#!/usr/bin/env python3
"""
Allele / mutation / tree analysis for every clone, in one run.

Input : ALL_CP_combined_wide_log10freq.csv  (output of run_CPtracer_all.sh)
        one row = one bartender cluster (= one allele), with
        Experiment, cluster_uid, clone_id, kmeans_cluster, Center, Cluster.Score, <Lineage columns>

Steps:
  0a. Cluster filter : keep only the k-means clusters given with --kmeans (e.g. c1 c2 c3 c9)
  0b. Overlap filter : remove alleles whose sequence from --allele-start on is exactly the same as
                       an allele under a different 21 bp barcode (removed_overlap_alleles.tsv)
  0b'. Small clones : clones left with fewer than --min-alleles alleles (default 2) after 0a-0b are
                       removed from all later steps (removed_small_clones.tsv)
  0c. Heatmap        : clone x Lineage heatmap of the clones left after 0a-0b (their remaining
                       alleles only), rows grouped by cluster in the --kmeans order
                       (heatmap_clones.png, heatmap_clones.tsv)
  (then the same logic as the original scripts)
  1. Alleleanalysis : align each allele to the reference, call mutations (Mut1, Mut2, ...)
  2. Count          : allele count per mutation per clone
  3. Tree           : per clone, weighted-Jaccard UPGMA tree of its alleles + allele visualization
  4. Poly           : per clone, collapse internal nodes that share the parent's mutations,
                      node x Lineage parameter matrix with depth, tree SVG
  5. Report         : filtered_alleles.csv  = every allele left after the filters (0a-0b'), all
                      input columns + all Lineage parameters + Mutations
                      filtered_clones.csv   = one row per clone left: cluster, 21 bp barcode, alleles
                      before / after the filters, Lineage values (sum of the remaining alleles)
  6. Combine        : All_ParentChild_28param_with_depth_combined.txt = Node_28param_with_depth.txt of
                      every clone in one table, with CloneID and kmeans_cluster (as Combine.phy), and
                      ParentMutations / ChildMutations (mutations shared by every allele under the node;
                      for a leaf, the allele's own) and ChildNewMutations (child's minus parent's)
  Resume: a re-run does only what is not finished. Steps 1-2 are reused when Alldata.txt and
  mutation.txt hold exactly the alleles left after this run's filters; a clone is skipped when its
  Node_28param_with_depth.txt exists and is newer than Alldata.txt; the heatmap is skipped when
  heatmap_clones.png is newer than the input. --force redoes everything.
  Per-clone results go to one folder per k-means cluster:
      <outdir>/Output/<kmeans_cluster>/<CloneID>/   (e.g. allele_tree/Output/c1/CP1_C3/)
  Trees are made only for clones in the clusters given with --kmeans (without --kmeans: every clone
  that has a cluster); clones without a cluster (NA) get no tree.
  (--no-cluster-folders keeps the old Output/<CloneID>/)

Mapping from the input file:
  AlleleID   = cluster_uid                     (e.g. CP1_12)
  CloneID    = clone_id                        (e.g. CP1_C3; same first 21 bp in one Experiment)
  allele seq = Center from position --allele-start (default 22, 1-based), i.e. the read after the
               21 bp clone barcode, starting at GAGTC like the reference
  parameters = the Lineage columns (log10((frequency + 1e-6) * 100))

Usage:
  python3 run_allele_tree_all.py ALL_CP_combined_wide_log10freq.csv --kmeans c1 c2 c3 c9
  python3 run_allele_tree_all.py ALL_CP_combined_wide_log10freq.csv --kmeans c9 c1 --overlap-scope experiment
  python3 run_allele_tree_all.py ALL_CP_combined_wide_log10freq.csv
  python3 run_allele_tree_all.py ALL_CP_combined_wide_log10freq.csv --outdir allele_tree \
          --min-alleles 2 --clones CP1_C1 CP1_C2 --no-svg

Requires: pandas, numpy, biopython, xlsxwriter, openpyxl, matplotlib (heatmap; or --no-heatmap),
          scipy (optional: row order inside each cluster), ete3 (+ PyQt5 for the SVG; or --no-svg)
"""
import argparse
import itertools
import math
import os
import sys
import warnings
from collections import defaultdict

import numpy as np
import pandas as pd

REFERENCE_SEQ = (
    "GAGTCGAGACGCTGACGATACCTTAGTCGACGTGCGCGCTCTCTGACGACTGCACGAAAGTCGACGAAGGGATAGTATGCGTACACG"
    "CGACCTTCGTCTGCGCGCTACGTATCACTGGAGAGCGCGCTCGACGACTAAGGATGAGACATGCAGCCACATCCCTTCGTCGTCTGTC"
    "GTGCAGTCTCAGGATACGTAGCACGGAGACGAAGG"
)
NON_PARAM_COLS = {"Experiment", "cluster_uid", "clone_id", "kmeans_cluster", "pass1_cluster", "contamination",
                  "Cluster.ID", "Center", "Cluster.Score"}
PSEUDO = 0.000001


# =====================================================================
# 0. Input
# =====================================================================
def load_input(path, allele_start):
    df = pd.read_csv(path)
    for c in ("cluster_uid", "clone_id", "Center"):
        if c not in df.columns:
            sys.exit(f"column '{c}' not found in {path}")
    param_cols = [c for c in df.columns if c not in NON_PARAM_COLS]
    # Lineage columns must be numbers; any other text column (e.g. a new annotation) is left out
    non_num = [c for c in param_cols if not pd.api.types.is_numeric_dtype(df[c])]
    if non_num:
        print(f"note: non-numeric columns not used as parameters: {' '.join(non_num)}")
        param_cols = [c for c in param_cols if c not in non_num]
    # barcodes that are not part of a clone (clone_id NA: no other barcode shares the first 21 bp)
    not_clone = df["clone_id"].isna() | df["clone_id"].astype(str).isin(["NA", "nan", ""])
    if not_clone.any():
        print(f"skipped {int(not_clone.sum())} alleles that are not in a clone (clone_id NA)")
        df = df[~not_clone].copy()
    df["AlleleID"] = df["cluster_uid"].astype(str)
    df["CloneID"] = df["clone_id"].astype(str)
    df["AlleleSeq"] = df["Center"].astype(str).str.strip().str.upper().str[allele_start - 1:]
    print(f"input: {len(df)} alleles, {df['CloneID'].nunique()} clones, {len(param_cols)} parameters")
    print(f"parameters: {' '.join(param_cols)}")
    return df, param_cols


# =====================================================================
# 0a-0c. Cluster filter, heatmap, overlap filter
# =====================================================================
def filter_clusters(df, kmeans):
    if not kmeans:
        # no --kmeans: keep every clone that has a k-means cluster; clones without one
        # (kmeans_cluster NA, e.g. removed as contamination) are dropped
        if "kmeans_cluster" not in df.columns:
            return df
        km = df["kmeans_cluster"].astype(str)
        na = df["kmeans_cluster"].isna() | km.isin(["NA", "nan", ""])
        out = df[~na].copy()
        print(f"step 0a: no --kmeans; dropped {int(na.sum())} alleles of clones without a cluster -> "
              f"{len(out)} alleles, {out['CloneID'].nunique()} clones in {' '.join(sorted(out['kmeans_cluster'].astype(str).unique()))}")
        return out
    if "kmeans_cluster" not in df.columns:
        sys.exit("--kmeans was given but the input has no kmeans_cluster column")
    have = set(df["kmeans_cluster"].astype(str))
    missing = [k for k in kmeans if k not in have]
    if missing:
        print(f"note: clusters not in the input: {' '.join(missing)}")
    out = df[df["kmeans_cluster"].astype(str).isin(kmeans)].copy()
    print(f"step 0a: kept clusters {' '.join(kmeans)} -> {len(out)} alleles, {out['CloneID'].nunique()} clones")
    return out


def clone_matrix(df, param_cols, scale):
    """Clone x Lineage values: allele frequencies summed per clone, then log10((sum + 1e-6) * scale)."""
    freq = (10 ** df[param_cols].astype(float)) / scale - PSEUDO
    freq = freq.clip(lower=0)
    freq["CloneID"] = df["CloneID"].values
    summed = freq.groupby("CloneID")[param_cols].sum()
    return np.log10((summed + PSEUDO) * scale)


def draw_heatmap(df, param_cols, kmeans, scale, outdir, vmin, vmax):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    mat = clone_matrix(df, param_cols, scale)
    km_of = df.groupby("CloneID")["kmeans_cluster"].first().astype(str)
    exp_of = df.groupby("CloneID")["Experiment"].first() if "Experiment" in df.columns else None
    order = kmeans or sorted(km_of.unique())
    rows, bands = [], []
    for k in order:
        ids = km_of.index[km_of == k].tolist()
        if not ids:
            continue
        sub = mat.loc[ids]
        if len(ids) > 2:                                   # rows within a cluster: hierarchical order
            try:
                from scipy.cluster.hierarchy import linkage, leaves_list
                ids = [ids[i] for i in leaves_list(linkage(sub.values, "average", metric="euclidean"))]
            except ImportError:
                ids = sub.sum(axis=1).sort_values(ascending=False).index.tolist()
        bands.append((k, len(rows), len(rows) + len(ids)))
        rows.extend(ids)
    m = mat.loc[rows]
    out = m.copy()
    out.insert(0, "kmeans_cluster", km_of.loc[rows].values)
    if exp_of is not None:
        out.insert(0, "Experiment", exp_of.loc[rows].values)
    out.to_csv(os.path.join(outdir, "heatmap_clones.tsv"), sep="\t")

    plt.rcParams.update({"font.size": 10, "savefig.dpi": 300, "savefig.bbox": "tight"})
    h = min(max(4.0, 0.012 * len(rows) + 2.5), 14.0)
    fig, ax = plt.subplots(figsize=(max(6.0, 0.28 * len(param_cols) + 2.5), h))
    im = ax.imshow(m.values, aspect="auto", interpolation="nearest",
                   cmap=matplotlib.colors.LinearSegmentedColormap.from_list("bwr3", ["blue", "white", "red"]),
                   vmin=vmin, vmax=vmax)
    ax.set_xticks(range(len(param_cols)), param_cols, rotation=90, fontsize=9)
    ax.set_yticks([(a + b - 1) / 2 for _, a, b in bands], [f"{k} (n={b - a})" for k, a, b in bands], fontsize=10)
    ax.tick_params(length=0)
    for _, a, b in bands[1:]:
        ax.axhline(a - 0.5, color="black", lw=1.2)
    for sp in ax.spines.values():
        sp.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
    cb.set_label(f"log10((frequency + 1e-6) x {scale:g})")
    ax.set_title(f"Clones in {' '.join(order)} ({len(rows)} clones)", loc="left")
    path = os.path.join(outdir, "heatmap_clones.png")
    fig.savefig(path)
    plt.close(fig)
    print(f"step 0c: heatmap of {len(rows)} clones x {len(param_cols)} Lineages -> {path}")


def drop_small_clones(df, min_alleles, outdir):
    """Drop clones left with fewer than min_alleles alleles (subclones) after the filters."""
    sizes = df.groupby("CloneID")["AlleleID"].transform("size")
    small = sizes < min_alleles
    gone = df.loc[small].groupby("CloneID").size()
    cols = [c for c in ("Experiment", "kmeans_cluster") if c in df.columns]
    info = df.loc[small].groupby("CloneID")[cols].first() if cols else pd.DataFrame(index=gone.index)
    info["n_alleles_left"] = gone
    info.to_csv(os.path.join(outdir, "removed_small_clones.tsv"), sep="\t")
    out = df[~small].copy()
    print(f"step 0b': {len(gone)} clones with < {min_alleles} alleles left after the filters removed "
          f"-> {len(out)} alleles in {out['CloneID'].nunique()} clones")
    return out


def write_filtered_report(df, df_before, param_cols, allele_start, outdir):
    """filtered_alleles.csv (allele level) and filtered_clones.csv (clone level) after the filters."""
    drop = {"AlleleID", "CloneID", "AlleleSeq"}
    lead = [c for c in ("Experiment", "kmeans_cluster", "clone_id", "cluster_uid") if c in df.columns]
    rest = [c for c in df.columns if c not in drop and c not in lead and c not in param_cols and c != "Mutations"]
    cols = lead + rest + (["Mutations"] if "Mutations" in df.columns else []) + param_cols
    df[cols].to_csv(os.path.join(outdir, "filtered_alleles.csv"), index=False)

    bc = df["Center"].astype(str).str.strip().str.upper().str[:allele_start - 1]
    g = df.assign(_bc=bc.values).groupby("CloneID")
    clones = pd.DataFrame({
        "Experiment": g["Experiment"].first() if "Experiment" in df.columns else "",
        "kmeans_cluster": g["kmeans_cluster"].first() if "kmeans_cluster" in df.columns else "",
        f"barcode_{allele_start - 1}bp": g["_bc"].first(),
        "n_alleles_before_filters": df_before.groupby("CloneID").size(),
        "n_alleles_after_filters": g.size(),
    }).loc[g.size().index]
    clones = clones.join(clone_matrix(df, param_cols, SCALE_FOR_REPORT[0]))
    clones.index.name = "CloneID"
    clones.to_csv(os.path.join(outdir, "filtered_clones.csv"))
    print(f"report: filtered_alleles.csv ({len(df)} alleles x {len(param_cols)} parameters), "
          f"filtered_clones.csv ({len(clones)} clones)")


SCALE_FOR_REPORT = [100]


def load_previous_mutations(df, outdir):
    """Reuse steps 1-2 when Alldata.txt / mutation.txt hold exactly the alleles of this run."""
    ad, mt = os.path.join(outdir, "Alldata.txt"), os.path.join(outdir, "mutation.txt")
    if not (os.path.isfile(ad) and os.path.isfile(mt)):
        return None
    try:
        prev = pd.read_csv(ad, sep="\t", usecols=["AlleleID", "Mutations"], dtype=str)
        mutation_df = pd.read_csv(mt, sep="\t", dtype={"MutationID": str})
    except Exception as e:
        print(f"note: could not read the previous Alldata.txt / mutation.txt ({e}); steps 1-2 are redone")
        return None
    if set(prev["AlleleID"]) != set(df["AlleleID"]) or len(prev) != len(df) or "FM" not in mutation_df.columns:
        print("note: previous Alldata.txt holds other alleles than this run's filters leave; steps 1-2 are redone")
        return None
    out = df.copy()
    out["Mutations"] = out["AlleleID"].map(dict(zip(prev["AlleleID"], prev["Mutations"].fillna("-"))))
    print(f"steps 1-2: skip (done) - reused Alldata.txt and mutation.txt "
          f"({len(mutation_df)} mutations, {len(out)} alleles)")
    return out, mutation_df


def clone_done(cdir, ref_time):
    node = os.path.join(cdir, "Node_28param_with_depth.txt")
    if not (os.path.isfile(node) and os.path.getmtime(node) >= ref_time):
        return False
    for f in ("Clone.dnd", "Poly.dnd", "AlleleParams.txt"):
        if not os.path.isfile(os.path.join(cdir, f)):
            return False
    return True


def node_mutations(dnd, allele_mutations):
    """Node / leaf name -> mutations shared by all its alleles (leaf: its own), from Poly_withNodeID.dnd."""
    from Bio import Phylo
    tree = Phylo.read(dnd, "newick")
    out = {}

    def walk(clade):
        if clade.is_terminal():
            m = {x for x in allele_mutations.get(str(clade.name), set()) if x and x != "-"}
        else:
            sets = [walk(c) for c in clade.clades]
            m = set.intersection(*sets) if sets else set()
        if clade.name is not None:
            out[str(clade.name)] = m
        return m
    walk(tree.root)
    return out


def fmt_muts(m):
    return ", ".join(sorted(m, key=mut_sort_key)) if m else "-"


def combine_parent_child(summary, outdir, allele_mutations,
                         out_name="All_ParentChild_28param_with_depth_combined.txt"):
    """As Combine.phy: Node_28param_with_depth.txt of every clone in one table, with CloneID, plus the
    mutations of each parent and child (mutations shared by all alleles under the node; for a leaf,
    the allele's own) and the mutations the child has beyond its parent."""
    parts, n = [], 0
    for s in summary:
        cdir = os.path.join(outdir, s["folder"])
        f = os.path.join(cdir, "Node_28param_with_depth.txt")
        if not os.path.isfile(f) or os.path.getsize(f) == 0:
            continue
        t = pd.read_csv(f, sep="\t", dtype={"ParentID": str, "ChildID": str})
        if t.empty:
            continue
        dnd = os.path.join(cdir, "Poly_withNodeID.dnd")
        nm = node_mutations(dnd, allele_mutations) if os.path.isfile(dnd) else {}
        pm = t["ParentID"].map(lambda x: nm.get(x))
        cm = t["ChildID"].map(lambda x: nm.get(x))
        t.insert(0, "kmeans_cluster", s["kmeans_cluster"])
        t.insert(0, "CloneID", s["CloneID"])
        pos = t.columns.get_loc("ParentDepth") + 1
        t.insert(pos, "ParentMutations", [fmt_muts(m) if m is not None else "NA" for m in pm])
        t.insert(pos + 1, "ChildMutations", [fmt_muts(m) if m is not None else "NA" for m in cm])
        t.insert(pos + 2, "ChildNewMutations",
                 [fmt_muts(c - p) if (c is not None and p is not None) else "NA" for p, c in zip(pm, cm)])
        parts.append(t)
        n += 1
    path = os.path.join(outdir, out_name)
    out = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    out.to_csv(path, sep="\t", index=False)
    print(f"combine: {path}  ({n} clones, {len(out)} parent-child rows, with parent / child mutations)")


def remove_overlapping_alleles(df, allele_start, scope, outdir):
    """Drop alleles whose sequence (from allele_start on) also occurs under a different barcode."""
    bc = df["Center"].astype(str).str.strip().str.upper().str[:allele_start - 1]
    key = df["AlleleSeq"] if scope == "all" else df["Experiment"].astype(str) + "|" + df["AlleleSeq"]
    n_bc = bc.groupby(key).nunique()
    bad_keys = set(n_bc.index[n_bc > 1])
    bad = key.isin(bad_keys)
    removed = df.loc[bad, [c for c in ("Experiment", "CloneID", "AlleleID", "kmeans_cluster") if c in df.columns]].copy()
    removed["barcode"] = bc[bad].values
    removed["n_barcodes_with_this_allele"] = key[bad].map(n_bc).values
    removed["AlleleSeq"] = df.loc[bad, "AlleleSeq"].values
    removed.sort_values(["AlleleSeq", "CloneID"]).to_csv(os.path.join(outdir, "removed_overlap_alleles.tsv"), sep="\t", index=False)
    out = df[~bad].copy()
    print(f"step 0b: {len(bad_keys)} allele sequences found under 2+ barcodes ({'all Experiments' if scope == 'all' else 'within each Experiment'}) "
          f"-> {int(bad.sum())} alleles removed, {len(out)} alleles in {out['CloneID'].nunique()} clones left")
    return out


# =====================================================================
# 1. Alleleanalysis: alignment to the reference and mutation calling
# =====================================================================
def make_aligner():
    """Global alignment, match 2, mismatch -1, gap open -2, gap extend -0.5 (as pairwise2.globalms)."""
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            from Bio import pairwise2

        def align(ref, alt):
            aln = pairwise2.align.globalms(ref, alt, 2, -1, -2, -0.5, one_alignment_only=True)[0]
            return aln.seqA, aln.seqB
        return align
    except ImportError:  # newer Biopython without pairwise2
        from Bio import Align
        aligner = Align.PairwiseAligner()
        aligner.mode = "global"
        aligner.match_score, aligner.mismatch_score = 2, -1
        aligner.open_gap_score, aligner.extend_gap_score = -2, -0.5

        def align(ref, alt):
            a = aligner.align(ref, alt)[0]
            return a[0], a[1]
        print("note: Bio.pairwise2 not available; using PairwiseAligner with the same scores")
        return align


def call_mutations(ref_aln, alt_aln, mutation_dict, counter):
    ref_pos_map, ref_pos = [], 0
    for c in ref_aln:
        if c != "-":
            ref_pos += 1
            ref_pos_map.append(ref_pos)
        else:
            ref_pos_map.append(None)

    mutations, i = [], 0
    while i < len(ref_aln):
        if ref_aln[i] != alt_aln[i]:
            start, ref_block, alt_block = i, [], []
            while i < len(ref_aln) and ref_aln[i] != alt_aln[i]:
                ref_block.append(ref_aln[i])
                alt_block.append(alt_aln[i])
                i += 1
            end = i
            ref_start = next((ref_pos_map[j] for j in range(start, end) if ref_pos_map[j] is not None), None)
            ref_end = next((ref_pos_map[j] for j in reversed(range(start, end)) if ref_pos_map[j] is not None), None)
            if ref_start is None and ref_end is None:          # insertion only
                insert_pos = None
                for back_i in range(start - 1, -1, -1):
                    if ref_pos_map[back_i] is not None:
                        insert_pos = ref_pos_map[back_i] + 1
                        break
                if insert_pos is None:
                    insert_pos = 1
                ref_start = ref_end = insert_pos
            else:
                if ref_start is None:
                    ref_start = start + 1
                if ref_end is None:
                    ref_end = end
            key = (ref_start, ref_end, "".join(ref_block), "".join(alt_block))
            if key not in mutation_dict:
                mutation_dict[key] = f"Mut{counter[0]}"
                counter[0] += 1
            mutations.append(mutation_dict[key])
        else:
            i += 1
    return mutations


def annotate_type(ref, alt):
    if set(alt) == {"-"}:
        return "deletion"
    if set(ref) == {"-"}:
        return "insertion"
    return "replacement"


def allele_analysis(df, ref_seq, outdir):
    align = make_aligner()
    mutation_dict, counter, cache = {}, [1], {}
    muts_per_allele = []
    n = len(df)
    for k, seq in enumerate(df["AlleleSeq"], 1):
        if seq not in cache:                       # identical sequences are aligned once
            ref_aln, alt_aln = align(ref_seq, seq)
            cache[seq] = call_mutations(ref_aln, alt_aln, mutation_dict, counter)
        muts_per_allele.append(cache[seq])
        if k % 5000 == 0 or k == n:
            print(f"  aligned {k}/{n}")

    df = df.copy()
    df["Mutations"] = [", ".join(m) if m else "-" for m in muts_per_allele]

    mutation_df = pd.DataFrame([
        {"MutationID": mid, "Alignment_Position": f"{s}-{e}",
         "Ref_Aligned": r.replace("-", "∅"), "Alt_Aligned": a.replace("-", "∅"),
         "Anno": annotate_type(r, a)}
        for (s, e, r, a), mid in mutation_dict.items()
    ])
    with open(os.path.join(outdir, "Alleles.txt"), "w") as f:
        for aid, seq in zip(df["AlleleID"], df["AlleleSeq"]):
            f.write(f"{aid}\t{seq}\n")
    with pd.ExcelWriter(os.path.join(outdir, "allele_mutation_aligned_summary.xlsx")) as w:
        mutation_df.drop(columns="Anno").to_excel(w, sheet_name="AlignedMutations", index=False)
        df[["AlleleID", "Mutations"]].to_excel(w, sheet_name="Alleles", index=False)
    print(f"step 1: {len(mutation_dict)} mutations in {len(df)} alleles "
          f"({len(cache)} unique sequences)")
    return df, mutation_df


# =====================================================================
# 2. Count: allele count per mutation per clone (+ FM = alleles with the mutation, all clones)
# =====================================================================
def mut_sort_key(x):
    x = str(x)
    if x.startswith("Mut"):
        try:
            return (0, int(x[3:]))
        except ValueError:
            return (0, x)
    return (1, x)


def count_mutations(df, mutation_df, outdir):
    counts = defaultdict(lambda: defaultdict(int))
    for clone, muts in zip(df["CloneID"], df["Mutations"]):
        for m in {m.strip() for m in str(muts).split(",") if m.strip()}:
            counts[clone][m] += 1
    all_muts = sorted({m for d in counts.values() for m in d}, key=mut_sort_key)
    clones = sorted(counts)
    out = pd.DataFrame(0, index=all_muts, columns=clones, dtype=int)
    for c in clones:
        for m, v in counts[c].items():
            out.at[m, c] = v
    out.index.name = "Mut"
    out.reset_index().to_csv(os.path.join(outdir, "mut_counts_per_clone_corrected.txt"), sep="\t", index=False)

    fm = out.sum(axis=1)                                   # alleles carrying each mutation
    mutation_df = mutation_df.copy()
    mutation_df["FM"] = mutation_df["MutationID"].map(fm).fillna(0).astype(int)
    mutation_df.to_csv(os.path.join(outdir, "mutation.txt"), sep="\t", index=False)
    print(f"step 2: {len(all_muts)} mutations x {len(clones)} clones")
    return mutation_df


# =====================================================================
# 3. Tree: weighted-Jaccard UPGMA per clone
# =====================================================================
class Node:
    def __init__(self, name, distance=0.0, left=None, right=None):
        self.name, self.distance, self.left, self.right = name, distance, left, right

    def to_newick(self):
        if self.left is None and self.right is None:
            return self.name
        return (f"({self.left.to_newick()}:{self.left.distance:.5f},"
                f"{self.right.to_newick()}:{self.right.distance:.5f})")


def weighted_jaccard(s1, s2, weights):
    all_mut, inter = set(s1) | set(s2), set(s1) & set(s2)
    num = sum(weights.get(m, 0) for m in inter)
    den = sum(weights.get(m, 0) for m in all_mut)
    return 1 - num / den if den > 0 else 1.0


def upgma(alleles, weights):
    alleles = dict(alleles)
    clusters = {name: Node(name) for name in alleles}
    cache = {}

    def dist(a, b):
        key = tuple(sorted((a, b)))
        if key not in cache:
            cache[key] = weighted_jaccard(alleles[a], alleles[b], weights)
        return cache[key]

    while len(clusters) > 1:
        a, b = min(itertools.combinations(clusters.keys(), 2), key=lambda x: dist(x[0], x[1]))
        d = dist(a, b) / 2
        new_name = f"{a}_{b}"
        new_node = Node(new_name, 0.0, left=clusters[a], right=clusters[b])
        clusters[a].distance = clusters[b].distance = d
        clusters[new_name] = new_node
        del clusters[a], clusters[b]
        alleles[new_name] = alleles[a]          # as in the original script
    return list(clusters.values())[0]


def compute_weights(alleles, mutation_df, fm_denominator):
    n = len(alleles)
    weights = {}
    for mid, fm in zip(mutation_df["MutationID"], mutation_df["FM"]):
        weights[mid] = (fm - 1) / fm_denominator
    within = defaultdict(int)
    for muts in alleles.values():
        for m in set(muts):
            within[m] += 1
    for m in list(weights):
        w = within.get(m, 0) / n - weights[m]
        weights[m] = 1 / n if w < 0 else w
    return weights


def get_leaves(node):
    if node.left is None and node.right is None:
        return [node.name]
    return get_leaves(node.left) + get_leaves(node.right)


def visualize_alleles(mutation_df, order_df, output_file):
    import xlsxwriter
    mut = mutation_df.copy()
    mut[["start", "end"]] = mut["Alignment_Position"].str.split("-", expand=True).astype(int)
    a = order_df.copy()
    a["MutationID"] = a["Mutations"].str.replace(" ", "").str.split(",")
    merged = a.explode("MutationID").merge(mut, on="MutationID", how="left")
    max_pos = int(mut["end"].max()) if len(mut) else 0

    wb = xlsxwriter.Workbook(output_file)
    ws = wb.add_worksheet()
    color_map = {"deletion": "#0000FF", "insertion": "#FF0000", "replacement": "#FFFF00"}
    fmt = {k: wb.add_format({"bg_color": v}) for k, v in color_map.items()}
    ws.write(0, 0, "AlleleID")
    for pos in range(1, max_pos + 1):
        ws.write(0, pos, pos)
    for row_idx, aid in enumerate(order_df["AlleleID"], start=1):
        ws.write(row_idx, 0, aid)
        for _, m in merged[merged["AlleleID"] == aid].iterrows():
            if pd.isna(m["start"]):            # allele without mutations ("-")
                continue
            f = fmt.get(m["Anno"])
            for col in range(int(m["start"]), int(m["end"]) + 1):
                ws.write(row_idx, col, "", f)
    wb.close()


def tree_for_clone(df_c, param_cols, mutation_df, fm_denominator, clone_dir, xlsx):
    os.makedirs(clone_dir, exist_ok=True)
    clone = df_c["CloneID"].iloc[0]
    df_c[["CloneID", "AlleleID", "Mutations"]].to_csv(os.path.join(clone_dir, "Clone.txt"), sep="\t", index=False)
    df_c[["AlleleID"] + param_cols].to_csv(os.path.join(clone_dir, "AlleleParams_original.txt"), sep="\t", index=False)

    alleles = {aid: [m.strip() for m in muts.split(",")] for aid, muts in zip(df_c["AlleleID"], df_c["Mutations"])}
    weights = compute_weights(alleles, mutation_df, fm_denominator)
    root = upgma(alleles, weights)
    with open(os.path.join(clone_dir, "Clone.dnd"), "w") as f:
        f.write(root.to_newick() + ";\n")

    leaves = get_leaves(root)
    order_df = pd.DataFrame({"AlleleID": leaves, "Mutations": [",".join(alleles[l]) for l in leaves]})
    order_df.to_csv(os.path.join(clone_dir, "Clone_order.txt"), sep="\t", index=False)
    params = df_c[["AlleleID"] + param_cols].set_index("AlleleID").loc[leaves].reset_index()
    params.to_csv(os.path.join(clone_dir, "AlleleParams.txt"), sep="\t", index=False)
    if xlsx:
        visualize_alleles(mutation_df, order_df, os.path.join(clone_dir, "allele_visualization.xlsx"))


# =====================================================================
# 4. Poly: simplify tree, node parameter matrix, SVG
# =====================================================================
def compute_common_mutations(clade, allele_mutations):
    if not clade.clades:
        clade.common_mutations = allele_mutations.get(clade.name, set())
    else:
        child_sets = [compute_common_mutations(c, allele_mutations) for c in clade.clades]
        clade.common_mutations = set.intersection(*child_sets) if child_sets else set()
    return clade.common_mutations


def simplify_tree(clade):
    new_children = []
    for c in clade.clades:
        simplify_tree(c)
        if (not c.is_terminal()) and c.common_mutations == clade.common_mutations:
            new_children.extend(c.clades)
        else:
            new_children.append(c)
    clade.clades = new_children


def to_newick(clade):
    if not clade.clades:
        return clade.name
    return "(" + ",".join(to_newick(c) for c in clade.clades) + ")"


def write_common_mutations_file(clade, f, prefix="Node"):
    node_id = getattr(clade, "name", None) or prefix
    f.write(f"{node_id}\t{', '.join(sorted(clade.common_mutations))}\n")
    for i, c in enumerate(clade.clades):
        write_common_mutations_file(c, f, f"{node_id}_{i + 1}")


def assign_node_ids(tree):
    node_map, counter = {}, [1]

    def assign(clade):
        if not clade.is_terminal():
            if clade == tree.root:
                clade.name = "Root"
            else:
                clade.name = f"Node{counter[0]}"
                counter[0] += 1
            node_map[clade.name] = clade
        for sub in clade.clades:
            assign(sub)
    assign(tree.root)
    return node_map


def calculate_depths(tree):
    depths = {}

    def walk(clade, d):
        if clade.name:
            depths[clade.name] = d
        for c in clade.clades:
            walk(c, d + 1)
    walk(tree.root, 0)
    return depths


def collect_leaves(clade):
    if clade.is_terminal():
        return [clade.name]
    out = []
    for c in clade.clades:
        out.extend(collect_leaves(c))
    return out


def node_parameter_matrix(poly_dnd, param_file, out_matrix, out_dnd, scale):
    from Bio import Phylo
    # back to frequency: value = log10((freq + 1e-6) * scale)  ->  freq = 10**value / scale - 1e-6
    df = pd.read_csv(param_file, sep="\t", index_col=0)
    freq = (10 ** df.astype(float)) / scale - PSEUDO
    tree = Phylo.read(poly_dnd, "newick")
    node_map = assign_node_ids(tree)
    depths = calculate_depths(tree)
    Phylo.write(tree, out_dnd, "newick")

    to_log = lambda v: np.log10((v + PSEUDO) * scale)
    leaf_params = {l.name: to_log(freq.loc[l.name]) for l in tree.get_terminals() if l.name in freq.index}
    node_params = {}
    for nid, clade in node_map.items():
        valid = [l for l in collect_leaves(clade) if l in freq.index]
        if valid:
            node_params[nid] = to_log(freq.loc[valid].sum())   # sum of leaf frequencies

    rows = []
    for pid, pclade in node_map.items():
        pvec = node_params.get(pid)
        if pvec is None:
            continue
        for child in pclade.clades:
            cvec = leaf_params.get(child.name) if child.is_terminal() else node_params.get(child.name)
            if cvec is not None:
                rows.append([pid, child.name, depths.get(pid)] + pvec.tolist() + cvec.tolist())
    cols = (["ParentID", "ChildID", "ParentDepth"]
            + [f"parent_{c}" for c in freq.columns] + [f"child_{c}" for c in freq.columns])
    pd.DataFrame(rows, columns=cols).to_csv(out_matrix, sep="\t", index=False)
    return len(rows)


def visualize_tree(poly_dnd, svg_out):
    from ete3 import Tree, TreeStyle, NodeStyle
    t = Tree(poly_dnd, format=1)
    colors = ["red", "blue", "green", "purple", "orange", "cyan", "magenta", "gold", "brown"]
    node_colors = {}
    for idx, node in enumerate(t.traverse("preorder")):
        node_colors[node] = colors[idx % len(colors)]
        ns = NodeStyle()
        ns["fgcolor"], ns["size"], ns["shape"] = node_colors[node], 10, "sphere"
        ns["hz_line_width"] = ns["vt_line_width"] = 1
        node.set_style(ns)

    def layout(node):
        if node.up:
            node.img_style["vt_line_color"] = node_colors[node]
            node.img_style["hz_line_color"] = node_colors[node.up]
        else:
            node.img_style["hz_line_color"] = node_colors[node]

    ts = TreeStyle()
    ts.layout_fn = layout
    ts.show_leaf_name, ts.show_branch_length, ts.show_branch_support = False, True, False
    ts.scale, ts.branch_vertical_margin = 1000, 0
    t.render(svg_out, tree_style=ts, w=1600)


def poly_for_clone(clone_dir, allele_mutations, scale, svg):
    from Bio import Phylo
    tree = Phylo.read(os.path.join(clone_dir, "Clone.dnd"), "newick")
    compute_common_mutations(tree.root, allele_mutations)
    simplify_tree(tree.root)
    poly_dnd = os.path.join(clone_dir, "Poly.dnd")
    with open(poly_dnd, "w") as f:
        f.write(to_newick(tree.root) + ";\n")
    with open(os.path.join(clone_dir, "Poly_common_mutations.txt"), "w") as f:
        write_common_mutations_file(tree.root, f)
    n = node_parameter_matrix(poly_dnd, os.path.join(clone_dir, "AlleleParams.txt"),
                              os.path.join(clone_dir, "Node_28param_with_depth.txt"),
                              os.path.join(clone_dir, "Poly_withNodeID.dnd"), scale)
    svg_ok = None
    if svg:
        try:
            visualize_tree(poly_dnd, os.path.join(clone_dir, "Poly_correct_parent_branches.svg"))
            svg_ok = True
        except Exception as e:                       # e.g. no PyQt5 for ete3 rendering
            svg_ok = f"{type(e).__name__}: {e}"
    return n, svg_ok


# =====================================================================
# Main
# =====================================================================
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", help="ALL_CP_combined_wide_log10freq.csv")
    ap.add_argument("--outdir", default="allele_tree", help="output directory (default: allele_tree)")
    ap.add_argument("--reference", default=REFERENCE_SEQ, help="reference sequence")
    ap.add_argument("--allele-start", type=int, default=22,
                    help="1-based position in Center where the allele (reference) part starts (default 22)")
    ap.add_argument("--min-alleles", type=int, default=2,
                    help="keep (and build trees for) only clones with at least this many alleles after the filters (default 2)")
    ap.add_argument("--clones", nargs="+", help="only these clone_ids for the tree steps")
    ap.add_argument("--kmeans", nargs="+",
                    help="keep only these k-means clusters, e.g. c1 c2 c3 c9; also the heatmap's row order")
    ap.add_argument("--overlap-scope", choices=["all", "experiment"], default="all",
                    help="where to look for the same allele under another barcode: all Experiments (default) "
                         "or only within the same Experiment")
    ap.add_argument("--no-overlap-filter", action="store_true", help="skip step 0b")
    ap.add_argument("--no-heatmap", action="store_true", help="skip step 0c")
    ap.add_argument("--heatmap-only", action="store_true",
                    help="run only steps 0a-0c (filters + heatmap) and stop; no alignment or trees")
    ap.add_argument("--heatmap-range", nargs=2, type=float, default=[-4, 0], metavar=("MIN", "MAX"),
                    help="colour range of the heatmap (default -4 0: 0 to 1%% frequency at scale 100)")
    ap.add_argument("--scale", type=float, default=100,
                    help="scale of the input values, log10((freq + 1e-6) * scale) (default 100)")
    ap.add_argument("--fm-denominator", type=float, default=None,
                    help="denominator of the global mutation weight (FM - 1) / D (default: number of alleles)")
    ap.add_argument("--no-xlsx", action="store_true", help="skip allele_visualization.xlsx per clone")
    ap.add_argument("--no-svg", action="store_true", help="skip tree SVG per clone")
    ap.add_argument("--no-cluster-folders", action="store_true",
                    help="put every clone directly in Output/<CloneID>/ instead of Output/<kmeans_cluster>/<CloneID>/")
    ap.add_argument("--force", action="store_true",
                    help="redo every step (default: skip steps and clones already finished in --outdir)")
    args = ap.parse_args()
    SCALE_FOR_REPORT[0] = args.scale

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")   # ete3 rendering without a display
    os.makedirs(args.outdir, exist_ok=True)
    clone_base = os.path.join(args.outdir, "Output")

    df, param_cols = load_input(args.input, args.allele_start)

    # 0a. cluster filter
    df = filter_clusters(df, args.kmeans)
    if df.empty:
        sys.exit("no alleles left after the cluster filter")
    df_before = df
    # 0b. overlap filter
    if not args.no_overlap_filter:
        df = remove_overlapping_alleles(df, args.allele_start, args.overlap_scope, args.outdir)
        if df.empty:
            sys.exit("no alleles left after the overlap filter")
    # 0b'. clones that no longer have >= min_alleles subclones are dropped from everything below
    df = drop_small_clones(df, args.min_alleles, args.outdir)
    if df.empty:
        sys.exit(f"no clone has >= {args.min_alleles} alleles after the filters")
    # 0c. heatmap of the clones (and alleles) left after the filters
    heat_png = os.path.join(args.outdir, "heatmap_clones.png")
    if (not args.no_heatmap and not args.force and os.path.isfile(heat_png)
            and os.path.getmtime(heat_png) >= os.path.getmtime(args.input)):
        print(f"step 0c: skip (done) - {heat_png}")
    elif not args.no_heatmap:
        try:
            draw_heatmap(df, param_cols, args.kmeans, args.scale, args.outdir, *args.heatmap_range)
        except ImportError as e:
            print(f"note: heatmap not drawn ({e}); install matplotlib or use --no-heatmap")
            if args.heatmap_only:
                sys.exit(1)
    if args.heatmap_only:
        write_filtered_report(df, df_before, param_cols, args.allele_start, args.outdir)
        print(f"done (--heatmap-only): {args.outdir}")
        return

    # 1-2. mutations, counts + FM (reused if a previous run left them for exactly these alleles)
    prev = None if args.force else load_previous_mutations(df, args.outdir)
    if prev is not None:
        df, mutation_df = prev
    else:
        df, mutation_df = allele_analysis(df, args.reference.upper(), args.outdir)
        mutation_df = count_mutations(df, mutation_df, args.outdir)
        alldata = df[["CloneID", "AlleleID", "Mutations"] + param_cols]
        alldata.to_csv(os.path.join(args.outdir, "Alldata.txt"), sep="\t", index=False)
        info_cols = [c for c in ("Experiment", "CloneID", "AlleleID", "kmeans_cluster", "Center", "AlleleSeq") if c in df.columns]
        df[info_cols].to_csv(os.path.join(args.outdir, "AlleleInfo.txt"), sep="\t", index=False)
    ref_time = os.path.getmtime(os.path.join(args.outdir, "Alldata.txt"))

    # 5. report of every allele / clone left after the filters
    write_filtered_report(df, df_before, param_cols, args.allele_start, args.outdir)

    fm_den = args.fm_denominator or df["AlleleID"].nunique()
    allele_mutations = {aid: {m.strip() for m in muts.split(",")} for aid, muts in zip(df["AlleleID"], df["Mutations"])}

    # 3 + 4. per clone
    sizes = df.groupby("CloneID").size()
    clones = [c for c in sizes.index if sizes[c] >= args.min_alleles]
    if args.clones:
        clones = [c for c in clones if c in set(args.clones)]
    print(f"steps 3-4: {len(clones)} clones with >= {args.min_alleles} alleles "
          f"({(sizes < args.min_alleles).sum()} smaller clones skipped)")

    # k-means cluster of each clone -> sub-folder of Output/
    if "kmeans_cluster" in df.columns and not args.no_cluster_folders:
        km_of = df.groupby("CloneID")["kmeans_cluster"].first().fillna("NA").astype(str).replace({"nan": "NA", "": "NA"})
    else:
        km_of = None
    summary, svg_errors, n_skip = [], 0, 0
    for k, clone in enumerate(clones, 1):
        km = km_of.get(clone, "NA") if km_of is not None else None
        cdir = os.path.join(clone_base, km, clone) if km is not None else os.path.join(clone_base, clone)
        if not args.force and clone_done(cdir, ref_time):
            with open(os.path.join(cdir, "Node_28param_with_depth.txt")) as fh:
                n_edges = max(sum(1 for line in fh if line.strip()) - 1, 0)
            n_skip += 1
            svg_path = os.path.join(cdir, "Poly_correct_parent_branches.svg")
            if not args.no_svg and not os.path.isfile(svg_path):      # only the missing SVG
                try:
                    visualize_tree(os.path.join(cdir, "Poly.dnd"), svg_path)
                except Exception as e:
                    svg_errors += 1
                    if svg_errors == 1:
                        print(f"  note: SVG not written ({type(e).__name__}: {e}); use --no-svg to skip it")
            summary.append({"CloneID": clone, "kmeans_cluster": km if km is not None else "",
                            "folder": os.path.relpath(cdir, args.outdir), "n_alleles": int(sizes[clone]),
                            "n_parent_child_rows": n_edges, "status": "ok (done before)"})
            if k % 100 == 0 or k == len(clones):
                print(f"  clones done {k}/{len(clones)}  ({n_skip} skipped as already finished)")
            continue
        try:
            tree_for_clone(df[df["CloneID"] == clone], param_cols, mutation_df, fm_den, cdir, not args.no_xlsx)
            n_edges, svg_ok = poly_for_clone(cdir, allele_mutations, args.scale, not args.no_svg)
            status = "ok"
            if isinstance(svg_ok, str):
                svg_errors += 1
                if svg_errors == 1:
                    print(f"  note: SVG not written ({svg_ok}); use --no-svg to skip it")
        except Exception as e:
            n_edges, status = 0, f"FAIL {type(e).__name__}: {e}"
            print(f"  [FAIL] {clone}: {status}")
        summary.append({"CloneID": clone, "kmeans_cluster": km if km is not None else "",
                        "folder": os.path.relpath(cdir, args.outdir), "n_alleles": int(sizes[clone]), "n_parent_child_rows": n_edges, "status": status})
        if k % 100 == 0 or k == len(clones):
            print(f"  clones done {k}/{len(clones)}  ({n_skip} skipped as already finished)")

    sm = pd.DataFrame(summary)
    sm.to_csv(os.path.join(args.outdir, "clone_summary.txt"), sep="\t", index=False)
    if km_of is not None and len(sm):
        # one summary per cluster folder as well
        for km, g in sm.groupby("kmeans_cluster"):
            d = os.path.join(clone_base, km)
            os.makedirs(d, exist_ok=True)
            g.to_csv(os.path.join(d, "clone_summary.txt"), sep="\t", index=False)
        print("trees per cluster folder: " + ", ".join(f"{km}={n}" for km, n in sm["kmeans_cluster"].value_counts().sort_index().items()))
    # 6. parent-child rows of every clone in one table (as Combine.phy)
    combine_parent_child(summary, args.outdir, allele_mutations)
    n_fail = sum(not s["status"].startswith("ok") for s in summary)
    print(f"done: {args.outdir}  ({len(summary) - n_fail} clones ok, {n_fail} failed"
          + (f", SVG skipped for {svg_errors}" if svg_errors else "") + ")")


if __name__ == "__main__":
    main()
