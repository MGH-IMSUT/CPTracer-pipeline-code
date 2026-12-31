#!/usr/bin/env python3
"""
Simulation of scratchpad mutation accumulation over a clone's divisions (based on mulSimud.phy).

Each simulated clone starts from an unedited root cell. In every generation each cell has
--children daughters; each daughter draws one new mutation, with probability proportional to FM,
among the mutations whose two end sites are both still unedited in its parent (inner sites may
overlap earlier mutations). Earlier mutations that overlap the new one are removed. After
--generations generations the leaves are the alleles of the clone.

Input: allele_tree/mutation.txt, the output of run_allele_tree_all.py (found automatically when this
script sits in the same folder as the other CPtracer scripts; or give --input). It holds MutationID,
Alignment_Position ("start-end") and FM. Each mutation covers the reference positions start..end and
is assigned to the Cas9 target sites (protospacer + PAM) it overlaps: the 6 sites of the scratchpad,
Site1-Site6 from 5' to 3' (TARGET_SITES below). Mutations that touch no target site, and mutations
with FM = 0, are never drawn. --sites gives other site positions; --per-position makes every
reference position its own site.

Output (folder --outdir, default mutation_simulation/):
  All_Allele_Mutations.txt   Simulation, CloneID, SubCloneID, AlleleID, Mutations
  Mut_used.txt               the MutationID / FM / site table that was used
  trees/Tree_c1.dnd ...      one Newick tree per simulated clone (leaves = AlleleID), as mulSimud.phy
  Ground truth (the true lineage of every simulated cell, for checking tree reconstruction):
  GroundTruth_lineage.txt    one row per cell (root, every internal cell, every leaf): Simulation,
                             CloneID, SubCloneID, ParentID, Generation, AlleleID (leaves),
                             NewMutation (drawn in this cell; "-" if none could be drawn),
                             LostMutations (earlier mutations erased by the overlap),
                             Mutations (all mutations the cell carries), n_leaves_below
  GroundTruth_parent_child.txt  one row per parent-daughter edge, with the parent's and the
                             daughter's mutations and the mutations gained / lost on the edge
  trees/Tree_c1_withNodeID.dnd  the same tree with internal cells named by SubCloneID
  Reconstruction and evaluation (skip with --no-reconstruct):
  trees/Reconstructed_c1.dnd ...  tree rebuilt from the simulated alleles alone, with the method of
                             run_allele_tree_all.py (weights from FM and within-clone frequency,
                             weighted Jaccard, UPGMA, collapse of nodes sharing their parent's
                             mutations). FM and its denominator are counted on the simulated alleles
                             of all clones, as the pipeline counts them on real data.
  simulation_summary.txt     one row per simulated clone:
      Pct_intersite_depletion   % of editing events (cells that drew a new mutation) whose new
                                mutation erased at least one earlier mutation (overlapping sites)
      Pct_alleles_with_depletion % of the clone's alleles with at least one erased mutation in
                                their ancestry
      Similarity_meanJaccard_pct similarity of the reconstructed tree to the simulated tree, x 100:
                                for every pair of sibling clades (A, B) of the simulated tree, the
                                best-matching sibling pair (A', B') of the reconstructed tree,
                                score = max over sibling pairs of (J(A, A') + J(B, B')) / 2, A and B
                                matched to A' and B' either way, J = Jaccard index of the leaf sets;
                                mean over the pairs
      Similarity_exact_pct      % of the simulated tree's sibling pairs found exactly
  The reconstruction uses run_allele_tree_bootstrap.py, which must be in the same folder.

Usage:
  python3 run_mutation_simulation.py
  python3 run_mutation_simulation.py --n-sim 1000 --children 4 --generations 4 --seed 2
  python3 run_mutation_simulation.py --sites 21-43 48-70 91-113 118-140 161-183 188-210   # = the default
  python3 run_mutation_simulation.py --per-position          # every reference position is one site
  python3 run_mutation_simulation.py --input other_run/mutation.txt --outdir sim_test

The simulation itself (random draws included) is that of mulSimud.phy; site masks are Python
integers here, so more than 64 sites are handled correctly (numpy.uint64 in mulSimud.phy cannot hold
sites beyond the 64th).

Requires: numpy, pandas
"""
import argparse
import os
import random
import sys

import numpy as np
import pandas as pd

# The 6 Cas9 target sites of the scratchpad (protospacer + PAM, 23 nt), in reference coordinates
# (1-based, the 210-nt reference of run_allele_tree_all.py, which starts at GAGTC), numbered 5' -> 3'.
# Three guides each target the scratchpad twice, once on each strand (C1 / C6 / C10, F and R):
#   Site1  21- 43  minus strand   GAGAGCGCGCACGTCGACTA (+ PAM)   pairs with Site4
#   Site2  48- 70  plus strand    GACTGCACGAAAGTCGACGA (+ PAM)   pairs with Site5
#   Site3  91-113  minus strand   GATACGTAGCGCGCAGACGA (+ PAM)   pairs with Site6
#   Site4 118-140  plus strand    GAGAGCGCGCTCGACGACTA (+ PAM)
#   Site5 161-183  minus strand   GACTGCACGACAGACGACGA (+ PAM)
#   Site6 188-210  plus strand    GATACGTAGCACGGAGACGA (+ PAM)
TARGET_SITES = [(21, 43), (48, 70), (91, 113), (118, 140), (161, 183), (188, 210)]


# ---------------------------------------------------------------------------
# input
# ---------------------------------------------------------------------------
def find_input(path):
    if path:
        return path
    for p in (os.path.join("allele_tree", "mutation.txt"), "mutation.txt"):
        if os.path.isfile(p):
            return p
    sys.exit("allele_tree/mutation.txt not found: run run_allele_tree_all.py first, or give --input")


def parse_sites(specs):
    out = []
    for s in specs:
        a, b = s.split("-") if "-" in s else (s, s)
        out.append((int(a), int(b)))
    return out


def load_table(path, sites, ref_len):
    """-> mutation_ids, fm, site masks (python int), site names, table used."""
    df = pd.read_csv(path, sep="\t", dtype={"MutationID": str})
    if "Alignment_Position" not in df.columns or "FM" not in df.columns:
        sys.exit(f"{path}: needs the columns MutationID, Alignment_Position and FM (mutation.txt)")
    pos = df["Alignment_Position"].astype(str).str.split("-", expand=True).astype(int)
    if sites:
        names = [f"Site{i + 1}" for i in range(len(sites))]
        ranges = sites
    else:
        L = max(ref_len, int(pos[1].max()))
        names = [f"Site{i}" for i in range(1, L + 1)]
        ranges = [(i, i) for i in range(1, L + 1)]
    masks, rows = [], []
    for s, e in zip(pos[0], pos[1]):
        m, bits = 0, []
        for i, (a, b) in enumerate(ranges):
            hit = int(s <= b and e >= a)                        # mutation span overlaps the site
            bits.append(hit)
            if hit:
                m |= 1 << i
        masks.append(m)
        rows.append(bits)
    used = pd.concat([df[["MutationID", "FM"]].reset_index(drop=True),
                      pd.DataFrame(rows, columns=names)], axis=1)
    return df["MutationID"].astype(str).values, df["FM"].astype(float).values, masks, names, used


# ---------------------------------------------------------------------------
# simulation (same logic and random draws as mulSimud.phy)
# ---------------------------------------------------------------------------
class CellNode:
    def __init__(self, subclone_id, muts=None, occupied=0, parent=None, generation=0, new=None, lost=None):
        self.subclone_id = subclone_id
        self.muts = muts or []            # [(MutationID, mask), ...]
        self.occupied = occupied
        self.children = []
        self.allele_id = None
        self.parent, self.generation = parent, generation
        self.new, self.lost = new, lost or []

    def to_newick(self):
        if not self.children:
            return self.allele_id
        return "(" + ",".join(c.to_newick() for c in self.children) + ")"

    def to_newick_ids(self):
        if not self.children:
            return self.allele_id
        return "(" + ",".join(c.to_newick_ids() for c in self.children) + ")" + self.subclone_id

    def walk(self):
        yield self
        for c in self.children:
            yield from c.walk()

    def n_leaves(self):
        return 1 if not self.children else sum(c.n_leaves() for c in self.children)


def lowest_bit(m):
    return (m & -m).bit_length() - 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", help="mutation.txt of run_allele_tree_all.py (default: allele_tree/mutation.txt)")
    ap.add_argument("--sites", nargs="+", metavar="START-END",
                    help="target-site positions in reference coordinates (default: the 6 scratchpad sites "
                         "21-43 48-70 91-113 118-140 161-183 188-210)")
    ap.add_argument("--per-position", action="store_true",
                    help="every reference position is its own site (instead of the target sites)")
    ap.add_argument("--ref-len", type=int, default=210, help="reference length for per-position sites (default 210)")
    ap.add_argument("--children", type=int, default=4, help="daughters per cell per generation (default 4)")
    ap.add_argument("--generations", type=int, default=4, help="generations (default 4)")
    ap.add_argument("--n-sim", type=int, default=100, help="simulated clones (default 100)")
    ap.add_argument("--seed", type=int, default=2, help="random seed (default 2, as mulSimud.phy)")
    ap.add_argument("--outdir", default="mutation_simulation", help="output folder (default mutation_simulation)")
    ap.add_argument("--no-reconstruct", action="store_true",
                    help="skip the tree reconstruction and the similarity / depletion summary")
    args = ap.parse_args()

    path = find_input(args.input)
    sites = None if args.per_position else (parse_sites(args.sites) if args.sites else TARGET_SITES)
    ids, fm, masks, site_names, used = load_table(path, sites, args.ref_len)
    edges = []
    for m in masks:
        edges.append((lowest_bit(m), m.bit_length() - 1) if m else (None, None))
    n_drawable = sum(1 for m, w in zip(masks, fm) if m and w > 0)
    print(f"input: {path}  ({len(ids)} mutations, {n_drawable} drawable (FM > 0, >= 1 site), {len(site_names)} sites)")
    if n_drawable == 0:
        sys.exit("no mutation can be drawn")

    os.makedirs(os.path.join(args.outdir, "trees"), exist_ok=True)
    used.to_csv(os.path.join(args.outdir, "Mut_used.txt"), sep="\t", index=False)

    random.seed(args.seed)
    np.random.seed(args.seed)

    def choose_mutation(parent):
        comp = [i for i, (l, r) in enumerate(edges)
                if l is not None and not (parent.occupied >> l) & 1 and not (parent.occupied >> r) & 1]
        if not comp:
            return None, None
        comp = np.array(comp)
        w = fm[comp]
        if w.sum() <= 0:
            return None, None
        idx = np.random.choice(comp, p=w / w.sum())
        return ids[idx], masks[idx]

    records, truth, edges_out = [], [], []
    for sim in range(1, args.n_sim + 1):
        clone_id = f"c{sim}"
        root = CellNode(f"{clone_id}-root", [], 0)
        current, counter = [root], 1
        for gen in range(1, args.generations + 1):
            nxt = []
            for parent in current:
                for _ in range(args.children):
                    mid, mmask = choose_mutation(parent)
                    lost = []
                    if mid is None:
                        new_muts, occ = parent.muts.copy(), parent.occupied
                    else:
                        lost = [o for o, b in parent.muts if (b & mmask) != 0]
                        new_muts = [(o, b) for o, b in parent.muts if (b & mmask) == 0] + [(mid, mmask)]
                        occ = 0
                        for _, b in new_muts:
                            occ |= b
                    child = CellNode(f"{clone_id}-{counter}", new_muts, occ, parent, gen, mid, lost)
                    parent.children.append(child)
                    nxt.append(child)
                    counter += 1
            current = nxt
        for k, leaf in enumerate(current, start=1):
            leaf.allele_id = f"Allele{k}"
            records.append({"Simulation": sim, "CloneID": clone_id, "SubCloneID": leaf.subclone_id,
                            "AlleleID": leaf.allele_id, "Mutations": ",".join(m[0] for m in leaf.muts)})
        with open(os.path.join(args.outdir, "trees", f"Tree_{clone_id}.dnd"), "w") as f:
            f.write(root.to_newick() + ";\n")
        with open(os.path.join(args.outdir, "trees", f"Tree_{clone_id}_withNodeID.dnd"), "w") as f:
            f.write(root.to_newick_ids() + ";\n")
        # ground truth: every cell and every parent-daughter edge
        fmt = lambda xs: ",".join(xs) if xs else "-"
        for node in root.walk():
            truth.append({"Simulation": sim, "CloneID": clone_id, "SubCloneID": node.subclone_id,
                          "ParentID": node.parent.subclone_id if node.parent else "-",
                          "Generation": node.generation, "AlleleID": node.allele_id or "-",
                          "NewMutation": node.new if node.new else "-",
                          "LostMutations": fmt(node.lost), "Mutations": fmt([m[0] for m in node.muts]),
                          "n_leaves_below": node.n_leaves()})
            for c in node.children:
                pm, cm = [m[0] for m in node.muts], [m[0] for m in c.muts]
                edges_out.append({"Simulation": sim, "CloneID": clone_id, "ParentID": node.subclone_id,
                                  "ChildID": c.subclone_id, "ChildAlleleID": c.allele_id or "-",
                                  "ParentGeneration": node.generation,
                                  "ParentMutations": fmt(pm), "ChildMutations": fmt(cm),
                                  "GainedMutations": fmt([m for m in cm if m not in pm]),
                                  "LostMutations": fmt([m for m in pm if m not in cm])})
        if sim % 100 == 0 or sim == args.n_sim:
            print(f"  simulated {sim}/{args.n_sim}")

    out = pd.DataFrame(records, columns=["Simulation", "CloneID", "SubCloneID", "AlleleID", "Mutations"])
    out.to_csv(os.path.join(args.outdir, "All_Allele_Mutations.txt"), sep="\t", index=False)
    pd.DataFrame(truth).to_csv(os.path.join(args.outdir, "GroundTruth_lineage.txt"), sep="\t", index=False)
    pd.DataFrame(edges_out).to_csv(os.path.join(args.outdir, "GroundTruth_parent_child.txt"), sep="\t", index=False)
    print(f"ground truth: GroundTruth_lineage.txt ({len(truth)} cells), "
          f"GroundTruth_parent_child.txt ({len(edges_out)} edges), trees/Tree_c*_withNodeID.dnd")
    print(f"done: {args.outdir}/All_Allele_Mutations.txt ({len(out)} alleles in {args.n_sim} clones), "
          f"{args.outdir}/trees/Tree_c1.dnd ...")
    if not args.no_reconstruct:
        evaluate(args.outdir, out, pd.DataFrame(truth))


def sibling_pairs_bits(t, index):
    """Sibling clade pairs of a parsed tree as leaf bitmasks, and per internal node the child bitmasks."""
    pairs, nodes = [], []

    def rec(node):
        name, kids = node
        if not kids:
            return 1 << index[name]
        bits = [rec(k) for k in kids]
        nodes.append(bits)
        for i in range(len(bits)):
            for j in range(i + 1, len(bits)):
                pairs.append((bits[i], bits[j]))
        return sum(bits)
    rec(t)
    return pairs, nodes


def mean_jaccard_similarity(true_tree, rec_tree, leaves):
    """Mean over the true tree's sibling pairs (A, B) of max over the reconstructed tree's sibling pairs
    (A', B') of (J(A, A') + J(B, B')) / 2, either matching. Returns (mean score, scores)."""
    index = {x: i for i, x in enumerate(leaves)}
    pairs, _ = sibling_pairs_bits(true_tree, index)
    _, rnodes = sibling_pairs_bits(rec_tree, index)
    pc = lambda x: bin(x).count("1")
    cache = {}

    def jvec(a):                     # J(a, child) for every child of every reconstructed node
        if a not in cache:
            na = pc(a)
            cache[a] = [[(lambda i: i / (na + pc(c) - i))(pc(a & c)) for c in kids] for kids in rnodes]
        return cache[a]
    scores = []
    for a, b in pairs:
        ja, jb = jvec(a), jvec(b)
        best = 0.0
        for va, vb in zip(ja, jb):
            if len(va) < 2:
                continue
            # best of (va[i] + vb[j]) / 2 with i != j
            ia = max(range(len(va)), key=va.__getitem__)
            ib = max(range(len(vb)), key=vb.__getitem__)
            if ia != ib:
                s = (va[ia] + vb[ib]) / 2
            else:
                sa2 = max(v for k, v in enumerate(va) if k != ia)
                sb2 = max(v for k, v in enumerate(vb) if k != ib)
                s = max(va[ia] + sb2, sa2 + vb[ib]) / 2
            best = max(best, s)
        scores.append(best)
    return (float(np.mean(scores)) if scores else float("nan")), scores


def evaluate(outdir, alleles, truth):
    """Rebuild each clone's tree from its alleles and compare it with the simulated tree."""
    here = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, here)
    try:
        import run_allele_tree_bootstrap as bt
    except ImportError:
        print("note: run_allele_tree_bootstrap.py not found next to this script; "
              "no reconstruction / similarity (use --no-reconstruct to silence this)")
        return
    muts = {r.CloneID + "|" + r.AlleleID: [m for m in str(r.Mutations).split(",") if m and m != "nan"]
            for r in alleles.itertuples()}
    fm = {}
    for ms in muts.values():
        for m in set(ms):
            fm[m] = fm.get(m, 0) + 1
    fm_den = len(alleles)
    kept = frozenset(fm)
    rows = []
    for cid, g in alleles.groupby("CloneID", sort=False):
        ids = g["AlleleID"].tolist()
        ms = [muts[cid + "|" + a] or ["-"] for a in ids]
        recon = bt.to_newick(bt.build_poly(ids, ms, kept, fm, fm_den)) + ";"
        with open(os.path.join(outdir, "trees", f"Reconstructed_{cid}.dnd"), "w") as f:
            f.write(recon + "\n")
        with open(os.path.join(outdir, "trees", f"Tree_{cid}.dnd")) as f:
            true_tree = bt.parse_newick(f.read())
        rec_tree = bt.parse_newick(recon)
        pairs = list(bt.sibling_pairs(true_tree))
        mean_j, _ = mean_jaccard_similarity(true_tree, rec_tree, ids)
        rec_pairs = bt.sibling_pairs(rec_tree)
        exact = [p in rec_pairs for p in pairs]
        t = truth[truth["CloneID"] == cid]
        ev = t[t["NewMutation"] != "-"]
        dep = ev[ev["LostMutations"] != "-"]
        # alleles with an erased mutation anywhere in their ancestry
        parent = dict(zip(t["SubCloneID"], t["ParentID"]))
        lost_cells = set(dep["SubCloneID"])
        leaves = t[t["AlleleID"] != "-"]["SubCloneID"]
        def has_loss(c):
            while c != "-":
                if c in lost_cells:
                    return True
                c = parent.get(c, "-")
            return False
        n_leaf_loss = sum(has_loss(c) for c in leaves)
        rows.append({"CloneID": cid, "n_alleles": len(ids), "n_edit_events": len(ev),
                     "n_intersite_depletion_events": len(dep),
                     "Pct_intersite_depletion": 100.0 * len(dep) / len(ev) if len(ev) else np.nan,
                     "Pct_alleles_with_depletion": 100.0 * n_leaf_loss / len(leaves) if len(leaves) else np.nan,
                     "n_sibling_pairs": len(pairs),
                     "Similarity_meanJaccard_pct": 100.0 * mean_j if len(pairs) else np.nan,
                     "Similarity_exact_pct": 100.0 * float(np.mean(exact)) if len(pairs) else np.nan})
    sm = pd.DataFrame(rows)
    sm.to_csv(os.path.join(outdir, "simulation_summary.txt"), sep="\t", index=False, float_format="%.4f")
    print(f"evaluation: {outdir}/simulation_summary.txt  ({len(sm)} clones)  "
          f"inter-site depletion {sm['Pct_intersite_depletion'].mean():.2f} % of edits (mean), "
          f"similarity (mean Jaccard) {sm['Similarity_meanJaccard_pct'].mean():.2f} %, "
          f"exact {sm['Similarity_exact_pct'].mean():.2f} %")


if __name__ == "__main__":
    main()
