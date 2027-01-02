#!/usr/bin/env python3
"""
Bootstrap support for the per-clone allele trees made by run_allele_tree_all.py.
Original + Bootstrap + Support in one run, resumable, with progress.

It reads the outputs of run_allele_tree_all.py (no Aline_visual.txt is needed):
    <outdir>/Alldata.txt                          CloneID, AlleleID, Mutations (+ Lineage columns)
    <outdir>/mutation.txt                         MutationID, Alignment_Position, Anno, FM
    <outdir>/clone_summary.txt                    CloneID, kmeans_cluster, folder   (else: Output/ is searched)
    <outdir>/Output/<cluster>/<CloneID>/Clone.txt
    <outdir>/Output/<cluster>/<CloneID>/Poly.dnd  the original tree (made by run_allele_tree_all.py)
    <outdir>/Output/<cluster>/<CloneID>/Poly_withNodeID.dnd

Steps
  Original : the original tree is Poly.dnd from run_allele_tree_all.py (not rebuilt).
             With --check-original N, N clones are rebuilt here with every position and compared
             with Poly.dnd, to check that the bootstrap uses the same tree method.
  Bootstrap: for replicate i (seed = --seed + i), the reference positions 1..L are resampled with
             replacement (the same positions for every clone, as in Boostrap.phy). A mutation is kept
             when at least one of its reference positions is drawn (an insertion: the position it is
             inserted at). Each clone's tree is then rebuilt exactly as in run_allele_tree_all.py:
             weights from FM (global, (FM-1)/D) and within-clone frequency, weighted-Jaccard
             distance, the same UPGMA (the merged cluster keeps its first member's mutations, ties
             broken in the same order), then nodes that share their parent's mutations are collapsed.
             -> <clone>/bootstrap/Poly1.dnd ... PolyN.dnd
  Support  : Jaccard support, as SupportJac.phy. For every pair of sibling clades (A, B) in Poly.dnd,
             and in each bootstrap tree, the best-matching pair of sibling clades (A', B') is found:
                 score = max over sibling pairs (A', B') of  mean( J(A, A'), J(B, B') )
                 J(X, Y) = |X ∩ Y| / |X ∪ Y|   (leaf sets), A and B matched to A' and B' either way.
                 A and B must both meet children of the same node; otherwise the score is 0.
             Support = mean of the score over the bootstrap trees (1 = the same pair in every tree).
             The exact-match support of Support.phy (pair present or not) is written beside it.
             -> <clone>/Clade_Support.txt   (CladeA, CladeB, Support [Jaccard], Exact_Support, Support_definition)
             -> <clone>/Node_Support.txt    (NodeID of Poly_withNodeID.dnd, ParentDepth, n_children,
                                             Mean_Support, Min_Support, Mean_Exact_Support)
             -> <outdir>/bootstrap_support_summary.txt  (one row per clone: Mean/Median_Support
                                             [Jaccard], Mean/Median_Exact_Support, n_trees)

Resume: a bootstrap tree that already exists is not made again, and a clone whose Clade_Support.txt
(Jaccard format) is newer than all its trees is skipped. Stop at any time (Ctrl+C) and run the same
command again. --force redoes everything. Progress is printed and written to <outdir>/bootstrap_progress.log.

--support-only: build no trees; compute the support from the bootstrap/Poly*.dnd already there
(every tree found in each clone's bootstrap folder is used). Alldata.txt and mutation.txt are then
not needed. A Clade_Support.txt of an older format (exact only, or the min of the two J) is recomputed.

Usage
  python3 run_allele_tree_bootstrap.py allele_tree
  python3 run_allele_tree_bootstrap.py allele_tree --n-boot 100 --jobs 4
  python3 run_allele_tree_bootstrap.py allele_tree --kmeans c1 c2 --jobs 6
  python3 run_allele_tree_bootstrap.py allele_tree --clones CP1_C3 CP1_C12
  python3 run_allele_tree_bootstrap.py allele_tree --support-only --jobs 4         # support only
  python3 run_allele_tree_bootstrap.py allele_tree --check-original 20 --n-boot 0   # only the check

Requires: numpy, pandas
"""
import argparse
import itertools
import os
import sys
import time
from multiprocessing import Pool

import glob
import re

import numpy as np
import pandas as pd

REF_LEN_DEFAULT = 210      # length of REFERENCE_SEQ in run_allele_tree_all.py
ROUND = 12                 # distances are rounded so that equal distances compare equal


# ---------------------------------------------------------------------------
# input
# ---------------------------------------------------------------------------
def load_mutations(outdir):
    mt = pd.read_csv(os.path.join(outdir, "mutation.txt"), sep="\t", dtype={"MutationID": str})
    pos = mt["Alignment_Position"].astype(str).str.split("-", expand=True).astype(int)
    span = {m: (s, e) for m, s, e in zip(mt["MutationID"], pos[0], pos[1])}
    fm = dict(zip(mt["MutationID"], mt["FM"].astype(float)))
    return span, fm


def find_clones(outdir):
    """CloneID -> (kmeans_cluster, folder) from clone_summary.txt, else by searching Output/."""
    cs = os.path.join(outdir, "clone_summary.txt")
    out = {}
    if os.path.isfile(cs):
        s = pd.read_csv(cs, sep="\t", dtype=str)
        s = s[s["status"].astype(str).str.startswith("ok")] if "status" in s.columns else s
        for cid, km, folder in zip(s["CloneID"], s.get("kmeans_cluster", [""] * len(s)), s["folder"]):
            out[cid] = (km if isinstance(km, str) else "", os.path.join(outdir, folder))
    else:
        for root, _, files in os.walk(os.path.join(outdir, "Output")):
            if "Clone.txt" in files and "Poly.dnd" in files:
                cid = os.path.basename(root)
                km = os.path.basename(os.path.dirname(root))
                out[cid] = (km if km != "Output" else "", root)
    return out


def read_clone(cdir):
    c = pd.read_csv(os.path.join(cdir, "Clone.txt"), sep="\t", dtype=str)
    ids = c["AlleleID"].tolist()
    muts = [[m.strip() for m in str(x).split(",")] for x in c["Mutations"].fillna("-")]
    return ids, muts


# ---------------------------------------------------------------------------
# tree building (same method as run_allele_tree_all.py, fast)
# ---------------------------------------------------------------------------
def clone_weights(muts, kept, fm, fm_den):
    """compute_weights() of run_allele_tree_all.py, for the mutations kept in this replicate."""
    n = len(muts)
    within = {}
    for ms in muts:
        for m in set(ms):
            if m in kept:
                within[m] = within.get(m, 0) + 1
    w = {}
    for m, k in within.items():
        g = (fm[m] - 1) / fm_den
        v = k / n - g
        w[m] = 1 / n if v < 0 else v
    return w


def distance_matrix(muts, weights):
    """Weighted Jaccard distance between every pair of alleles (vectorised)."""
    n = len(muts)
    mids = sorted({m for ms in muts for m in ms if m in weights})
    if not mids:
        return np.ones((n, n))
    col = {m: j for j, m in enumerate(mids)}
    B = np.zeros((n, len(mids)))
    for i, ms in enumerate(muts):
        for m in set(ms):
            j = col.get(m)
            if j is not None:
                B[i, j] = 1.0
    w = np.array([weights[m] for m in mids])
    num = (B * w) @ B.T
    s = B @ w
    den = s[:, None] + s[None, :] - num
    with np.errstate(divide="ignore", invalid="ignore"):
        d = np.where(den > 0, 1 - num / den, 1.0)
    return np.round(d, ROUND)


def upgma_tree(D, names):
    """upgma() of run_allele_tree_all.py: repeatedly merge the closest pair of clusters (first pair in
    itertools.combinations order of the current cluster list when distances tie); the merged cluster
    goes to the end of the list and keeps the first member's mutations (its distances).
    Returns nested lists (leaf = name)."""
    n = len(names)
    if n == 1:
        return names[0]
    cap = 2 * n
    rep = np.zeros(cap, dtype=int)
    node = [None] * cap
    for i in range(n):
        rep[i], node[i] = i, names[i]
    order = list(range(n))
    rowmin = np.full(cap, np.inf)
    rowarg = np.full(cap, -1, dtype=int)

    def recompute(p):
        cid = order[p]
        later = order[p + 1:]
        if not later:
            rowmin[cid], rowarg[cid] = np.inf, -1
            return
        vals = D[rep[cid], rep[later]]
        j = int(np.argmin(vals))
        rowmin[cid], rowarg[cid] = vals[j], later[j]

    for p in range(n):
        recompute(p)
    nxt = n
    while len(order) > 1:
        oa = np.array(order)
        p = int(np.argmin(rowmin[oa]))
        a = order[p]
        b = int(rowarg[a])
        new = nxt
        nxt += 1
        rep[new] = rep[a]
        node[new] = [node[a], node[b]]
        order.remove(a)
        order.remove(b)
        order.append(new)
        rowmin[new], rowarg[new] = np.inf, -1
        ra = rep[a]
        oa = np.array(order[:-1])
        if len(oa):
            cand = D[rep[oa], ra]
            stale = (rowarg[oa] == a) | (rowarg[oa] == b)
            better = (~stale) & (cand < rowmin[oa])
            ids = oa[better]
            rowmin[ids], rowarg[ids] = cand[better], new
            for cid in oa[stale]:
                recompute(order.index(int(cid)))
    return node[order[0]]


def collapse(tree, allele_sets):
    """compute_common_mutations + simplify_tree of run_allele_tree_all.py."""
    def build(t):                       # leaf -> name ; internal -> (common, [children])
        if isinstance(t, str):
            return t
        kids = [build(c) for c in t]
        cm = set.intersection(*[allele_sets.get(k, set()) if isinstance(k, str) else k[0] for k in kids])
        return (cm, kids)

    def simplify(t):
        if isinstance(t, str):
            return t
        cm, kids = t
        new = []
        for c in kids:
            c = simplify(c)
            if not isinstance(c, str) and c[0] == cm:
                new.extend(c[1])
            else:
                new.append(c)
        return (cm, new)

    return simplify(build(tree))


def to_newick(t):
    if isinstance(t, str):
        return t
    return "(" + ",".join(to_newick(c) for c in t[1]) + ")"


def build_poly(ids, muts, kept, fm, fm_den):
    bmuts = [[m for m in ms if m in kept] or ["-"] for ms in muts]
    w = clone_weights(bmuts, kept, fm, fm_den)
    D = distance_matrix(bmuts, w)
    tree = upgma_tree(D, ids)
    return collapse(tree, {a: set(ms) for a, ms in zip(ids, bmuts)})


# ---------------------------------------------------------------------------
# reading trees, sibling pairs
# ---------------------------------------------------------------------------
def parse_newick(s):
    """Minimal Newick reader -> (name, [children]); leaves have no children. Branch lengths ignored."""
    s = s.strip().rstrip(";")
    pos = 0

    def node():
        nonlocal pos
        kids = []
        if s[pos] == "(":
            pos += 1
            while True:
                kids.append(node())
                if s[pos] == ",":
                    pos += 1
                elif s[pos] == ")":
                    pos += 1
                    break
        start = pos
        while pos < len(s) and s[pos] not in ",();":
            pos += 1
        label = s[start:pos].split(":")[0] or None
        return (label, kids)
    return node()


def leaves(t):
    name, kids = t
    if not kids:
        return frozenset([name])
    return frozenset().union(*[leaves(k) for k in kids])


def sibling_pairs(t, out=None, with_node=False):
    """All pairs of sibling clades (as leaf sets); optionally grouped by node name."""
    if out is None:
        out = {} if with_node else set()
    name, kids = t
    if len(kids) >= 2:
        sets = [leaves(k) for k in kids]
        pairs = {frozenset(p) for p in itertools.combinations(sets, 2)}
        if with_node:
            out[name] = pairs
        else:
            out |= pairs
    for k in kids:
        sibling_pairs(k, out, with_node)
    return out


def node_depths(t, d=0, out=None):
    out = {} if out is None else out
    name, kids = t
    if kids:
        out[name] = d
    for k in kids:
        node_depths(k, d + 1, out)
    return out


def read_tree(path):
    with open(path) as f:
        return parse_newick(f.read())


def clade_sets(t, out=None):
    out = set() if out is None else out
    name, kids = t
    if kids:
        out.add(leaves(t))
        for k in kids:
            clade_sets(k, out)
    return out


def child_clades(t):
    """Every child clade of every internal node: (list of leaf sets, array of parent-node index)."""
    clades, parent = [], []
    counter = [0]

    def rec(t):
        name, kids = t
        if not kids:
            return frozenset([name])
        u = counter[0]
        counter[0] += 1
        sets = [rec(k) for k in kids]
        for s in sets:
            clades.append(s)
            parent.append(u)
        return frozenset().union(*sets)
    rec(t)
    return clades, np.array(parent, dtype=np.int64), counter[0]


def incidence(clades, leaf_index):
    """(clade index, leaf index) of every membership, sorted by leaf."""
    rows, cols = [], []
    for k, c in enumerate(clades):
        for x in c:
            j = leaf_index.get(x)
            if j is not None:
                rows.append(k)
                cols.append(j)
    rows, cols = np.array(rows, dtype=np.int64), np.array(cols, dtype=np.int64)
    o = np.argsort(cols, kind="stable")
    return rows[o], cols[o]


def intersections(ref_inc, bs_inc, n_leaves, n_bs):
    """|X ∩ Y| for every reference clade X and bootstrap clade Y that share a leaf (numpy only)."""
    r_row, r_leaf = ref_inc
    b_col, b_leaf = bs_inc
    cb = np.bincount(b_leaf, minlength=n_leaves)
    start_b = np.concatenate(([0], np.cumsum(cb)[:-1]))
    rep = cb[r_leaf]
    total = int(rep.sum())
    if total == 0:
        e = np.zeros(0, dtype=np.int64)
        return e, e, np.zeros(0)
    rows = np.repeat(r_row, rep)
    offs = np.arange(total, dtype=np.int64) - np.repeat(np.cumsum(rep) - rep, rep)
    cols = b_col[np.repeat(start_b[r_leaf], rep) + offs]
    key, cnt = np.unique(rows * n_bs + cols, return_counts=True)
    return key // n_bs, key % n_bs, cnt.astype(np.float64)


class JaccardRef:
    """The reference tree's sibling pairs, ready to be scored against bootstrap trees."""

    def __init__(self, ref_pairs):
        self.pairs = list(ref_pairs)
        ab = [tuple(p) for p in self.pairs]
        rc = list({c for p in ab for c in p})
        ri = {c: k for k, c in enumerate(rc)}
        self.leaf_index = {x: k for k, x in enumerate(sorted({x for c in rc for x in c}))}
        self.M = incidence(rc, self.leaf_index)
        self.size = np.array([len(c) for c in rc], np.float64)
        self.pa = np.array([ri[a] for a, b in ab], dtype=np.int64)
        self.pb = np.array([ri[b] for a, b in ab], dtype=np.int64)
        self.R = len(rc)

    def score(self, tree):
        """Per reference pair: max over the tree's sibling pairs (A', B') of mean(J(A,A'), J(B,B')),
        either matching (as SupportJac.phy)."""
        clades, par, n_nodes = child_clades(tree)
        P = len(self.pairs)
        if not clades or P == 0:
            return np.zeros(P)
        Mb = incidence(clades, self.leaf_index)
        sb = np.array([len(c) for c in clades], np.float64)
        x, c, inter = intersections(self.M, Mb, len(self.leaf_index), len(clades))
        if len(x) == 0:
            return np.zeros(P)
        j = inter / (self.size[x] + sb[c] - inter)
        node = par[c]
        # per (reference clade, bootstrap node): best and second-best child
        o = np.lexsort((-j, node, x))
        x, c, j, node = x[o], c[o], j[o], node[o]
        key = x * n_nodes + node
        first = np.r_[True, key[1:] != key[:-1]]
        second = np.r_[False, (~first[1:]) & first[:-1]]
        k1, t1, a1 = key[first], j[first], c[first]
        t2 = np.zeros(len(k1))
        t2[np.searchsorted(k1, key[second])] = j[second]
        gx, gn = k1 // n_nodes, k1 % n_nodes
        # a pair is scored only where A and B both overlap children of the same bootstrap node;
        # there, A and B go to two different children: max over i != j of mean(J(A,ci), J(B,cj))
        score = np.zeros(P)
        g = pd.DataFrame({"x": gx, "node": gn, "t1": t1, "a1": a1, "t2": t2})
        pr = pd.DataFrame({"pid": np.arange(P), "A": self.pa, "B": self.pb})
        m = pr.merge(g.rename(columns={"x": "A"}), on="A")
        m = m.merge(g.rename(columns={"x": "B"}), on=["B", "node"], suffixes=("A", "B"))
        if len(m):
            s = np.where(m["a1A"].values != m["a1B"].values,
                         (m["t1A"].values + m["t1B"].values) / 2.0,
                         np.maximum((m["t1A"].values + m["t2B"].values) / 2.0,
                                    (m["t2A"].values + m["t1B"].values) / 2.0))
            best = pd.Series(s).groupby(m["pid"].values).max()
            score[best.index.values] = best.values
        return score


# ---------------------------------------------------------------------------
# per clone work
# ---------------------------------------------------------------------------
G = {}   # shared read-only data for worker processes


def init_worker(g):
    G.update(g)


def tree_files(cdir, n_boot, support_only):
    """Bootstrap trees used for the support: Poly1..PolyN (or, with --support-only, every PolyK.dnd found)."""
    bdir = os.path.join(cdir, "bootstrap")
    if support_only:
        fs = [f for f in glob.glob(os.path.join(bdir, "Poly*.dnd")) if re.fullmatch(r"Poly\d+\.dnd", os.path.basename(f))]
        return sorted(fs, key=lambda f: int(re.sub(r"\D", "", os.path.basename(f))))
    return [os.path.join(bdir, f"Poly{i}.dnd") for i in range(1, n_boot + 1)]


def support_up_to_date(cdir, files):
    out = os.path.join(cdir, "Clade_Support.txt")
    if not os.path.isfile(out) or not files:
        return False
    with open(out) as f:
        if "Support_definition" not in f.readline():  # older format (exact only) -> recompute
            return False
        line = f.readline().rstrip("\n").split("\t")
        if line and line[-1] != "jaccard_mean":       # older definition (min of the two J) -> recompute
            return False
    if not all(os.path.isfile(f) for f in files):
        return False
    t = os.path.getmtime(out)
    return all(os.path.getmtime(f) <= t for f in files) and os.path.getmtime(os.path.join(cdir, "Poly.dnd")) <= t


def run_clone(job):
    cid, km, cdir = job
    n_boot, force, so = G["n_boot"], G["force"], G["support_only"]
    t0 = time.time()
    try:
        files = tree_files(cdir, n_boot, so)
        if so and not files:
            return cid, km, "FAIL no bootstrap/Poly*.dnd", 0, None, time.time() - t0
        if not force and support_up_to_date(cdir, files):
            return cid, km, "skip", 0, None, time.time() - t0
        made = 0
        if not so:
            ids, muts = read_clone(cdir)
            os.makedirs(os.path.join(cdir, "bootstrap"), exist_ok=True)
            for i, f in enumerate(files, start=1):
                if not force and os.path.isfile(f) and os.path.getsize(f) > 0:
                    continue
                tree = build_poly(ids, muts, G["kept"][i - 1], G["fm"], G["fm_den"])
                tmp = f + ".tmp"
                with open(tmp, "w") as fh:
                    fh.write(to_newick(tree) + ";\n")
                os.replace(tmp, f)                       # a file is either complete or absent
                made += 1
        mean = write_support(cdir, files) if files else None
        what = f"ok ({len(files)} trees)" if so else f"ok ({made} new trees)"
        return cid, km, what, 0, mean, time.time() - t0
    except Exception as e:
        return cid, km, f"FAIL {type(e).__name__}: {e}", 0, None, time.time() - t0


def write_support(cdir, files):
    ref = read_tree(os.path.join(cdir, "Poly.dnd"))
    ref_pairs = list(sibling_pairs(ref))
    jr = JaccardRef(ref_pairs)
    jac = np.zeros(len(ref_pairs))
    exact = np.zeros(len(ref_pairs))
    for fpath in files:
        bt = read_tree(fpath)
        jac += jr.score(bt)
        bs = sibling_pairs(bt)
        exact += np.fromiter((p in bs for p in ref_pairs), dtype=float, count=len(ref_pairs))
    n = len(files)
    sup = dict(zip(ref_pairs, np.minimum(jac / n, 1.0)))
    ex = dict(zip(ref_pairs, exact / n))
    with open(os.path.join(cdir, "Clade_Support.txt.tmp"), "w") as f:
        f.write("CladeA\tCladeB\tSupport\tExact_Support\tSupport_definition\n")
        for p in ref_pairs:
            a, b = sorted(("|".join(sorted(x)) for x in p))
            f.write(f"{a}\t{b}\t{sup[p]:.3f}\t{ex[p]:.3f}\tjaccard_mean\n")
    # per node of Poly_withNodeID.dnd (Root, Node1, ...), as in Node_28param_with_depth.txt
    nid_file = os.path.join(cdir, "Poly_withNodeID.dnd")
    if os.path.isfile(nid_file):
        nt = read_tree(nid_file)
        by_node = sibling_pairs(nt, with_node=True)
        depth = node_depths(nt)
        rows = []
        for name, pairs in by_node.items():
            vals = [sup[p] for p in pairs if p in sup]
            evals = [ex[p] for p in pairs if p in ex]
            n_ch = len(nt_children(nt, name))
            rows.append((name, depth.get(name), n_ch,
                         np.mean(vals) if vals else np.nan, np.min(vals) if vals else np.nan,
                         np.mean(evals) if evals else np.nan))
        pd.DataFrame(rows, columns=["NodeID", "ParentDepth", "n_children", "Mean_Support", "Min_Support",
                                    "Mean_Exact_Support"]
                     ).to_csv(os.path.join(cdir, "Node_Support.txt"), sep="\t", index=False, float_format="%.3f")
    os.replace(os.path.join(cdir, "Clade_Support.txt.tmp"), os.path.join(cdir, "Clade_Support.txt"))
    return float(np.mean(list(sup.values()))) if sup else np.nan


def nt_children(t, name):
    n, kids = t
    if n == name:
        return kids
    for k in kids:
        r = nt_children(k, name)
        if r is not None:
            return r
    return None


# ---------------------------------------------------------------------------
# progress
# ---------------------------------------------------------------------------
class Progress:
    def __init__(self, total_work, n_jobs, log_path):
        self.total, self.done, self.n, self.k = total_work, 0.0, n_jobs, 0
        self.t0 = time.time()
        self.log = open(log_path, "a")
        self.log.write(f"\n=== start {time.strftime('%Y-%m-%d %H:%M:%S')}  ({n_jobs} clones) ===\n")

    def update(self, work, msg):
        self.k += 1
        self.done += work
        el = time.time() - self.t0
        frac = self.done / self.total if self.total else 1
        eta = el / frac - el if frac > 0 else float("nan")
        bar = "#" * int(30 * frac) + "-" * (30 - int(30 * frac))
        line = (f"[{bar}] {100 * frac:5.1f}%  clones {self.k}/{self.n}  "
                f"elapsed {fmt_t(el)}  ETA {fmt_t(eta)}  | {msg}")
        print(line, flush=True)
        self.log.write(line + "\n")
        self.log.flush()

    def close(self, msg):
        self.log.write(msg + "\n")
        self.log.close()


def fmt_t(s):
    if s != s or s == float("inf"):
        return "--:--"
    s = int(s)
    return f"{s // 3600:d}:{s % 3600 // 60:02d}:{s % 60:02d}"


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("outdir", help="output folder of run_allele_tree_all.py (default name: allele_tree)")
    ap.add_argument("--n-boot", type=int, default=100, help="bootstrap replicates (default 100)")
    ap.add_argument("--seed", type=int, default=0, help="replicate i uses seed SEED + i (default 0: seeds 1..N, as Boostrap.phy)")
    ap.add_argument("--jobs", type=int, default=1, help="clones run in parallel (default 1)")
    ap.add_argument("--kmeans", nargs="+", help="only clones of these k-means clusters")
    ap.add_argument("--clones", nargs="+", help="only these CloneIDs")
    ap.add_argument("--ref-len", type=int, default=REF_LEN_DEFAULT, help="reference length (default 210)")
    ap.add_argument("--fm-denominator", type=float, default=None,
                    help="as in run_allele_tree_all.py (default: number of alleles in Alldata.txt)")
    ap.add_argument("--check-original", type=int, default=0, metavar="N",
                    help="rebuild N small clones with every position and compare with Poly.dnd")
    ap.add_argument("--force", action="store_true", help="redo every bootstrap tree and support table")
    ap.add_argument("--support-only", action="store_true",
                    help="build no trees: compute the (Jaccard) support from the bootstrap trees already there")
    args = ap.parse_args()
    od = args.outdir
    so = args.support_only

    if so:
        span, fm, fm_den = {}, {}, None
    else:
        for f in ("Alldata.txt", "mutation.txt"):
            if not os.path.isfile(os.path.join(od, f)):
                sys.exit(f"{f} not found in {od}: give the output folder of run_allele_tree_all.py")
        span, fm = load_mutations(od)
        n_alleles = sum(1 for _ in open(os.path.join(od, "Alldata.txt"))) - 1
        fm_den = args.fm_denominator or n_alleles
    clones = find_clones(od)
    if args.kmeans:
        clones = {c: v for c, v in clones.items() if v[0] in set(args.kmeans)}
    if args.clones:
        clones = {c: v for c, v in clones.items() if c in set(args.clones)}
    clones = {c: v for c, v in clones.items() if os.path.isfile(os.path.join(v[1], "Poly.dnd"))}
    if so:
        print(f"{len(clones)} clones with Poly.dnd; support only, from the bootstrap trees already there")
    else:
        print(f"{len(clones)} clones with Poly.dnd, {len(span)} mutations, FM denominator {fm_den:g}")

    # positions drawn in each replicate (same for every clone) and the mutations they keep
    bdir = os.path.join(od, "bootstrap")
    L, kept, rows = args.ref_len, [], []
    if not so:
        os.makedirs(bdir, exist_ok=True)
    for i in range(1, 0 if so else args.n_boot + 1):
        rng = np.random.RandomState(args.seed + i)
        draw = rng.choice(np.arange(1, L + 1), size=L, replace=True)
        hit = np.zeros(L + 2, dtype=bool)
        hit[draw] = True
        kept.append(frozenset(m for m, (s, e) in span.items() if hit[max(s, 1):min(e, L) + 1].any()))
        rows.append((i, args.seed + i, len(np.unique(draw)), len(kept[-1]), ",".join(map(str, sorted(draw)))))
    if args.n_boot and not so:
        pd.DataFrame(rows, columns=["replicate", "seed", "n_distinct_positions", "n_mutations_kept", "positions"]
                     ).to_csv(os.path.join(bdir, "bootstrap_positions.tsv"), sep="\t", index=False)
        print(f"bootstrap: {args.n_boot} replicates; mutations kept per replicate "
              f"{min(len(k) for k in kept)}-{max(len(k) for k in kept)} of {len(span)} "
              f"(positions: {os.path.join(bdir, 'bootstrap_positions.tsv')})")

    # Original: check that this script rebuilds Poly.dnd
    if args.check_original and not so:
        small = sorted(clones.items(), key=lambda kv: os.path.getsize(os.path.join(kv[1][1], "Clone.txt")))
        small = small[:args.check_original]
        allm = frozenset(span)
        same = 0
        for cid, (km, cdir) in small:
            ids, muts = read_clone(cdir)
            mine = clade_sets(parse_newick(to_newick(build_poly(ids, muts, allm, fm, fm_den)) + ";"))
            orig = clade_sets(read_tree(os.path.join(cdir, "Poly.dnd")))
            ok = mine == orig
            same += ok
            print(f"  check {cid} ({len(ids)} alleles): {'same as Poly.dnd' if ok else 'DIFFERENT from Poly.dnd'}")
        print(f"original check: {same}/{len(small)} clones rebuilt identically")
    if args.n_boot == 0 and not so:
        return

    # largest clones first (better use of parallel workers); work ~ n_alleles^2
    def n_alleles_of(cdir):
        f = os.path.join(cdir, "Clone.txt")
        if os.path.isfile(f):
            return max(sum(1 for _ in open(f)) - 1, 1)
        return max(len(leaves(read_tree(os.path.join(cdir, "Poly.dnd")))), 1)
    size = {c: n_alleles_of(v[1]) for c, v in clones.items()}
    jobs = [(c, clones[c][0], clones[c][1]) for c in sorted(clones, key=lambda c: -size[c])]
    work = {c: size[c] ** 2 for c in clones}
    prog = Progress(sum(work.values()), len(jobs), os.path.join(od, "bootstrap_progress.log"))
    g = {"n_boot": args.n_boot, "force": args.force, "kept": kept, "fm": fm, "fm_den": fm_den,
         "support_only": so}
    results = []
    try:
        if args.jobs > 1:
            with Pool(args.jobs, initializer=init_worker, initargs=(g,)) as pool:
                for r in pool.imap_unordered(run_clone, jobs):
                    results.append(r)
                    prog.update(work[r[0]], f"{r[0]} ({size[r[0]]} alleles) {r[2]} {r[5]:.1f}s")
        else:
            init_worker(g)
            for j in jobs:
                r = run_clone(j)
                results.append(r)
                prog.update(work[r[0]], f"{r[0]} ({size[r[0]]} alleles) {r[2]} {r[5]:.1f}s")
    except KeyboardInterrupt:
        prog.close("stopped by user")
        print("\nstopped. Run the same command again to continue from here.")
        sys.exit(1)

    # summary of every clone (also those skipped as done)
    summ = []
    for cid, (km, cdir) in clones.items():
        f = os.path.join(cdir, "Clade_Support.txt")
        if os.path.isfile(f):
            s = pd.read_csv(f, sep="\t")
            if "Support_definition" not in s.columns:     # older format (not recomputed): leave out
                continue
            nt = len(tree_files(cdir, args.n_boot, so))
            summ.append((cid, km, size[cid], len(s), nt,
                         s["Support"].mean() if len(s) else np.nan,
                         s["Support"].median() if len(s) else np.nan,
                         s["Exact_Support"].mean() if len(s) else np.nan,
                         s["Exact_Support"].median() if len(s) else np.nan))
    sm = pd.DataFrame(summ, columns=["CloneID", "kmeans_cluster", "n_alleles", "n_sibling_pairs", "n_trees",
                                     "Mean_Support", "Median_Support",
                                     "Mean_Exact_Support", "Median_Exact_Support"]).sort_values("CloneID")
    sm.to_csv(os.path.join(od, "bootstrap_support_summary.txt"), sep="\t", index=False, float_format="%.4f")
    n_fail = sum(r[2].startswith("FAIL") for r in results)
    for r in results:
        if r[2].startswith("FAIL"):
            print(f"  [FAIL] {r[0]}: {r[2]}")
    msg = (f"done: {len(sm)} clones with support, {n_fail} failed. "
           f"Mean_Support (Jaccard) over clones {sm['Mean_Support'].mean():.4f}, "
           f"exact {sm['Mean_Exact_Support'].mean():.4f} -> {os.path.join(od, 'bootstrap_support_summary.txt')}")
    print(msg)
    prog.close(msg)


if __name__ == "__main__":
    main()
