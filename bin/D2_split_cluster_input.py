#!/usr/bin/env python3
"""
D2_split_cluster_input.py - cut D1's cluster input parts into chunks of whole gene orthogroups

D2_cluster_EXs.R loops over the gene orthogroups of its input in order of first appearance and
appends each one's results to its two output files; orthogroups do not interact. So running D2
on consecutive runs of orthogroups and concatenating the outputs in chunk order reproduces the
part's outputs exactly. This lets a part's giant orthogroups run alone, with many threads, while
the small ones are grouped, instead of one part = one sequential R process.

Cost per orthogroup is estimated as COEF * edges^2 * vertices seconds (fitted on D2 timings).
An orthogroup above --alone seconds gets its own chunk; others are grouped until --budget.
A chunk is "big" (to run with many threads) if it is an orthogroup on its own or holds a graph
of at least --fast-min-edges edges, which D2_cluster_EXs_fast.R hands to the multi-threaded
fast_eb: the estimate can be far off for dense graphs (OG000209, 47,706 edges: estimated 15 min,
2.6 h in R). The other chunks are "small".

Writes, for every part PART_xx-cluster_input.tab, chunk files
  <big|small>__PART_xx-cluster_input__<kkkk>.tab
with the part's lines copied unchanged and in their original order, plus chunks.tsv
(part, k, chunk, n_orthogroups, est_seconds).

Usage: D2_split_cluster_input.py <part file> [...] [--outdir .] [--budget 1800] [--alone 1800]
                                 [--fast-min-edges 20000]
"""

import sys
import argparse
import os

COEF = 2e-10


def read_part(path):
    """
    Lines of one part grouped by orthogroup, in order of first appearance
    """
    groups = {}
    order = []
    with open(path, "rb") as f:
        for line in f:
            og = line.split(b"\t", 1)[0]
            if og not in groups:
                groups[og] = []
                order.append(og)
            groups[og].append(line)
    return order, groups


def est_seconds(lines):
    """
    Estimated D2 time for one orthogroup from its edge and vertex counts
    """
    verts = set()
    for line in lines:
        cols = line.split(b"\t")
        verts.add(cols[1])
        verts.add(cols[2])
    e = len(lines)
    return COEF * e * e * len(verts), e


def main():
    """
    Split every part into chunks and write them with their class in the name
    """
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("parts", nargs="+")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--budget", type=float, default=1800.0)
    ap.add_argument("--alone", type=float, default=1800.0)
    ap.add_argument("--fast-min-edges", type=int, default=20000)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    rows = []
    for path in sorted(args.parts, key=os.path.basename):
        part = os.path.basename(path)[:-len(".tab")]
        order, groups = read_part(path)
        chunks = []
        cur, cur_cost, cur_edges = [], 0.0, 0
        for og in order:
            c, e = est_seconds(groups[og])
            if c > args.alone or (cur and cur_cost + c > args.budget):
                if cur:
                    chunks.append((cur, cur_cost, cur_edges))
                cur, cur_cost, cur_edges = [], 0.0, 0
            cur.append(og)
            cur_cost += c
            cur_edges = max(cur_edges, e)
            if c > args.alone:
                chunks.append((cur, cur_cost, cur_edges))
                cur, cur_cost, cur_edges = [], 0.0, 0
        if cur:
            chunks.append((cur, cur_cost, cur_edges))
        for k, (ogs, cost, max_edges) in enumerate(chunks):
            kind = "big" if cost > args.alone or max_edges >= args.fast_min_edges else "small"
            name = "%s__%s__%04d.tab" % (kind, part, k)
            with open(os.path.join(args.outdir, name), "wb") as f:
                for og in ogs:
                    f.writelines(groups[og])
            rows.append((part, k, name, len(ogs), cost, kind))
        print("%s: %d orthogroups -> %d chunks" % (part, len(order), len(chunks)), file=sys.stderr)
    with open(os.path.join(args.outdir, "chunks.tsv"), "w") as f:
        f.write("part\tk\tchunk\tn_og\test_s\n")
        for r in rows:
            f.write("%s\t%d\t%s\t%d\t%.1f\n" % r[:5])
    big = [r for r in rows if r[5] == "big"]
    print("chunks: %d big (%.0f core-h est), %d small (%.0f core-h est)"
          % (len(big), sum(r[4] for r in big) / 3600, len(rows) - len(big),
             sum(r[4] for r in rows if r[5] == "small") / 3600), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
