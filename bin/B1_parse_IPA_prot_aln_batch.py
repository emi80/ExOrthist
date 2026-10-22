#!/usr/bin/env python3
"""
B1_parse_IPA_prot_aln_batch.py - B1_parse_IPA_prot_aln.pl for many cluster parts of one species pair

Produces, for every part file <sp1>-<sp2>.cls.tab-part_<k>, what
`B1_parse_IPA_prot_aln.pl ... <k> blosum <sp1>-<sp2>-<k> <min_sim> <cpus> [prevaln]` produces
in the current directory (the <sp1>-<sp2>-<k>/ folder and <sp1>-<sp2>_EXs_to_split_part_<k>.txt),
but:
  - the species files are read once, not once per part;
  - each protein pair is aligned with MAFFT 7.429 in-process and B0's intron-position
    annotation is computed in Python (b1_ipa.py), instead of starting B0, a shell, the
    mafft script and sed for every pair;
  - parts run in --workers processes.
Line order in the EX_aln_features, PROT_aln_features and pos_part files can differ from a
given Perl run (Perl's hash order is random); see b1_ipa.py.

Usage:
  B1_parse_IPA_prot_aln_batch.py sp1 sp2 sp1_dir sp2_dir blosum min_sim cpus [part_file ...]
                                 [--parts-file LIST] [--prevaln DIR] [--workers N]
"""

import sys
import argparse
import multiprocessing
import os
import resource
import subprocess
import time
import b1_ipa
import b3_realign as b3r

_worker = {}
_pair = {}   # species-pair data, set before the worker processes fork


def parse_args(argv):
    """
    Species pair, shared inputs, and the part files to process
    """
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("sp1", "sp2", "sp1_dir", "sp2_dir", "blosum", "min_sim", "cpus"):
        parser.add_argument(name)
    parser.add_argument("parts", nargs="*")
    parser.add_argument("--parts-file", help="file with one part file path per line")
    parser.add_argument("--prevaln", default="", help="folder with pre-computed alignments (B1's optional argument)")
    parser.add_argument("--workers", type=int, default=len(os.sched_getaffinity(0)))
    parser.add_argument("--inproc-dir", default=b3r.INPROC_DIR)
    parser.add_argument("--tmp", default="/dev/shm", help="work dir root for MAFFT's temp files")
    return parser.parse_args(argv)


def regular(exint_text):
    """
    True for the usual B1 input: two records, each a header and one non-empty sequence line,
    with different names. Anything else goes to the original B0 + mafft.
    """
    lines = exint_text.split("\n")
    if len(lines) != 5 or lines[4] != "":
        return False
    h1, q1, h2, q2 = lines[:4]
    if not (h1.startswith(">") and h2.startswith(">")) or not q1 or not q2 or ">" in q1 + q2:
        return False
    n1, n2 = h1[1:].split(), h2[1:].split()
    return bool(n1) and bool(n2) and n1[0] != n2[0]


def aligner(exint_text, root, te):
    """
    gde and INT_ALIGN texts for one pair, as B0 writes them to <root>.gde / <root>.INT_ALIGN.aln
    """
    if regular(exint_text):
        cache = _worker["cache"]
        gde = cache.get(exint_text)
        if gde is None:
            gde = b1_ipa.align_gde(exint_text, _worker["cpus"])
            cache[exint_text] = gde
        return gde, b1_ipa.b0_int_align(exint_text, gde, root)
    # irregular pair: run the original B0 (and mafft) exactly as B1 does, from the task directory
    # (the in-process MAFFT changes the working directory, so paths are taken relative to it explicitly)
    wd = _worker["wd"]
    with open(os.path.join(wd, te), "w") as f:
        f.write(exint_text)
    subprocess.run(["B0_generate_IPA_prot_aln.pl", te, "MAFFT", _worker["cpus"]], cwd=wd,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    texts = []
    for ext in (".gde", ".INT_ALIGN.aln"):
        try:
            with open(os.path.join(wd, root + ext)) as f:
                texts.append(f.read())
        except OSError:
            texts.append("")
    return texts[0], texts[1]


def part_cost(cls_file, s1, s2, sps):
    """
    Rough alignment cost of a cluster part: per gene cluster, the summed protein lengths of the
    two species multiplied (the sum of length1 x length2 over the protein pairs B1 aligns)
    """
    if "lengths" not in _pair:
        lengths = []
        for sp in sps:
            by_gene = {}
            for ln in sp.protids:
                f = ln.split("|")
                rec = sp.exint.get(ln)
                if len(f) > 1 and rec is not None and rec[1] is not None:
                    by_gene[f[1]] = by_gene.get(f[1], 0) + len(rec[1])
            lengths.append(by_gene)
        _pair["lengths"] = lengths
    tot = {}
    with open(cls_file) as f:
        for ln in f:
            l = ln.rstrip("\n").split("\t")
            if len(l) > 2 and l[1] in (s1, s2):
                k = 0 if l[1] == s1 else 1
                t = tot.setdefault(l[0], [0, 0])
                t[k] += _pair["lengths"][k].get(l[2], 0)
    return sum(a * b for a, b in tot.values())


def worker_init(libdir, tmproot, cpus, wd):
    """
    One in-process MAFFT per worker process
    """
    _worker["wd"] = wd
    b3r.inproc_init(libdir, tmproot, cpus)
    _worker["cpus"] = cpus
    _worker["cache"] = {}


def run_part(job):
    """
    One B1 run (one cluster part); returns (part, seconds, B1's stdout)
    """
    cls_file, min_sim, prevaln = job
    pair = _pair["pair"]
    part = os.path.basename(cls_file).split("_")[1]
    t0 = time.perf_counter()
    b1 = b1_ipa.B1Part(pair, cls_file, part, "%s-%s-%s" % (pair.s1, pair.s2, part), min_sim,
                       _worker["cpus"], prevaln, aligner, _worker["wd"])
    out = b1.run()
    return part, time.perf_counter() - t0, out


def main():
    """
    Load the species pair once, then run B1 on every part
    """
    args = parse_args(sys.argv[1:])
    if args.parts_file:
        with open(args.parts_file) as f:
            args.parts += [line.strip() for line in f if line.strip()]
    args.parts = [os.path.abspath(p) for p in args.parts]
    args.blosum = os.path.abspath(args.blosum)
    if args.prevaln:
        args.prevaln = os.path.abspath(args.prevaln)
    if not args.parts:
        raise SystemExit("no part files given")
    t0 = time.perf_counter()
    sps = []
    for sp, d in ((args.sp1, args.sp1_dir), (args.sp2, args.sp2_dir)):
        sps.append(b1_ipa.Species(os.path.join(d, sp + "_annot_exons_prot_ids.txt"),
                                  os.path.join(d, sp + "_protein_ids_exons_pos.txt"),
                                  os.path.join(d, sp + ".exint")))
    _pair["pair"] = b1_ipa.Pair(args.sp1, args.sp2, sps[0], sps[1], args.blosum)
    t_load = time.perf_counter() - t0
    # most expensive parts first, so a slow part does not start last and hold up the whole batch
    parts = sorted(args.parts, key=lambda p: part_cost(p, args.sp1, args.sp2, sps), reverse=True)
    jobs = [(p, args.min_sim, args.prevaln) for p in parts]
    initargs = (args.inproc_dir, args.tmp, args.cpus, os.getcwd())
    if args.workers > 1:
        with multiprocessing.get_context("fork").Pool(args.workers, initializer=worker_init,
                                                      initargs=initargs) as pool:
            results = list(pool.imap_unordered(run_part, jobs))
    else:
        worker_init(*initargs)
        results = [run_part(j) for j in jobs]
    for part, sec, out in sorted(results, key=lambda r: r[0]):
        sys.stdout.write(out)
    print("parts=%d workers=%d load_s=%.1f total_s=%.1f part_s_max=%.1f maxrss_mb=%.0f workers_maxrss_mb=%.0f"
          % (len(results), args.workers, t_load, time.perf_counter() - t0, max(r[1] for r in results),
             resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
             resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
