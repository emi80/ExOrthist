#!/usr/bin/env python3
"""
B3_realign_EX_pairs_batch.py - B3_realign_EX_pairs.pl for many part files of one species pair

Produces the same realigned_<part file> as running B3_realign_EX_pairs.pl once per
part file, byte for byte, but:
  - the two species' .exint files are read once, not once per part file;
  - each exon pair is aligned once across all part files (B3 only skips repeats
    within one file), with MAFFT run in-process (b3_realign.py) instead of
    B0 -> sh -> mafft -> sed per pair;
  - part files are streamed: read, aligned, written and released one at a time;
  - alignments run in --workers processes.

Usage:
  B3_realign_EX_pairs_batch.py sp1 sp2 exint1 exint2 blosum outdir [part_file ...]
                               [--parts-file LIST] [--workers N] [--mafft-threads N]
"""

import sys
import argparse
import hashlib
import multiprocessing
import os
import resource
import time
import b3_realign as b3

_worker = {}


def parse_args(argv):
    """
    Species pair, shared inputs, and the part files to process
    """
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("sp1", "sp2", "exint1", "exint2", "blosum", "outdir"):
        parser.add_argument(name)
    parser.add_argument("parts", nargs="*")
    parser.add_argument("--parts-file", help="file with one part file path per line")
    parser.add_argument("--workers", type=int, default=len(os.sched_getaffinity(0)))
    parser.add_argument("--mafft-threads", type=int, default=2,
                        help="--thread for the mafft executable, used only for exons of 10,000+ "
                             "residues (B3 passes the task's cpus)")
    parser.add_argument("--inproc-dir", default=b3.INPROC_DIR)
    parser.add_argument("--tmp", default="/dev/shm", help="work dir root for MAFFT's temp files")
    return parser.parse_args(argv)


def worker_init(libdir, tmproot, mafft_threads, blosum):
    """
    Set up one aligner (in this process or a worker process) plus the BLOSUM table
    """
    _worker["scores"] = b3.read_blosum(blosum)
    b3.inproc_init(libdir, tmproot, mafft_threads)


def worker_score(item):
    """
    Align one exon pair and return (digest, B3 score tuple or None)
    """
    digest, (name1, sq1, name2, sq2) = item
    alignment = b3.inproc_align(name1, sq1, name2, sq2)
    return digest, b3.score_alignment(alignment, _worker["scores"])


def pair_digest(pair):
    """
    16-byte key for a 'seq1=seq2' exon pair
    """
    return hashlib.blake2b(pair.encode(), digest_size=16).digest()


def main():
    """
    Load the proteomes once, then stream the part files through align + replay
    """
    args = parse_args(sys.argv[1:])
    if args.parts_file:
        with open(args.parts_file) as f:
            args.parts += [line.strip() for line in f if line.strip()]
    if not args.parts:
        raise SystemExit("no part files given")
    t0 = time.perf_counter()
    seqs = b3.read_exint([args.exint1, args.exint2], {})
    os.makedirs(args.outdir, exist_ok=True)

    initargs = (args.inproc_dir, args.tmp, args.mafft_threads, args.blosum)
    pool = None
    if args.workers > 1:
        pool = multiprocessing.get_context("fork").Pool(args.workers, initializer=worker_init,
                                                         initargs=initargs)
    else:
        worker_init(*initargs)

    # scores of every exon pair aligned so far, shared by all part files
    cache = {}
    n_rows = 0
    for part in args.parts:
        rows = b3.read_rows(part, seqs)
        n_rows += len(rows)
        todo = {}
        for r in rows:
            ln = r["ln"]
            # B3 gets no usable alignment for an empty exon or a protein against itself
            if r["sq1"] and r["sq2"] and b3.field(ln, 1) != b3.field(ln, 8):
                d = pair_digest(r["sq1"] + "=" + r["sq2"])
                if d not in cache and d not in todo:
                    todo[d] = (b3.field(ln, 1), r["sq1"], b3.field(ln, 8), r["sq2"])
        if pool is not None:
            cache.update(pool.imap_unordered(worker_score, todo.items(), chunksize=16))
        else:
            cache.update(map(worker_score, todo.items()))
        results = {}
        for r in rows:
            pair = r["sq1"] + "=" + r["sq2"]
            d = pair_digest(pair)
            if d in cache:
                results[pair] = cache[d]
        b3.write_b3_scored(rows, results, os.path.join(args.outdir, "realigned_" + os.path.basename(part)))
        del rows, results, todo

    if pool is not None:
        pool.close()
        pool.join()
    print("parts=%d rows=%d unique_pairs=%d workers=%d total_s=%.1f maxrss_mb=%.0f"
          % (len(args.parts), n_rows, len(cache), args.workers, time.perf_counter() - t0,
             resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
