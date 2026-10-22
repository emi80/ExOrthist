"""
b3_realign.py - B3_realign_EX_pairs.pl ported to Python, with MAFFT run in-process

Used by B3_realign_EX_pairs_batch.py. The scoring (score_proteins) and the per-row
best-hit bookkeeping are ported line for line from B3, including Perl's split,
substr and truthiness rules, so the realigned_* output is byte-identical to B3's.

Each exon pair is aligned as B3 -> B0 -> `mafft --auto --thread N --quiet` would,
but without starting any process: tbfast, dvtditr, disttbfast and dndpre from
patched MAFFT 7.429 are loaded once as shared libraries (libmafftinproc.so, see
docker/aligners_inproc) and their globals are reset before every alignment. As in
`mafft --auto`, pairs whose longer exon has < 3,000 residues use L-INS-i and
3,000-9,999 use FFT-NS-i; for 10,000+ the `mafft` executable itself is run, as B0
does.
"""

import atexit
import ctypes
import os
import re
import shutil
import subprocess
import tempfile

SIMILAR = {"FY", "YF", "FW", "WF", "YW", "WY", "VI", "IV", "VL", "LV",
           "LI", "IL", "RK", "RH", "KR", "HR", "KH", "HK", "DE", "ED",
           "ST", "TS", "NQ", "QN"}

HEADER = ("CID\tProt_query\tExon_number_query\tAA_pos_exon_query\tChr_query\t"
          "Exon_coords_query\tStrand\tExon_hits_subject\tProt_subject\t"
          "Aln_AA_pos_subject\t%Sim_aln_qry_sbj\t%Id_aln_qry_sbj\tGap_number\t"
          "%Gaps\tProt_subject\tExon_number_subject\tAA_pos_exon_subject\t"
          "Chr_subject\tExon_coords_subject\tStrand\tSp_query\tSp_subject\n")

INPROC_DIR = os.environ.get("MAFFT_INPROC_DIR", "/usr/local/lib/mafft-inproc")
INPROC_UNSUPPORTED = 400
M_TRIM_THRESHOLD = -1                   # glibc mallopt parameter
TRIM_THRESHOLD = 1 << 30

_inproc = {}


def perl_split(pattern, text):
    """
    Perl split(): keeps a leading empty field, drops trailing empty fields
    """
    fields = re.split(pattern, text)
    while fields and fields[-1] == "":
        fields.pop()
    return fields


def perl_true(value):
    """
    Perl truthiness: undef, "", "0" and numeric 0 are false; "0.00" is true
    """
    if value is None or value == "" or value == "0":
        return False
    if isinstance(value, (int, float)) and value == 0:
        return False
    return True


def num(value):
    """
    Perl numeric context for the values B3 compares
    """
    if value is None or value == "":
        return 0.0
    return float(value)


def field(fields, i):
    """
    Perl array access: out of range is undef, which prints as ""
    """
    return fields[i] if i < len(fields) else ""


def perl_substr(text, start, length):
    """
    substr() as B3 uses it; out of range gives undef, i.e. ""
    """
    if text is None:
        return ""
    if start < 0:
        start = len(text) + start
        if start < 0:
            return ""
    if start > len(text):
        return ""
    return text[start:start + length]


def read_blosum(path):
    """
    Parse the blosum file exactly as B3 does (row/column by position)
    """
    scores = {}
    head = []
    with open(path) as handle:
        for c, line in enumerate(handle):
            line = line.rstrip("\n")
            if c == 0:
                head = perl_split(r"\s+", line)
                continue
            row = perl_split(r"\s+", line)
            for j in range(1, len(row) - 1):
                scores[field(head, c) + field(head, j)] = int(row[j])
    return scores


def read_exint(paths, seqs):
    """
    Concatenate sequence lines under the first token of each > header
    """
    for path in paths:
        key = None
        with open(path) as handle:
            for line in handle:
                line = line.rstrip("\n")
                if ">" in line:
                    key = perl_split(r"\s+", line)[0].replace(">", "", 1)
                elif key is not None:
                    seqs[key] = seqs.get(key, "") + line
    return seqs


def score_proteins(seq1, seq2, scores):
    """
    Port of B3's score_proteins(); returns (sim, id, gaps, global)
    """
    ng = -1
    id_score = 0
    sim_score = 0
    e_score = 0
    m1 = 0
    m2 = 0
    g = 0
    e = 0
    l1 = len(seq1.replace("-", ""))
    l2 = len(seq2.replace("-", ""))
    sim1, sim2, id1, id2 = 0, 0, 0, 0
    gl1, gl2 = 0, 0
    for a, b in zip(seq1, seq2):
        e_score += scores.get(a + b, 0)
        if a == b:
            id_score += 1
            sim_score += 1
            ng = 0
        elif (a + b) in SIMILAR:
            sim_score += 1
            ng = 0
        elif a == "-" or b == "-":
            if ng == 0:
                g += 1
            else:
                e += 1
            ng = 1
        m1 += scores.get(a + a, 0)
        m2 += scores.get(b + b, 0)
    if l1 > 0 and l2 > 0:
        sim1 = "%.2f" % (sim_score / l1 * 100)
        sim2 = "%.2f" % (sim_score / l2 * 100)
        id1 = "%.2f" % (id_score / l1 * 100)
        id2 = "%.2f" % (id_score / l2 * 100)
        gl1 = 0 if m1 == 0 else (e_score + g * -4 + e * -1) / m1
        gl2 = 0 if m2 == 0 else (e_score + g * -4 + e * -1) / m2
        gl1 = "%.2f" % gl1
        gl2 = "%.2f" % gl2
    simt = sim1 if num(sim1) < num(sim2) else sim2
    idt = id1 if num(id1) < num(id2) else id2
    glt = gl1 if num(gl1) < num(gl2) else gl2
    return simt, idt, g, glt


def read_rows(path, seqs):
    """
    Parse an exons-to-realign file into per-row values exactly as B3 does
    """
    rows = []
    m = 16
    with open(path) as handle:
        handle.readline()
        for line in handle:
            ln = perl_split(r"\t", line.rstrip("\n"))
            cr1 = perl_split(r"-", field(ln, 3))
            size1 = int(cr1[1]) - int(cr1[0]) + 1
            cr2 = perl_split(r"-", field(ln, 16))
            size2 = int(cr2[1]) - int(cr2[0]) + 1
            rows.append({
                "ln": ln,
                "size1": size1,
                "sq1": perl_substr(seqs.get(field(ln, 1)), int(cr1[0]) - 1, size1),
                "sq2": perl_substr(seqs.get(field(ln, 8)), int(cr2[0]) - 1, size2),
                "idex": "\t".join([field(ln, 8), field(ln, m - 1), field(ln, m),
                                   field(ln, m + 1), field(ln, m + 2),
                                   field(ln, 19)[:1]]),
                "key": field(ln, 1) + "_" + field(ln, 2) + "_" + field(ln, 8),
            })
    return rows


def read_alignment(path):
    """
    Parse MAFFT's FASTA output into {name: aligned_seq} the way B3 reads the .gde
    """
    seqs = {}
    name = None
    with open(path) as fin:
        for line in fin:
            line = line.rstrip("\n")
            if line.startswith(">"):
                name = perl_split(r"\s+", line[1:])[0]
            elif name is not None:
                seqs[name] = seqs.get(name, "") + line.upper()
    return seqs


def inproc_init(libdir, tmproot, mafft_threads):
    """
    Load the in-process MAFFT (one per process) and make a private work dir
    """
    lib = ctypes.CDLL(os.path.join(libdir, "libmafftinproc.so"), mode=ctypes.RTLD_GLOBAL)
    lib.mafft_inproc_error.restype = ctypes.c_char_p
    rc = lib.mafft_inproc_init(libdir.encode())
    if rc != 0:
        raise RuntimeError("mafft_inproc_init: %s" % lib.mafft_inproc_error().decode())
    # Keep freed heap memory instead of returning it to the kernel after every alignment:
    # MAFFT allocates and frees its matrices per call, and the init above pins glibc's mmap
    # threshold, which also pins the trim threshold at 128 kB. Re-growing the heap each call
    # cost ~18% of the run time on long proteins (page faults); the results are unchanged.
    ctypes.CDLL(None).mallopt(M_TRIM_THRESHOLD, TRIM_THRESHOLD)
    _inproc["lib"] = lib
    _inproc["dir"] = tempfile.mkdtemp(dir=tmproot, prefix="b3inproc.")
    _inproc["threads"] = str(mafft_threads)
    atexit.register(shutil.rmtree, _inproc["dir"], True)


def mafft_auto(infile, threads):
    """
    `mafft --auto --thread N --quiet`, exactly as B0 runs it; {name: aligned_seq} or None
    """
    out = infile + ".aln"
    with open(out, "w") as fout:
        r = subprocess.run(["mafft", "--auto", "--thread", threads, "--quiet", infile],
                           stdout=fout, stderr=subprocess.DEVNULL)
    if r.returncode != 0:
        return None
    return read_alignment(out)


def inproc_align(name1, sq1, name2, sq2):
    """
    Align one exon pair as `mafft --auto` would; {name: aligned_seq} or None
    """
    d = _inproc["dir"]
    infile = os.path.join(d, "infile")
    with open(infile, "w") as f:
        f.write(">%s\n%s\n>%s\n%s\n" % (name1, sq1, name2, sq2))
    rc = _inproc["lib"].mafft_inproc_align(d.encode())
    if rc == INPROC_UNSUPPORTED:
        # longest exon >= 10,000 residues: a strategy not reproduced in-process
        return mafft_auto(infile, _inproc["threads"])
    if rc != 0:
        return None
    return read_alignment(os.path.join(d, "pre"))


def score_alignment(alignment, scores):
    """
    B3's scoring of one MAFFT alignment ({name: aligned_seq}); None when B3 would
    skip it (no output, fewer than two named sequences, or an empty sequence)
    """
    if alignment is None:
        return None
    names = list(alignment)
    if len(names) >= 2 and names[0] and names[1]:
        s1 = alignment[names[0]]
        s2 = alignment[names[1]]
        if s1 and s2:
            return score_proteins(s1, s2, scores)
    return None


def write_b3_scored(rows, results, outfile):
    """
    Replay B3's per-row bookkeeping over one part file's rows, given each exon
    pair's score result ({pair: (sim, id, gaps, global) or None}), and write its
    realigned_* file
    """
    score = {}
    ex = {}
    rex = {}
    for r in rows:
        ln = r["ln"]
        key = r["key"]
        result = results.get(r["sq1"] + "=" + r["sq2"])
        if result is not None:
            sim, ident, gp, _ = result
            png = "%.2f" % (gp / r["size1"] * 100)
            if not perl_true(score.get(key)) or num(sim) > num(score[key]):
                score[key] = sim
                ex[key] = "\t".join([field(ln, 8), field(ln, 16), str(sim),
                                     str(ident), str(gp), png, r["idex"]])
        if perl_true(score.get(key)):
            head = "\t".join(field(ln, i) for i in range(7))
            sp1 = field(ln, 20)
            sp2 = field(ln, 21)
            if num(score[key]) >= 5:
                rex[key] = head + "\t1\t" + ex[key] + "\t" + sp1 + "\t" + sp2
            else:
                rex[key] = (head + "\t0\t" + field(ln, 8) + "\tNO_EXON_ALN"
                            + "\tNA" * 10 + "\t" + sp1 + "\t" + sp2)

    with open(outfile, "w") as out:
        out.write(HEADER)
        for key in sorted(rex):
            out.write(rex[key] + "\n")
