"""
b1_ipa.py - B1_parse_IPA_prot_aln.pl and B0_generate_IPA_prot_aln.pl ported to Python

Used by B1_parse_IPA_prot_aln_batch.py. Each protein pair is aligned as B1 -> B0 ->
`mafft --auto --thread N --quiet | sed 's/>/%/g'` would, but with MAFFT 7.429 in-process
(b3_realign.py); B0's intron-position (IPA) annotation and B1's parsing and scoring are
ported line for line, including Perl's undef, numeric-string, negative-index and
array-growth behaviour, so the output files are the same as B1's.

Two things cannot be reproduced and are not needed:
  - Perl's randomised hash order: B1 takes the two aligned sequence names from
    keys(%seq), so which protein is "n1" varies between Perl runs. That only changes
    the order of lines in the EX_aln_features, PROT_aln_features and pos_part files
    (both directions are scored the same way); here n1 is the first sequence of the
    alignment. All other files are deterministic in B1 and identical here.
  - Irregular pairs (a protein without a sequence, an empty sequence, two sequences
    with the same name) are handed to the original B0 and mafft unchanged.
"""

import bisect
import gzip
import os
import re
import subprocess

import b3_realign as b3r

SIM_PAIRS = ("FY", "YF", "FW", "WF", "YW", "WY", "VI", "IV", "VL", "LV", "LI", "IL",
             "RK", "RH", "KR", "HR", "KH", "HK", "DE", "ED", "ST", "TS", "NQ", "QN")
SIM = {p: 1 for p in SIM_PAIRS}
MIN_EXON_OVERLAP = 15
CODE = ("u", "u", "u", "v", "w", "x", "y", "z", "z", "z", "z")
PHASE_CODE = {"0": "0", "1": "1", "2": "2", "": "*"}
WINDOW = 10
ALENGTH = 140

_NUM_RE = re.compile(r"\s*([+-]?(?:\d+\.?\d*(?:[eE][+-]?\d+)?|\.\d+(?:[eE][+-]?\d+)?))")
_INT_RE = re.compile(r"[+-]?\d+")
_SPLIT_RE = {}
_WS_RE = re.compile(r"\s")
_WORD_RE = re.compile(r"\w+")
_CHUNK_RE = re.compile(r".{1,%d}" % ALENGTH)
_SHARED_RE = re.compile(r"(.)\1")
# single characters, for the per-character /[a-zA-Z]/, /[A-Z]/, /\d/ and /\s/ tests in hot loops
LETTERS = frozenset("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz")
UPPER = frozenset("ABCDEFGHIJKLMNOPQRSTUVWXYZ")
DIGITS = frozenset("0123456789")
SPACES = frozenset(" \t\n\r\f\v")


# ---------------------------------------------------------------- Perl semantics

def num(v):
    """
    Perl numeric value of a scalar (undef and non-numeric strings are 0)
    """
    if v is None:
        return 0
    if isinstance(v, (int, float)):
        return v
    if v.isdigit() and v.isascii():
        return int(v)
    m = _NUM_RE.match(v)
    if not m:
        return 0
    s = m.group(1)
    if _INT_RE.fullmatch(s):
        return int(s)
    return float(s)


def true(v):
    """
    Perl truthiness: undef, "", "0" and numeric 0 are false
    """
    if v is None or v == "" or v == "0":
        return False
    if isinstance(v, (int, float)) and v == 0:
        return False
    return True


def s(v):
    """
    Perl string value: undef is "", integers and floats as Perl prints them
    """
    if v is None:
        return ""
    if isinstance(v, bool):
        return "1" if v else ""
    if isinstance(v, float):
        if v == int(v) and abs(v) < 1e15:
            return str(int(v))
        return "%.15g" % v
    return str(v)


def get(lst, i):
    """
    Perl array element: negative indices count from the end; out of range is undef
    """
    if i < 0:
        i += len(lst)
        if i < 0:
            return None
    return lst[i] if i < len(lst) else None


def put(lst, i, v):
    """
    Perl array assignment: negative indices count from the end, the array grows with undef
    """
    if i < 0:
        i += len(lst)
        if i < 0:
            raise RuntimeError("Modification of non-creatable array value attempted")
    if i >= len(lst):
        lst.extend([None] * (i + 1 - len(lst)))
    lst[i] = v


def psplit(pattern, text):
    """
    Perl split(/pattern/): keeps leading empty fields, drops trailing empty fields
    """
    if text is None:
        return []
    rx = _SPLIT_RE.get(pattern)
    if rx is None:
        rx = _SPLIT_RE[pattern] = re.compile(pattern)
    fields = rx.split(text)
    while fields and fields[-1] == "":
        fields.pop()
    return fields


def lines_of(text):
    """
    Lines as `while (<FH>) { chomp; ... }` sees them
    """
    out = text.split("\n")
    if out and out[-1] == "":
        out.pop()
    return out


def f2(x):
    """
    sprintf("%.2f", x)
    """
    return "%.2f" % x


# ---------------------------------------------------------------- B0 (IPA alignment)

class Match:
    """
    Perl's $&: the text of the last successful match
    """
    def __init__(self):
        self.last = None


_GDE_RE = re.compile(r"%\s*(\S+).*\n([A-Za-z\-\n\s]+)(\n%|\s*$)")
_EXINT_RE = re.compile(r"\s*(\S+)\s+\[?([ \t\d\.]+)\]?")


def b0_int_align(exint_text, gde_text, root):
    """
    Port of B0_generate_IPA_prot_aln.pl after the alignment: the .INT_ALIGN.aln text for
    the exint records (exint_text) and their alignment (gde_text: mafft output with
    '>' -> '%'); root is the exint path without its extension
    """
    out = []
    # GET INTRONS FROM .EXINT FILE ($/ = ">": records end with '>')
    introns = {}
    rest = exint_text
    while rest:
        k = rest.find(">")
        rec, rest = (rest[:k + 1], rest[k + 1:]) if k >= 0 else (rest, "")
        m = _EXINT_RE.match(rec)
        gene, intr = (m.group(1), m.group(2)) if m else (None, None)
        introns[s(gene)] = intr
        out.append(s(gene) + "\n")
    out.append("\n")

    # OPEN THE ALN GDE (read as one record: it has no '>')
    text = gde_text
    S = {}
    seq = {}
    intpos = {}
    lst = []
    gene = None
    while True:
        m = _GDE_RE.search(text)
        if not m:
            break
        gene, sq = m.group(1), m.group(2)
        text = text[:m.start()] + m.group(3) + text[m.end():]
        lst.append(gene)
        sq = _WS_RE.sub("", sq).upper()
        seq[gene] = sq
        S[gene] = list(sq)
        ip = {}
        for intron in re.findall(r"\d+\.\d", introns.get(gene) or ""):
            mm = re.match(r"(\d+)\.(\d)", intron)
            ip[int(mm.group(1))] = mm.group(2)
        intpos[gene] = ip
    length = len(seq[gene]) if gene is not None else 0

    # FILTERING
    pairwise = {}
    mstr = {}
    for i in range(len(lst)):
        for j in range(i + 1, len(lst)):
            g1, g2 = lst[i], lst[j]
            a, b = S[g1], S[g2]
            n = min(length, len(a), len(b))
            chars = [("1" if a[p] == b[p] else "0") if (a[p] in LETTERS and b[p] in LETTERS) else " "
                     for p in range(n)]
            chars.extend(" " * (length - n))
            mstr[g1 + ":" + g2] = mstr[g2 + ":" + g1] = "".join(chars)
        for j in range(len(lst)):
            if i == j:
                continue
            g1, g2 = lst[i], lst[j]
            mm = mstr.get(g1 + ":" + g2, "")
            ns = [k for k, ch in enumerate(mm) if ch != " "]       # mm holds only "1", "0", " "
            ones = [0]
            for k in ns:
                ones.append(ones[-1] + (mm[k] == "1"))
            pw = pairwise.setdefault(g1 + ":" + g2, {})
            nns = len(ns)
            for pos in range(WINDOW, length - WINDOW):
                if pos > len(mm):
                    continue
                k = bisect.bisect_left(ns, pos)
                if k < WINDOW or nns - k < WINDOW:
                    continue
                up = ones[k] - ones[k - WINDOW]
                down = ones[k + WINDOW] - ones[k]
                pw[pos] = up if up < down else down
            pairwise[g2 + ":" + g1] = pw

    cons = []
    for i in list(range(0, WINDOW + 1)) + list(range(length - WINDOW, length + 1)):
        put(cons, i, " ")
    tally = []
    pws = [pairwise.get(lst[i] + ":" + lst[j], {}) for i in range(len(lst)) for j in range(i + 1, len(lst))]
    for pos in range(WINDOW, length - WINDOW):
        mn = 50
        for pw in pws:
            v = pw.get(pos)
            mn = mn if (mn or 0) < (v or 0) else v          # sub min (undef is 0)
        idx = mn or 0
        put(cons, pos, CODE[idx] if idx < len(CODE) else None)
        put(tally, idx, (get(tally, idx) or 0) + 1)

    out.append("INTRON_CODES: ")
    ind = {g: 0 for g in seq}
    genes = list(seq)
    for i in range(length):
        there = 0
        for g in genes:
            Sg = S[g]
            if i < len(Sg) and Sg[i] in LETTERS:      # still one character: only earlier positions were annotated
                ind[g] += 1
            ph = intpos[g].get(ind[g])
            if ph is not None and ph != "":
                there += 1
        if there:
            shared = ""
            intcode = 0
            for gi, g in enumerate(lst):
                ph = intpos[g].get(ind[g])
                if ph is not None and ph in DIGITS:
                    intcode += 2 ** gi
                code = PHASE_CODE.get(s(ph), "")
                put(S[g], i, s(get(S[g], i)) + " " + code + " ")
                shared += code
                intpos[g][ind[g]] = ""
            while True:
                shared2 = _SHARED_RE.sub(r"\1", shared, count=1)
                if shared2 == shared:
                    break
                shared = shared2
            if len(shared) > 1:
                shared = "*"
            c = get(cons, i)
            if c is not None and re.search(r"[wxyz]", c):
                put(cons, i, c + "_" + shared + " ")
                out.append(str(intcode) + " ")
            else:
                put(cons, i, s(c) + " " + shared + " ")
    for g in seq:
        seq[g] = "".join(s(x) for x in S[g])
    cons_s = "".join(s(x) for x in cons)

    out.append(" ".join(s(x) for x in tally) + "\n")
    out.append("> " + root + "\n\n")
    amp = Match()
    while lst and len(seq[lst[0]]):
        for g in lst:
            spec = g[:6]
            amp.last = spec                                  # ($spec) = $gene =~ /(.{0,6})/
            m = _CHUNK_RE.match(seq[g])
            if m:
                amp.last = m.group(0)
                seq[g] = seq[g][m.end():]
            out.append(spec + "\t" + amp.last + "\t" + spec + "\n")
        out.append("\n")
        m = _CHUNK_RE.match(cons_s)
        if m:
            amp.last = m.group(0)
            cons_s = cons_s[m.end():]
        out.append("\t" + amp.last + "\n\n")
    return "".join(out)


def align_gde(exint_text, threads):
    """
    `mafft --auto --thread N --quiet <exint file> | sed 's/>/%/g'`, MAFFT in-process
    (mafft keeps the whole header lines, so the exint text is passed through unchanged)
    """
    d = b3r._inproc["dir"]
    infile = os.path.join(d, "infile")
    with open(infile, "w") as f:
        f.write(exint_text)
    rc = b3r._inproc["lib"].mafft_inproc_align(d.encode())
    if rc == b3r.INPROC_UNSUPPORTED:
        r = subprocess.run(["mafft", "--auto", "--thread", str(threads), "--quiet", infile],
                           stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        text = r.stdout.decode()
    elif rc != 0:
        text = ""
    else:
        with open(os.path.join(d, "pre")) as f:
            text = f.read()
    return text.replace(">", "%")


# ---------------------------------------------------------------- species-level inputs

class Species:
    """
    The per-species files B1 reads, loaded once per species pair
    """
    def __init__(self, protid_file, exonpos_file, exint_file):
        with open(protid_file) as f:
            self.protids = [ln.rstrip("\n") for ln in f]
        # exon positions: lines per protein in file order, and last exon number (all lines)
        self.pos_lines = {}
        self.last_exon = {}
        with open(exonpos_file) as f:
            for ln in f:
                ln = ln.rstrip("\n")
                line = psplit(r"\t", ln)
                key = s(get(line, 0))
                self.pos_lines.setdefault(key, []).append(ln)
                m = re.search(r"exon_(\d+)", s(get(line, 1)))
                exn = int(m.group(1)) if m else None
                if key not in self.last_exon or self.last_exon[key] is None:
                    self.last_exon[key] = exn
                elif num(exn) >= num(self.last_exon[key]):
                    self.last_exon[key] = exn
        # exint: header and (last) sequence line per protein, intron aa positions
        self.exint = {}
        with open(exint_file) as f:
            cur = None
            for ln in f:
                ln = ln.rstrip("\n")
                if ">" in ln:
                    l = psplit(r"\s+", ln)
                    l0 = s(get(l, 0)).replace(">", "", 1)
                    cur = [ln, None, [psplit(r"\.", z)[0] if psplit(r"\.", z) else None for z in l[1:]]]
                    self.exint[l0] = cur
                    cur_key = l0
                elif cur is not None:
                    cur[1] = ln


class Pair:
    """
    Species-pair inputs and the part-specific tables B1 builds from them
    """
    def __init__(self, s1, s2, sp_a, sp_b, blosum):
        self.s1, self.s2 = s1, s2
        self.A, self.B = sp_a, sp_b
        self.sc = b3r.read_blosum(blosum)


# ---------------------------------------------------------------- B1 per part

class B1Part:
    """
    One B1_parse_IPA_prot_aln.pl run (one cluster part), with alignments from an aligner
    callable: aligner(exint_text) -> (gde_text, int_align_text) given root
    """
    def __init__(self, pair, cls_file, part, outf, min_sim, cpus, prev_folder, aligner, workdir):
        self.P = pair
        self.part = part
        self.outf = outf
        self.min_sim = min_sim
        self.cpus = cpus
        self.prev = prev_folder
        self.aligner = aligner
        self.wd = workdir
        self.load(cls_file)

    # ---- inputs
    def load(self, cls_file):
        P = self.P
        s1, s2 = P.s1, P.s2
        with open(cls_file) as f:
            rows = [psplit(r"\t", ln.rstrip("\n")) for ln in f]
        c1, c2 = set(), set()
        for l in rows:
            if s(get(l, 1)) == s1:
                c1.add(s(get(l, 0)))
            elif s(get(l, 1)) == s2:
                c2.add(s(get(l, 0)))
        gn = {}
        for l in rows:
            l0 = s(get(l, 0))
            if l0 in c1 and l0 in c2:
                if s(get(l, 1)) == s1 or s(get(l, 1)) == s2:
                    gn[s(get(l, 2))] = get(l, 0)
        self.gn = gn
        self.pid1, self.pid2, self.spid, self.chpr = {}, {}, {}, {}
        self.p1, self.p2 = set(), set()
        for sp, ids, pid, pset, spname in ((P.A, P.A.protids, self.pid1, self.p1, s1),
                                           (P.B, P.B.protids, self.pid2, self.p2, s2)):
            for ln in ids:
                l = psplit(r"\|", ln)
                g = s(get(l, 1))
                if true(gn.get(g)):
                    cid = gn[g]
                    pset.add(ln)
                    self.spid[ln] = spname
                    if not true(pid.get(cid)):
                        pid[cid] = ln
                        self.chpr[ln] = 1
                    elif not self.chpr.get(ln):
                        pid[cid] = pid[cid] + "," + ln
                        self.chpr[ln] = 1
        # exon positions of the part's proteins (file order: species 1 then 2)
        self.pos = {}
        self.exon = {}
        self.last_exon = dict(P.A.last_exon)
        for k, v in P.B.last_exon.items():
            if k not in self.last_exon or self.last_exon[k] is None or v is None:
                self.last_exon[k] = v if (k not in self.last_exon or self.last_exon[k] is None) else self.last_exon[k]
            elif num(v) >= num(self.last_exon[k]):
                self.last_exon[k] = v
        for sp in (P.A, P.B):
            for prot in list(self.chpr):
                for ln in sp.pos_lines.get(prot, ()):
                    self.pos[prot] = ln if prot not in self.pos else self.pos[prot] + "\n" + ln
        # exint sequences and intron aa positions of the part's proteins
        self.seqs, self.intron_aa = {}, {}
        for sp, pset in ((P.A, self.p1), (P.B, self.p2)):
            for prot in pset:
                rec = sp.exint.get(prot)
                if rec is None:
                    continue
                hdr, sq, ints = rec
                for x, v in enumerate(ints, 1):
                    self.intron_aa[prot + "\tintron_" + str(x)] = v
                if sq is not None:
                    self.seqs[prot] = hdr + "\n" + sq

    def exon_at(self, prot, k):
        """
        $exon{"prot_k"}: the exon line covering residue k (last one in file order)
        """
        if prot not in self.exon:
            mp = {}
            if prot in self.chpr:
                for sp in (self.P.A, self.P.B):
                    for ln in sp.pos_lines.get(prot, ()):
                        line = psplit(r"\t", ln)
                        l = psplit(r"\-", s(get(line, 2)))
                        a, b = num(get(l, 0)), num(get(l, 1))
                        r = a
                        while r <= b:
                            mp[r] = ln
                            r += 1
            self.exon[prot] = mp
        return self.exon[prot].get(k)

    def load_prev(self):
        """
        Optional pre-computed alignments (prevaln) for the pair
        """
        self.pre = {"EX": {}, "INT": {}, "PROT": {}, "ALN": {}}
        if not self.prev:
            return
        s1, s2 = self.P.s1, self.P.s2
        base = "%s/%s-%s/" % (self.prev, s1, s2)
        files = {"EX": base + "all_EX_aln_features.txt", "INT": base + "all_INT_aln_features.txt",
                 "PROT": base + "all_PROT_aln_features.txt", "ALN": base + "EXINT_aln.gz"}
        if not all(os.path.exists(f) for f in files.values()):
            self.stdout.append("*** WARNING: Precomputed files missing for %s-%s in %s\n" % (s1, s2, self.prev))
            return

        def cluster_of(prot):
            m = re.match(r".+\|(.+)", s(prot))
            g = m.group(1) if m else None
            return self.gn.get(g) if g is not None else None

        for kind, c1, c2 in (("EX", 1, 8), ("INT", 1, 5), ("PROT", 2, 3)):
            with open(files[kind]) as f:
                f.readline()
                for ln in f:
                    t = psplit(r"\t", ln.rstrip("\n"))
                    a, b = get(t, c1), get(t, c2)
                    ca, cb = cluster_of(a), cluster_of(b)
                    if true(ca) and s(ca) == s(cb):
                        d = self.pre[kind].setdefault(s(a), {})
                        d[s(b)] = d.get(s(b), "") + "\t".join([s(ca)] + [s(x) for x in t[1:]]) + "\n"
        valid = False
        a = b = None
        with gzip.open(files["ALN"], "rt") as f:
            for ln in f:
                ln = ln.rstrip("\n")
                if ln.startswith(">>>"):
                    t = psplit(r" ", ln)
                    a, b = get(t, 3), get(t, 4)
                    ca, cb = cluster_of(a), cluster_of(b)
                    valid = true(ca) and s(ca) == s(cb)
                    if valid:
                        d = self.pre["ALN"].setdefault(s(a), {})
                        d[s(b)] = d.get(s(b), "") + ln + "\n"
                elif valid:
                    d = self.pre["ALN"].setdefault(s(a), {})
                    d[s(b)] = d.get(s(b), "") + ln + "\n"

    # ---- main loop
    def run(self):
        P = self.P
        s1, s2 = P.s1, P.s2
        part = self.part
        outf = self.outf
        self.stdout = []
        os.makedirs(os.path.join(self.wd, outf), exist_ok=True)
        self.EX, self.INT, self.PROT, self.MISS, self.ALN = [], [], [], [], []
        self.PROT.append("CID\tALN\tQuery\tSubject\t%Sim_qry_sbj\t%Sim_sbj_qry\t%Min_Identity\tGlobal_Score\tSp_query\tSp_subject\n")
        hdr = ("CID\tProt_query\tExon_number_query\tAA_pos_exon_query\tChr_query\tExon_coords_query\tStrand\t"
               "Exon_hits_subject\tProt_subject\tAln_AA_pos_subject\t%Sim_aln_qry_sbj\t%Id_aln_qry_sbj\tGap_number\t"
               "%Gaps\tProt_subject\tExon_number_subject\tAA_pos_exon_subject\tChr_subject\tExon_coords_subject\t"
               "Strand\tSp_query\tSp_subject\n")
        self.EX.append(hdr)
        self.MISS.append(hdr)
        self.INT.append("CID\tProt_query\tIntron_number_query\tAA_pos_intron_query\tIntron_phase_query\tProt_subject\t"
                        "Intron_number_subject\tAA_pos_intron_subject\tIntron_phase_subject\tAln_dev\tAln_score\t"
                        "Intron_score\tSp_query\tSp_subject\n")
        self.load_prev()
        self.onehit, self.miss = set(), set()
        self.tmp = {}
        te = outf + "/tmp_part_" + part + ".exint"
        root = outf + "/tmp_part_" + part
        tp = outf + "/pos_part_" + part + ".txt"
        self.tp = tp
        score = {}
        already = set()
        pre = self.pre
        for el in sorted(self.pid1):
            v1, v2 = self.pid1.get(el), self.pid2.get(el)
            t1 = psplit(r",", v1) if v1 is not None and "," in v1 else [v1]
            t2 = psplit(r",", v2) if v2 is not None and "," in v2 else [v2]
            gclid = el
            for a in t1:
                for b in t2:
                    sa, sb = s(a), s(b)
                    if true(pre["PROT"].get(sa, {}).get(sb)) or true(pre["PROT"].get(sb, {}).get(sa)):
                        for kind, out in (("EX", self.EX), ("INT", self.INT), ("PROT", self.PROT), ("ALN", self.ALN)):
                            for x, y in ((sa, sb), (sb, sa)):
                                v = pre[kind].get(x, {}).get(y)
                                if true(v):
                                    out.append(v)
                        continue
                    m = re.search(r"\n(.+)", s(self.seqs.get(sa)))
                    q1 = s1 + "=" + (m.group(1) if m else "")
                    m = re.search(r"\n(.+)", s(self.seqs.get(sb)))
                    q2 = s2 + "=" + (m.group(1) if m else "")
                    if (q1, q2) in already:
                        continue
                    already.add((q1, q2))
                    self.ALN.append(">>> %s %s %s %s\n\n" % (s1, s2, sa, sb))
                    exint_text = s(self.seqs.get(sa)) + "\n" + s(self.seqs.get(sb)) + "\n"
                    gde, ialn_text = self.aligner(exint_text, root, te)
                    self.tmp.update({"exint": exint_text, "gde": gde, "int": ialn_text})
                    self.ALN.append(gde)
                    self.ALN.append(ialn_text)
                    self.pair(gclid, gde, ialn_text, score)
        return self.finish()

    def pair(self, gclid, gde, ialn_text, score):
        """
        Steps 2) to 6) of B1's loop for one aligned protein pair
        """
        P = self.P
        seq = {}
        order = []
        name = self._name if hasattr(self, "_name") else None
        for ln in lines_of(gde):
            if "%" in ln:
                l = psplit(r"\s+", ln)
                name = s(get(l, 0)).replace("%", "", 1)
            else:
                if name not in seq:
                    order.append(name)
                seq[name] = seq.get(name, "") + ln
        self._name = name
        for k in list(seq):
            if k not in order:
                order.append(k)
        n1 = get(order, 0)
        n2 = get(order, 1)
        seq1 = seq.get(n1) if n1 is not None else None
        seq2 = seq.get(n2) if n2 is not None else None
        sp1 = self.spid.get(s(n1)) if n1 is not None else None
        sp2 = self.spid.get(s(n2)) if n2 is not None else None
        sim1, sim2, idt, glt = self.score_proteins(seq1, seq2)
        self.PROT.append("%s\tProtein\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" % (gclid, s(n1), s(n2), s(sim1), s(sim2), s(idt), s(glt), s(sp1), s(sp2)))
        self.PROT.append("%s\tProtein\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" % (gclid, s(n2), s(n1), s(sim2), s(sim1), s(idt), s(glt), s(sp2), s(sp1)))
        # 4) INT_ALIGN
        inn1 = inn2 = None
        is1 = is2 = ialn = None
        c = -1
        for ln in lines_of(ialn_text):
            if "|" in ln:
                c += 1
                if c == 0:
                    inn1 = ln
                if c == 1:
                    inn2 = ln
            elif ">" in ln:
                c = -1
            elif _WORD_RE.search(ln):
                w1 = psplit(r"\t", ln)
                if len(w1) == 3:
                    c += 1
                    if c == 0:
                        is1 = s(is1) + s(w1[1])
                    elif c == 1:
                        is2 = s(is2) + s(w1[1])
                elif len(w1) != 3 and true(get(w1, 1)):
                    ialn = s(ialn) + w1[1]
            else:
                c = -1
        ms = num(self.min_sim)
        if (((num(sim1) >= ms * 100 and num(sim2) >= ms * 100) or num(sim1) >= ms * 100 * 2 or num(sim2) >= ms * 100 * 2)
                and s(sp1) != s(sp2) and not score.get(s(n1) + "," + s(n2))):
            if true(is1) and true(is2) and true(ialn) and true(inn1) and true(inn2):
                self.score_introns(is1, ialn, is2, inn1, inn2, self.spid.get(inn1), self.spid.get(inn2), gclid)
            pp1, pp2 = self.pos.get(s(n1)), self.pos.get(s(n2))
            if true(seq1) and true(seq2) and true(n1) and true(n2) and true(pp1) and true(pp2):
                self.score_exons(seq1, seq2, n1, n2, gclid, pp1, pp2)
            score[s(n1) + "," + s(n2)] = 1

    # ---- I) proteins
    def score_proteins(self, seq1, seq2):
        sc = self.P.sc
        a = seq1 if seq1 is not None else ""
        b = seq2 if seq2 is not None else ""
        lb = len(b)
        ng = -1
        id_score = sim_score = e_score = 0
        m1 = m2 = 0
        g = e = 0
        l1 = len(a.replace("-", ""))
        l2 = len(b.replace("-", ""))
        for i in range(len(a)):
            x = a[i]
            y = b[i] if i < lb else ""
            xy = x + y
            v = sc.get(xy)
            if v:
                e_score += v
            if x == y:
                id_score += 1
                sim_score += 1
                ng = 0
            elif xy in SIM:
                sim_score += 1
                ng = 0
            elif y == "-" or x == "-":
                if ng == 0:
                    g += 1
                    ng = 1
                else:
                    e += 1
                    ng = 1
            v = sc.get(x + x)
            if v:
                m1 += v
            v = sc.get(y + y)
            if v:
                m2 += v
        if l1 > 0 and l2 > 0:
            sim1 = f2((sim_score / l1) * 100)
            sim2 = f2((sim_score / l2) * 100)
            id1 = f2((id_score / l1) * 100)
            id2 = f2((id_score / l2) * 100)
            gs1 = 0 if m1 == 0 else (e_score + (g * -4) + (e * -1)) / m1
            gs2 = 0 if m2 == 0 else (e_score + (g * -4) + (e * -1)) / m2
            gs1, gs2 = f2(gs1), f2(gs2)
            idt = id1 if float(id1) < float(id2) else id2
            glt = gs1 if float(gs1) < float(gs2) else gs2
            return sim1, sim2, idt, glt
        return "", None, None, None          # the false value of `$l1>0 && $l2>0`

    # ---- II) introns
    def score_introns(self, s1, aln, s2, n1, n2, sp1, sp2, el):
        iaa = self.intron_aa
        out = self.INT
        nseq1 = list(s1)
        naln = list(aln.replace("_", " "))
        nseq2 = list(s2)
        ln2, lnaln = len(nseq2), len(naln)
        seq1, seq2, aln = [], [], []
        for n in range(len(nseq1)):
            a = nseq1[n]
            b = nseq2[n] if n < ln2 else None
            if n >= lnaln:                          # !defined $naln[$n]
                seq1.append(a); seq2.append(b); aln.append(" ")
            elif a in SPACES and b is not None and b in SPACES and naln[n] in SPACES:
                pass
            else:
                seq1.append(a); seq2.append(b); aln.append(naln[n])
        both = true(n1) and true(n2)
        # state that Perl keeps in subroutine-level variables, across positions and both directions
        idin = paa1 = paa2 = None
        apos = gp = dev = 0
        nlen = len(seq1)

        def mark(i):
            if get(aln, i) is None:
                put(aln, i, "n")

        for direction in (0, 1):
            if direction == 0:
                A, B, na, nb, spa, spb, ident = seq1, seq2, n1, n2, sp1, sp2, True
            else:
                A, B, na, nb, spa, spb, ident = seq2, seq1, n2, n1, sp2, sp1, False
            sna, snb, sspa, sspb = s(na), s(nb), s(spa), s(spb)
            lenB = len(B)
            i1 = i2 = 0
            dev = 0
            gp = 0
            insc, indev = {}, {}
            for n in range(len(A)):
                an, bn = A[n], B[n]
                adig = an in DIGITS
                if adig:
                    i1 += 1
                    dev = 0
                if bn is not None and bn in DIGITS:
                    i2 += 1
                if not adig:
                    continue
                if bn is not None and bn in DIGITS:
                    dev = 1
                    m1, m2 = n - 1, n + 1
                    paa1 = iaa.get(sna + "\tintron_" + str(i1))
                    paa2 = iaa.get(snb + "\tintron_" + str(i2))
                    if true(paa1) and true(paa2):
                        sc = 10 if int(an) == int(bn) else -10
                        if both:
                            mark(m1); mark(m2)
                            out.append("%s\t%s\tintron_%d\t%s\t%s\t%s\tintron_%d\t%s\t%s\t0\t%s,%s\t%d\t%s\t%s\n" % (
                                el, sna, i1, s(paa1), an, snb, i2, s(paa2), bn,
                                s(get(aln, m1)), s(get(aln, m2)), sc, sspa, sspb))
                else:
                    pa1 = n - 12
                    if pa1 < 0:
                        pa1 = 0
                    pa2 = n + 12
                    if pa2 > nlen:
                        pa2 = nlen - 1
                    np_ = 0
                    simfr = 0
                    ngp = 0
                    win = 10
                    for f in range(pa1, pa2):
                        x, y = seq1[f], seq2[f]
                        if y is None:
                            y = ""
                        if x in UPPER and y in UPPER:
                            np_ += 1
                            if ident:
                                if x + y in SIM or x == y:
                                    simfr += 1
                            elif x + y in SIM:
                                simfr += SIM[x + y]
                        if x == "-" or y == "-":
                            ngp += 1
                            np_ += 1
                    if np_ > 0:
                        tsimfr = (simfr / np_) * 100
                        if tsimfr < 30 or ngp >= (np_ * 0.3):
                            win = 10
                        elif 30 <= tsimfr < 50:
                            win = 8
                        elif 50 <= tsimfr < 70:
                            win = 6
                        elif 70 <= tsimfr < 80:
                            win = 4
                        elif 80 <= tsimfr < 90:
                            win = 3
                        elif tsimfr >= 90:
                            win = 2
                    win = win + int(ngp / 2)
                    j = -win
                    r = i2
                    apos = 0
                    gp = 0
                    gp_right = 0
                    for t in range(n + j, n + win + 1):
                        if t <= lenB - 1:
                            bt = B[t] if t >= -lenB else None     # Perl: negative indices count from the end
                            if bt == "-":
                                gp += 1
                                apos += 1
                                if t > n:
                                    gp_right += 1
                            elif bt is not None and bt in UPPER:
                                apos += 1
                            elif bt is not None and bt in DIGITS:
                                dev = 1
                                if j > 0:
                                    r += 1
                                m1, m2, m3 = t - 1, t + 1, j - 1
                                idin = el + "\t" + sna + "\tintron_" + str(i1)
                                paa1 = iaa.get(sna + "\tintron_" + str(i1))
                                paa2 = iaa.get(snb + "\tintron_" + str(r))
                                if true(paa1) and true(paa2):
                                    if m3 > 0:
                                        sc = 10 if an == bt else -10
                                        sc = sc - abs(m3)
                                        sc = sc + gp_right
                                        if ident and sc == 0:
                                            sc = -1
                                        dv = "+" + str(m3)
                                    else:
                                        w = m3 + 2
                                        sc = 10 if an == bt else -10
                                        sc = sc - abs(w)
                                        gp_left = 0
                                        for sub in range(t, n + 1):
                                            if get(B, sub) == "-":
                                                gp_left += 1
                                        sc = sc + gp_left
                                        if ident and sc == 0:
                                            sc = -1
                                        dv = str(w)
                                    if idin not in insc or sc > indev[idin]:
                                        if both:
                                            mark(m1); mark(m2)
                                            insc[idin] = "\t".join([el, sna, "intron_" + str(i1), s(paa1), an, snb,
                                                                    "intron_" + str(r), s(paa2), bt, dv,
                                                                    s(get(aln, m1)) + "," + s(get(aln, m2)), str(sc), sspa, sspb])
                                            indev[idin] = sc
                        j += 1
                    if dev and true(insc.get(idin)):
                        out.append(insc[idin] + "\n")
                if dev == 0 or not true(paa2):
                    paa1 = iaa.get(sna + "\tintron_" + str(i1))
                    if both:
                        if gp >= int(apos * 0.6):
                            out.append("%s\t%s\tintron_%d\t%s\t%s\t%s\tNO_ALN\tNA\tNA\tNA\tNA\tNA\t%s\t%s\n" % (
                                el, sna, i1, s(paa1), an, snb, sspa, sspb))
                        else:
                            out.append("%s\t%s\tintron_%d\t%s\t%s\t%s\tNO_INTRON\tNA\tNA\tNA\tNA\t0\t%s\t%s\n" % (
                                el, sna, i1, s(paa1), an, snb, sspa, sspb))

    # ---- III) exons
    def score_exons(self, seq1, seq2, n1, n2, el, pp1, pp2):
        self.tmp["pos"] = pp1 + "\n" + pp2 + "\n"
        sp1, sp2 = self.spid.get(s(n1)), self.spid.get(s(n2))
        a, b = seq1, seq2
        lb = len(b)
        res1 = res2 = 0
        s12, s21 = {}, {}
        sim1, sim2, id1, id2 = {}, {}, {}, {}
        for i in range(len(a)):
            x = a[i]
            y = b[i] if i < lb else ""
            if y != "-":
                res2 += 1
            if x != "-":
                res1 += 1
            if not s12.get(res1):
                s12[res1] = res2
            if not s21.get(res2):
                s21[res2] = res1
            v = SIM.get(x + y)
            if v:
                sim1[res1] = v
                sim2[res2] = v
            if x == y:
                sim1[res1] = 1; sim2[res2] = 1; id1[res1] = 1; id2[res2] = 1
            if y == "-" and x in UPPER:
                sim1[res1] = "gap"; id1[res1] = "gap"
            if x == "-" and y in UPPER:
                sim2[res2] = "gap"; id2[res2] = "gap"
        if res1 == 0 or res2 == 0:
            return
        sn1, sn2 = s(n1), s(n2)
        for ln in lines_of(pp1 + "\n" + pp2 + "\n"):
            line = psplit(r"\s+", ln)
            l0 = line[0] if line else ""
            if l0 == sn1:
                self.exon_block(ln, line, n2, s12, sim1, id1, el, sp1, sp2)
            elif l0 == sn2:
                self.exon_block(ln, line, n1, s21, sim2, id2, el, sp2, sp1)

    def exon_block(self, ln, line, other, res_map, sims, ids, el, spa, spb):
        """
        The "checking N1" / "checking N2" block of score_exons (they are mirror images)
        """
        out = self.EX
        l = psplit(r"\-", s(get(line, 2)))
        l0, l1 = get(l, 0), get(l, 1)
        size = (num(l1) - num(l0)) + 1 if (true(l0) and true(l1)) else 1000000
        sim_score = id_score = ng = 0
        rs2 = ""
        r = num(l0)
        last = num(l1)
        while r <= last:                      # map values are ints (falsy when 0), 1 or "gap"
            m = res_map.get(r)
            if not m:
                size -= 1
            v = sims.get(r)
            if v:
                if v != "gap":
                    sim_score += 1
                else:
                    ng += 1
            v = ids.get(r)
            if v and v != "gap":
                id_score += 1
            if m:
                rs2 = m
            r += 1
        rs1 = res_map.get(num(l0)) if (l0 is not None and re.fullmatch(r"\d+", l0)) else None
        if size != 0:
            id_score = f2((id_score / size) * 100)
            sim_score = f2((sim_score / size) * 100)
            png = f2((ng / size) * 100)
        else:
            id_score = sim_score = png = -1
        tex = ""
        check = set()
        none_line = "%s\t%s\t0\t%s\tNO_EXON_ALN\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\t%s\t%s\n" % (el, ln, s(other), s(spa), s(spb))
        if not (num(sim_score) > 0):
            out.append(none_line)
            return
        if not true(rs2):
            out.append(none_line)
            return
        k = num(rs1)
        while k <= num(rs2):
            ex = self.exon_at(s(other), k)
            if true(ex) and ex not in check:
                check.add(ex)
                tex = ex if not tex else tex + "," + ex
            k += 1
        if not true(tex):
            out.append(none_line)
            return
        if num(rs1) == 0:
            rs1 = 1
        head = "%s\t%s" % (el, ln)
        if "," in tex:
            total = 0
            tally = {}
            done = set()
            for tp in range(num(l0), num(l1) + 1):
                mo = res_map.get(tp)
                if true(mo):
                    eo = self.exon_at(s(other), mo)
                    if mo not in done and true(eo):
                        tally[eo] = tally.get(eo, 0) + 1
                        total += 1
                        done.add(mo)
            nex = []
            for x in psplit(r",", tex):
                perc = 0
                if tally.get(x) and total > 0:
                    perc = f2(100 * tally[x] / total)
                if num(perc) >= MIN_EXON_OVERLAP:
                    nex.append(x)
            if len(nex) > 1:
                for x in nex:
                    tstr = "\t".join([el, ln, str(len(nex)), s(other), s(rs1) + "-" + s(rs2), s(id_score), s(sim_score),
                                      s(ng), s(png), x, s(spa), s(spb)])
                    self.miss.add(tstr)
                    out.append(tstr + "\n")
            elif len(nex) == 1:
                out.append("%s\t1\t%s\t%s-%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" % (head, s(other), s(rs1), s(rs2), s(id_score),
                                                                              s(sim_score), s(ng), s(png), nex[0], s(spa), s(spb)))
                self.one_hit(ln, other, nex[0], el, png, sim_score)
            else:
                out.append("%s\t0\t%s\tMANY_EX_ALN\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\t%s\t%s\n" % (head, s(other), s(spa), s(spb)))
        else:
            out.append("%s\t1\t%s\t%s-%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" % (head, s(other), s(rs1), s(rs2), s(id_score),
                                                                          s(sim_score), s(ng), s(png), tex, s(spa), s(spb)))
            self.one_hit(ln, other, tex, el, png, sim_score)

    def one_hit(self, ln, other, hit, el, png, sim_score):
        """
        Mark a single best exon hit (%onehit), as both single-hit branches of score_exons do
        """
        lnf = psplit(r"\t", ln)
        tn1 = psplit(r"\|", s(get(lnf, 0)))
        tn2 = psplit(r"\|", s(other))
        idex = "%s\t%s\t%s\t%s" % (el, s(get(tn1, 1)), s(get(lnf, 4)), s(get(tn2, 1)))
        lnb = psplit(r"\t", hit)
        m1 = re.match(r"(.+?)\-(.+)", s(get(lnf, 4)))
        m2 = re.match(r"(.+?)\-(.+)", s(get(lnb, 4)))
        le1 = (num(m1.group(2)) - num(m1.group(1))) + 1 if m1 else 1
        le2 = (num(m2.group(2)) - num(m2.group(1))) + 1 if m2 else 1
        ratio = le1 / le2
        if le1 / le2 > 1:
            ratio = le2 / le1
        last1 = "exon_" + s(self.last_exon.get(s(get(lnf, 0))))
        last2 = "exon_" + s(self.last_exon.get(s(other)))
        hitf = psplit(r"\t", hit)
        ok = (100 - num(png)) > 70 and num(sim_score) > 40 and ratio > 0.6
        if s(get(lnf, 1)) == "exon_1" or s(get(lnf, 1)) == last1:
            if ok:
                self.onehit.add(idex)
        elif s(get(hitf, 1)) != "exon_1" and s(get(hitf, 1)) != last2:
            if ok:
                self.onehit.add(idex)

    # ---- outputs
    def finish(self):
        P = self.P
        for tstr in sorted(self.miss):
            ln = psplit(r"\t", tstr)
            tn1 = psplit(r"\|", s(get(ln, 1)))
            tn2 = psplit(r"\|", s(get(ln, 8)))
            idex = "%s\t%s\t%s\t%s" % (s(get(ln, 0)), s(get(tn1, 1)), s(get(ln, 5)), s(get(tn2, 1)))
            if idex not in self.onehit:
                self.MISS.append(tstr + "\n")
        o = os.path.join(self.wd, self.outf)
        tag = "%s_%s_part_%s.txt" % (P.s1, P.s2, self.part)
        files = {
            os.path.join(o, "EX_aln_features_" + tag): self.EX,
            os.path.join(o, "INT_aln_features_" + tag): self.INT,
            os.path.join(o, "PROT_aln_features_" + tag): self.PROT,
            os.path.join(self.wd, "%s-%s_EXs_to_split_part_%s.txt" % (P.s1, P.s2, self.part)): self.MISS,
            os.path.join(o, "%s-%s-part_%s.ALL.aln" % (P.s1, P.s2, self.part)): self.ALN,
        }
        tmpname = {"exint": "tmp_part_%s.exint", "gde": "tmp_part_%s.gde", "int": "tmp_part_%s.INT_ALIGN.aln",
                   "pos": "pos_part_%s.txt"}
        for k, v in self.tmp.items():
            files[os.path.join(o, tmpname[k] % self.part)] = [v]
        for path, chunks in files.items():
            with open(path, "w") as f:
                f.writelines(chunks)
        return "".join(self.stdout)
