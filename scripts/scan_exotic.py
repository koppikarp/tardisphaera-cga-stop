#!/usr/bin/env python3
"""Unified 7-Hypothesis Exotic Coding & Translation Scanner across GTDB genomes.

Hypotheses scanned per genome:
  H1: Codon-specific +1 / -1 frameshifting & quadruplet decoding (DIAMOND -F 15)
  H2: Programmed transcriptional slippage at homopolymer tracts (DIAMOND -F 15)
  H3: Translational bypassing ("ribosome hopping") & short protein-coding introns 15-1500 bp (miniprot -C 0 -j 0)
  H4: Sense-to-sense codon reassignment & sense-to-stop reassignment (DIAMOND 64x20 matrix + C-term stops)
  H5: Context-dependent / dual-meaning stop codons (+4 nt tetranucleotide bias, internal vs terminal stops)
  H6: Non-canonical translation initiation at conserved N-termini (sstart==1/2)
  H7: Deep conserved gene overlaps (same-strand out-of-frame & antisense) and split/permuted markers
"""

import argparse
import concurrent.futures
import csv
import gzip
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict

SPROT_DMND = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data/uniprot/sprot.dmnd")
MARKERS_FAA = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data/uniprot/universal_markers.faa")
GENOME_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data/genomes")

RC_TABLE = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
def revcomp(s: str) -> str:
    return s.translate(RC_TABLE)[::-1]

TT11 = {
    "TTT":"F","TTC":"F","TTA":"L","TTG":"L","CTT":"L","CTC":"L","CTA":"L","CTG":"L",
    "ATT":"I","ATC":"I","ATA":"I","ATG":"M","GTT":"V","GTC":"V","GTA":"V","GTG":"V",
    "TCT":"S","TCC":"S","TCA":"S","TCG":"S","CCT":"P","CCC":"P","CCA":"P","CCG":"P",
    "ACT":"T","ACC":"T","ACA":"T","ACG":"T","GCT":"A","GCC":"A","GCA":"A","GCG":"A",
    "TAT":"Y","TAC":"Y","TAA":"*","TAG":"*","CAT":"H","CAC":"H","CAA":"Q","CAG":"Q",
    "AAT":"N","AAC":"N","AAA":"K","AAG":"K","GAT":"D","GAC":"D","GAA":"E","GAG":"E",
    "TGT":"C","TGC":"C","TGA":"*","TGG":"W","CGT":"R","CGC":"R","CGA":"R","CGG":"R",
    "AGT":"S","AGC":"S","AGA":"R","AGG":"R","GGT":"G","GGC":"G","GGA":"G","GGG":"G",
}
STOPS = {"TAA", "TAG", "TGA"}
CANON_STARTS = {"ATG", "GTG", "TTG"}
VALID_BASES = set("ACGT")
CODONS = sorted(TT11.keys())

BS = chr(92)
BTOP_RE = re.compile(r"(\d+|\\-|/-|[A-Z*-]{2})")
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=XFGUV])")

def read_fasta_gz(path: str) -> dict:
    seqs = {}
    name = None
    chunks = []
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks).upper()
                name = line[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        seqs[name] = "".join(chunks).upper()
    return seqs

def max_homopolymer_around(dna: str, pos: int) -> tuple:
    """Return (base, run_len) of the longest homopolymer overlapping [pos-2, pos+2]."""
    n = len(dna)
    best_b, best_l = "", 0
    for p in range(max(0, pos - 2), min(n, pos + 3)):
        b = dna[p]
        if b not in VALID_BASES:
            continue
        l = p
        while l > 0 and dna[l - 1] == b:
            l -= 1
        r = p
        while r + 1 < n and dna[r + 1] == b:
            r += 1
        run = r - l + 1
        if run > best_l:
            best_l = run
            best_b = b
    return best_b, best_l

def has_inframe_stop(seq: str) -> bool:
    for i in range(0, len(seq) - 2, 3):
        if seq[i:i+3] in STOPS:
            return True
    return False

def longest_direct_repeat_at_ends(left_flank: str, ins_seq: str, right_flank: str) -> int:
    """Check longest exact direct repeat (2-12 bp) bridging takeoff (left_flank+ins_start)
    and landing (ins_end+right_flank), hallmark of ribosome hopping."""
    # Check k-mers near 5' junction (last 6 of left_flank + first 6 of ins) matching near 3' junction (last 6 of ins + first 6 of right_flank)
    a = left_flank[-6:] + ins_seq[:6]
    b = ins_seq[-6:] + right_flank[:6]
    best = 0
    for k in range(min(10, len(a), len(b)), 2, -1):
        for i in range(len(a) - k + 1):
            sub = a[i:i+k]
            if sub in b and set(sub) <= VALID_BASES:
                return k
    return best

def has_stem_loop(seq: str, min_stem: int = 5) -> bool:
    """Quick check for an inverted repeat stem >= min_stem bp inside or near insertion."""
    if len(seq) < 2 * min_stem + 3:
        return False
    rc_seq = revcomp(seq)
    # Check if any min_stem k-mer in first half appears in revcomp of second half
    n = len(seq)
    for i in range(0, n - 2 * min_stem - 2):
        sub = seq[i:i+min_stem]
        if not (set(sub) <= VALID_BASES):
            continue
        rsub = revcomp(sub)
        if rsub in seq[i + min_stem + 3:]:
            return True
    return False

def analyze_genome_diamond_and_miniprot(acc: str, hits: list, genome_path: str, run_miniprot: bool = True) -> dict:
    contigs = read_fasta_gz(genome_path)

    # ---- H7: Deep conserved overlaps (computed BEFORE same-strand culling, deduped by gene name) ----
    hits.sort(key=lambda h: h["bitscore"], reverse=True)
    deep_ov_same = 0
    deep_ov_anti = 0
    raw_by_ctg = defaultdict(list)
    seen_gene_pos = defaultdict(list)
    for h in hits:
        if h["pident"] >= 45.0 and h["aln_len"] >= 85:
            s, e = min(h["qstart"], h["qend"]), max(h["qstart"], h["qend"])
            gname = h["sseqid"].split("|")[-1].split("_")[0]
            # Avoid duplicate hits of same gene family at same locus
            dup = False
            for os_, oe_, og in seen_gene_pos[h["contig"]]:
                if og == gname and min(e, oe_) - max(s, os_) > 0:
                    dup = True
                    break
            if dup:
                continue
            seen_gene_pos[h["contig"]].append((s, e, gname))
            raw_by_ctg[h["contig"]].append((s, e, h["qframe"], gname, h["sseqid"]))
    for c, lst in raw_by_ctg.items():
        lst.sort()
        for i in range(len(lst)):
            s1, e1, f1, g1, _ = lst[i]
            for j in range(i + 1, len(lst)):
                s2, e2, f2, g2, _ = lst[j]
                if s2 > e1 - 60:
                    break
                ov_len = min(e1, e2) - s2 + 1
                if ov_len >= 60 and g1 != g2:
                    if (f1 > 0) == (f2 > 0):
                        if abs(f1) != abs(f2):
                            deep_ov_same += 1
                    else:
                        deep_ov_anti += 1

    # Filter overlapping hits on same strand/locus: keep highest bitscore non-overlapping per contig+strand
    kept_hits = []
    intervals_by_cs = defaultdict(list)
    for h in hits:
        if h["pident"] < 32.0 or h["aln_len"] < 60:
            continue
        c = h["contig"]
        strand = "+" if h["qframe"] > 0 else "-"
        s, e = min(h["qstart"], h["qend"]), max(h["qstart"], h["qend"])
        ov = False
        for os_, oe_, _ in intervals_by_cs[(c, strand)]:
            inter = min(e, oe_) - max(s, os_) + 1
            if inter > 0.3 * min(e - s + 1, oe_ - os_ + 1):
                ov = True
                break
        if ov:
            continue
        intervals_by_cs[(c, strand)].append((s, e, h["sseqid"]))
        kept_hits.append(h)

    # Counters
    plus1_cod = Counter()
    plus1_4mer = Counter()
    plus1_post_aa = Counter()
    plus1_homopoly = Counter()
    minus1_cod = Counter()
    minus1_hep = Counter()
    minus1_homopoly = Counter()
    total_plus1 = 0
    total_minus1 = 0
    total_plus1_hp6 = 0
    total_minus1_hp6 = 0

    # H4: 64 x 20 codon->ref_aa matrix (on pident >= 40, trimmed 10 aa from edges)
    cod_to_aa = defaultdict(Counter)
    cod_total = Counter()

    # H4b & H5: C-terminal stops (for alignments reaching near C-term: send >= slen - 8)
    cterm_stop_codons = Counter()        # first canonical stop or non-canonical terminator
    cterm_exact_next = Counter()         # exact codon at alignment end when send == slen
    cterm_stop_tetra = Counter()         # 4-mer (stop + next base) for canonical stops
    premature_next_cod = Counter()       # codon right after premature truncation (send < slen - 20)
    internal_stop_aa = defaultdict(Counter)
    internal_stop_tetra = Counter()      # 4-mer of internal stop codons (TAA/TAG/TGA + next base)
    internal_stop_genes = defaultdict(set)

    # H6: N-terminal start codons (strictly obligate non-canonical starts with no ATG/GTG/TTG upstream before stop or within +5 codons)
    nterm_starts = Counter()
    obligate_nc_starts = Counter()
    cterm_win_codons = Counter()         # codons in [0..15 nt] downstream of conserved C-term (for sense-to-stop)

    # Track fs details for reporting
    fs_examples = []

    for h in kept_hits:
        c = h["contig"]
        if c not in contigs:
            continue
        ctg_seq = contigs[c]
        ctg_len = len(ctg_seq)
        qframe = h["qframe"]
        dna = revcomp(h["qseq"]) if qframe < 0 else h["qseq"]
        dna_len = len(dna)
        btop = h["btop"]
        pident = h["pident"]
        sstart, send, slen = h["sstart"], h["send"], h["slen"]

        # Helper to extract genomic coding-strand sequence relative to alignment start/end
        # qstart/qend are 1-based inclusive.
        # If qframe > 0: alignment covers ctg_seq[qstart-1 : qend]
        # If qframe < 0: alignment covers revcomp(ctg_seq[qend-1 : qstart])
        def get_upstream(n_nt: int) -> str:
            if qframe > 0:
                p0 = h["qstart"] - 1
                return ctg_seq[max(0, p0 - n_nt):p0]
            else:
                p0 = h["qstart"]  # 1-based inclusive right end on + strand
                return revcomp(ctg_seq[p0:min(ctg_len, p0 + n_nt)])

        def get_downstream(n_nt: int) -> str:
            if qframe > 0:
                p1 = h["qend"]
                return ctg_seq[p1:min(ctg_len, p1 + n_nt)]
            else:
                p1 = h["qend"] - 1
                return revcomp(ctg_seq[max(0, p1 - n_nt):p1])

        # ---- H6: Conserved N-terminus start codon (obligate non-canonical check) ----
        if pident >= 40.0 and sstart in (1, 2):
            if sstart == 1:
                sc = dna[0:3]
                up_seq = get_upstream(90)
                dn_start = dna[3:18]
            else:
                up_all = get_upstream(93)
                sc = up_all[-3:] if len(up_all) >= 3 else ""
                up_seq = up_all[:-3] if len(up_all) >= 3 else ""
                dn_start = dna[0:15]
            if len(sc) == 3 and set(sc) <= VALID_BASES:
                nterm_starts[sc] += 1
                if sc not in CANON_STARTS:
                    # Check if ANY canonical start exists upstream before nearest in-frame stop, or within +5 codons downstream
                    has_canon = False
                    for k in range(len(up_seq) - 3, -1, -3):
                        uc = up_seq[k:k+3]
                        if uc in STOPS:
                            break
                        if uc in CANON_STARTS:
                            has_canon = True
                            break
                    if not has_canon:
                        for k in range(0, len(dn_start) - 2, 3):
                            if dn_start[k:k+3] in CANON_STARTS:
                                has_canon = True
                                break
                    if not has_canon:
                        obligate_nc_starts[sc] += 1

        # ---- H4b & H5: C-terminus stop codon & premature truncation ----
        if pident >= 38.0:
            dn = get_downstream(60)
            if send >= slen - 3:
                off = (slen - send) * 3
                if off + 4 <= len(dn):
                    ec = dn[off:off+3]
                    if set(ec) <= VALID_BASES:
                        cterm_exact_next[ec] += 1
                        if ec in STOPS and dn[off+3] in VALID_BASES:
                            cterm_stop_tetra[ec + dn[off+3]] += 1
                # Also check if NO canonical stop occurs within 15 nt (5 codons) downstream; record codons in [off..off+15]
                found_canon_stop = False
                for k in range(0, min(len(dn) - 3, 30), 3):
                    cod = dn[k:k+3]
                    if cod in STOPS:
                        cterm_stop_codons[cod] += 1
                        if k <= off + 12:
                            found_canon_stop = True
                        if k + 3 < len(dn) and dn[k+3] in VALID_BASES and k != off:
                            cterm_stop_tetra[cod + dn[k+3]] += 1
                        break
                if not found_canon_stop:
                    for k in range(off, min(len(dn) - 2, off + 15), 3):
                        wc = dn[k:k+3]
                        if len(wc) == 3 and set(wc) <= VALID_BASES:
                            cterm_win_codons[wc] += 1
            elif send < slen - 25 and h["aln_len"] >= 80:
                if len(dn) >= 3:
                    pc = dn[0:3]
                    if set(pc) <= VALID_BASES:
                        premature_next_cod[pc] += 1

        # ---- Walk BTOP for H1, H2, H4a, H5 ----
        nt = 0
        aa_idx = 0
        aln_aa_est = h["aln_len"]
        margin = 12  # trim 12 aa from alignment ends for frameshift & internal stop calls

        tokens = BTOP_RE.findall(btop)
        for ti, t in enumerate(tokens):
            if t[0].isdigit():
                k = int(t)
                if pident >= 40.0:
                    for j in range(k):
                        pos_aa = aa_idx + j
                        if margin <= pos_aa < aln_aa_est - margin:
                            cod = dna[nt + 3*j : nt + 3*j + 3]
                            if len(cod) == 3 and set(cod) <= VALID_BASES:
                                aa = TT11[cod]
                                if aa != "*":
                                    cod_to_aa[cod][aa] += 1
                                    cod_total[cod] += 1
                nt += 3 * k
                aa_idx += k
            elif t == BS + "-":
                # +1 frameshift!
                if margin <= aa_idx < aln_aa_est - margin and 6 <= nt <= dna_len - 7:
                    total_plus1 += 1
                    cod = dna[nt:nt+3]
                    fmer = dna[nt:nt+4]
                    post_cod = dna[nt+1:nt+4]
                    if set(cod) <= VALID_BASES:
                        plus1_cod[cod] += 1
                    if set(fmer) <= VALID_BASES:
                        plus1_4mer[fmer] += 1
                    # Identify next aligned ref AA from next token
                    next_ref_aa = "?"
                    if ti + 1 < len(tokens):
                        ntok = tokens[ti + 1]
                        if ntok[0].isdigit():
                            next_ref_aa = TT11.get(post_cod, "?")
                        elif len(ntok) == 2 and ntok[1] not in "-/\\":
                            next_ref_aa = ntok[1]
                    if set(cod) <= VALID_BASES and next_ref_aa != "?":
                        plus1_post_aa[(cod, next_ref_aa)] += 1
                    hb, hl = max_homopolymer_around(dna, nt)
                    if hl >= 6:
                        total_plus1_hp6 += 1
                        plus1_homopoly[hb] += 1
                    if len(fs_examples) < 8:
                        fs_examples.append(("+1", h["sseqid"], cod, fmer, next_ref_aa, dna[nt-6:nt+10], f"{hb}x{hl}"))
                nt += 1
            elif t == "/-":
                # -1 frameshift!
                if margin <= aa_idx < aln_aa_est - margin and 6 <= nt <= dna_len - 7:
                    total_minus1 += 1
                    cod = dna[nt-3:nt]
                    hep = dna[nt-6:nt+1]
                    if set(cod) <= VALID_BASES:
                        minus1_cod[cod] += 1
                    if set(hep) <= VALID_BASES:
                        minus1_hep[hep] += 1
                    hb, hl = max_homopolymer_around(dna, nt - 1)
                    if hl >= 6:
                        total_minus1_hp6 += 1
                        minus1_homopoly[hb] += 1
                    if len(fs_examples) < 8:
                        fs_examples.append(("-1", h["sseqid"], cod, hep, "", dna[nt-6:nt+10], f"{hb}x{hl}"))
                nt -= 1
            else:
                q_ch, s_ch = t[0], t[1]
                if q_ch != "-" and s_ch != "-":
                    if margin <= aa_idx < aln_aa_est - margin and nt + 3 <= dna_len:
                        cod = dna[nt:nt+3]
                        if set(cod) <= VALID_BASES:
                            if pident >= 40.0 and s_ch != "*":
                                cod_to_aa[cod][s_ch] += 1
                                cod_total[cod] += 1
                            if cod in STOPS and s_ch != "*":
                                internal_stop_aa[cod][s_ch] += 1
                                internal_stop_genes[cod].add(h["sseqid"])
                                if nt + 4 <= dna_len and dna[nt+3] in VALID_BASES:
                                    internal_stop_tetra[cod + dna[nt+3]] += 1
                    nt += 3
                    aa_idx += 1
                elif q_ch != "-":
                    nt += 3
                elif s_ch != "-":
                    aa_idx += 1

    # Check if this genome has stop-codon reassignment (for H3 filter)
    has_stop_reassignment = any(len(internal_stop_genes[st]) >= 30 for st in STOPS)

    # ---- H3: MINIPROT BYPASS / SHORT INTRON SCAN ----
    mp_intron_genes = 0
    mp_non3_or_stop_introns = 0
    mp_dr_introns = 0
    mp_stem_introns = 0
    mp_intron_details = []
    mp_split_genes = 0

    if run_miniprot:
        cmd = [
            "miniprot", "-t", "2", "-T", "11", "-C", "0", "-j", "0",
            "-G", "2000", "-F", "18", "--outc=0.35", "--outs=0.8",
            genome_path, MARKERS_FAA
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        # Deduplicate hits by genomic locus (contig, strand, overlapping interval) keeping best AS score
        mp_hits = []
        for line in res.stdout.splitlines():
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 12:
                continue
            qname = cols[0]
            qlen, qs, qe = int(cols[1]), int(cols[2]), int(cols[3])
            strand = cols[4]
            tname = cols[5]
            ts, te = int(cols[7]), int(cols[8])
            nmatch, alen = int(cols[9]), int(cols[10])
            tags = {}
            for tg in cols[12:]:
                p = tg.split(":", 2)
                if len(p) == 3:
                    tags[p[0]] = p[2]
            score = int(tags.get("AS", 0))
            cg = tags.get("cg", "")
            ident = nmatch / alen if alen > 0 else 0.0
            mp_hits.append((score, ident, qname, qlen, qs, qe, strand, tname, ts, te, cg))

        mp_hits.sort(reverse=True)
        used_loci = defaultdict(list)
        dedup_mp = []
        for mh in mp_hits:
            score, ident, qname, qlen, qs, qe, strand, tname, ts, te, cg = mh
            if ident < 0.35 or (qe - qs) < 60:
                continue
            ov = False
            for os_, oe_ in used_loci[(tname, strand)]:
                if min(te, oe_) - max(ts, os_) > 0.25 * min(te - ts, oe_ - os_):
                    ov = True
                    break
            if ov:
                continue
            used_loci[(tname, strand)].append((ts, te))
            dedup_mp.append(mh)

        # Inspect CIGAR for introns (N, U, V) in deduplicated universal housekeeping loci
        for score, ident, qname, qlen, qs, qe, strand, tname, ts, te, cg in dedup_mp:
            if tname not in contigs:
                continue
            ops = [(int(n), op) for n, op in CIGAR_RE.findall(cg)]
            # Walk genome offset (0-based within [ts, te) on forward or reverse strand)
            # In miniprot PAF, CIGAR is along the protein (query) direction!
            # So on + strand it walks ts -> te; on - strand it walks te -> ts!
            ctg_seq = contigs[tname]
            seq_span = ctg_seq[ts:te] if strand == "+" else revcomp(ctg_seq[ts:te])
            gpos = 0
            aa_before = 0
            total_aa = sum(n for n, op in ops if op in ("M", "I"))
            gene_has_intron = False
            for n, op in ops:
                if op == "M":
                    gpos += 3 * n
                    aa_before += n
                elif op == "D":
                    gpos += 3 * n
                elif op == "I":
                    aa_before += n
                elif op == "F":
                    gpos += n
                elif op == "G":
                    gpos += n
                    aa_before += 1
                elif op in ("N", "U", "V"):
                    # U/V are phase-1/2 split codons + intron (length n includes the split codon's 3 nt!)
                    intron_nt = n if op == "N" else (n - 3)
                    aa_after = total_aa - aa_before
                    min_intron = 45 if has_stop_reassignment else 21
                    if min_intron <= intron_nt <= 1500 and aa_before >= 30 and aa_after >= 30:
                        ins_seq = seq_span[gpos : gpos + n]
                        lflank = seq_span[max(0, gpos - 12) : gpos]
                        rflank = seq_span[gpos + n : gpos + n + 12]
                        non3 = (intron_nt % 3 != 0)
                        has_stp = has_inframe_stop(ins_seq)
                        dr = longest_direct_repeat_at_ends(lflank, ins_seq, rflank)
                        stem = has_stem_loop(ins_seq)
                        if non3 or has_stp:
                            mp_non3_or_stop_introns += 1
                            if dr >= 4:
                                mp_dr_introns += 1
                            if stem:
                                mp_stem_introns += 1
                            if not gene_has_intron:
                                mp_intron_genes += 1
                                gene_has_intron = True
                            if len(mp_intron_details) < 10:
                                mp_intron_details.append({
                                    "gene": qname, "contig": tname, "strand": strand,
                                    "len": intron_nt, "op": op, "non3": non3, "has_stop": has_stp,
                                    "dr": dr, "stem": stem,
                                    "flank_5": lflank[-6:] + "|" + ins_seq[:10],
                                    "flank_3": ins_seq[-10:] + "|" + rflank[:6],
                                })
                    gpos += n
                    if op in ("U", "V"):
                        aa_before += 1

    # ---- SUMMARIZE SCORES FOR ALL 7 HYPOTHESES ----
    # H1: +1 and -1 frameshifts
    p1_top_cod, p1_top_cnt = plus1_cod.most_common(1)[0] if plus1_cod else ("", 0)
    p1_top_frac = p1_top_cnt / total_plus1 if total_plus1 > 0 else 0.0
    p1_4_top, p1_4_cnt = plus1_4mer.most_common(1)[0] if plus1_4mer else ("", 0)

    m1_top_cod, m1_top_cnt = minus1_cod.most_common(1)[0] if minus1_cod else ("", 0)
    m1_top_frac = m1_top_cnt / total_minus1 if total_minus1 > 0 else 0.0
    m1_hep_top, m1_hep_cnt = minus1_hep.most_common(1)[0] if minus1_hep else ("", 0)

    # H2: Homopolymer slippage
    tot_fs = total_plus1 + total_minus1
    hp_tot = total_plus1_hp6 + total_minus1_hp6
    hp_frac = hp_tot / tot_fs if tot_fs > 0 else 0.0
    hp_base_counts = plus1_homopoly + minus1_homopoly
    hp_top_base, hp_top_cnt = hp_base_counts.most_common(1)[0] if hp_base_counts else ("", 0)

    # H4a: Sense-to-sense reassignment (check every sense codon with >= 15 obs)
    best_s2s_score = 0.0
    best_s2s_desc = ""
    for cod in CODONS:
        if cod in STOPS:
            continue
        tot = cod_total[cod]
        if tot < 15:
            continue
        std_aa = TT11[cod]
        std_cnt = cod_to_aa[cod][std_aa]
        # Top non-standard AA
        nonstd = [(aa, cnt) for aa, cnt in cod_to_aa[cod].items() if aa != std_aa]
        if not nonstd:
            continue
        nonstd.sort(key=lambda x: x[1], reverse=True)
        alt_aa, alt_cnt = nonstd[0]
        alt_frac = alt_cnt / tot
        std_frac = std_cnt / tot
        # Score = alt_frac - std_frac (positive when alt beats standard!)
        if alt_frac >= 0.25 and alt_cnt >= 8:
            score = alt_frac - std_frac
            if score > best_s2s_score:
                best_s2s_score = score
                best_s2s_desc = f"{cod}:{std_aa}->{alt_aa}({alt_cnt}/{tot}={alt_frac:.2f},std={std_frac:.2f})"

    # H4b: Sense-to-stop reassignment
    tot_aligned_codons = sum(cod_total.values())
    tot_cterm_exact = sum(cterm_exact_next.values())
    tot_cterm_win = sum(cterm_win_codons.values())
    best_s2stop_score = 0.0
    best_s2stop_desc = ""
    if tot_aligned_codons >= 10000 and (tot_cterm_exact >= 15 or tot_cterm_win >= 20):
        for cod in CODONS:
            if cod in STOPS:
                continue
            int_rate = cod_total[cod] / tot_aligned_codons
            ct_cnt = cterm_exact_next[cod]
            win_cnt = cterm_win_codons[cod]
            pm_cnt = premature_next_cod[cod]
            # Check exact C-term enrichment OR non-canonical-stop C-term window enrichment when internally depleted (<0.004)
            if int_rate < 0.004:
                enr1 = (ct_cnt / tot_cterm_exact) / max(int_rate, 1e-5) if (tot_cterm_exact >= 15 and ct_cnt >= 4) else 0.0
                enr2 = (win_cnt / tot_cterm_win) / max(int_rate, 1e-5) if (tot_cterm_win >= 20 and win_cnt >= 6) else 0.0
                enr = max(enr1, enr2)
                if enr > best_s2stop_score:
                    best_s2stop_score = enr
                    best_s2stop_desc = f"{cod}:cterm={ct_cnt}/{tot_cterm_exact},win={win_cnt}/{tot_cterm_win},prem={pm_cnt},int={cod_total[cod]}({int_rate:.5f}),enr={enr:.1f}x"

    # H5: Internal stops & +4 context dependence
    int_stop_summary = []
    max_int_stop_genes = 0
    ctx_dep_desc = ""
    ctx_dep_score = 0.0
    for st in ("TAA", "TAG", "TGA"):
        ng = len(internal_stop_genes[st])
        tot_st = sum(internal_stop_aa[st].values())
        if ng > max_int_stop_genes:
            max_int_stop_genes = ng
        if ng >= 5:
            top_aa, top_c = internal_stop_aa[st].most_common(1)[0]
            int_stop_summary.append(f"{st}->{top_aa}({top_c}/{tot_st},{ng}g)")
        # Check +4 base split between internal and terminal stops (when both exist >= 5!)
        int_4 = {b: internal_stop_tetra[st + b] for b in "ACGT"}
        trm_4 = {b: cterm_stop_tetra[st + b] for b in "ACGT"}
        s_int = sum(int_4.values())
        s_trm = sum(trm_4.values())
        if s_int >= 8 and s_trm >= 8:
            # Total variation distance between internal +4 distribution and terminal +4 distribution
            tvd = 0.5 * sum(abs(int_4[b]/s_int - trm_4[b]/s_trm) for b in "ACGT")
            if tvd > ctx_dep_score:
                ctx_dep_score = tvd
                ctx_dep_desc = f"{st}:TVD={tvd:.2f}|int={int_4}|trm={trm_4}"

    # H6: Obligate non-canonical start codons (no ATG/GTG/TTG upstream before stop or within +5 codons)
    tot_starts = sum(nterm_starts.values())
    noncanon_starts = sum(obligate_nc_starts.values())
    noncanon_start_frac = noncanon_starts / tot_starts if tot_starts > 0 else 0.0
    top_noncanon = obligate_nc_starts.most_common(3)
    top_nc_str = f"{top_noncanon[0][0]}:{top_noncanon[0][1]}/{tot_starts}" if top_noncanon else ""
    atg_frac = nterm_starts["ATG"] / tot_starts if tot_starts > 0 else 0.0

    return {
        "ncbi_acc": acc,
        "kept_hits": len(kept_hits),
        "tot_codons": tot_aligned_codons,
        # H1
        "p1_tot": total_plus1,
        "p1_top_cod": p1_top_cod,
        "p1_top_cnt": p1_top_cnt,
        "p1_top_frac": round(p1_top_frac, 4),
        "p1_top_4mer": f"{p1_4_top}:{p1_4_cnt}" if p1_4_cnt else "",
        "m1_tot": total_minus1,
        "m1_top_cod": m1_top_cod,
        "m1_top_cnt": m1_top_cnt,
        "m1_top_frac": round(m1_top_frac, 4),
        "m1_top_hep": f"{m1_hep_top}:{m1_hep_cnt}" if m1_hep_cnt else "",
        # H2
        "hp6_tot": hp_tot,
        "hp6_frac": round(hp_frac, 4),
        "hp6_top_base": f"{hp_top_base}:{hp_top_cnt}" if hp_top_cnt else "",
        # H3
        "mp_intron_genes": mp_intron_genes,
        "mp_non3_stop_introns": mp_non3_or_stop_introns,
        "mp_dr4_introns": mp_dr_introns,
        "mp_stem_introns": mp_stem_introns,
        # H4
        "s2s_score": round(best_s2s_score, 4),
        "s2s_desc": best_s2s_desc,
        "s2stop_score": round(best_s2stop_score, 2),
        "s2stop_desc": best_s2stop_desc,
        # H5
        "max_int_stop_genes": max_int_stop_genes,
        "int_stops": ";".join(int_stop_summary),
        "ctx_stop_tvd": round(ctx_dep_score, 4),
        "ctx_stop_desc": ctx_dep_desc,
        # H6
        "tot_starts": tot_starts,
        "atg_frac": round(atg_frac, 4),
        "noncanon_start_frac": round(noncanon_start_frac, 4),
        "top_noncanon_start": top_nc_str,
        # H7
        "deep_ov_same": deep_ov_same,
        "deep_ov_anti": deep_ov_anti,
        # Extra details (stored in JSONL)
        "_fs_examples": fs_examples,
        "_mp_introns": mp_intron_details,
        "_nterm_top5": nterm_starts.most_common(5),
        "_cterm_top5": cterm_exact_next.most_common(5),
    }

def process_batch(batch_rows: list, genome_dir: str, threads: int, run_miniprot: bool) -> list:
    # 1. Concatenate genomes in batch into a temporary FASTA with acc__contig headers
    with tempfile.NamedTemporaryFile(mode="w", suffix=".fna", delete=False) as tf:
        batch_fa = tf.name
        acc_to_path = {}
        for r in batch_rows:
            acc = r["ncbi_acc"]
            p = os.path.join(genome_dir, f"{acc}.fna.gz")
            if not os.path.exists(p):
                continue
            acc_to_path[acc] = p
            with gzip.open(p, "rt") as gf:
                for line in gf:
                    if line.startswith(">"):
                        ctg = line[1:].strip().split()[0]
                        tf.write(f">{acc}__{ctg}\n")
                    else:
                        tf.write(line)

    out_tsv = batch_fa + ".dmnd.tsv"
    try:
        cmd = [
            "diamond", "blastx",
            "-d", SPROT_DMND,
            "-q", batch_fa,
            "-F", "15",
            "--query-gencode", "11",
            "--range-culling",
            "-k", "1",
            "--evalue", "1e-10",
            "--threads", str(threads),
            "--quiet",
            "--outfmt", "6",
            "qseqid", "sseqid", "pident", "length", "qstart", "qend",
            "sstart", "send", "slen", "evalue", "bitscore", "qframe", "qseq", "btop",
            "-o", out_tsv
        ]
        subprocess.run(cmd, check=True)

        hits_by_acc = defaultdict(list)
        with open(out_tsv) as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) < 14:
                    continue
                acc, ctg = p[0].split("__", 1)
                hits_by_acc[acc].append({
                    "contig": ctg,
                    "sseqid": p[1],
                    "pident": float(p[2]),
                    "aln_len": int(p[3]),
                    "qstart": int(p[4]),
                    "qend": int(p[5]),
                    "sstart": int(p[6]),
                    "send": int(p[7]),
                    "slen": int(p[8]),
                    "bitscore": float(p[10]),
                    "qframe": int(p[11]),
                    "qseq": p[12],
                    "btop": p[13],
                })
    finally:
        if os.path.exists(batch_fa):
            os.remove(batch_fa)
        if os.path.exists(out_tsv):
            os.remove(out_tsv)

    # 2. Analyze each genome in parallel (Python + miniprot)
    results = []
    meta_by_acc = {r["ncbi_acc"]: r for r in batch_rows}
    workers = max(1, threads // 2) if run_miniprot else threads

    def _job(acc):
        res = analyze_genome_diamond_and_miniprot(acc, hits_by_acc.get(acc, []), acc_to_path[acc], run_miniprot=run_miniprot)
        m = meta_by_acc[acc]
        res["tier"] = m.get("tier", "")
        res["domain"] = m.get("domain", "")
        res["asm_level"] = m.get("asm_level", "")
        res["gc"] = m.get("gc", "")
        res["comp"] = m.get("comp", "")
        res["cont"] = m.get("cont", "")
        res["taxonomy"] = m.get("taxonomy", "")
        return res

    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        for r in ex.map(_job, acc_to_path.keys()):
            results.append(r)
    return results

SUMMARY_COLS = [
    "ncbi_acc", "tier", "domain", "asm_level", "gc", "comp", "cont",
    "kept_hits", "tot_codons",
    "p1_tot", "p1_top_cod", "p1_top_cnt", "p1_top_frac", "p1_top_4mer",
    "m1_tot", "m1_top_cod", "m1_top_cnt", "m1_top_frac", "m1_top_hep",
    "hp6_tot", "hp6_frac", "hp6_top_base",
    "mp_intron_genes", "mp_non3_stop_introns", "mp_dr4_introns", "mp_stem_introns",
    "s2s_score", "s2s_desc", "s2stop_score", "s2stop_desc",
    "max_int_stop_genes", "int_stops", "ctx_stop_tvd", "ctx_stop_desc",
    "tot_starts", "atg_frac", "noncanon_start_frac", "top_noncanon_start",
    "deep_ov_same", "deep_ov_anti", "taxonomy"
]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("panel", help="Panel TSV")
    ap.add_argument("--out-prefix", required=True, help="Output prefix (writes .tsv and .details.jsonl)")
    ap.add_argument("--genome-dir", default=GENOME_DIR)
    ap.add_argument("--batch-size", type=int, default=50)
    ap.add_argument("--threads", type=int, default=10)
    ap.add_argument("--no-miniprot", action="store_true")
    ap.add_argument("--resume", action="store_true", help="Skip accessions already in output TSV")
    args = ap.parse_args()

    with open(args.panel) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))

    tsv_path = args.out_prefix + ".tsv"
    jsonl_path = args.out_prefix + ".details.jsonl"

    done_accs = set()
    if args.resume and os.path.exists(tsv_path):
        with open(tsv_path) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                done_accs.add(r["ncbi_acc"])
        print(f"Resuming: {len(done_accs)} already done.", flush=True)

    todo = [r for r in rows if r["ncbi_acc"] not in done_accs and os.path.exists(os.path.join(args.genome_dir, f"{r['ncbi_acc']}.fna.gz"))]
    print(f"Scanning {len(todo)} genomes in batches of {args.batch_size} (threads={args.threads}, miniprot={not args.no_miniprot})", flush=True)

    mode = "a" if (args.resume and os.path.exists(tsv_path) and len(done_accs) > 0) else "w"
    t0 = time.time()
    scanned = 0
    with open(tsv_path, mode, newline="") as tf, open(jsonl_path, mode) as jf:
        w = csv.DictWriter(tf, fieldnames=SUMMARY_COLS, delimiter="\t", extrasaction="ignore")
        if mode == "w":
            w.writeheader()
        for i in range(0, len(todo), args.batch_size):
            batch = todo[i:i + args.batch_size]
            bt0 = time.time()
            res_list = process_batch(batch, args.genome_dir, args.threads, run_miniprot=not args.no_miniprot)
            for res in res_list:
                w.writerow(res)
                jf.write(json.dumps(res) + "\n")
            tf.flush()
            jf.flush()
            scanned += len(res_list)
            bt = time.time() - bt0
            tot_t = time.time() - t0
            rate = scanned / max(tot_t, 0.1)
            print(f"  Batch {i//args.batch_size + 1}: {len(res_list)} genomes in {bt:.1f}s | Total {scanned}/{len(todo)} ({rate:.2f} gen/s)", flush=True)

if __name__ == "__main__":
    main()
