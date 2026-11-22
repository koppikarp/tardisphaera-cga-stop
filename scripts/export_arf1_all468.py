import os
#!/usr/bin/env python3
"""Fast, exact archaeal aRF1 screen across all 496 archaeal families using aRF1 DIAMOND DB,
plus canonical-exclusive C-terminal stop counts for all 32 o__Marsarchaeales genomes."""
import csv, gzip, json, math, os, re, subprocess
from collections import Counter, defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_DIR = f"{ROOT}/preprint/data"
RC = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
def revcomp(s): return s.translate(RC)[::-1]
CT = {
    "TTT":"F","TTC":"F","TTA":"L","TTG":"L","CTT":"L","CTC":"L","CTA":"L","CTG":"L",
    "ATT":"I","ATC":"I","ATA":"I","ATG":"M","GTT":"V","GTC":"V","GTA":"V","GTG":"V",
    "TCT":"S","TCC":"S","TCA":"S","TCG":"S","CCT":"P","CCC":"P","CCA":"P","CCG":"P",
    "ACT":"T","ACC":"T","ACA":"T","ACG":"T","GCT":"A","GCC":"A","GCA":"A","GCG":"A",
    "TAT":"Y","TAC":"Y","TAA":"*","TAG":"*","CAT":"H","CAC":"H","CAA":"Q","CAG":"Q",
    "AAT":"N","AAC":"N","AAA":"K","AAG":"K","GAT":"D","GAC":"D","GAA":"E","GAG":"E",
    "TGT":"C","TGC":"C","TGA":"*","TGG":"W","CGT":"R","CGC":"R","CGA":"R","CGG":"R",
    "AGT":"S","AGC":"S","AGA":"R","AGG":"R","GGT":"G","GGC":"G","GGA":"G","GGG":"G",
}
def tr(s): return "".join(CT.get(s[i:i+3],"X") for i in range(0,len(s)-2,3))
def load_fa(p):
    d={}; n=None; b=[]
    with gzip.open(p,"rt") as f:
        for l in f:
            if l.startswith(">"):
                if n: d[n]="".join(b).upper()
                n=l[1:].strip().split()[0]; b=[]
            else: b.append(l.strip())
    if n: d[n]="".join(b).upper()
    return d

# ---------------------------------------------------------------------------
# 1. Canonical-exclusive exact +-2 aa C-terminal stops for all 32 o__Marsarchaeales
# ---------------------------------------------------------------------------
rows = list(csv.DictReader(open(f"{OUT_DIR}/marsarchaeales_32.tsv"), delimiter="\t"))
for r in rows:
    acc = r["ncbi_acc"]
    ctgs = load_fa(f"{ROOT}/data/genomes/{acc}.fna.gz")
    est = Counter()
    for l in open(f"/tmp/mars32_{acc}.tsv"):
        p = l.rstrip("\n").split("\t")
        if float(p[2]) < 35 or int(p[7]) < int(p[8]) - 5:
            continue
        ctg, qe, se, sl, qf = p[0], int(p[5]), int(p[7]), int(p[8]), int(p[11])
        cseq = ctgs[ctg]
        dn = cseq[qe:qe+60] if qf > 0 else revcomp(cseq[max(0,qe-61):qe-1])
        cods = [dn[k:k+3] for k in range(0, min(len(dn)-2, 45), 3)]
        exp_i = sl - se
        f_can = next(((i, cd) for i, cd in enumerate(cods) if cd in ("TAA","TAG","TGA")), None)
        if f_can and abs(f_can[0] - exp_i) <= 2:
            est[f_can[1]] += 1
        else:
            f_cga = next(((i, cd) for i, cd in enumerate(cods) if cd == "CGA"), None)
            if f_cga and abs(f_cga[0] - exp_i) <= 2 and (f_can is None or f_cga[0] < f_can[0]):
                est["CGA"] += 1
    etot = sum(est.values())
    r["exact_stop_tot"] = etot
    r["exact_stop_TGA"] = est["TGA"]
    r["exact_stop_CGA"] = est["CGA"]
    r["exact_stop_TAG"] = est["TAG"]
    r["exact_stop_TAA"] = est["TAA"]
    r["exact_cga_pct"] = round(100.0 * est["CGA"] / max(etot, 1), 2)

with open(f"{OUT_DIR}/marsarchaeales_32.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(rows)

print("1. Canonical-exclusive exact +-2 aa C-term CGA%:")
uba_ex = [float(r["exact_cga_pct"]) for r in rows if r["family"] == "f__UBA168"]
sis_ex = [float(r["exact_cga_pct"]) for r in rows if r["family"] != "f__UBA168"]
print(f"   f__UBA168 (n=13): min={min(uba_ex):.2f}%, med={sorted(uba_ex)[6]:.2f}%, max={max(uba_ex):.2f}%")
print(f"   f__Marsarchaeaceae (n=19): min={min(sis_ex):.2f}%, med={sorted(sis_ex)[9]:.2f}%, max={max(sis_ex):.2f}%")

# ---------------------------------------------------------------------------
# 2. Extract all archaeal ERF1 (aRF1) from Swiss-Prot & run fast DIAMOND tblastn/blastx
#    Actually even faster: use the single-pass tblastn-like search with diamond blastp?
#    No, diamond blastx of 496 genomes against a 40-seq aRF1 DB takes ~6 seconds!
# ---------------------------------------------------------------------------
arf_faa = "/tmp/sprot_arf1.faa"
n_ref = 0
with gzip.open(f"{ROOT}/data/uniprot/uniprot_sprot.fasta.gz", "rt") as fin, open(arf_faa, "w") as fout:
    keep = False
    for line in fin:
        if line.startswith(">"):
            keep = ("|ERF1_" in line) and ("OS=" in line)
            if keep: n_ref += 1
        if keep:
            fout.write(line)
subprocess.run(["diamond", "makedb", "--in", arf_faa, "-d", "/tmp/sprot_arf1.dmnd", "--quiet"], check=True)
print(f"\n2. Built aRF1 reference DB ({n_ref} Swiss-Prot ERF1/aRF1 proteins). Scanning 496 archaeal families...")

arch_accs = []
with open(f"{ROOT}/data/scan1200_panel.tsv") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["domain"] == "Archaea":
            arch_accs.append((r["ncbi_acc"], r["taxonomy"]))

# Concatenate? Even simpler: run diamond blastx per genome or batch?
# Better: stream all 496 archaea into a single /tmp/all_archaea.fna with acc|ctg headers -> ONE diamond blastx call (~4 sec)!
all_fa = "/tmp/all_archaea_arf1scan.fna"
with open(all_fa, "w") as fout:
    for acc, _ in arch_accs:
        gp = f"{ROOT}/data/genomes/{acc}.fna.gz"
        if not os.path.exists(gp): continue
        with gzip.open(gp, "rt") as fin:
            for line in fin:
                if line.startswith(">"):
                    ctg = line[1:].strip().split()[0]
                    fout.write(f">{acc}|{ctg}\n")
                else:
                    fout.write(line)

dm_out = "/tmp/all_archaea_arf1.tsv"
subprocess.run([
    "diamond", "blastx", "-d", "/tmp/sprot_arf1.dmnd", "-q", all_fa,
    "--query-gencode", "11", "-k", "1", "--evalue", "1e-15", "--threads", "10", "--quiet",
    "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qstart", "qend", "qframe", "qseq",
    "-o", dm_out
], check=True)
os.remove(all_fa)

best_hit = {}
for line in open(dm_out):
    p = line.rstrip("\n").split("\t")
    acc = p[0].split("|")[0]
    alen = int(p[3])
    if acc not in best_hit or alen > best_hit[acc][0]:
        dna = revcomp(p[7]) if int(p[6]) < 0 else p[7]
        best_hit[acc] = (alen, p[1], float(p[2]), dna)

tax_map = dict(arch_accs)
gts_pos34 = Counter()
gts_all_pos34 = Counter()
nik_pos58 = Counter()
yxc_pos129 = Counter()
r123_cod_cnt = Counter()
l34_f_list = []
s58_ng_list = []
r123_cga_list = []
n_gts = 0; n_gts_all = 0; n_nik = 0; n_yxc = 0

for acc, (alen, sid, pid, dna) in best_hit.items():
    aa = tr(dna)
    tax = tax_map.get(acc, "")
    # Find TASNIKS / NIK motif
    mn = re.search(r"([A-Z]{2})([A-Z])NIK([A-Z]{2})", aa)
    if not mn:
        mn = re.search(r"([A-Z]{2})([A-Z])N[ILV]K([A-Z]{2})", aa)
    if mn:
        n_nik += 1
        s58 = mn.group(2)
        nik_pos58[s58] += 1
        pos = mn.start()
        if s58 in ("N", "G"):
            s58_ng_list.append((acc, mn.group(0), tax))
        # GTS loop: ~24-30 aa upstream of TASNIKS -> canonical GxGTx subset + anchored [LMIVF][YF][IVL][PA] all-418 set
        up = aa[max(0, pos-38):pos]
        mg = re.search(r"G[A-Z]GT[A-Z]([A-Z])([A-Z]{2})", up)
        if mg:
            n_gts += 1
            l34 = mg.group(1)
            gts_pos34[l34] += 1
            if l34 == "F":
                l34_f_list.append((acc, mg.group(0), mn.group(0), tax))
        mg_all = re.search(r"([A-Z])[A-Z]{2}[LMIVF][YF][IVL][PA]", up)
        if mg_all:
            n_gts_all += 1
            gts_all_pos34[mg_all.group(1)] += 1
        # YxCxxxF loop: ~55-75 aa downstream of TASNIKS
        dn = aa[pos:min(len(aa), pos+95)]
        my = re.search(r"Y([A-Z])C[A-Z]{3}F([A-Z])", dn)
        if my:
            n_yxc += 1
            yxc_pos129[my.group(2)] += 1
            y_nt = (pos + my.start()) * 3
            r_cod = dna[y_nt+3:y_nt+6]
            if len(r_cod) == 3:
                r123_cod_cnt[r_cod] += 1
                if r_cod == "CGA":
                    r123_cga_list.append((acc, mg.group(0) if mg else "", mn.group(0), my.group(0), tax))
        if acc == "GCA_013340765.1":
            print(f"  [Conexivisphaera calida] GTS={mg.group(0) if mg else ''} NIK={mn.group(0)} YxC={my.group(0) if my else ''} R123_cod={dna[(pos+my.start())*3+3:(pos+my.start())*3+6] if my else ''}")

# Load existing 3AGK distances from arf1_archaea_summary.json
old = json.load(open(f"{OUT_DIR}/arf1_archaea_summary.json"))
summary = {
    "n_archaea_checked": len(arch_accs),
    "n_arf1_found": len(best_hit),
    "n_gts_found": n_gts,
    "n_gts_all_found": n_gts_all,
    "n_nik_found": n_nik,
    "n_yxc_found": n_yxc,
    "gts_pos34_counts": dict(gts_pos34),
    "gts_all_pos34_counts": dict(gts_all_pos34),
    "tasniks_pos58_counts": dict(nik_pos58),
    "yxc_pos129_counts": dict(yxc_pos129),
    "r123_codon_counts": dict(r123_cod_cnt),
    "l34_f_genomes": l34_f_list,
    "s58_ng_genomes": s58_ng_list,
    "r123_cga_genomes": r123_cga_list,
    "dists_3agk": old["dists_3agk"],
}
with open(f"{OUT_DIR}/arf1_archaea_summary.json", "w") as f:
    json.dump(summary, f, indent=2)

print(f"\n  Archaea checked={len(arch_accs)}, aRF1 hits={len(best_hit)}, GTS={n_gts}, NIK={n_nik}, YxC={n_yxc}")
print(f"  GTS pos34 (3AGK L34): {dict(gts_pos34)}")
print(f"  TASNIKS pos58 (3AGK S58): {dict(nik_pos58)}")
print(f"  YxCxxxF pos129 (3AGK I129): {dict(yxc_pos129)}")
print(f"  L34=F unique hits: {l34_f_list}")
print(f"  S58=N/G hits ({len(s58_ng_list)}): {[(x[0], x[1], x[2].split(';')[-2]) for x in s58_ng_list[:10]]}")
print(f"  R123=CGA across Archaea: {len(r123_cga_list)}/{n_yxc} families")
