import os
#!/usr/bin/env python3
"""Export adversarial aRF1 autoregulation proof metrics to preprint/data/autoreg_proof.json."""
import csv, gzip, json, math, os, re
from collections import Counter, defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_DIR = f"{ROOT}/preprint/data"
FOUR_FOLD_AA = {"V", "P", "T", "A", "G"}
FOUR_FOLD_CODONS = {
    "CTT","CTC","CTA","CTG",
    "GTT","GTC","GTA","GTG",
    "TCT","TCC","TCA","TCG",
    "CCT","CCC","CCA","CCG",
    "ACT","ACC","ACA","ACG",
    "GCT","GCC","GCA","GCG",
    "CGT","CGC","CGA","CGG",
    "GGT","GGC","GGA","GGG",
}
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

rows = list(csv.DictReader(open(f"{OUT_DIR}/marsarchaeales_32.tsv"), delimiter="\t"))
uba_accs = [r["ncbi_acc"] for r in rows if r["family"] == "f__UBA168"]

arf_seqs = {}
for acc in uba_accs:
    ctgs = load_fa(f"{ROOT}/data/genomes/{acc}.fna.gz")
    for ctg, seq in ctgs.items():
        found = False
        for st, sseq in [("+", seq), ("-", revcomp(seq))]:
            for fr in range(3):
                aa = tr(sseq[fr:])
                m = re.search(r"GRGTEFVS", aa)
                if m and re.search(r"GGQ", aa[m.start():m.start()+200]):
                    s_nt = fr + m.start() * 3
                    core_dna = sseq[s_nt : s_nt + 240*3]
                    arf_seqs[acc] = (core_dna, tr(core_dna))
                    found = True; break
            if found: break
        if found: break

ref_dna, ref_aa = arf_seqs["GCA_050886295.1"]
r123_idx = ref_aa.find("YRCDS") + 1
syn_div = {}
for acc in uba_accs:
    dna, aa = arf_seqs[acc]
    syn_tot = syn_diff = arg_tot = arg_diff = p4d_tot = p4d_diff = 0
    for i in range(len(ref_aa)):
        if ref_aa[i] == aa[i]:
            c1, c2 = ref_dna[3*i:3*i+3], dna[3*i:3*i+3]
            if ref_aa[i] not in ("M", "W"):
                syn_tot += 1
                if c1 != c2: syn_diff += 1
            if c1 in FOUR_FOLD_CODONS and c2 in FOUR_FOLD_CODONS and c1[:2] == c2[:2]:
                p4d_tot += 1
                if c1[2] != c2[2]: p4d_diff += 1
            if ref_aa[i] == "R" and i != r123_idx:
                arg_tot += 1
                if c1 != c2: arg_diff += 1
    p4d = p4d_diff / max(p4d_tot, 1)
    d4d = round(-0.75 * math.log(1.0 - (4.0 / 3.0) * p4d), 3) if p4d < 0.749 else None
    syn_div[acc] = {
        "syn_pct": round(100.0 * syn_diff / max(syn_tot, 1), 1),
        "syn_diff": syn_diff, "syn_tot": syn_tot,
        "p4d_pct": round(100.0 * p4d, 1),
        "p4d_diff": p4d_diff, "p4d_tot": p4d_tot,
        "d4d_jc": d4d,
        "arg_pct": round(100.0 * arg_diff / max(arg_tot, 1), 1),
        "arg_diff": arg_diff, "arg_tot": arg_tot,
    }

BS = chr(92)
BTOP_RE = re.compile(r"(\d+|\\-|/-|[A-Z*-]{2})")
if all(os.path.exists(f"/tmp/mars32_{acc}.tsv") for acc in uba_accs):
    gene_r_matches = defaultdict(set)
    for acc in uba_accs:
        for l in open(f"/tmp/mars32_{acc}.tsv"):
            p = l.rstrip("\n").split("\t")
            if float(p[2]) < 35 or int(p[3]) < 50: continue
            gname = p[1].split("|")[-1].split("_")[0]
            dna = revcomp(p[12]) if int(p[11]) < 0 else p[12]
            nt = 0; aa = 0; alen = int(p[3])
            for t in BTOP_RE.findall(p[13]):
                if t[0].isdigit():
                    k = int(t)
                    for j in range(k):
                        if 10 <= aa+j < alen-10 and dna[nt+3*j:nt+3*j+3] == "CGA":
                            gene_r_matches[gname].add(acc)
                    nt += 3*k; aa += k
                elif t == BS + "-": nt += 1
                elif t == "/-": nt -= 1
                else:
                    if t[0] != "-" and t[1] != "-":
                        if 10 <= aa < alen-10 and dna[nt:nt+3] == "CGA" and t[1] == "R":
                            gene_r_matches[gname].add(acc)
                        nt += 3; aa += 1
                    elif t[0] != "-": nt += 3
                    elif t[1] != "-": aa += 1
    top_genes = sorted(((g, len(s)) for g, s in gene_r_matches.items()), key=lambda kv: (-kv[1], kv[0]))[:10]
else:
    top_genes = json.load(open(f"{OUT_DIR}/autoreg_proof.json"))["top_pangenome_cga_genes"]
out = {"syn_div": syn_div, "top_pangenome_cga_genes": top_genes}
with open(f"{OUT_DIR}/autoreg_proof.json", "w") as f:
    json.dump(out, f, indent=2)
print("Exported autoreg_proof.json:", top_genes[:7])
print("Sample syn_div:", [(k, v["syn_pct"], v["p4d_pct"], v["d4d_jc"], v["arg_pct"], v["arg_tot"]) for k, v in list(syn_div.items())[:6]])
