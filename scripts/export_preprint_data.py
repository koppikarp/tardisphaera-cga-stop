import os
#!/usr/bin/env python3
"""Export all verified datasets for the Tardisphaera (f__UBA168) preprint & figures."""
import csv, gzip, json, math, os, re, subprocess, tempfile
from collections import Counter, defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_DIR = f"{ROOT}/preprint/data"
os.makedirs(OUT_DIR, exist_ok=True)

RC = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
def revcomp(s): return s.translate(RC)[::-1]

CODON_TABLE_11 = {
    "TTT":"F","TTC":"F","TTA":"L","TTG":"L","CTT":"L","CTC":"L","CTA":"L","CTG":"L",
    "ATT":"I","ATC":"I","ATA":"I","ATG":"M","GTT":"V","GTC":"V","GTA":"V","GTG":"V",
    "TCT":"S","TCC":"S","TCA":"S","TCG":"S","CCT":"P","CCC":"P","CCA":"P","CCG":"P",
    "ACT":"T","ACC":"T","ACA":"T","ACG":"T","GCT":"A","GCC":"A","GCA":"A","GCG":"A",
    "TAT":"Y","TAC":"Y","TAA":"*","TAG":"*","CAT":"H","CAC":"H","CAA":"Q","CAG":"Q",
    "AAT":"N","AAC":"N","AAA":"K","AAG":"K","GAT":"D","GAC":"D","GAA":"E","GAG":"E",
    "TGT":"C","TGC":"C","TGA":"*","TGG":"W","CGT":"R","CGC":"R","CGA":"R","CGG":"R",
    "AGT":"S","AGC":"S","AGA":"R","AGG":"R","GGT":"G","GGC":"G","GGA":"G","GGG":"G",
}

def translate(dna):
    return "".join(CODON_TABLE_11.get(dna[i:i+3], "X") for i in range(0, len(dna)-2, 3))

def load_fa(p):
    d = {}; n = None; b = []
    with gzip.open(p, "rt") as f:
        for l in f:
            if l.startswith(">"):
                if n: d[n] = "".join(b).upper()
                n = l[1:].strip().split()[0]; b = []
            else: b.append(l.strip())
    if n: d[n] = "".join(b).upper()
    return d

# ---------------------------------------------------------------------------
# 1. All 2,339 genomes sense-to-stop scan summary (Figure 1A)
# ---------------------------------------------------------------------------
print("1. Exporting 2,339-genome sense-to-stop scan summary...")
all_rows = []
seen_acc = set()
for src, path in [("wave1", f"{ROOT}/results/scan1200.tsv"), ("wave2", f"{ROOT}/results/wave2_scan_v3.tsv")]:
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc = r["ncbi_acc"]
            if acc in seen_acc:
                continue
            seen_acc.add(acc)
            score = float(r.get("s2stop_score") or 0.0)
            desc = r.get("s2stop_desc") or ""
            # Parse s2stop_desc e.g. "CGA:enrich=6737.0x(c=36/389,int=1/88147)" or similar
            m_cod = re.match(r"([ACGT]{3}):", desc)
            cod = m_cod.group(1) if m_cod else ""
            m_c = re.search(r"(?:term|c)=(\d+)/(\d+)", desc)
            m_i = re.search(r"int=(\d+)(?:/(\d+)|\()", desc)
            term_n = int(m_c.group(1)) if m_c else 0
            term_tot = int(m_c.group(2)) if m_c else 0
            int_n = int(m_i.group(1)) if m_i else 0
            int_tot = int(m_i.group(2)) if (m_i and m_i.group(2)) else int(r.get("tot_codons") or 0)
            all_rows.append({
                "ncbi_acc": acc,
                "source": src,
                "domain": r["domain"],
                "gc": float(r["gc"]),
                "comp": float(r["comp"]),
                "s2stop_score": score,
                "codon": cod,
                "term_n": term_n,
                "term_tot": term_tot,
                "int_n": int_n,
                "int_tot": int_tot,
                "s2stop_desc": desc,
                "taxonomy": r["taxonomy"],
            })

with open(f"{OUT_DIR}/all_2339_s2stop.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(all_rows)

top10 = sorted(all_rows, key=lambda x: x["s2stop_score"], reverse=True)[:10]
print(f"  Exported {len(all_rows)} unique genomes. Top 5 s2stop:")
for t in top10[:5]:
    print(f"    {t['ncbi_acc']} score={t['s2stop_score']} {t['s2stop_desc']} | {t['taxonomy']}")

# ---------------------------------------------------------------------------
# 2. All 32 o__Marsarchaeales genomes: metadata, Arg usage, C-term stops, aRF1, tRNA-Arg(UCG)
# ---------------------------------------------------------------------------
print("\n2. Analyzing all 32 o__Marsarchaeales genomes...")
ar_meta = {}
with gzip.open(f"{ROOT}/data/gtdb/ar53_metadata.tsv.gz", "rt") as f:
    hdr = f.readline().strip().split("\t")
    idx = {k: hdr.index(k) for k in [
        "accession", "gtdb_taxonomy", "ncbi_bioproject", "ncbi_biosample",
        "ncbi_organism_name", "ncbi_isolation_source", "ncbi_assembly_level",
        "checkm_completeness", "checkm_contamination", "gc_percentage",
        "genome_size", "contig_count"
    ]}
    for line in f:
        p = line.strip().split("\t")
        acc = p[idx["accession"]].replace("GB_", "").replace("RS_", "")
        if "o__Marsarchaeales" in p[idx["gtdb_taxonomy"]]:
            ar_meta[acc] = {k: p[v] for k, v in idx.items()}

val_rows = {}
with open(f"{ROOT}/results/val_marsarchaeales.tsv") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        val_rows[r["ncbi_acc"]] = r

BS = chr(92)
BTOP_RE = re.compile(r"(\d+|\\-|/-|[A-Z*-]{2})")

def get_diamond_stats(acc):
    g = f"{ROOT}/data/genomes/{acc}.fna.gz"
    dm = f"/tmp/mars32_{acc}.tsv"
    if not os.path.exists(dm) or os.path.getsize(dm) == 0:
        subprocess.run([
            "diamond", "blastx", "-d", f"{ROOT}/data/uniprot/sprot.dmnd",
            "-q", g, "-F", "15", "--query-gencode", "11", "--range-culling", "-k", "1",
            "--evalue", "1e-10", "--threads", "10", "--quiet",
            "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qstart", "qend",
            "sstart", "send", "slen", "evalue", "bitscore", "qframe", "qseq", "btop", "-o", dm
        ], check=True)
    ctgs = load_fa(g)
    arg_cnt = Counter()
    tot_int_codons = 0
    stop_cnt = Counter()
    cga_int_loci = []
    for l in open(dm):
        p = l.rstrip("\n").split("\t")
        pident = float(p[2]); alen = int(p[3])
        ctg, qs, qe, ss, se, sl, qf = p[0], int(p[4]), int(p[5]), int(p[6]), int(p[7]), int(p[8]), int(p[11])
        # Internal Arg codons (pident>=35, len>=50, >=10 aa from alignment ends)
        if pident >= 35 and alen >= 50:
            dna = revcomp(p[12]) if qf < 0 else p[12]
            nt = 0; aa = 0
            for t in BTOP_RE.findall(p[13]):
                if t[0].isdigit():
                    k = int(t)
                    for j in range(k):
                        if 10 <= aa + j < alen - 10:
                            cod = dna[nt+3*j:nt+3*j+3]
                            if len(cod) == 3 and "N" not in cod:
                                tot_int_codons += 1
                                if cod in ("CGT","CGC","CGA","CGG","AGA","AGG"):
                                    arg_cnt[cod] += 1
                                    if cod == "CGA":
                                        cga_int_loci.append((p[1], pident, aa+j, dna[max(0,nt+3*j-9):nt+3*j+12]))
                    nt += 3*k; aa += k
                elif t == BS + "-": nt += 1
                elif t == "/-": nt -= 1
                else:
                    if t[0] != "-" and t[1] != "-":
                        if 10 <= aa < alen - 10:
                            cod = dna[nt:nt+3]
                            if len(cod) == 3 and "N" not in cod:
                                tot_int_codons += 1
                                if cod in ("CGT","CGC","CGA","CGG","AGA","AGG"):
                                    arg_cnt[cod] += 1
                                    if cod == "CGA":
                                        cga_int_loci.append((p[1], pident, aa, dna[max(0,nt-9):nt+12]))
                        nt += 3; aa += 1
                    elif t[0] != "-": nt += 3
                    elif t[1] != "-": aa += 1
        # C-terminal stop codons (alignment reaches within 10 aa of subject end)
        if pident >= 35 and se >= sl - 10:
            cseq = ctgs[ctg]
            dn = cseq[qe:qe+90] if qf > 0 else revcomp(cseq[max(0,qe-91):qe-1])
            cods = [dn[k:k+3] for k in range(0, min(len(dn)-2, 60), 3)]
            f_any = next(((i, cd) for i, cd in enumerate(cods) if cd in ("TAA","TAG","TGA","CGA")), None)
            if f_any and abs(f_any[0] - (sl - se)) <= 10:
                stop_cnt[f_any[1]] += 1
    return arg_cnt, tot_int_codons, stop_cnt, cga_int_loci

def extract_arf1(acc):
    ctgs = load_fa(f"{ROOT}/data/genomes/{acc}.fna.gz")
    # Search 6-frame translations for NIKS/NIKR/NIK motif in aRF1
    for ctg, seq in ctgs.items():
        for st, sseq in [("+", seq), ("-", revcomp(seq))]:
            n = len(sseq)
            for fr in range(3):
                aa = translate(sseq[fr:])
                for m in re.finditer(r"TA[A-Z]NIK[A-Z]{2}", aa):
                    pos = m.start()
                    # Check GTS loop ~25 aa upstream and YxCxxxF ~65 aa downstream
                    win_up = aa[max(0, pos-35):pos]
                    win_dn = aa[pos:min(len(aa), pos+90)]
                    mg = re.search(r"GRGTE[A-Z]{3}", win_up)
                    my = re.search(r"Y[A-Z]CDS[A-Z]{3}", win_dn)
                    if mg and my:
                        y_aa_idx = pos + my.start()
                        y_nt_idx = fr + y_aa_idx * 3
                        y_dna = sseq[y_nt_idx:y_nt_idx+24] # 8 codons: Y R C D S X X X
                        codons = [y_dna[i:i+3] for i in range(0, 24, 3)]
                        return {
                            "gts": mg.group(0),
                            "tasniks": m.group(0),
                            "yxc": my.group(0),
                            "y_cod": codons[0],
                            "r123_cod": codons[1],
                            "c_cod": codons[2],
                            "d_cod": codons[3],
                            "s_cod": codons[4],
                            "yxc_dna": y_dna[:15],
                            "ctg": ctg,
                            "strand": st,
                        }
    return None

def extract_trna_ucg(acc):
    g = f"{ROOT}/data/genomes/{acc}.fna.gz"
    ctgs = load_fa(g)
    with tempfile.NamedTemporaryFile(suffix=".fna", delete=False) as tf:
        tmp = tf.name
        with gzip.open(g, "rb") as gf: tf.write(gf.read())
    res_info = {"present": False, "pos37": "", "ac_window": "", "d_loop": "", "seq": ""}
    try:
        res = subprocess.run(["aragorn", "-t", "-i", "-w", tmp], capture_output=True, text=True)
        cur_ctg = None
        for line in res.stdout.splitlines():
            if line.startswith(">"):
                cur_ctg = line[1:].strip().split()[0]
            elif "tRNA-Arg" in line and "(tcg)" in line.lower():
                m = re.search(r"(c?)\[(\d+),(\d+)\]", line)
                if m and cur_ctg in ctgs:
                    is_c = (m.group(1) == "c")
                    s, e = int(m.group(2)), int(m.group(3))
                    seq = ctgs[cur_ctg][s-1:e]
                    if is_c: seq = revcomp(seq)
                    # Locate CTTCGA or CTTCGG anticodon loop
                    ma = re.search(r"CTTCG([ACGT])", seq)
                    if not ma:
                        ma = re.search(r"TCG([ACGT])", seq[25:48])
                    pos37 = ma.group(1) if ma else ""
                    ac_win = seq[30:42] if len(seq) >= 42 else seq
                    d_loop = seq[10:25] if len(seq) >= 25 else ""
                    res_info = {"present": True, "pos37": pos37, "ac_window": ac_win, "d_loop": d_loop, "seq": seq}
                    break
    finally:
        if os.path.exists(tmp): os.remove(tmp)
    return res_info

mars_panel = list(csv.DictReader(open(f"{ROOT}/data/val_marsarchaeales.tsv"), delimiter="\t"))
mars_panel.sort(key=lambda r: (0 if r["family"] == "f__UBA168" else 1, r["genus"], r["ncbi_acc"]))

mars_out = []
for r in mars_panel:
    acc = r["ncbi_acc"]
    m = ar_meta.get(acc, {})
    vr = val_rows.get(acc, {})
    arg_cnt, tot_cod, stop_cnt, cga_loci = get_diamond_stats(acc)
    arf = extract_arf1(acc) or {}
    trna = extract_trna_ucg(acc)
    arg_tot = sum(arg_cnt.values())
    stop_tot = sum(stop_cnt.values())
    row = {
        "ncbi_acc": acc,
        "family": r["family"],
        "genus": r["genus"],
        "species": r["species"],
        "bioproject": m.get("ncbi_bioproject", ""),
        "organism_name": m.get("ncbi_organism_name", ""),
        "asm_level": m.get("ncbi_assembly_level", ""),
        "comp": float(m.get("checkm_completeness") or 0),
        "cont": float(m.get("checkm_contamination") or 0),
        "gc": float(m.get("gc_percentage") or 0),
        "genome_size": int(m.get("genome_size") or 0),
        "contig_count": int(m.get("contig_count") or 0),
        "s2stop_score": float(vr.get("s2stop_score") or 0),
        "tot_int_codons": tot_cod,
        "arg_tot": arg_tot,
        "int_CGA": arg_cnt["CGA"],
        "int_CGT": arg_cnt["CGT"],
        "int_CGC": arg_cnt["CGC"],
        "int_CGG": arg_cnt["CGG"],
        "int_AGA": arg_cnt["AGA"],
        "int_AGG": arg_cnt["AGG"],
        "cga_pct_arg": round(100.0 * arg_cnt["CGA"] / max(arg_tot, 1), 4),
        "stop_tot": stop_tot,
        "stop_TGA": stop_cnt["TGA"],
        "stop_CGA": stop_cnt["CGA"],
        "stop_TAG": stop_cnt["TAG"],
        "stop_TAA": stop_cnt["TAA"],
        "cga_pct_stop": round(100.0 * stop_cnt["CGA"] / max(stop_tot, 1), 2),
        "arf1_gts": arf.get("gts", ""),
        "arf1_tasniks": arf.get("tasniks", ""),
        "arf1_yxc": arf.get("yxc", ""),
        "arf1_y_cod": arf.get("y_cod", ""),
        "arf1_r123_cod": arf.get("r123_cod", ""),
        "arf1_c_cod": arf.get("c_cod", ""),
        "arf1_d_cod": arf.get("d_cod", ""),
        "arf1_s_cod": arf.get("s_cod", ""),
        "trna_ucg_present": trna["present"],
        "trna_ucg_pos37": trna["pos37"],
        "trna_ucg_dloop": trna["d_loop"],
    }
    mars_out.append(row)
    print(f"  {row['family']:18s} {acc:15s} {row['bioproject']:13s} CGA%Arg={row['cga_pct_arg']:6.3f}% CGA%Stop={row['cga_pct_stop']:5.1f}% ({row['stop_CGA']:2d}/{row['stop_tot']:3d}) | {row['arf1_gts']:8s} {row['arf1_tasniks']:8s} {row['arf1_yxc']:8s} R123={row['arf1_r123_cod']:3s} ({row['arf1_y_cod']}-{row['arf1_r123_cod']}-{row['arf1_c_cod']}-{row['arf1_d_cod']}-{row['arf1_s_cod']}) | tRNA37={row['trna_ucg_pos37']}")

with open(f"{OUT_DIR}/marsarchaeales_32.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(mars_out[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(mars_out)

# ---------------------------------------------------------------------------
# 3. CP117708.1 (T. miroshnichenkoae) ORF lengths, poly-T terminators, +4 context, trpB->trpA & operon crashes
# ---------------------------------------------------------------------------
print("\n3. Computing CP117708.1 & GCA_049966815.1 genomic termination proof...")
ctgs_tm = load_fa(f"{ROOT}/data/genomes/GCA_050886295.1.fna.gz")
chr_name, chr_seq = list(ctgs_tm.items())[0]

def scan_orfs(seq, stops):
    orfs = []
    for st, sseq in [("+", seq), ("-", revcomp(seq))]:
        n = len(sseq)
        for fr in range(3):
            last_stop = fr - 3
            for i in range(fr, n - 2, 3):
                cod = sseq[i:i+3]
                if cod in stops:
                    seg_len = (i - (last_stop + 3)) // 3
                    if seg_len >= 100:
                        for j in range(last_stop + 3, i, 3):
                            if sseq[j:j+3] in ("ATG", "GTG", "TTG"):
                                aa_len = (i - j) // 3
                                if aa_len >= 100:
                                    orfs.append((aa_len, cod))
                                break
                    last_stop = i
    return orfs

orfs_11 = scan_orfs(chr_seq, {"TAA","TAG","TGA"})
orfs_cga = scan_orfs(chr_seq, {"TAA","TAG","TGA","CGA"})

# Poly-T terminator frequency (TTTT within +30 nt downstream) and +4 nucleotide context
def term_and_ctx(acc):
    ctgs = load_fa(f"{ROOT}/data/genomes/{acc}.fna.gz")
    dm = f"/tmp/mars32_{acc}.tsv"
    polyt = defaultdict(lambda: [0, 0]) # [has_tttt, total]
    ctx4 = defaultdict(Counter)
    crashes = []
    trp_overlap = None
    for l in open(dm):
        p = l.rstrip("\n").split("\t")
        pident = float(p[2]); alen = int(p[3])
        ctg, qs, qe, ss, se, sl, qf = p[0], int(p[4]), int(p[5]), int(p[6]), int(p[7]), int(p[8]), int(p[11])
        if pident < 35 or se < sl - 10:
            continue
        cseq = ctgs[ctg]
        dn = cseq[qe:qe+120] if qf > 0 else revcomp(cseq[max(0,qe-121):qe-1])
        cods = [dn[k:k+3] for k in range(0, min(len(dn)-3, 60), 3)]
        f_any = next(((i, cd) for i, cd in enumerate(cods) if cd in ("TAA","TAG","TGA","CGA")), None)
        if f_any and abs(f_any[0] - (sl - se)) <= 10:
            idx, cd = f_any
            after30 = dn[idx*3+3 : idx*3+33]
            polyt[cd][1] += 1
            if "TTTT" in after30:
                polyt[cd][0] += 1
            nb = dn[idx*3+3] if idx*3+3 < len(dn) else ""
            if nb in "ACGT":
                ctx4[cd][nb] += 1
            if cd == "CGA" and "TRPB" in p[1].upper():
                trp_overlap = {
                    "sseqid": p[1], "ctg": ctg, "qstart": qs, "qend": qe, "qframe": qf,
                    "stop_idx": idx, "junction_dna": dn[max(0, idx*3-12):idx*3+24]
                }
        # Sense codon background: check +30 nt after random internal codon (mid-alignment)
        if pident >= 40 and alen >= 100:
            mid = (qs + qe) // 2
            seg = cseq[mid:mid+30] if qf > 0 else revcomp(cseq[max(0,mid-30):mid])
            polyt["SENSE_BG"][1] += 1
            if "TTTT" in seg:
                polyt["SENSE_BG"][0] += 1
    return {k: v for k, v in polyt.items()}, {k: dict(v) for k, v in ctx4.items()}, trp_overlap

polyt_tm, ctx4_tm, trp_ov = term_and_ctx("GCA_050886295.1")
polyt_81, ctx4_81, _ = term_and_ctx("GCA_049966815.1")

# Measure Table-11 run-on distance past CGA stops in GCA_050886295.1 & GCA_049966815.1
def runon_stats(acc):
    ctgs = load_fa(f"{ROOT}/data/genomes/{acc}.fna.gz")
    dm = f"/tmp/mars32_{acc}.tsv"
    runons = []
    for l in open(dm):
        p = l.rstrip("\n").split("\t")
        if float(p[2]) < 35 or int(p[7]) < int(p[8]) - 10:
            continue
        ctg, qs, qe, se, sl, qf = p[0], int(p[4]), int(p[5]), int(p[7]), int(p[8]), int(p[11])
        cseq = ctgs[ctg]
        dn = cseq[qe:qe+900] if qf > 0 else revcomp(cseq[max(0,qe-901):qe-1])
        cods = [dn[k:k+3] for k in range(0, len(dn)-2, 3)]
        f_any = next(((i, cd) for i, cd in enumerate(cods[:20]) if cd in ("TAA","TAG","TGA","CGA")), None)
        if f_any and f_any[1] == "CGA" and abs(f_any[0] - (sl - se)) <= 10:
            idx = f_any[0]
            # Distance to next canonical stop
            nxt = next((j - idx for j in range(idx+1, len(cods)) if cods[j] in ("TAA","TAG","TGA")), None)
            if nxt is not None:
                runons.append({"sseqid": p[1], "runon_aa": nxt, "runon_bp": nxt*3, "ctg": ctg, "qe": qe, "qf": qf})
    return runons

runons_tm = runon_stats("GCA_050886295.1")
runons_81 = runon_stats("GCA_049966815.1")

cp_data = {
    "chr_name": chr_name,
    "chr_len": len(chr_seq),
    "orfs_table11_lens": [x[0] for x in orfs_11],
    "orfs_table11_cga_lens": [x[0] for x in orfs_cga],
    "orfs_table11_cga_stops": dict(Counter(x[1] for x in orfs_cga)),
    "polyt_tm": polyt_tm,
    "polyt_81": polyt_81,
    "ctx4_tm": ctx4_tm,
    "ctx4_81": ctx4_81,
    "trp_overlap": trp_ov,
    "runons_tm": runons_tm,
    "runons_81": runons_81,
}
with open(f"{OUT_DIR}/cp117708_proof.json", "w") as f:
    json.dump(cp_data, f, indent=2)

print(f"  CP117708.1 ORFs>=100aa: Table11={len(orfs_11)} (med={sorted(x[0] for x in orfs_11)[len(orfs_11)//2]}), +CGA={len(orfs_cga)} (med={sorted(x[0] for x in orfs_cga)[len(orfs_cga)//2]})")
print(f"  CP117708.1 +CGA stops: {cp_data['orfs_table11_cga_stops']}")
print(f"  CP117708.1 poly-T (+30nt): {polyt_tm}")
print(f"  CP117708.1 +4 base: {ctx4_tm}")
print(f"  GCA_049966815.1 +4 base: {ctx4_81}")
print(f"  trpB overlap: {trp_ov}")
print(f"  Runons past CGA (TM n={len(runons_tm)}, med={sorted(x['runon_aa'] for x in runons_tm)[len(runons_tm)//2]} aa; 81 n={len(runons_81)}, med={sorted(x['runon_aa'] for x in runons_81)[len(runons_81)//2]} aa)")

# ---------------------------------------------------------------------------
# 4. All archaeal families aRF1 screen (from scan1200_panel.tsv) + 3AGK distances
# ---------------------------------------------------------------------------
print("\n4. Screening aRF1 across all archaeal families in scan1200_panel.tsv...")
arch_accs = []
with open(f"{ROOT}/data/scan1200_panel.tsv") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["domain"] == "Archaea":
            arch_accs.append((r["ncbi_acc"], r["taxonomy"]))

gts_pos5 = Counter() # L34 in 3AGK (0-based idx 5 in GRGTE[L]IS)
nik_pre = Counter()  # S58 in 3AGK (0-based idx 2 in TA[S]NIKSK)
yxc_r123_cod = Counter()
arf1_found = 0
arf1_details = []

for acc, tax in arch_accs:
    gp = f"{ROOT}/data/genomes/{acc}.fna.gz"
    if not os.path.exists(gp):
        continue
    ctgs = load_fa(gp)
    found = False
    for ctg, seq in ctgs.items():
        if found: break
        for st, sseq in [("+", seq), ("-", revcomp(seq))]:
            if found: break
            for fr in range(3):
                aa = translate(sseq[fr:])
                for m in re.finditer(r"TA([A-Z])NIK([A-Z]{2})", aa):
                    pos = m.start()
                    win_up = aa[max(0, pos-35):pos]
                    win_dn = aa[pos:min(len(aa), pos+95)]
                    mg = re.search(r"GRGTE([A-Z])([A-Z]{2})", win_up)
                    my = re.search(r"Y([A-Z])C[A-Z]{3}F([A-Z])", win_dn)
                    if mg:
                        arf1_found += 1
                        gts_pos5[mg.group(1)] += 1
                        nik_pre[m.group(1)] += 1
                        r_cod = ""
                        if my:
                            y_nt = fr + (pos + my.start()) * 3
                            r_cod = sseq[y_nt+3:y_nt+6]
                            yxc_r123_cod[r_cod] += 1
                        arf1_details.append({
                            "acc": acc, "tax": tax,
                            "gts": mg.group(0), "l34": mg.group(1),
                            "tasniks": m.group(0), "s58": m.group(1),
                            "yxc": my.group(0) if my else "", "r123_cod": r_cod,
                        })
                        found = True
                        break
            if found: break

# Compute exact 3AGK heavy-atom & CA distances from data/3AGK.cif
cif_path = f"{ROOT}/data/3AGK.cif"
atoms = defaultdict(list)
with open(cif_path) as f:
    for line in f:
        if line.startswith("ATOM "):
            parts = line.split()
            # Standard mmCIF ATOM line: chain auth_asym_id is parts[18] or label_asym_id parts[6], seq_id parts[8], atom parts[3], x,y,z parts[10:13]
            chain = parts[6]
            if chain == "A":
                resseq = int(parts[8])
                aname = parts[3]
                x, y, z = float(parts[10]), float(parts[11]), float(parts[12])
                atoms[resseq].append((aname, x, y, z))

def min_dist(r1, r2):
    dmin = 1e9
    for _, x1, y1, z1 in atoms[r1]:
        for _, x2, y2, z2 in atoms[r2]:
            d = math.dist((x1,y1,z1), (x2,y2,z2))
            if d < dmin: dmin = d
    return round(dmin, 2)

def ca_dist(r1, r2):
    p1 = next((x,y,z) for a,x,y,z in atoms[r1] if a == "CA")
    p2 = next((x,y,z) for a,x,y,z in atoms[r2] if a == "CA")
    return round(math.dist(p1, p2), 2)

dists_3agk = {
    "L34_F128_min": min_dist(34, 128), "L34_F128_CA": ca_dist(34, 128),
    "L34_R123_min": min_dist(34, 123), "L34_R123_CA": ca_dist(34, 123),
    "L34_I129_min": min_dist(34, 129), "L34_I129_CA": ca_dist(34, 129),
    "L34_D60_min": min_dist(34, 60),   "L34_D60_CA": ca_dist(34, 60),
    "D60_R123_min": min_dist(60, 123), "D60_R123_CA": ca_dist(60, 123),
    "R123_F128_min": min_dist(123, 128), "R123_I129_min": min_dist(123, 129),
}

arf1_summary = {
    "n_archaea_checked": len(arch_accs),
    "n_arf1_found": arf1_found,
    "gts_pos34_counts": dict(gts_pos5),
    "tasniks_pos58_counts": dict(nik_pre),
    "r123_codon_counts": dict(yxc_r123_cod),
    "r123_cga_genomes": [x for x in arf1_details if x["r123_cod"] == "CGA"],
    "l34_f_genomes": [x for x in arf1_details if x["l34"] == "F"],
    "s58_n_or_g_genomes": [x for x in arf1_details if x["s58"] in ("N", "G")],
    "dists_3agk": dists_3agk,
}
with open(f"{OUT_DIR}/arf1_archaea_summary.json", "w") as f:
    json.dump(arf1_summary, f, indent=2)

print(f"  Archaea checked={len(arch_accs)}, aRF1 found={arf1_found}")
print(f"  GTS pos34: {dict(gts_pos5)}")
print(f"  TASNIKS pos58: {dict(nik_pre)}")
print(f"  R123 CGA genomes across all Archaea: {[(x['acc'], x['tax']) for x in arf1_summary['r123_cga_genomes']]}")
print(f"  L34=F genomes across all Archaea: {[(x['acc'], x['gts'], x['tasniks'], x['tax']) for x in arf1_summary['l34_f_genomes']]}")
print(f"  3AGK distances: {dists_3agk}")
print("\nDONE!")
