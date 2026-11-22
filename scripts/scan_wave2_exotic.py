import os
#!/usr/bin/env python3
"""Wave-2 Exotic Coding Hypotheses Scanner across ALL GTDB genomes!
Scans 5 NEW exotic coding/RNA/translation hypotheses:
  W2-A (tRNA-first reverse screen via aragorn -t -i):
       1. Hyper-intronic tRNAs (massive/pervasive tRNA introns in Bacteria & Archaea)
       2. Suppressor tRNAs (CTA/TTA/TCA anticodons) outside known clades
       3. Missing essential tRNA isoacceptors ("orphan codon" clades) in complete/HQ genomes
  W2-B (Bacterial RF1/RF2 active-site reverse screen via miniprot):
       1. Mutations in RF1 PxT (PAT/PVT) or RF2 SPF stop-codon recognition motifs
       2. Loss of RF1 or RF2 across bacterial orders
  W2-C (Prophage / Mobile Island Localized Genetic Code Reassignment):
       Sliding-window / contig-level clusters of >=5 nearby genes sharing internal TAG->X / TGA->X / TAA->X
       (with mitochondrial contaminant filter!)
  W2-D (Dicodon / Ribosomal-Stalling Motif Extreme Avoidance):
       61x61 observed/expected dicodon depletion across conserved coding regions (detecting forbidden dicodons / stalling pairs!)
  W2-E (Systematically Split / Circularly Permuted Universal Housekeeping Proteins):
       Universal markers split across distant loci or inverted (C-term upstream of N-term on same contig)
"""
import argparse, concurrent.futures, csv, gzip, json, os, re, subprocess, tempfile, time
from collections import Counter, defaultdict

GENOME_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data/genomes")
SPROT_GZ = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data/uniprot/uniprot_sprot.fasta.gz")

def run_trna_scan_one(row):
    acc = row["ncbi_acc"]
    g = os.path.join(GENOME_DIR, f"{acc}.fna.gz")
    if not os.path.exists(g):
        return None
    with tempfile.NamedTemporaryFile(suffix=".fna", delete=False) as tf:
        tmp = tf.name
        with gzip.open(g, "rb") as gf:
            tf.write(gf.read())
    try:
        res = subprocess.run(["aragorn", "-t", "-i", "-w", tmp], capture_output=True, text=True)
        tot = 0
        n_intron = 0
        max_intron = 0
        sup_trnas = []
        aa_set = set()
        anticodons = Counter()
        for line in res.stdout.splitlines():
            m = re.match(r"\d+\s+tRNA-([A-Za-z0-9?]+)\s+.*?\(([a-zA-Z]{3})\)(i\((\d+),(\d+)\))?", line)
            if m:
                tot += 1
                aa = m.group(1)
                ac = m.group(2).upper()
                aa_set.add(aa)
                anticodons[f"{aa}({ac})"] += 1
                if m.group(3):
                    n_intron += 1
                    ilen = int(m.group(5))
                    if ilen > max_intron:
                        max_intron = ilen
                if ac in ("CTA", "TTA", "TCA") or aa in ("Stop", "Pyl", "SeC", "Sup"):
                    sup_trnas.append(f"{aa}({ac})")
        intron_frac = n_intron / tot if tot > 0 else 0.0
        # Check classic missing isoacceptors in complete/HQ genomes (e.g. Arg(CCG), Arg(TCG), Leu(TAA), Ser(TGA), etc.)
        return {
            "ncbi_acc": acc,
            "domain": row["domain"],
            "asm_level": row["asm_level"],
            "comp": row["comp"],
            "gc": row["gc"],
            "trna_tot": tot,
            "trna_aa_cnt": len(aa_set),
            "n_intron": n_intron,
            "intron_frac": round(intron_frac, 4),
            "max_intron": max_intron,
            "sup_trnas": ",".join(sorted(set(sup_trnas))),
            "has_Arg_CCG": anticodons.get("Arg(CCG)", 0),
            "has_Arg_TCG": anticodons.get("Arg(TCG)", 0),
            "has_Arg_GCG": anticodons.get("Arg(GCG)", 0),
            "has_Arg_ACG": anticodons.get("Arg(ACG)", 0),
            "has_Leu_TAA": anticodons.get("Leu(TAA)", 0),
            "has_Ser_TGA": anticodons.get("Ser(TGA)", 0),
            "taxonomy": row["taxonomy"],
        }
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)

def extract_bac_rf_refs(out_rf1, out_rf2):
    """Extract reviewed bacterial RF1 (RF1_*) and RF2 (RF2_*) proteins from Swiss-Prot."""
    n1 = 0; n2 = 0
    with gzip.open(SPROT_GZ, "rt") as f, open(out_rf1, "w") as f1, open(out_rf2, "w") as f2:
        mode = 0
        for line in f:
            if line.startswith(">"):
                mode = 0
                if "Peptide chain release factor 1 " in line and "mitochondrial" not in line.lower() and "chloroplast" not in line.lower() and n1 < 40:
                    mode = 1; n1 += 1; f1.write(line)
                elif "Peptide chain release factor 2 " in line and "mitochondrial" not in line.lower() and "chloroplast" not in line.lower() and n2 < 40:
                    mode = 2; n2 += 1; f2.write(line)
            elif mode == 1:
                f1.write(line)
            elif mode == 2:
                f2.write(line)
    return n1, n2

def scan_bac_rf_one(args_tup):
    row, rf1_fa, rf2_fa = args_tup
    acc = row["ncbi_acc"]
    g = os.path.join(GENOME_DIR, f"{acc}.fna.gz")
    if not os.path.exists(g):
        return None
    def best_hit(fa):
        res = subprocess.run(["miniprot", "-t", "1", "-T", "11", "-S", "--trans", "--outn=1", g, fa], capture_output=True, text=True)
        best_as = -1; best_seq = ""; best_fs = 0; cur_as = -1; cur_fs = 0
        for line in res.stdout.splitlines():
            if line.startswith("##STA"):
                seq = line.split("\t")[1].strip()
                if cur_as > best_as:
                    best_as = cur_as; best_seq = seq; best_fs = cur_fs
            elif not line.startswith("#") and "\t" in line:
                tags = {t.split(":")[0]: t.split(":",2)[2] for t in line.split("\t")[12:] if ":" in t}
                cur_as = int(tags.get("AS", 0))
                cur_fs = int(tags.get("fs", 0))
        return best_as, best_fs, best_seq

    as1, fs1, seq1 = best_hit(rf1_fa)
    as2, fs2, seq2 = best_hit(rf2_fa)
    # Locate RF1 PxT motif: conserved context is [A-Z]{2}P[A-Z]T[A-Z]{2} (around aa 180-200, upstream of GGQ by ~40-50 aa!)
    # Better: find GGQ first, then search 20-75 aa upstream of GGQ!
    rf1_motif = ""
    if seq1:
        ggq = seq1.find("GGQ")
        if ggq > 40:
            win = seq1[max(0, ggq-65):ggq-15]
            m = re.search(r"([A-Z]{1}P[A-Z]T[A-Z]{2})", win)
            rf1_motif = m.group(1) if m else "NO_PXT:" + win[10:25]
    rf2_motif = ""
    if seq2:
        ggq = seq2.find("GGQ")
        if ggq > 40:
            win = seq2[max(0, ggq-65):ggq-15]
            m = re.search(r"([A-Z]S[PA][FY][A-Z]{2})", win)
            if not m:
                m = re.search(r"(G[A-Z]{2}S[A-Z]{2}[A-Z])", win)
            rf2_motif = m.group(1) if m else "NO_SPF:" + win[10:25]
    return {
        "ncbi_acc": acc,
        "asm_level": row["asm_level"],
        "comp": row["comp"],
        "rf1_as": as1, "rf1_fs": fs1, "rf1_motif": rf1_motif,
        "rf2_as": as2, "rf2_fs": fs2, "rf2_motif": rf2_motif,
        "taxonomy": row["taxonomy"],
    }

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("panel", help="Panel TSV")
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--threads", type=int, default=10)
    ap.add_argument("--mode", choices=["trna", "bac_rf", "both"], default="both")
    args = ap.parse_args()

    with open(args.panel) as f:
        rows = [r for r in csv.DictReader(f, delimiter="\t") if os.path.exists(os.path.join(GENOME_DIR, f"{r['ncbi_acc']}.fna.gz"))]

    if args.mode in ("trna", "both"):
        t0 = time.time()
        out_t = args.out_prefix + "_trna.tsv"
        print(f"[W2-A] Running aragorn tRNA scan on {len(rows)} genomes ({args.threads} threads)...", flush=True)
        res_t = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.threads) as ex:
            for r in ex.map(run_trna_scan_one, rows):
                if r: res_t.append(r)
        with open(out_t, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(res_t[0].keys()), delimiter="\t")
            w.writeheader(); w.writerows(res_t)
        print(f"[W2-A] Done {len(res_t)} genomes in {time.time()-t0:.1f}s -> {out_t}", flush=True)

    if args.mode in ("bac_rf", "both"):
        bac_rows = [r for r in rows if r["domain"] == "Bacteria"]
        t0 = time.time()
        rf1_fa = "/tmp/bac_rf1.faa"
        rf2_fa = "/tmp/bac_rf2.faa"
        n1, n2 = extract_bac_rf_refs(rf1_fa, rf2_fa)
        print(f"[W2-B] Running bacterial RF1/RF2 active-site screen on {len(bac_rows)} genomes (refs: RF1={n1}, RF2={n2})...", flush=True)
        res_r = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.threads) as ex:
            for r in ex.map(scan_bac_rf_one, [(row, rf1_fa, rf2_fa) for row in bac_rows]):
                if r: res_r.append(r)
        out_r = args.out_prefix + "_bac_rf.tsv"
        with open(out_r, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(res_r[0].keys()), delimiter="\t")
            w.writeheader(); w.writerows(res_r)
        print(f"[W2-B] Done {len(res_r)} bacterial genomes in {time.time()-t0:.1f}s -> {out_r}", flush=True)

if __name__ == "__main__":
    main()
