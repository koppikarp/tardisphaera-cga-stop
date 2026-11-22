import os
#!/usr/bin/env python3
"""Community-grade 4-stop (TAA/TAG/TGA/CGA) genome re-annotation for the two cultured
Tardisphaera type strains:
  - T. miroshnichenkoae MP-3918T (GCA_050886295.1, complete chr CP117708.1)
  - T. saccharovorans AK-3817T   (GCA_046635845.1)

Fixes all four classes of NCBI PGAP Table-11 errors:
  1. 3' readthrough tails past CGA stops
  2. 5' N-terminal over-extensions across upstream CGA stops
  3. Chimeric two-gene fusions bridged across CGA stops (split & annotated via Swiss-Prot)
  4. Falsely pseudogenized "missing C-terminus" genes rescued cleanly to their true CGA stop
Plus applies an explicit INSDC-compliant /transl_except=(pos:...,aa:Arg) at aRF1 R123.
"""
import csv, gzip, json, os, re, subprocess
from collections import Counter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_DIR = f"{ROOT}/preprint/reannotation"
os.makedirs(OUT_DIR, exist_ok=True)

RC = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
def revcomp(s): return s.translate(RC)[::-1]

STOPS_4 = {"TAA", "TAG", "TGA", "CGA"}
STARTS = {"ATG", "GTG", "TTG"}

TABLE_4STOP = {
    "TTT":"F","TTC":"F","TTA":"L","TTG":"L","CTT":"L","CTC":"L","CTA":"L","CTG":"L",
    "ATT":"I","ATC":"I","ATA":"I","ATG":"M","GTT":"V","GTC":"V","GTA":"V","GTG":"V",
    "TCT":"S","TCC":"S","TCA":"S","TCG":"S","CCT":"P","CCC":"P","CCA":"P","CCG":"P",
    "ACT":"T","ACC":"T","ACA":"T","ACG":"T","GCT":"A","GCC":"A","GCA":"A","GCG":"A",
    "TAT":"Y","TAC":"Y","TAA":"*","TAG":"*","CAT":"H","CAC":"H","CAA":"Q","CAG":"Q",
    "AAT":"N","AAC":"N","AAA":"K","AAG":"K","GAT":"D","GAC":"D","GAA":"E","GAG":"E",
    "TGT":"C","TGC":"C","TGA":"*","TGG":"W","CGT":"R","CGC":"R","CGA":"*","CGG":"R",
    "AGT":"S","AGC":"S","AGA":"R","AGG":"R","GGT":"G","GGC":"G","GGA":"G","GGG":"G",
}

def translate_4stop(dna, r123_aa_idx=None, phase=0, is_5partial=False):
    dna = dna[phase:]
    aa = []
    n_cod = len(dna) // 3
    for i in range(n_cod):
        c = dna[3*i:3*i+3]
        if i == 0 and not is_5partial and c in STARTS:
            aa.append("M")
        elif r123_aa_idx is not None and i == r123_aa_idx and c == "CGA":
            aa.append("R")
        elif i == n_cod - 1 and c in STOPS_4:
            break
        else:
            aa.append(TABLE_4STOP.get(c, "X"))
    return "".join(aa)

def load_fa(p):
    d={}; n=None; b=[]
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rt") as f:
        for l in f:
            if l.startswith(">"):
                if n: d[n]="".join(b).upper()
                n=l[1:].strip().split()[0]; b=[]
            else: b.append(l.strip())
    if n: d[n]="".join(b).upper()
    return d

def parse_attrs(s):
    out = {}
    for kv in s.split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            out[k] = v
    return out

def format_attrs(d):
    return ";".join(f"{k}={v}" for k, v in d.items() if v is not None and v != "")

def slice_cds(ctgs, ctg, s, e, st):
    full = ctgs[ctg]
    L = len(full)
    if e <= L:
        seq = full[s-1:e]
    else:
        # GFF3 circular origin wrap-around (e > contig length)
        seq = full[s-1:] + full[:e - L]
    return revcomp(seq) if st == "-" else seq

def cds_codon_to_genomic(s, e, st, cod_idx):
    """1-based inclusive genomic (gstart, gend) for 0-based codon index within CDS [s,e]."""
    if st == "+":
        gs = s + 3 * cod_idx
        return gs, gs + 2
    else:
        ge = e - 3 * cod_idx
        return ge - 2, ge

def find_best_start(cods, start_idx, end_idx):
    """Find best in-frame ATG/GTG/TTG start between start_idx and end_idx (exclusive).
    Prefer first ATG within 25 codons of start_idx; otherwise first ATG/GTG/TTG."""
    first_any = None
    first_atg = None
    for i in range(start_idx, end_idx):
        if cods[i] in STARTS:
            if first_any is None:
                first_any = i
            if cods[i] == "ATG":
                first_atg = i
                break
        if first_any is not None and i - first_any > 25:
            break
    if first_atg is not None and (first_any is None or first_atg - first_any <= 25):
        return first_atg
    return first_any

def reannotate_genome(acc, sp_slug, sp_name):
    ctgs = load_fa(f"{ROOT}/data/genomes/{acc}.fna.gz")
    gff_in = f"{ROOT}/data/tardisphaera_ncbi/ncbi_dataset/data/{acc}/genomic.gff"

    gff_header = []
    other_features = []
    cds_records = []
    pseudo_records = []

    for line in open(gff_in):
        if line.startswith("#"):
            if not line.startswith("###"):
                gff_header.append(line.rstrip("\n"))
            continue
        if not line.strip():
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9:
            continue
        ftype = p[2]
        attrs = parse_attrs(p[8])
        if ftype == "CDS":
            ph = int(p[7]) if p[7].isdigit() else 0
            rec = {"ctg": p[0], "src": p[1], "s": int(p[3]), "e": int(p[4]), "st": p[6], "ph": ph, "attrs": attrs}
            if attrs.get("pseudo") == "true":
                pseudo_records.append(rec)
            else:
                cds_records.append(rec)
        elif ftype not in ("gene", "pseudogene"):
            # Preserve rRNA, tRNA, ncRNA, exon, region, etc.
            other_features.append(p)

    new_cdss = []
    changelog = []
    stats_cnt = Counter()
    split_candidates = []  # store split downstream proteins for Swiss-Prot annotation

    # 1. Process all coding CDSs
    for rec in cds_records:
        ctg, s, e, st, ph, a = rec["ctg"], rec["s"], rec["e"], rec["st"], rec["ph"], dict(rec["attrs"])
        lt = a.get("locus_tag", a.get("ID", ""))
        prod = a.get("product", "hypothetical protein")
        dna = slice_cds(ctgs, ctg, s, e, st)
        is_5partial = (ph > 0) or (st == "+" and "start_range" in a) or (st == "-" and "end_range" in a)
        is_3partial = (st == "+" and "end_range" in a) or (st == "-" and "start_range" in a)
        dna_inframe = dna[ph:]
        n_cod = len(dna_inframe) // 3
        if is_5partial or is_3partial or (len(dna_inframe) % 3 != 0):
            # Contig-edge partial CDS: still trim if an in-frame CGA precedes the 3' end!
            cods_p = [dna_inframe[3*i:3*i+3] for i in range(n_cod)]
            cga_p = [i for i, c in enumerate(cods_p[:-1] if not is_3partial else cods_p) if c == "CGA"]
            if cga_p:
                stop_i = cga_p[0]
                if st == "+":
                    ns, ne = s, s + ph + 3 * stop_i + 2
                else:
                    ns, ne = e - ph - 3 * stop_i - 2, e
                ndna = slice_cds(ctgs, ctg, ns, ne, st)
                old_aa = n_cod - (0 if is_3partial else 1)
                new_aa = stop_i
                a.pop("end_range" if st == "+" else "start_range", None)
                a["Note"] = f"3'-trimmed partial CDS to true CGA stop (removed +{old_aa - new_aa} aa readthrough tail)"
                new_cdss.append({"lt": lt, "ctg": ctg, "s": ns, "e": ne, "st": st, "ph": ph, "is_5p": is_5partial,
                                 "prod": prod, "action": "trimmed_3prime_tail", "dna": ndna, "r123": None, "attrs": a})
                changelog.append({
                    "locus_tag": lt, "category": "trimmed_3prime_tail", "contig": ctg, "strand": st,
                    "old_start": s, "old_end": e, "old_aa": old_aa,
                    "new_start": ns, "new_end": ne, "new_aa": new_aa, "delta_aa": new_aa - old_aa,
                    "stop_codon": "CGA", "product": prod, "detail": f"trimmed +{old_aa - new_aa}aa tail from 5'-partial CDS"
                })
                stats_cnt["trimmed_3prime_tail"] += 1
            else:
                new_cdss.append({"lt": lt, "ctg": ctg, "s": s, "e": e, "st": st, "ph": ph, "is_5p": is_5partial,
                                 "prod": prod, "action": "unchanged_partial", "dna": dna, "r123": None, "attrs": a})
                stats_cnt["unchanged_partial"] += 1
            continue

        cods = [dna[i:i+3] for i in range(0, len(dna), 3)]
        n_aa = len(cods) - 1
        cga_pos = [i for i, c in enumerate(cods[:-1]) if c == "CGA"]

        # Case 0: aRF1 programmed readthrough exception!
        if "release factor" in prod.lower() or "arf-1" in prod.lower():
            assert len(cga_pos) == 1, f"Expected 1 internal CGA in aRF1, got {cga_pos}"
            r_idx = cga_pos[0]
            gs, ge = cds_codon_to_genomic(s, e, st, r_idx)
            te_str = f"(pos:{gs}..{ge},aa:Arg)" if st == "+" else f"(pos:complement({gs}..{ge}),aa:Arg)"
            a["transl_except"] = te_str
            a["Note"] = "Programmed CGA readthrough at invariant R123 (Y-[CGA]-CDS) under 4-stop Tardisphaera code"
            new_cdss.append({"lt": lt, "ctg": ctg, "s": s, "e": e, "st": st, "prod": prod,
                             "action": "transl_except_aRF1", "dna": dna, "r123": r_idx, "attrs": a})
            changelog.append({
                "locus_tag": lt, "category": "transl_except_aRF1", "contig": ctg, "strand": st,
                "old_start": s, "old_end": e, "old_aa": n_aa,
                "new_start": s, "new_end": e, "new_aa": n_aa, "delta_aa": 0,
                "stop_codon": cods[-1], "product": prod, "detail": f"transl_except={te_str}"
            })
            stats_cnt["transl_except_aRF1"] += 1
            continue

        if not cga_pos:
            new_cdss.append({"lt": lt, "ctg": ctg, "s": s, "e": e, "st": st, "prod": prod,
                             "action": "unchanged", "dna": dna, "r123": None, "attrs": a})
            stats_cnt["unchanged"] += 1
            continue

        # Contains >=1 in-frame CGA! Determine whether 5' over-extension, chimeric fusion, or 3' readthrough tail.
        first_cga = cga_pos[0]
        # Partition into stop-free segments [seg_start_cod, seg_stop_cod] (inclusive of terminal stop)
        boundaries = [-1] + cga_pos + [len(cods) - 1]
        segs = []
        for k in range(len(boundaries) - 1):
            b0 = boundaries[k] + 1
            b1 = boundaries[k+1]  # index of stop codon terminating this segment
            if k == 0:
                st_idx = 0
            else:
                st_idx = find_best_start(cods, b0, b1)
            if st_idx is not None and (b1 - st_idx) >= 30:
                segs.append((st_idx, b1, b1 - st_idx))

        # Check Case A: 5' N-terminal over-extension (first_cga < 50 aa AND a downstream segment >= 50% of PGAP length or >= 30 aa when first_cga < 25 aa)
        if first_cga < 50 and any(seg[0] > first_cga and (seg[2] >= 0.50 * n_aa or (first_cga < 25 and seg[2] >= 30)) for seg in segs):
            best_seg = max([seg for seg in segs if seg[0] > first_cga], key=lambda z: z[2])
            st_i, stop_i, new_aa = best_seg
            if st == "+":
                ns = s + 3 * st_i
                ne = s + 3 * stop_i + 2
            else:
                ne = e - 3 * st_i
                ns = e - 3 * stop_i - 2
            ndna = slice_cds(ctgs, ctg, ns, ne, st)
            a["Note"] = f"5'-trimmed across upstream CGA stop (removed {st_i} spurious N-term aa under 4-stop code)"
            new_cdss.append({"lt": lt, "ctg": ctg, "s": ns, "e": ne, "st": st, "prod": prod,
                             "action": "trimmed_5prime_Nterm", "dna": ndna, "r123": None, "attrs": a})
            changelog.append({
                "locus_tag": lt, "category": "trimmed_5prime_Nterm", "contig": ctg, "strand": st,
                "old_start": s, "old_end": e, "old_aa": n_aa,
                "new_start": ns, "new_end": ne, "new_aa": new_aa, "delta_aa": new_aa - n_aa,
                "stop_codon": cods[stop_i], "product": prod,
                "detail": f"trimmed {st_i}aa N-term past CGA@{first_cga}" + (f" & {n_aa-stop_i}aa C-term" if stop_i < n_aa else "")
            })
            stats_cnt["trimmed_5prime_Nterm"] += 1
            continue

        # Check Case B: Chimeric fusion (seg_0 >= 80 aa AND at least one downstream ORF >= 80 aa)
        valid_fusions = [seg for seg in segs if seg[2] >= 80]
        if len(valid_fusions) >= 2 and valid_fusions[0][0] == 0:
            stats_cnt["split_chimeric_fusion"] += 1
            for part_i, (st_i, stop_i, new_aa) in enumerate(valid_fusions, 1):
                if st == "+":
                    ns = s + 3 * st_i
                    ne = s + 3 * stop_i + 2
                else:
                    ne = e - 3 * st_i
                    ns = e - 3 * stop_i - 2
                ndna = slice_cds(ctgs, ctg, ns, ne, st)
                sub_lt = f"{lt}_{part_i}"
                sub_a = dict(a)
                sub_a["locus_tag"] = sub_lt
                sub_a["ID"] = f"cds-{sub_lt}"
                sub_a["Note"] = f"Split from PGAP chimeric fusion {lt} at CGA stop (part {part_i}/{len(valid_fusions)})"
                sub_prod = prod if part_i == 1 else f"protein split from {lt} (pending Swiss-Prot check)"
                item = {"lt": sub_lt, "ctg": ctg, "s": ns, "e": ne, "st": st, "prod": sub_prod,
                        "action": "split_chimeric_fusion", "dna": ndna, "r123": None, "attrs": sub_a}
                new_cdss.append(item)
                if part_i > 1:
                    split_candidates.append(item)
                changelog.append({
                    "locus_tag": sub_lt, "category": "split_chimeric_fusion", "contig": ctg, "strand": st,
                    "old_start": s, "old_end": e, "old_aa": n_aa,
                    "new_start": ns, "new_end": ne, "new_aa": new_aa, "delta_aa": new_aa - n_aa,
                    "stop_codon": cods[stop_i], "product": sub_prod,
                    "detail": f"part {part_i}/{len(valid_fusions)} of fused {lt} (split at CGA@{first_cga})"
                })
            continue

        # Case C: Standard 3' readthrough tail -> trim cleanly to first_cga
        stop_i = first_cga
        if st == "+":
            ns, ne = s, s + 3 * stop_i + 2
        else:
            ns, ne = e - 3 * stop_i - 2, e
        ndna = slice_cds(ctgs, ctg, ns, ne, st)
        new_aa = stop_i
        tail_aa = n_aa - new_aa
        a["Note"] = f"3'-trimmed to true CGA stop (removed +{tail_aa} aa PGAP Table-11 readthrough tail)"
        new_cdss.append({"lt": lt, "ctg": ctg, "s": ns, "e": ne, "st": st, "prod": prod,
                         "action": "trimmed_3prime_tail", "dna": ndna, "r123": None, "attrs": a})
        changelog.append({
            "locus_tag": lt, "category": "trimmed_3prime_tail", "contig": ctg, "strand": st,
            "old_start": s, "old_end": e, "old_aa": n_aa,
            "new_start": ns, "new_end": ne, "new_aa": new_aa, "delta_aa": -tail_aa,
            "stop_codon": "CGA", "product": prod, "detail": f"trimmed +{tail_aa}aa Table-11 readthrough tail"
        })
        stats_cnt["trimmed_3prime_tail"] += 1

    # 2. Rescue PGAP "missing C-terminus" pseudogenes that terminate cleanly at CGA!
    kept_pseudos = []
    for rec in pseudo_records:
        ctg, s, e, st, a = rec["ctg"], rec["s"], rec["e"], rec["st"], dict(rec["attrs"])
        lt = a.get("locus_tag", a.get("ID", ""))
        prod = a.get("product", "hypothetical protein")
        rescued = False
        if "missing C-terminus" in a.get("Note", "") and "missing N-terminus" not in a.get("Note", ""):
            seq = ctgs[ctg]
            # Check body for valid start and no internal stops
            body_dna = slice_cds(ctgs, ctg, s, e, st)
            if len(body_dna) % 3 == 0 and body_dna[:3] in STARTS:
                body_cods = [body_dna[i:i+3] for i in range(0, len(body_dna), 3)]
                if not any(c in STOPS_4 for c in body_cods):
                    tail = seq[e : e+210] if st == "+" else revcomp(seq[max(0, s-211) : s-1])
                    tcods = [tail[i:i+3] for i in range(0, len(tail)-2, 3)]
                    f_stop = next(((i+1, c) for i, c in enumerate(tcods) if c in STOPS_4), None)
                    if f_stop and f_stop[1] == "CGA":
                        ext_cod = f_stop[0]
                        if st == "+":
                            ns, ne = s, e + 3 * ext_cod
                        else:
                            ns, ne = s - 3 * ext_cod, e
                        ndna = slice_cds(ctgs, ctg, ns, ne, st)
                        new_aa = len(ndna)//3 - 1
                        old_aa = len(body_dna)//3
                        a.pop("pseudo", None)
                        a["Note"] = f"Rescued from PGAP missing-C-terminus pseudogene (+{ext_cod-1} aa to true CGA stop)"
                        new_cdss.append({"lt": lt, "ctg": ctg, "s": ns, "e": ne, "st": st, "prod": prod,
                                         "action": "rescued_pseudogene", "dna": ndna, "r123": None, "attrs": a})
                        changelog.append({
                            "locus_tag": lt, "category": "rescued_pseudogene", "contig": ctg, "strand": st,
                            "old_start": s, "old_end": e, "old_aa": old_aa,
                            "new_start": ns, "new_end": ne, "new_aa": new_aa, "delta_aa": new_aa - old_aa,
                            "stop_codon": "CGA", "product": prod,
                            "detail": f"rescued PGAP missing-C-term pseudogene (+{ext_cod-1}aa to CGA stop)"
                        })
                        stats_cnt["rescued_pseudogene"] += 1
                        rescued = True
        if not rescued:
            kept_pseudos.append(rec)
            stats_cnt["kept_pseudogene"] += 1

    # 3. Annotate split downstream ORFs (part 2 of chimeric fusions) via DIAMOND blastp against Swiss-Prot!
    if split_candidates:
        qfaa = f"/tmp/split_{acc}.faa"
        with open(qfaa, "w") as f:
            for item in split_candidates:
                f.write(f">{item['lt']}\n{translate_4stop(item['dna'])}\n")
        dout = f"/tmp/split_{acc}.tsv"
        subprocess.run([
            "diamond", "blastp", "-d", f"{ROOT}/data/uniprot/sprot.dmnd", "-q", qfaa,
            "-k", "1", "--evalue", "1e-5", "--threads", "8", "--quiet",
            "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qlen", "slen", "stitle", "-o", dout
        ], check=True)
        sp_map = {}
        for l in open(dout):
            p = l.rstrip("\n").split("\t")
            # Extract protein description from stitle
            m = re.match(r"\S+\s+(.*?)\s+OS=", p[6])
            desc = m.group(1) if m else p[6]
            sp_map[p[0]] = (desc, float(p[2]), int(p[3]), int(p[4]), int(p[5]))
        for item in split_candidates:
            if item["lt"] in sp_map:
                desc, pid, alen, qlen, slen = sp_map[item["lt"]]
                item["prod"] = f"{desc} (Swiss-Prot {pid:.1f}% id)"
                item["attrs"]["product"] = item["prod"]
                for ch in changelog:
                    if ch["locus_tag"] == item["lt"]:
                        ch["product"] = item["prod"]
                        ch["detail"] += f" | Swiss-Prot: {desc} ({pid:.1f}% id, {qlen}/{slen} aa)"
            else:
                item["prod"] = "hypothetical protein"
                item["attrs"]["product"] = item["prod"]
                for ch in changelog:
                    if ch["locus_tag"] == item["lt"]:
                        ch["product"] = "hypothetical protein"

    # Sort all new CDSs by genomic coordinate
    new_cdss.sort(key=lambda x: (x["ctg"], x["s"], x["e"]))

    # 4. Write validated GFF3, FAA, FFN, and Changelog TSV!
    gff_out = f"{OUT_DIR}/{acc}_{sp_slug}_4stop.gff3"
    faa_out = f"{OUT_DIR}/{acc}_{sp_slug}_4stop.faa"
    ffn_out = f"{OUT_DIR}/{acc}_{sp_slug}_4stop.ffn"
    tsv_out = f"{OUT_DIR}/{acc}_pgap_vs_4stop_changelog.tsv"

    stop_dist = Counter()
    internal_stop_errors = 0

    with open(gff_out, "w") as fgff, open(faa_out, "w") as ffaa, open(ffn_out, "w") as fffn:
        fgff.write("##gff-version 3\n")
        fgff.write(f"# Re-annotated {sp_name} ({acc}) using 4-stop archaeal code (TAA, TAG, TGA, CGA)\n")
        fgff.write("# Programmed CGA readthrough exception explicitly annotated via transl_except at aRF1 R123\n")
        for h in gff_header:
            if not h.startswith("##gff-version"):
                fgff.write(h + "\n")
        # Write preserved non-CDS features
        for p in other_features:
            fgff.write("\t".join(p) + "\n")
        # Write re-annotated coding genes & CDSs
        for item in new_cdss:
            lt = item["lt"]
            ph = item.get("ph", 0)
            is_5p = item.get("is_5p", False)
            prot = translate_4stop(item["dna"], r123_aa_idx=item["r123"], phase=ph, is_5partial=is_5p)
            if "*" in prot:
                internal_stop_errors += 1
            dna_in = item["dna"][ph:]
            is_3p = (item["st"] == "+" and "end_range" in item["attrs"]) or (item["st"] == "-" and "start_range" in item["attrs"])
            term_cod = "PARTIAL_3P" if is_3p else dna_in[(len(dna_in)//3 - 1)*3 : (len(dna_in)//3)*3]
            stop_dist[term_cod] += 1
            # Gene line
            g_attrs = f"ID=gene-{lt};locus_tag={lt};gene_biotype=protein_coding"
            fgff.write(f"{item['ctg']}\tTardisphaera4Stop\tgene\t{item['s']}\t{item['e']}\t.\t{item['st']}\t.\t{g_attrs}\n")
            # CDS line
            a = dict(item["attrs"])
            a["ID"] = f"cds-{lt}"
            a["Parent"] = f"gene-{lt}"
            a["locus_tag"] = lt
            a["product"] = item["prod"]
            a["transl_table"] = "11+CGA_stop"
            fgff.write(f"{item['ctg']}\tTardisphaera4Stop\tCDS\t{item['s']}\t{item['e']}\t.\t{item['st']}\t{ph}\t{format_attrs(a)}\n")
            # FAA & FFN
            te_tag = f" [transl_except={a['transl_except']}]" if "transl_except" in a else ""
            ffaa.write(f">{lt} {item['prod']} [{sp_name}] [{item['ctg']}:{item['s']}..{item['e']}({item['st']})] [stop={term_cod}]{te_tag}\n")
            for i in range(0, len(prot), 70):
                ffaa.write(prot[i:i+70] + "\n")
            fffn.write(f">{lt} {item['prod']} [{item['ctg']}:{item['s']}..{item['e']}({item['st']})] [stop={term_cod}]\n")
            for i in range(0, len(item["dna"]), 70):
                fffn.write(item["dna"][i:i+70] + "\n")
        assert internal_stop_errors == 0, f"Unexpected internal stop errors in {acc}: {internal_stop_errors}"
        # Write remaining genuine pseudogenes
        for rec in kept_pseudos:
            lt = rec["attrs"].get("locus_tag", rec["attrs"].get("ID", ""))
            fgff.write(f"{rec['ctg']}\t{rec['src']}\tpseudogene\t{rec['s']}\t{rec['e']}\t.\t{rec['st']}\t.\tID=gene-{lt};locus_tag={lt};pseudo=true\n")
            fgff.write(f"{rec['ctg']}\t{rec['src']}\tCDS\t{rec['s']}\t{rec['e']}\t.\t{rec['st']}\t{rec['ph']}\t{format_attrs(rec['attrs'])}\n")

    with open(tsv_out, "w", newline="") as f:
        cols = ["locus_tag","category","contig","strand","old_start","old_end","old_aa","new_start","new_end","new_aa","delta_aa","stop_codon","product","detail"]
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(changelog)

    # 5. Global Swiss-Prot length-accuracy validation: old PGAP protein.faa vs new 4-stop protein.faa!
    old_faa = f"{ROOT}/data/tardisphaera_ncbi/ncbi_dataset/data/{acc}/protein.faa"
    def sp_len_err(faa_path, tag):
        out_tsv = f"/tmp/val_{acc}_{tag}.tsv"
        subprocess.run([
            "diamond", "blastp", "-d", f"{ROOT}/data/uniprot/sprot.dmnd", "-q", faa_path,
            "-k", "1", "--evalue", "1e-10", "--threads", "8", "--quiet",
            "--outfmt", "6", "qseqid", "sseqid", "pident", "qlen", "slen", "qend", "send", "-o", out_tsv
        ], check=True)
        overshoots = []
        hits = 0
        for l in open(out_tsv):
            p = l.rstrip("\n").split("\t")
            if float(p[2]) < 35: continue
            hits += 1
            qlen, slen, qend, send = int(p[3]), int(p[4]), int(p[5]), int(p[6])
            if send >= slen - 15:
                # Extra unaligned 3' tail on query past homolog C-terminus
                overshoots.append((qlen - qend) - (slen - send))
        return hits, overshoots

    old_hits, old_ov = sp_len_err(old_faa, "old")
    new_hits, new_ov = sp_len_err(faa_out, "new")
    old_gt15 = sum(1 for x in old_ov if x > 15)
    new_gt15 = sum(1 for x in new_ov if x > 15)

    summary = {
        "acc": acc, "species": sp_name,
        "old_pgap_cdss": len(cds_records), "old_pgap_pseudos": len(pseudo_records),
        "new_4stop_cdss": len(new_cdss), "new_kept_pseudos": len(kept_pseudos),
        "actions": dict(stats_cnt),
        "stop_codon_counts": dict(stop_dist),
        "internal_stop_errors": internal_stop_errors,
        "sp_old_hits": old_hits, "sp_new_hits": new_hits,
        "sp_old_cterm_overshoot_gt15aa": f"{old_gt15}/{len(old_ov)} ({100*old_gt15/max(len(old_ov),1):.1f}%)",
        "sp_new_cterm_overshoot_gt15aa": f"{new_gt15}/{len(new_ov)} ({100*new_gt15/max(len(new_ov),1):.1f}%)",
        "splits": [c for c in changelog if c["category"] == "split_chimeric_fusion"],
        "rescued": [c for c in changelog if c["category"] == "rescued_pseudogene"],
    }
    print(f"\n================ RE-ANNOTATION SUMMARY: {sp_name} ({acc}) ================")
    print(f"  Coding CDSs: {len(cds_records)} (PGAP) -> {len(new_cdss)} (4-stop) | Pseudogenes: {len(pseudo_records)} -> {len(kept_pseudos)}")
    print(f"  Actions: {dict(stats_cnt)}")
    print(f"  Stop codons in re-annotated proteome: {dict(stop_dist)}")
    print(f"  Internal stop validation errors (must be 0): {internal_stop_errors}")
    print(f"  Swiss-Prot C-term >15aa overshoot rate: {summary['sp_old_cterm_overshoot_gt15aa']} (PGAP) -> {summary['sp_new_cterm_overshoot_gt15aa']} (4-stop)!!")
    print(f"  Swiss-Prot validated split fusions ({stats_cnt['split_chimeric_fusion']} fused PGAP loci -> {len(summary['splits'])} genes):")
    for c in summary["splits"]:
        if c["locus_tag"].endswith("_2"):
            print(f"    {c['locus_tag']} ({c['new_aa']}aa): {c['product']} | {c['detail']}")
    print(f"  Rescued missing-C-term pseudogenes ({len(summary['rescued'])}):")
    for c in summary["rescued"]:
        print(f"    {c['locus_tag']} ({c['new_aa']}aa, stop={c['stop_codon']}): {c['product']}")
    return summary

s1 = reannotate_genome("GCA_050886295.1", "Tardisphaera_miroshnichenkoae", "Tardisphaera miroshnichenkoae MP-3918T")
s2 = reannotate_genome("GCA_046635845.1", "Tardisphaera_saccharovorans", "Tardisphaera saccharovorans AK-3817T")

with open(f"{OUT_DIR}/reannotation_summary.json", "w") as f:
    json.dump({"GCA_050886295.1": s1, "GCA_046635845.1": s2}, f, indent=2)
print("\nALL COMMUNITY RE-ANNOTATION FILES WRITTEN TO:", OUT_DIR)
