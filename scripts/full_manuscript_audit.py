import os
#!/usr/bin/env python3
"""Full quantitative audit of all data files, statistics, coordinates, and text consistency."""
import csv, json, re
import numpy as np
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
all_scan = list(csv.DictReader(open(f"{ROOT}/preprint/data/all_2339_s2stop.tsv"), delimiter="\t"))
mars32 = list(csv.DictReader(open(f"{ROOT}/preprint/data/marsarchaeales_32.tsv"), delimiter="\t"))
cp = json.load(open(f"{ROOT}/preprint/data/cp117708_proof.json"))
arf = json.load(open(f"{ROOT}/preprint/data/arf1_archaea_summary.json"))
auto = json.load(open(f"{ROOT}/preprint/data/autoreg_proof.json"))
rean = json.load(open(f"{ROOT}/preprint/reannotation/reannotation_summary.json"))

print("1. SCAN COUNTS:")
n_bac = sum(1 for r in all_scan if r["domain"] == "Bacteria")
n_arc = sum(1 for r in all_scan if r["domain"] == "Archaea")
print(f"   Total={len(all_scan)}, Bacteria={n_bac}, Archaea={n_arc}")
top2 = sorted(all_scan, key=lambda r: -float(r["s2stop_score"]))[:3]
for r in top2:
    print("   Top:", r["ncbi_acc"], r["domain"], r["codon"], r["s2stop_score"], r["term_n"], r["term_tot"], r["int_n"], r["int_tot"])

print("\n2. MARSARCHAEALES 32:")
uba = [r for r in mars32 if r["family"] == "f__UBA168"]
sis = [r for r in mars32 if r["family"] != "f__UBA168"]
sis_gen = sorted(set(r["genus"] for r in sis))
uba_bp = sorted(set(r["bioproject"] for r in uba))
sis_bp = sorted(set(r["bioproject"] for r in sis))
print(f"   UBA168={len(uba)}, Sister={len(sis)}, Sister genera ({len(sis_gen)})={sis_gen}")
print(f"   UBA168 BioProjects ({len(uba_bp)}): {uba_bp}")
print(f"   Sister BioProjects ({len(sis_bp)}): {sis_bp}")
u_cga = sorted(float(r["cga_pct_arg"]) for r in uba)
s_cga = sorted(float(r["cga_pct_arg"]) for r in sis)
u_stat, p_mw = stats.mannwhitneyu(u_cga, s_cga, alternative="two-sided")
print(f"   UBA int CGA (%Arg): min={u_cga[0]:.3f}%, 12th={u_cga[11]:.3f}%, max={u_cga[-1]:.3f}%")
print(f"   Sis int CGA (%Arg): min={s_cga[0]:.2f}%, med={s_cga[len(s_cga)//2]:.2f}%, max={s_cga[-1]:.2f}%, U={u_stat}, P={p_mw:.2e}")
u_gc = sorted(float(r["gc"]) for r in uba)
s_gc = sorted(float(r["gc"]) for r in sis)
print(f"   UBA GC%: {u_gc[0]:.1f}-{u_gc[-1]:.1f} | Sis GC%: {s_gc[0]:.1f}-{s_gc[-1]:.1f}")
u_stop = sorted(float(r["cga_pct_stop"]) for r in uba)
print(f"   UBA C-term CGA%: {u_stop[0]:.1f}%-{u_stop[-1]:.1f}%")
for r in uba:
    if r["ncbi_acc"] in ("GCA_050886295.1", "GCA_046635845.1", "GCA_049966815.1", "GCA_046534355.1"):
        pct = r["cga_pct_stop"]
        print(f"   {r['ncbi_acc']}: GC={r['gc']} intCGA={r['cga_pct_arg']}% cterm={r['stop_CGA']}/{r['stop_tot']} ({pct}%) TGA={r['stop_TGA']} TAG={r['stop_TAG']} TAA={r['stop_TAA']} enr={r['s2stop_score']} trna37={r['trna_ucg_pos37']}")

print("\n3. FISHER EXACT TESTS:")
_, p_arf = stats.fisher_exact([[13, 0], [0, 19]])
print(f"   aRF1 13/13 vs 0/19: 2-sided Fisher P = {p_arf:.2e}")
u_a = sum(1 for r in uba if r["trna_ucg_pos37"] == "A")
u_d = sum(1 for r in uba if r["trna_ucg_present"] == "True")
s_a = sum(1 for r in sis if r["trna_ucg_pos37"] == "A")
s_d = sum(1 for r in sis if r["trna_ucg_present"] == "True")
_, p_trna = stats.fisher_exact([[u_a, u_d - u_a], [s_a, s_d - s_a]])
print(f"   tRNA A37 {u_a}/{u_d} vs {s_a}/{s_d}: 2-sided Fisher P = {p_trna:.2e}")
kc, nc = cp["polyt_tm"]["CGA"]; kb, nb = cp["polyt_tm"]["SENSE_BG"]
_, p_pt1 = stats.fisher_exact([[kc, nc-kc], [kb, nb-kb]], alternative="greater")
_, p_pt2 = stats.fisher_exact([[kc, nc-kc], [kb, nb-kb]], alternative="two-sided")
print(f"   Poly-T CGA {kc}/{nc} ({100*kc/nc:.1f}%) vs BG {kb}/{nb} ({100*kb/nb:.1f}%): 1-sided P={p_pt1:.2e}, 2-sided P={p_pt2:.2e}")
print("   Poly-T all:", cp["polyt_tm"])
print("   ctx4_tm:", cp["ctx4_tm"])
print("   ctx4_81:", cp["ctx4_81"])

print("\n4. ORF RESTORATION:")
l11 = cp["orfs_table11_lens"]; lcga = cp["orfs_table11_cga_lens"]
print(f"   Table11 n={len(l11)} med={np.median(l11)} | +CGA n={len(lcga)} med={np.median(lcga)} | diff={len(l11)-len(lcga)}")
print("   +CGA stops:", cp["orfs_table11_cga_stops"])

print("\n5. aRF1 ARCHAEA SCREEN:")
print("  ", {k: v for k, v in arf.items() if k != "dists_3agk"})
print("   3AGK dists:", arf["dists_3agk"])

print("\n6. AUTOREG SYN DIV:")
syns = [d["syn_pct"] for a,d in auto["syn_div"].items() if a != "GCA_050886295.1"]
args = [d["arg_pct"] for a,d in auto["syn_div"].items() if a != "GCA_050886295.1"]
print(f"   syn_pct range: {min(syns):.1f}%..{max(syns):.1f}% | arg_pct range: {min(args):.1f}%..{max(args):.1f}%")
print("   top pangenome:", auto["top_pangenome_cga_genes"][:8])

print("\n7. REANNOTATION SUMMARY:")
for acc, d in rean.items():
    tot_old = d["old_pgap_cdss"] + d["old_pgap_pseudos"]
    a = d["actions"]
    rep = a["trimmed_3prime_tail"] + a["split_chimeric_fusion"] + a["trimmed_5prime_Nterm"] + a["rescued_pseudogene"] + a["transl_except_aRF1"]
    print(f"   {acc}: old={d['old_pgap_cdss']}+{d['old_pgap_pseudos']}={tot_old}, repaired={rep} ({100*rep/tot_old:.1f}%), new={d['new_4stop_cdss']}, err={d['internal_stop_errors']}, stops={d['stop_codon_counts']}")

print("\n8. CHECK TEX FOR LEFTOVER NUMBERING/COORDINATE INCONSISTENCIES:")
tex = open(f"{ROOT}/preprint/tardisphaera_preprint.tex").read()
for pat in [r"S58", r"N58", r"K63", r"231,405", r"838,307", r"dinoflagellate", r"GRGTELIS", r"1--122"]:
    hits = [(i+1, l.strip()[:120]) for i, l in enumerate(tex.splitlines()) if re.search(pat, l)]
    if hits:
        print(f"   Pattern /{pat}/ ({len(hits)} hits):")
        for ln, txt in hits:
            print(f"     L{ln}: {txt}")
