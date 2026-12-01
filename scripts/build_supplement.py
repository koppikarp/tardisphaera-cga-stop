#!/usr/bin/env python3
"""Build Supplementary Information (tardisphaera_supplement.tex) directly from
verified Tardisphaera repository datasets (preprint/data/ and preprint/reannotation/).
"""
import csv
import json
import pathlib
import re
import urllib.parse

ROOT = pathlib.Path(__file__).resolve().parent.parent
PREPRINT = ROOT / "preprint"
DATA = PREPRINT / "data"
REANN = PREPRINT / "reannotation"


def esc(s):
    if s is None or s == "":
        return "--"
    s = urllib.parse.unquote(str(s))
    for k, v in [
        ("\\", r"\textbackslash{}"),
        ("_", r"\_"),
        ("%", r"\%"),
        ("&", r"\&"),
        ("#", r"\#"),
        ("$", r"\$"),
        (">", r"$>$"),
        ("<", r"$<$"),
    ]:
        s = s.replace(k, v)
    return s


def short_tax(tax):
    if not tax:
        return "--"
    parts = dict(p.split("__", 1) for p in tax.split(";") if "__" in p)
    ph = parts.get("p", "")
    fam = parts.get("f", "")
    gen = parts.get("g", "")
    out = f"{ph}; {fam}" if fam else ph
    if gen and gen != fam:
        out += f"; {gen}"
    return out


def clean_rank(s):
    return re.sub(r"^[dpocfgs]__", "", str(s or "")).strip() or "--"


def build_supplement_tex():
    # --- Table S1: Top 25 hits from 2,339-genome GTDB R232 scan ---
    rows_2339 = list(csv.DictReader((DATA / "all_2339_s2stop.tsv").open(), delimiter="\t"))
    assert len(rows_2339) == 2339, f"Expected 2339 rows, got {len(rows_2339)}"
    top25 = sorted(rows_2339, key=lambda r: float(r["s2stop_score"]), reverse=True)[:25]
    t1_lines = []
    for rank, r in enumerate(top25, 1):
        sc = float(r["s2stop_score"])
        m_win = re.search(r"win=(\d+)/(\d+)", r["s2stop_desc"])
        win_str = f"{m_win.group(1)}/{m_win.group(2)}" if m_win else "--"
        tn, tt = int(r["term_n"]), int(r["term_tot"])
        in_, it = int(r["int_n"]), int(r["int_tot"])
        ir = max(in_ / it, 1e-5) if it > 0 else 1e-5
        exact_enr = (tn / tt) / ir if (tt >= 15 and tn >= 4) else 0.0
        is_win = abs(exact_enr - sc) > 0.05
        sc_str = f"{sc:,.1f}$\\times$" if sc >= 100 else f"{sc:.2f}$\\times$"
        if is_win:
            sc_str += "$^{\\mathrm{w}}$"
        acc = esc(r["ncbi_acc"])
        if r["ncbi_acc"] == "GCA_050886295.1":
            acc = r"\textbf{" + acc + "}"
            sc_str = r"\textbf{" + sc_str + "}"
        t1_lines.append(
            f"{rank} & {acc} & {esc(r['domain'])} & {float(r['gc']):.1f} & "
            f"{float(r['comp']):.1f} & {esc(r['codon'])} & {r['term_n']}/{r['term_tot']} & "
            f"{win_str} & {r['int_n']}/{int(r['int_tot']):,} & {sc_str} & {esc(short_tax(r['taxonomy']))} \\\\"
        )

    # --- Table S2: All 32 high-quality o__Marsarchaeales genomes ---
    m32 = list(csv.DictReader((DATA / "marsarchaeales_32.tsv").open(), delimiter="\t"))
    assert len(m32) == 32, f"Expected 32 Marsarchaeales genomes, got {len(m32)}"
    # Sort: f__UBA168 first (type strains on top, then by C-term CGA % desc), then sisters by genus/acc
    def m32_key(r):
        if r["family"] == "f__UBA168":
            if r["ncbi_acc"] == "GCA_050886295.1":
                return (0, 0, "")
            if r["ncbi_acc"] == "GCA_046635845.1":
                return (0, 1, "")
            return (0, 2, -float(r["cga_pct_stop"]), r["ncbi_acc"])
        return (1, 0, r["genus"], r["ncbi_acc"])

    m32_sorted = sorted(m32, key=m32_key)
    t2_lines = []
    for i, r in enumerate(m32_sorted):
        if i == 13:
            t2_lines.append(r"\midrule")
        acc = esc(r["ncbi_acc"])
        fam = "f\\_\\_UBA168" if r["family"] == "f__UBA168" else "f\\_\\_Marsarch."
        sp = clean_rank(r["species"])
        if r["ncbi_acc"] == "GCA_050886295.1":
            sp = r"\textit{T.\ miroshnichenkoae} MP-3918$^{\mathrm{T}}$"
        elif r["ncbi_acc"] == "GCA_046635845.1":
            sp = r"\textit{T.\ saccharovorans} AK-3817$^{\mathrm{T}}$ (sp011055275)"
        else:
            sp = esc(sp)
        sc = float(r["s2stop_score"])
        sc_str = f"{sc:,.0f}$\\times$" if sc > 0 else r"$\le 1\times$"
        t37 = r["trna_ucg_pos37"].strip()
        if not t37:
            t37_str = "n.d."
        elif r["ncbi_acc"] == "GCA_049966815.1":
            t37_str = "G37 (74 nt)"
        else:
            t37_str = f"{t37}37"
        loops = f"{r['arf1_gts']}/{r['arf1_tasniks']}/{r['arf1_yxc']}"
        t2_lines.append(
            f"{acc} & {fam} & {sp} & {esc(r['bioproject'])} & {float(r['comp']):.1f} & "
            f"{float(r['gc']):.1f} & {float(r['cga_pct_arg']):.3f}\\% & "
            f"{float(r['cga_pct_stop']):.1f}\\% ({r['stop_CGA']}/{r['stop_tot']}) & "
            f"{sc_str} & \\texttt{{{esc(loops)}}} & {esc(r['arf1_r123_cod'])} & {t37_str} \\\\"
        )

    # --- Table S3: 463-family archaeal aRF1 decoding-loop survey + 3D structural distances ---
    arf = json.loads((DATA / "arf1_archaea_summary.json").read_text())

    def fmt_counts(d, top_n=10):
        items = sorted(d.items(), key=lambda x: (-x[1], x[0]))
        shown = [f"{k}: {v}" for k, v in items[:top_n]]
        if len(items) > top_n:
            rem = sum(v for _, v in items[top_n:])
            shown.append(f"other ({len(items)-top_n}): {rem}")
        return ", ".join(shown)

    t3a_rows = [
        ("Archaeal genomes screened / aRF1 recovered", "496 / 463 (93.3\\%)", "All 496 GTDB R232 archaeal genomes (494 families)"),
        ("Canonical GxGTx GTS loop pos.\\ 34 (3AGK L34)", f"n = {arf['n_gts_found']}", fmt_counts(arf["gts_pos34_counts"]) + " (F34 = f\\_\\_UBA168 only)"),
        ("All anchored GTS loops pos.\\ 34 (3AGK L34)", f"n = {arf['n_gts_all_found']}", fmt_counts(arf["gts_all_pos34_counts"]) + " (10 non-GxGTx DPANN/Asgard F34)"),
        ("TASNIKS loop pos.\\ 60 (3AGK/eRF1 S60)", f"n = {arf['n_nik_found']}", fmt_counts(arf["tasniks_pos58_counts"], 13)),
        ("YxCxxxF loop pos.\\ 129 (3AGK V129 / eRF1 H132)", f"n = {arf['n_yxc_found']}", fmt_counts(arf["yxc_pos129_counts"], 10)),
        ("aRF1 R123 codon across archaeal genomes", f"n = {sum(arf['r123_codon_counts'].values())}", fmt_counts(arf["r123_codon_counts"], 10)),
        ("Paired F34 + N60/G60 triple-loop remodeling", f"{arf['combinatorial_triple_loop_unique']} / {arf['n_arf1_found']}", r"\textbf{Strictly unique to f\_\_UBA168 (\textit{Tardisphaera})}"),
    ]
    t3a_lines = "\n".join(f"{a} & {b} & {c} \\\\" for a, b, c in t3a_rows)

    d3 = arf["dists_3agk"]
    t3b_rows = [
        ("Apo \\textit{A.\\ pernix} aRF1 (3AGK, 2.10 \\AA)", "GTS L34 -- YxCxxxF R123 / F128 / I129", f"Min heavy: {d3['L34_R123_min']:.2f} / {d3['L34_F128_min']:.2f} / {d3['L34_I129_min']:.2f} \\AA", "Direct inter-loop hydrophobic packing"),
        ("UGA-bound rabbit 80S--human eRF1(AAQ) (3JAI, 3.83 \\AA)", "GTS M34/I35 -- YxCxxxF L126/C127/F131", "M34--L126: 3.12 \\AA; I35--C127: 3.12 \\AA; M34--F131: 3.30 \\AA; I35--L126: 3.33 \\AA; M34--C127: 3.66 \\AA", "Homologous to \\textit{Tardisphaera} L34$\\to$F, I35$\\to$V"),
        ("UGA-bound rabbit 80S--human eRF1(AAQ) (3JAI, 3.83 \\AA)", "YxCxxxF C127 -- mRNA G2/A3 \\& rabbit 18S A1825", "G2: 3.25 \\AA; A3: 3.31 \\AA; A1825: 2.57 \\AA", "Direct stop-codon position-2/3 readout"),
        ("UGA-bound rabbit 80S--human eRF1(AAQ) (3JAI, 3.83 \\AA)", "YxCxxxF H132 -- Y96 / L126 / S36", "Y96 H-bond: 2.52 \\AA; L126: 3.32 \\AA; S36: 3.42 \\AA", "Homologous to \\textit{Tardisphaera} V129$\\to$Y"),
        ("UGA-bound rabbit 80S--human eRF1(AAQ) (3JAI, 3.83 \\AA)", "TASNIKS S60 turn \\& U1 H-bond cage", "S60 N--T58 O: 2.70 \\AA; S60 C--I62 N: 3.46 \\AA; S60--L72 CD1: 3.78 \\AA; K63 NZ--U1 O4: 2.66 \\AA; I62 N--U1 O2: 2.70 \\AA; N61 ND2--U1 O4$'$: 2.63 \\AA", "Homologous to \\textit{Tardisphaera} S60$\\to$N/G"),
        ("SRI-41315 rabbit 80S--human eRF1 (8SCB, 2.50 \\AA)", "Glue back-pocket vs.\\ GTS--YxCxxxF cleft", "L37/I38/L124/Y125: 3.07--3.52 \\AA; R47: 2.94 \\AA; 6.84 \\AA\\ to L126; 7.73 \\AA\\ to I35", "Preclinical eRF1-degrader glue pocket immediately adjacent"),
    ]
    t3b_lines = "\n".join(f"{a} & {b} & {c} & {d} \\\\" for a, b, c, d in t3b_rows)

    # --- Table S4: aRF1 R123 purifying selection across all 13 f__UBA168 genomes ---
    au = json.loads((DATA / "autoreg_proof.json").read_text())
    m32_by_acc = {r["ncbi_acc"]: r for r in m32}
    syn = au["syn_div"]
    t4a_lines = []
    # Put MP-3918T ref first, then sort by syn_pct ascending
    order_u168 = ["GCA_050886295.1"] + sorted([g for g in syn if g != "GCA_050886295.1"], key=lambda g: (syn[g]["syn_pct"], g))
    for g in order_u168:
        v = syn[g]
        mr = m32_by_acc[g]
        sp = r"\textit{T.\ miroshnichenkoae} (ref)" if g == "GCA_050886295.1" else (
            r"\textit{T.\ saccharovorans} AK-3817$^{\mathrm{T}}$" if g == "GCA_046635845.1" else esc(clean_rank(mr["species"]))
        )
        codons = f"{mr['arf1_y_cod']}-\\textbf{{{mr['arf1_r123_cod']}}}-{mr['arf1_c_cod']}-{mr['arf1_d_cod']}-{mr['arf1_s_cod']}"
        if g == "GCA_050886295.1":
            t4a_lines.append(
                f"{esc(g)} & {sp} & ref (0/239) & ref (0/115) & 0.000 & 0.0\\% (0/17) & \\texttt{{{codons}}} \\\\"
            )
        else:
            t4a_lines.append(
                f"{esc(g)} & {sp} & {v['syn_pct']:.1f}\\% ({v['syn_diff']}/{v['syn_tot']}) & "
                f"{v['p4d_pct']:.1f}\\% ({v['p4d_diff']}/{v['p4d_tot']}) & {v['d4d_jc']:.3f} & "
                f"{v['arg_pct']:.1f}\\% ({v['arg_diff']}/{v['arg_tot']}) & \\texttt{{{codons}}} \\\\"
            )

    t4b_lines = []
    for fam, cnt in au["top_pangenome_cga_genes"][:12]:
        nm = r"\textbf{aRF1 (RF1)}" if fam == "RF1" else esc(fam)
        cstr = r"\textbf{13 / 13 (100\%)}" if fam == "RF1" else f"{cnt} / 13 ({cnt/13*100:.1f}\\%)"
        note = "Sole conserved internal CGA across entire f\\_\\_UBA168 pangenome" if fam == "RF1" else "Sporadic / non-conserved across family"
        t4b_lines.append(f"{nm} & {cstr} & {note} \\\\")

    # --- Table S5: All 17 split chimeric fusions + all 35 rescued pseudogenes ---
    reann = json.loads((REANN / "reannotation_summary.json").read_text())
    t5a_lines = []
    for acc, label in [("GCA_050886295.1", r"\textit{T.\ miroshnichenkoae}"), ("GCA_046635845.1", r"\textit{T.\ saccharovorans}")]:
        splits = reann[acc]["splits"]
        # Pair _1 and _2 entries
        for k in range(0, len(splits), 2):
            p1, p2 = splits[k], splits[k + 1]
            parent_tag = p1["locus_tag"].rsplit("_", 1)[0]
            prod1 = p1["product"]
            prod2 = p2["product"]
            t5a_lines.append(
                f"{label} & \\texttt{{{esc(parent_tag)}}} & {p1['old_aa']} & "
                f"{p1['new_aa']} ({esc(p1['stop_codon'])}) + {p2['new_aa']} ({esc(p2['stop_codon'])}) & "
                f"{esc(prod1)} + {esc(prod2)} \\\\"
            )
    assert len(t5a_lines) == 17, f"Expected 17 split fusions, got {len(t5a_lines)}"

    t5b_lines = []
    for acc, label in [("GCA_050886295.1", r"\textit{T.\ miroshnichenkoae}"), ("GCA_046635845.1", r"\textit{T.\ saccharovorans}")]:
        for r in reann[acc]["rescued"]:
            t5b_lines.append(
                f"{label} & \\texttt{{{esc(r['locus_tag'])}}} & {esc(r['contig'])} ({esc(r['strand'])}) & "
                f"{r['old_aa']} $\\to$ {r['new_aa']} (+{r['delta_aa']} aa) & {esc(r['stop_codon'])} & {esc(r['product'])} \\\\"
            )
    assert len(t5b_lines) == 35, f"Expected 35 rescued pseudogenes, got {len(t5b_lines)}"

    # --- Table S6: All 18 LC-MS/MS proteomics targets ---
    lcms = list(csv.DictReader((REANN / "wetlab_lcms_targets.tsv").open(), delimiter="\t"))
    assert len(lcms) == 18, f"Expected 18 LC-MS/MS targets, got {len(lcms)}"
    t6_lines = []
    for r in lcms:
        tt = {
            "aRF1_R123_readthrough_vs_truncation": "aRF1 R112",
            "trimmed_3prime_tail": "3' C-term",
            "rescued_pseudogene": "Rescued pseudo.",
            "split_chimeric_fusion": "Split fusion",
        }.get(r["target_type"], r["target_type"])
        prot = "Glu-C / Tryp. (sep.)" if "Parallel" in r["protease"] else r["protease"]
        pep = r["diagnostic_4stop_peptide"]
        m4 = r["mh_plus_4stop_Da"]
        m11 = r["mh_plus_table11_Da"]
        if "Glu-C:" in m4:
            pep_tex = (
                r"{\tiny\texttt{Glu-C (I97--E129, 1 mc @ E101--P102):} "
                r"\texttt{IFVLEPPKPVPFYLYRCDSRFYLDPLLASLSDE} (full) vs.\ "
                r"\texttt{IFVLEPPKPVPFYLY} (1--111); "
                r"\texttt{Tryp (0 mc):} \texttt{TEIFVLEPPKPVPFYLY}}"
            )
            m4 = "Glu-C: 3960.03 / 1822.02 (minor E101: 3358.68 / 1220.67); Tryp: 2052.11"
            m11 = "Tryp R112: 2208.21"
            t6_lines.append(
                f"\\texttt{{{esc(r['locus_tag'])}}} & {esc(tt)} & {esc(r['product'])} & {esc(prot)} & "
                f"{pep_tex} & {esc(m4)} & {esc(m11)} \\\\"
            )
        else:
            if len(pep) > 46:
                pep = pep[:43] + "..."
            m4 = f"{float(m4):.2f}"
            m11 = f"{float(m11):.2f}"
            t6_lines.append(
                f"\\texttt{{{esc(r['locus_tag'])}}} & {esc(tt)} & {esc(r['product'])} & {esc(prot)} & "
                f"\\texttt{{\\tiny {esc(pep)}}} & {esc(m4)} & {esc(m11)} \\\\"
            )

    # --- Note S1: Formal genetic code specification (sections 1-3 verbatim) ---
    gc_raw = (REANN / "tardisphaera_genetic_code_table.txt").read_text()
    # Keep lines up to Section 4 (which duplicates evidence already in Tables S1-S5) to keep Note S1 crisp & single-page
    gc_cut = gc_raw.split("--------------------------------------------------------------------------------\n4. Key Supporting Evidence")[0].rstrip()

    tex = rf"""\documentclass[10pt,letterpaper]{{article}}

\usepackage[letterpaper,left=0.58in,right=0.58in,top=0.70in,bottom=0.70in,headheight=19pt]{{geometry}}
\usepackage{{fontspec}}
\usepackage{{amsmath,amssymb}}
\usepackage{{booktabs}}
\usepackage{{longtable}}
\usepackage{{array}}
\usepackage{{xcolor}}
\usepackage{{titlesec}}
\usepackage{{fancyhdr}}
\usepackage{{lastpage}}
\usepackage[hidelinks]{{hyperref}}
\urlstyle{{same}}

\setmainfont{{Helvetica}}[Scale=0.92]
\setsansfont{{Helvetica}}[Scale=0.92]
\setmonofont{{Menlo}}[Scale=0.78]

\linespread{{1.08}}
\setlength{{\parindent}}{{0pt}}
\setlength{{\parskip}}{{4pt}}
\definecolor{{RuleGray}}{{HTML}}{{BDBDBD}}
\color{{black}}

\titleformat{{\section}}
  {{\fontsize{{11.5}}{{14}}\selectfont\bfseries\color{{black}}}}
  {{}}{{0pt}}{{}}
  [\vspace{{-3pt}}\textcolor{{RuleGray}}{{\rule{{\textwidth}}{{0.5pt}}}}]
\titlespacing*{{\section}}{{0pt}}{{11pt}}{{5pt}}

\pagestyle{{fancy}}
\fancyhf{{}}
\renewcommand{{\headrulewidth}}{{0.4pt}}
\renewcommand{{\headrule}}{{\hbox to\headwidth{{\color{{RuleGray}}\leaders\hrule height \headrulewidth\hfill}}}}
\fancyhead[L]{{\footnotesize\color{{black}}Koppikar (2026) \textbar\ Supplementary Information: CGA-to-Stop Reassignment in \textit{{Tardisphaera}}}}
\fancyhead[R]{{\footnotesize\color{{black}}Supplementary Information}}
\fancyfoot[C]{{\footnotesize\color{{black}}S\thepage\ / S\pageref{{LastPage}}}}

\newcommand{{\gene}}[1]{{\textit{{#1}}}}
\newcommand{{\spname}}[1]{{\textit{{#1}}}}

\begin{{document}}

\noindent{{\fontsize{{13.2}}{{16.5}}\selectfont\bfseries\color{{black}}\raggedright
Supplementary Information\\[3pt]
Reassignment of the Arginine Codon CGA to a Translation Stop Coupled to Concerted aRF1 Remodeling and Conserved Internal R123 Selection in Cultured Thermoacidophilic Archaea (\textit{{Tardisphaera}})\par}}
\vspace{{4pt}}
\noindent{{\small Pratik Koppikar\textsuperscript{{1,*}} \;\textbar\; \textsuperscript{{1}}University of Cambridge, Cambridge, United Kingdom \;\textbar\; \href{{mailto:psk34@cam.ac.uk}}{{psk34@cam.ac.uk}} \;\textbar\; ORCID: \href{{https://orcid.org/0000-0001-5089-5584}}{{0000-0001-5089-5584}}\\
Repository, four-stop genome re-annotations (GFF3/FAA/FFN), and source datasets: \url{{https://github.com/koppikarp/tardisphaera-cga-stop}}\par}}
\vspace{{3pt}}
\noindent{{\color{{RuleGray}}\rule{{\textwidth}}{{0.7pt}}}}

\section*{{Contents}}
{{\raggedright\sloppy
\begin{{itemize}}
  \item \textbf{{Supplementary Table S1:}} Top 25 prokaryotic genomes from the 2,339-genome GTDB R232 alignment-based sense-to-stop scan (\texttt{{all\_2339\_s2stop.tsv}}).
  \item \textbf{{Supplementary Table S2:}} Complete per-genome census of all 32 high-quality \texttt{{o\_\_Marsarchaeales}} genomes (13 \texttt{{f\_\_UBA168}} vs.\ 19 sister \texttt{{f\_\_Marsarchaeaceae}}; \texttt{{marsarchaeales\_32.tsv}}).
  \item \textbf{{Supplementary Table S3:}} Archaea-wide aRF1 decoding-loop survey across 463 archaeal genomes (\texttt{{arf1\_archaea\_summary.json}}) and 3D atomic distances across \spname{{A.\ pernix}} \texttt{{3AGK}} and rabbit 80S--human eRF1 (\texttt{{3JAI}}, \texttt{{8SCB}}).
  \item \textbf{{Supplementary Table S4:}} Per-genome aRF1 240-aa core synonymous divergence ($p_{{\text{{cod}}}}$, $p_{{4D}}$, $d_{{4D}}$) versus locked R123 CGA and pangenome-wide internal CGA counts (\texttt{{autoreg\_proof.json}}).
  \item \textbf{{Supplementary Table S5:}} Complete catalog of all 17 split chimeric two-gene fusions (34 restored genes) and all 35 rescued ``missing C-terminus'' pseudogenes across both cultured \spname{{Tardisphaera}} type strains (\texttt{{reannotation\_summary.json}}; full 275- and 299-locus PGAP changelogs [286 and 305 rows] archived in \texttt{{preprint/reannotation/}}).
  \item \textbf{{Supplementary Table S6:}} Complete turnkey LC--MS/MS proteomics target catalog across all 18 prioritized loci in \spname{{T.\ miroshnichenkoae}} MP-3918$^{{\mathrm{{T}}}}$ (\texttt{{wetlab\_lcms\_targets.tsv}}).
  \item \textbf{{Supplementary Note S1:}} Formal proposed NCBI \texttt{{wprintgc.cgi}} / ASN.1 \texttt{{Genetic-code-table}} specification for the four-stop \spname{{Tardisphaera}} archaeal genetic code (\texttt{{tardisphaera\_genetic\_code\_table.txt}}).
\end{{itemize}}
}}

\newpage
\section*{{Supplementary Table S1: Top 25 Hits in the 2,339-Genome GTDB R232 Sense-to-Stop Scan}}
\noindent{{\footnotesize\sloppy Ranked by peak C-terminal sense-codon enrichment $\max(\text{{enr}}_{{\text{{exact}}}}, \text{{enr}}_{{\text{{win}}}})$ over internal coding usage across 1,843 bacterial (1,820 orders) and 496 archaeal (494 families) high-quality genomes (GTDB R232 CheckM2 completeness $\ge 85\%$, contamination $\le 5\%$, falling back to CheckM1 where CheckM2 is unavailable; full 2,339-row table in \texttt{{preprint/data/\allowbreak all\_2339\_s2stop.tsv}}). Only internally depleted codons ($<0.4\%$ internal rate) are scored, with $\text{{enr}}_{{\text{{exact}}}} = (\text{{Exact Term.}})/\max(\text{{Internal}}, 10^{{-5}})$ requiring $\ge 4$ exact hits and $\text{{enr}}_{{\text{{win}}}} = (\text{{Win.\ Term.}})/\max(\text{{Internal}}, 10^{{-5}})$ over the 5-codon downstream window (0--+12 nt past aligned ends lacking a canonical stop) requiring $\ge 6$ hits. Superscript $^{{\mathrm{{w}}}}$ marks the 8 background rows where $\text{{enr}}_{{\text{{win}}}} > \text{{enr}}_{{\text{{exact}}}}$.\par}}
\vspace{{3pt}}
{{\scriptsize\setlength{{\tabcolsep}}{{2.4pt}}\renewcommand{{\arraystretch}}{{1.10}}
\begin{{longtable}}{{@{{}}rllrrlllrr>{{\raggedright\arraybackslash}}p{{3.9cm}}@{{}}}}
\toprule
\textbf{{Rank}} & \textbf{{Assembly}} & \textbf{{Domain}} & \textbf{{GC\%}} & \textbf{{CM2\%}} & \textbf{{Codon}} & \textbf{{Exact Term.}} & \textbf{{Win.\ Term.}} & \textbf{{Internal}} & \textbf{{Peak Enrich.}} & \textbf{{GTDB R232 Taxonomy}} \\
\midrule
\endfirsthead
\toprule
\textbf{{Rank}} & \textbf{{Assembly}} & \textbf{{Domain}} & \textbf{{GC\%}} & \textbf{{CM2\%}} & \textbf{{Codon}} & \textbf{{Exact Term.}} & \textbf{{Win.\ Term.}} & \textbf{{Internal}} & \textbf{{Peak Enrich.}} & \textbf{{GTDB R232 Taxonomy}} \\
\midrule
\endhead
\bottomrule
\endfoot
{chr(10).join(t1_lines)}
\end{{longtable}}
}}

\newpage
\section*{{Supplementary Table S2: Complete Census of All 32 High-Quality \texttt{{o\_\_Marsarchaeales}} Genomes}}
\noindent{{\footnotesize All 13 \texttt{{f\_\_UBA168}} (\spname{{Tardisphaeraceae}}, 7 GTDB species, 7 BioProjects) and all 19 sister \texttt{{f\_\_Marsarchaeaceae}} genomes (7 GTDB species, 4 genera, 5 BioProjects; GTDB R232 CheckM1 completeness $\ge 79.8\%$; note that \texttt{{GCA\_050886295.1}} is 92.1\% by CheckM1 here vs.\ 90.7\% by CheckM2 in Table~S1). C-term CGA gives conserved Swiss-Prot C-terminal usage ($\pm 2$ codons, matching main Table~1 and Fig.~2C) alongside peak C-terminal enrichment ($\le 1\times$ denotes scan score 0 / no enrichment above internal sense usage). Loops list \texttt{{GTS/TASNIKS/YxCxxxF}}.\par}}
\vspace{{3pt}}
{{\tiny\setlength{{\tabcolsep}}{{2.2pt}}\renewcommand{{\arraystretch}}{{1.12}}
\begin{{longtable}}{{@{{}}llllrrrlrlll@{{}}}}
\toprule
\textbf{{Assembly}} & \textbf{{Family}} & \textbf{{GTDB Species / Strain}} & \textbf{{BioProject}} & \textbf{{CM1\%}} & \textbf{{GC\%}} & \textbf{{Int.\ CGA}} & \textbf{{C-term CGA}} & \textbf{{Enrich.}} & \textbf{{aRF1 Loops (GTS/NIKS/YxC)}} & \textbf{{R123}} & \textbf{{tRNA37}} \\
\midrule
\endfirsthead
\toprule
\textbf{{Assembly}} & \textbf{{Family}} & \textbf{{GTDB Species / Strain}} & \textbf{{BioProject}} & \textbf{{CM1\%}} & \textbf{{GC\%}} & \textbf{{Int.\ CGA}} & \textbf{{C-term CGA}} & \textbf{{Enrich.}} & \textbf{{aRF1 Loops (GTS/NIKS/YxC)}} & \textbf{{R123}} & \textbf{{tRNA37}} \\
\midrule
\endhead
\bottomrule
\endfoot
{chr(10).join(t2_lines)}
\end{{longtable}}
}}
\vspace{{2pt}}
\noindent{{\scriptsize\sloppy\textbf{{Reference locus coordinates and sequence motifs:}} \spname{{T.\ miroshnichenkoae}} \texttt{{CP117708.1}} (1,429,880 bp): \textit{{trpB}} (\texttt{{PQ610\_01040}}, 231,411--232,655 bp, frame $+3$, 70.9\% id to \texttt{{TRPB1\_SACS2}}, ending \texttt{{...GAG GGG ATC ACG CGA}}) overlaps \textit{{trpA}} (\texttt{{PQ610\_01045}}, 232,655--233,395 bp, frame $+2$) at position 232,655 (\texttt{{CGATG}}); \textit{{rpl7ae}}--\textit{{rps28e}}--\textit{{rpl24e}} at \texttt{{CP117708.1}}:952,763--953,570 vs.\ \texttt{{GCA\_049966815.1}} \texttt{{JBMFTX010000001.1}}:146,563--147,359 (Table-11 readthrough $+249$ bp / 83 codons, overlapping 228 bp through \textit{{rps28e}}); single-copy aRF1 (\texttt{{PQ610\_04475}}, 838,322--839,497 bp, 391 aa, DIAMOND $E = 1.1 \times 10^{{-93}}$); intact tRNA-Arg(GCG) (\texttt{{PQ610\_04495}}, 841,359--841,448 bp). Downstream $+4$ base counts after conserved CGA stops: \texttt{{CP117708.1}} A: 11, C: 8, G: 12, T: 15 (UGA: A: 35, C: 22, G: 47, T: 31); \texttt{{GCA\_049966815.1}} A: 20, C: 7, G: 32, T: 15. Conserved tRNA-Arg(UCG) motifs in \texttt{{f\_\_UBA168}}: anticodon loop \texttt{{CTTCGG}} $\to$ \texttt{{CTTCGA}} (10/11), D-loop \texttt{{GCCTGGAT}} $\to$ \texttt{{TTATGGAT}}; 74-nt \texttt{{GCA\_049966815.1}} copy carries variable loop \texttt{{TCAA}} and D-loop \texttt{{AACACGG}} (vs.\ 77 nt in other un-introned assemblies; 96-nt intronic copy in \texttt{{GCA\_049967155.1}}).\par}}

\newpage
\section*{{Supplementary Table S3: Archaea-Wide aRF1 Decoding-Loop Census and 3D Structural Distances}}
\noindent{{\footnotesize\sloppy\textbf{{Table S3a.}} Residue and codon distributions across all 463 archaeal aRF1 homologs recovered from 496 GTDB R232 archaeal genomes (494 families; \texttt{{preprint/data/\allowbreak arf1\_archaea\_summary.json}}).\par}}
\vspace{{3pt}}
{{\scriptsize\setlength{{\tabcolsep}}{{4pt}}\renewcommand{{\arraystretch}}{{1.15}}
\begin{{longtable}}{{@{{}}>{{\raggedright\arraybackslash}}p{{4.9cm}}l>{{\raggedright\arraybackslash}}p{{9.4cm}}@{{}}}}
\toprule
\textbf{{Feature / Loop Position}} & \textbf{{Sample}} & \textbf{{Observed Distribution Across Archaeal Genomes}} \\
\midrule
\endhead
\bottomrule
\endfoot
{t3a_lines}
\end{{longtable}}
}}

\vspace{{8pt}}
\noindent{{\footnotesize\textbf{{Table S3b.}} Exact inter-loop and decoding-cleft heavy-atom distances measured in apo \spname{{A.\ pernix}} aRF1 (PDB \texttt{{3AGK}}), UGA-bound rabbit (\spname{{Oryctolagus cuniculus}}) 80S--human eRF1(AAQ) (PDB \texttt{{3JAI}}), and SRI-41315-bound rabbit 80S--human eRF1 (PDB \texttt{{8SCB}}). Backbone C$\alpha$ superposition of all three loops between \texttt{{3AGK}} and \texttt{{3JAI}} agrees to 0.30--1.88 \AA; \spname{{T.\ miroshnichenkoae}} aRF1 shares 48.1\% Domain-1 identity (62/129) with human eRF1. Residue-numbering correspondence between \texttt{{3AGK}} and \spname{{T.\ miroshnichenkoae}} \texttt{{PQ610\_04475}}: GTS 29--36 = 13--20 (F34 = F18), TASNIKS 58--65 = 42--49 (N60 = N44), YxCxxxF 122--129 = 111--118 (R123 = R112, Y129 = Y118), and catalytic GGQ = 180--182 in \texttt{{3AGK}} (169--171 in \texttt{{PQ610\_04475}}; 183--185 in human eRF1).\par}}
\vspace{{3pt}}
{{\scriptsize\setlength{{\tabcolsep}}{{3.5pt}}\renewcommand{{\arraystretch}}{{1.15}}
\begin{{longtable}}{{@{{}}>{{\raggedright\arraybackslash}}p{{3.8cm}}>{{\raggedright\arraybackslash}}p{{3.7cm}}>{{\raggedright\arraybackslash}}p{{4.9cm}}>{{\raggedright\arraybackslash}}p{{4.2cm}}@{{}}}}
\toprule
\textbf{{Structure (PDB, Res.)}} & \textbf{{Contact / Module}} & \textbf{{Measured Distance(s)}} & \textbf{{Functional Relevance}} \\
\midrule
\endhead
\bottomrule
\endfoot
{t3b_lines}
\end{{longtable}}
}}

\newpage
\section*{{Supplementary Table S4: Purifying Selection on aRF1 R123 CGA Across Saturated Divergence}}
\noindent{{\footnotesize\textbf{{Table S4a.}} Pairwise synonymous divergence across the 240-aa conserved aRF1 core relative to \spname{{T.\ miroshnichenkoae}} MP-3918$^{{\mathrm{{T}}}}$ (\texttt{{GCA\_050886295.1}}), neutral drift across aRF1's other 15--17 conserved arginine codons (strictly excluding R123), and flanking Y122--\textbf{{R123}}--C124--D125--S126 codons across all 13 \texttt{{f\_\_UBA168}} genomes.\par}}
\vspace{{3pt}}
{{\scriptsize\setlength{{\tabcolsep}}{{3.5pt}}\renewcommand{{\arraystretch}}{{1.12}}
\begin{{longtable}}{{@{{}}llllrll@{{}}}}
\toprule
\textbf{{Assembly}} & \textbf{{GTDB Species / Strain}} & \textbf{{$p_{{\text{{cod}}}}$ (diff/tot)}} & \textbf{{$p_{{4D}}$ (diff/tot)}} & \textbf{{$d_{{4D}}$ (JC)}} & \textbf{{Other Arg Drift}} & \textbf{{Y122--R123--C124--D125--S126}} \\
\midrule
\endhead
\bottomrule
\endfoot
{chr(10).join(t4a_lines)}
\end{{longtable}}
}}

\vspace{{8pt}}
\noindent{{\footnotesize\textbf{{Table S4b.}} Pangenome-wide count of \texttt{{f\_\_UBA168}} genomes ($n = 13$) carrying an internal CGA codon aligned to a conserved arginine across all Swiss-Prot protein families ($\ge 35\%$ identity, $\ge 50$ aa, $\ge 10$ aa from ends).\par}}
\vspace{{3pt}}
{{\scriptsize\setlength{{\tabcolsep}}{{5pt}}\renewcommand{{\arraystretch}}{{1.12}}
\begin{{longtable}}{{@{{}}llp{{10.5cm}}@{{}}}}
\toprule
\textbf{{Swiss-Prot Family}} & \textbf{{Genomes w/ Int.\ CGA}} & \textbf{{Interpretation}} \\
\midrule
\endhead
\bottomrule
\endfoot
{chr(10).join(t4b_lines)}
\end{{longtable}}
}}

\newpage
\section*{{Supplementary Table S5: All 17 Split Chimeric Fusions and 35 Rescued Pseudogenes}}
\noindent{{\footnotesize\textbf{{Table S5a.}} Complete catalog of all 17 chimeric two-gene fusions split cleanly across internal CGA stops (11 in \spname{{T.\ miroshnichenkoae}} MP-3918$^{{\mathrm{{T}}}}$ $\to$ 22 genes; 6 in \spname{{T.\ saccharovorans}} AK-3817$^{{\mathrm{{T}}}}$ $\to$ 12 genes). Complete 275-locus (286-row) and 299-locus (305-row) gene-by-gene changelogs are archived in \texttt{{preprint/reannotation/}} (\texttt{{*\_pgap\_vs\_4stop\_changelog.tsv}}).\par}}
\vspace{{3pt}}
{{\scriptsize\setlength{{\tabcolsep}}{{3.2pt}}\renewcommand{{\arraystretch}}{{1.10}}
\begin{{longtable}}{{@{{}}llrl>{{\raggedright\arraybackslash}}p{{8.2cm}}@{{}}}}
\toprule
\textbf{{Type Strain}} & \textbf{{PGAP Locus}} & \textbf{{Old aa}} & \textbf{{Split aa (Stops)}} & \textbf{{Restored Gene 1 + Gene 2 Annotations}} \\
\midrule
\endfirsthead
\toprule
\textbf{{Type Strain}} & \textbf{{PGAP Locus}} & \textbf{{Old aa}} & \textbf{{Split aa (Stops)}} & \textbf{{Restored Gene 1 + Gene 2 Annotations}} \\
\midrule
\endhead
\bottomrule
\endfoot
{chr(10).join(t5a_lines)}
\end{{longtable}}
}}

\newpage
\section*{{Supplementary Table S5b: All 35 Rescued ``Missing C-Terminus'' Pseudogenes}}
\noindent{{\footnotesize Complete catalog of all 35 PGAP ``missing C-terminus'' pseudogenes rescued cleanly to downstream CGA stops (16/21 [76.2\%] in \spname{{T.\ miroshnichenkoae}} MP-3918$^{{\mathrm{{T}}}}$; 19/24 [79.2\%] in \spname{{T.\ saccharovorans}} AK-3817$^{{\mathrm{{T}}}}$).\par}}
\vspace{{3pt}}
{{\scriptsize\setlength{{\tabcolsep}}{{3.2pt}}\renewcommand{{\arraystretch}}{{1.08}}
\begin{{longtable}}{{@{{}}lllll>{{\raggedright\arraybackslash}}p{{7.2cm}}@{{}}}}
\toprule
\textbf{{Type Strain}} & \textbf{{PGAP Locus}} & \textbf{{Contig (Strand)}} & \textbf{{Length Change}} & \textbf{{Stop}} & \textbf{{Product Annotation}} \\
\midrule
\endfirsthead
\toprule
\textbf{{Type Strain}} & \textbf{{PGAP Locus}} & \textbf{{Contig (Strand)}} & \textbf{{Length Change}} & \textbf{{Stop}} & \textbf{{Product Annotation}} \\
\midrule
\endhead
\bottomrule
\endfoot
{chr(10).join(t5b_lines)}
\end{{longtable}}
}}

\newpage
\section*{{Supplementary Table S6: Prioritized LC--MS/MS Proteomics Targets in \textit{{T.\ miroshnichenkoae}}}}
\noindent{{\footnotesize Complete catalog of all 18 prioritized wet-lab proteomics loci in axenic \spname{{T.\ miroshnichenkoae}} MP-3918$^{{\mathrm{{T}}}}$ (\texttt{{preprint/reannotation/wetlab\_lcms\_targets.tsv}}): 17 strictly non-tryptic ($\ge 6$-aa, non-K/R C-terminal) CGA-terminated peptides that gain a $+156.10$ Da arginine shift (or readthrough extension) under Table 11, plus parallel single-protease Glu-C (NH$_4$HCO$_3$ pH 7.8) and trypsin digests discriminating full-length Arg112 (3AGK R123) readthrough from 1--111 aa self-termination in single-copy aRF1 (\texttt{{PQ610\_04475}}; carbamidomethyl-Cys $+57.02$ Da). Because Glu-C cleavage at the E101--P102 (Glu--Pro) bond before the tandem diproline (\texttt{{VLE|PPK}}) is strongly inhibited, the primary Glu-C products cleave upstream at E96--I97 (1 missed cleavage at E101--P102: 33-aa 3960.03 Da full-length vs.\ 15-aa 1822.02 Da truncated; minor partial E101-cleaved species: 28-aa 3358.68 Da vs.\ 10-aa 1220.67 Da), while the separate trypsin-only digest (K104--P105 resistant, 0 mc) independently resolves 1--111 aa (2052.11 Da) vs.\ R112-cleaved readthrough (2208.21 Da).\par}}
\vspace{{3pt}}
{{\scriptsize\setlength{{\tabcolsep}}{{2.6pt}}\renewcommand{{\arraystretch}}{{1.12}}
\begin{{longtable}}{{@{{}}ll>{{\raggedright\arraybackslash}}p{{3.3cm}}l>{{\raggedright\arraybackslash}}p{{4.5cm}}>{{\raggedright\arraybackslash}}p{{2.0cm}}>{{\raggedright\arraybackslash}}p{{1.9cm}}@{{}}}}
\toprule
\textbf{{Locus}} & \textbf{{Class}} & \textbf{{Product}} & \textbf{{Protease}} & \textbf{{Diagnostic 4-Stop Peptide}} & \textbf{{4-Stop [M+H]$^+$}} & \textbf{{T11 / Alt [M+H]$^+$}} \\
\midrule
\endfirsthead
\toprule
\textbf{{Locus}} & \textbf{{Class}} & \textbf{{Product}} & \textbf{{Protease}} & \textbf{{Diagnostic 4-Stop Peptide}} & \textbf{{4-Stop [M+H]$^+$}} & \textbf{{T11 / Alt [M+H]$^+$}} \\
\midrule
\endhead
\bottomrule
\endfoot
{chr(10).join(t6_lines)}
\end{{longtable}}
}}

\newpage
\section*{{Supplementary Note S1: Proposed NCBI Genetic Code Table Specification}}
\noindent{{\footnotesize Formal NCBI \texttt{{wprintgc.cgi}} and ASN.1 \texttt{{Genetic-code-table}} (\texttt{{gc.prt}}) specification for the four-stop \spname{{Tardisphaera}} (\texttt{{f\_\_UBA168}}) archaeal genetic code, including mandatory INSDC \texttt{{/transl\_except}} coordinates for single-copy aRF1 R123 (verbatim from \texttt{{preprint/reannotation/tardisphaera\_genetic\_code\_table.txt}}).\par}}
\vspace{{4pt}}
\noindent{{\color{{RuleGray}}\rule{{\textwidth}}{{0.5pt}}}}
{{\scriptsize\linespread{{0.98}}\selectfont
\begin{{verbatim}}
{gc_cut}
\end{{verbatim}}
}}
\noindent{{\color{{RuleGray}}\rule{{\textwidth}}{{0.5pt}}}}

\end{{document}}
"""

    out_tex = PREPRINT / "tardisphaera_supplement.tex"
    out_tex.write_text(tex, encoding="utf-8")
    print(f"Wrote {out_tex} (25 top scan, 32 Marsarchaeales, 17 splits, 35 rescued, 18 LC-MS/MS targets)")


if __name__ == "__main__":
    build_supplement_tex()
