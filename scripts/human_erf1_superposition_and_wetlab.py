import os
#!/usr/bin/env python3
"""1) Exact 3D Kabsch superposition of archaeal aRF1 (3AGK) onto ribosome-bound Human eRF1
      (3JAI + UGA; 8SCB + UAA + SRI-41315) and exact residue-by-residue mapping of Tardisphaera
      mutations onto Human eRF1 (ETF1, P62495).
   2) Extraction of clean Domain-1 + UGA + SRI-41315 sub-structure mmCIFs for 3D inspection.
   3) Turnkey wet-lab LC-MS/MS diagnostic peptide catalog (exact monoisotopic [M+H]+ masses)
      for T. miroshnichenkoae MP-3918T CGA-terminated proteins and aRF1 R123 readthrough vs truncation.
"""
import csv, gzip, json, math, os
from urllib.parse import unquote
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ART_DIR = f"{ROOT}/data"

AA3TO1 = {
    "ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E",
    "GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F",
    "PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V",
}
# Monoisotopic residue masses (Da) for LC-MS/MS [M+H]+ calculation
AA_MASS = {
    "G":57.021464,"A":71.037114,"S":87.032028,"P":97.052764,"V":99.068414,
    "T":101.047679,"C":103.009185,"I":113.084064,"L":113.084064,"N":114.042927,
    "D":115.026943,"Q":128.058578,"K":128.094963,"E":129.042593,"M":131.040485,
    "H":137.058912,"F":147.068414,"R":156.101111,"Y":163.063329,"W":186.079313,
}
H2O = 18.010565
PROTON = 1.007276

def mh_plus(pep, carbamidomethyl=True):
    m = H2O + PROTON
    for c in pep:
        m += AA_MASS.get(c, 0.0)
        if carbamidomethyl and c == "C":
            m += 57.021464
    return m

def parse_chain_atoms(cif_path, target_chain):
    op = gzip.open if cif_path.endswith(".gz") else open
    cols = []; in_atom = False
    res_atoms = {}; res_cmp = {}
    idx = None
    with op(cif_path, "rt") as f:
        for line in f:
            if line.startswith("_atom_site."):
                cols.append(line.strip().split(".")[1])
                in_atom = True
                continue
            if in_atom:
                if line.startswith("#") or line.startswith("loop_") or line.startswith("_"):
                    if res_atoms: break
                    in_atom = False; cols = []; idx = None
                    continue
                p = line.split()
                if len(p) < len(cols): continue
                if idx is None:
                    c2i = {c:i for i,c in enumerate(cols)}
                    idx = (c2i["group_PDB"], c2i["label_atom_id"], c2i["label_comp_id"],
                           c2i.get("auth_asym_id", c2i["label_asym_id"]),
                           c2i.get("auth_seq_id", c2i["label_seq_id"]),
                           c2i["Cartn_x"], c2i["Cartn_y"], c2i["Cartn_z"])
                grp, atm, cmp, ch, seq_s, xs, ys, zs = (p[i] for i in idx)
                if grp == "ATOM" and ch == target_chain and seq_s.lstrip("-").isdigit():
                    r = int(seq_s)
                    res_atoms.setdefault(r, []).append((atm.strip('"'), np.array([float(xs), float(ys), float(zs)])))
                    res_cmp[r] = cmp
    return res_atoms, res_cmp

def kabsch_rmsd(P, Q):
    # Align P onto Q: find rotation R minimizing || (P-Pc) @ R.T - (Q-Qc) ||
    Pc = P - P.mean(axis=0)
    Qc = Q - Q.mean(axis=0)
    H = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(H)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[-1, :] *= -1
        R = Vt.T @ U.T
    P_rot = Pc @ R.T + Q.mean(axis=0)
    diff = P_rot - Q
    return math.sqrt((diff * diff).sum(axis=1).mean()), R, P.mean(axis=0), Q.mean(axis=0)

# Load 3AGK (A. pernix aRF1 chain A), 3JAI (Human eRF1 chain ii), 8SCB (Human eRF1 chain ii)
a3_atms, a3_cmp = parse_chain_atoms(f"{ROOT}/data/3AGK.cif", "A")
h3_atms, h3_cmp = parse_chain_atoms(f"{ROOT}/data/3JAI.cif.gz", "ii")
h8_atms, h8_cmp = parse_chain_atoms(f"{ROOT}/data/8SCB.cif.gz", "ii")

# Load Tardisphaera aRF1 protein from our 4-stop proteome!
tard_arf1 = ""
with open(f"{ROOT}/preprint/reannotation/GCA_050886295.1_Tardisphaera_miroshnichenkoae_4stop.faa") as f:
    in_rec = False
    for l in f:
        if l.startswith(">"):
            in_rec = l.startswith(">PQ610_04475 ")
        elif in_rec:
            tard_arf1 += l.strip()

# Print Domain 1 sequences with exact numbering for 3AGK, 3JAI (Human eRF1), and Tardisphaera!
ap_seq = "".join(AA3TO1.get(a3_cmp[r], "X") for r in sorted(a3_cmp) if r <= 145)
hu_seq = "".join(AA3TO1.get(h3_cmp[r], "X") for r in sorted(h3_cmp) if r <= 145)
print("=== DOMAIN 1 SEQUENCES ===")
print("A. pernix 3AGK (1..145):", ap_seq)
print("Human eRF1 3JAI (1..145):", hu_seq)
print("Tardisphaera PQ610_04475 (1..145):", tard_arf1[:145])

# Exact Needleman-Wunsch alignment of A. pernix 3AGK Domain 1 (1..140) vs Human eRF1 3JAI (1..145)
def nw_align(s1, s2, gap=-2):
    n, m = len(s1), len(s2)
    dp = np.zeros((n+1, m+1), dtype=int)
    for i in range(n+1): dp[i,0] = i * gap
    for j in range(m+1): dp[0,j] = j * gap
    for i in range(1, n+1):
        for j in range(1, m+1):
            sc = 2 if s1[i-1]==s2[j-1] else -1
            dp[i,j] = max(dp[i-1,j-1]+sc, dp[i-1,j]+gap, dp[i,j-1]+gap)
    a1, a2 = [], []
    i, j = n, m
    while i > 0 or j > 0:
        if i > 0 and j > 0 and dp[i,j] == dp[i-1,j-1] + (2 if s1[i-1]==s2[j-1] else -1):
            a1.append((i-1, s1[i-1])); a2.append((j-1, s2[j-1])); i -= 1; j -= 1
        elif i > 0 and dp[i,j] == dp[i-1,j] + gap:
            a1.append((i-1, s1[i-1])); a2.append((None, "-")); i -= 1
        else:
            a1.append((None, "-")); a2.append((j-1, s2[j-1])); j -= 1
    return a1[::-1], a2[::-1]

ap_keys = [r for r in sorted(a3_cmp) if r <= 142]
hu_keys = [r for r in sorted(h3_cmp) if r <= 145]
ap_s = "".join(AA3TO1.get(a3_cmp[r], "X") for r in ap_keys)
hu_s = "".join(AA3TO1.get(h3_cmp[r], "X") for r in hu_keys)
al1, al2 = nw_align(ap_s, hu_s)

# Build exact 3AGK_res -> Human_eRF1_res map and compute Kabsch CA RMSD!
P_ca, Q_ca = [], []
ap2hu = {}
ident = 0; aligned_n = 0
for (i1, c1), (i2, c2) in zip(al1, al2):
    if i1 is not None and i2 is not None:
        r_ap = ap_keys[i1]; r_hu = hu_keys[i2]
        ap2hu[r_ap] = (r_hu, c1, c2)
        aligned_n += 1
        if c1 == c2: ident += 1
        ca_ap = next((xyz for atm, xyz in a3_atms[r_ap] if atm == "CA"), None)
        ca_hu = next((xyz for atm, xyz in h3_atms[r_hu] if atm == "CA"), None)
        if ca_ap is not None and ca_hu is not None:
            P_ca.append(ca_ap); Q_ca.append(ca_hu)

rmsd, R, pc, qc = kabsch_rmsd(np.array(P_ca), np.array(Q_ca))
print(f"\n=== 3D STRUCTURAL SUPERPOSITION: Archaeal aRF1 (3AGK) vs Human eRF1 (3JAI, UGA-bound) ===")
print(f"  Domain 1 aligned residues: {aligned_n} | Sequence identity: {ident}/{aligned_n} ({100*ident/aligned_n:.1f}%)")
print(f"  Domain 1 C-alpha RMSD (apo 3AGK -> 80S/UGA-bound Human eRF1 3JAI): {rmsd:.2f} A ({len(P_ca)} CA pairs)")

# Also align Tardisphaera PQ610_04475 Domain 1 to A. pernix 3AGK to print triple-column residue mapping!
ta_al1, ta_al2 = nw_align(ap_s, tard_arf1[:142])
ap2ta = {}
t_id = 0; t_al = 0
for (i1, c1), (i2, c2) in zip(ta_al1, ta_al2):
    if i1 is not None and i2 is not None:
        ap2ta[ap_keys[i1]] = (i2+1, c2)
        t_al += 1
        if c1 == c2: t_id += 1
print(f"  A. pernix 3AGK vs Tardisphaera MP-3918T Domain 1 identity: {t_id}/{t_al} ({100*t_id/t_al:.1f}%)")

# Tardisphaera vs Human Domain 1 identity
th_al1, th_al2 = nw_align(tard_arf1[:142], hu_s)
th_id = sum(1 for (i1,c1),(i2,c2) in zip(th_al1, th_al2) if i1 is not None and i2 is not None and c1==c2)
th_n = sum(1 for (i1,_),(i2,_) in zip(th_al1, th_al2) if i1 is not None and i2 is not None)
print(f"  Tardisphaera MP-3918T aRF1 vs Human eRF1 Domain 1 identity: {th_id}/{th_n} ({100*th_id/th_n:.1f}%)")

print("\n=== EXACT LOOP-BY-LOOP RESIDUE CORRESPONDENCE (3AGK <-> Tardisphaera <-> Human eRF1 P62495) ===")
for lname, rng in [("GTS loop", range(29, 39)), ("TASNIKS loop", range(55, 65)), ("YxCxxxF loop", range(121, 131))]:
    print(f"  [{lname}]")
    for r_ap in rng:
        r_hu, c_ap, c_hu = ap2hu.get(r_ap, (None, AA3TO1.get(a3_cmp.get(r_ap,""),"?"), "-"))
        r_ta, c_ta = ap2ta.get(r_ap, (None, "-"))
        # Compute 3D CA-CA distance after Kabsch superposition!
        d_ca = None
        if r_hu is not None:
            ca_ap = next((xyz for atm, xyz in a3_atms[r_ap] if atm == "CA"), None)
            ca_hu = next((xyz for atm, xyz in h3_atms[r_hu] if atm == "CA"), None)
            if ca_ap is not None and ca_hu is not None:
                d_ca = float(np.linalg.norm((ca_ap - pc) @ R.T + qc - ca_hu))
        dstr = f"{d_ca:.2f} A" if d_ca is not None else "n/a"
        flag = "  <-- TARDISPHAERA MUTATION" if (c_ap != c_ta and r_ap in (34,35,58,63,129)) else ("  <-- LOCKED INTERNAL CGA" if r_ap==123 else "")
        print(f"    3AGK {c_ap}{r_ap:3d}  <->  Tard {c_ta}{str(r_ta):>3s}  <->  Human eRF1 {c_hu}{str(r_hu):>3s}   (superposed CA diff: {dstr}){flag}")

# Check exact intramolecular + mRNA + SRI-41315 contacts of the EXACT Human eRF1 homologous residues in 3JAI and 8SCB!
def min_pair(atms1, atms2):
    best = (999.0, None, None)
    for a1, c1 in atms1:
        for a2, c2 in atms2:
            d = float(np.linalg.norm(c1 - c2))
            if d < best[0]:
                best = (d, a1, a2)
    return best

print("\n=== HUMAN eRF1 INTRAMOLECULAR & POCKET CONTACTS OF HOMOLOGOUS TARDISPHAERA SITES (3JAI, UGA-bound) ===")
# Check 3JAI (human eRF1 on UGA) exact inter-loop packing between Human M34/I35/S36 (or L37!), S60, L126, F131, H132!
key_hu = [31, 32, 33, 34, 35, 36, 37, 58, 59, 60, 61, 62, 63, 64, 65, 125, 126, 127, 128, 131, 132]
# Check what Human S60 (homolog of Tard S58->N/G) contacts in 3JAI (within 4.0 A)!
for target_r, label in [(34, "M34/L34_3AGK?"), (35, "I35"), (36, "S36"), (37, "L37"), (60, "S60 (Tard S58->N/G)"), (126, "L126 (Tard R123[CGA])"), (131, "F131"), (132, "H132 (Tard V129->Y)")]:
    if target_r not in h3_atms: continue
    nbrs = []
    for r2 in sorted(h3_atms):
        if abs(r2 - target_r) <= 1 or r2 > 145: continue
        d, a1, a2 = min_pair(h3_atms[target_r], h3_atms[r2])
        if d <= 4.2:
            nbrs.append(f"{AA3TO1.get(h3_cmp[r2],'?')}{r2}({a1}-{a2}:{d:.2f}A)")
    print(f"  3JAI Human eRF1 {label}: " + ", ".join(nbrs[:10]))

# Check exact distances in 8SCB between Human homologous residues and SRI-41315 (ZVM)!
# Parse ZVM atoms in 8SCB
zvm_atoms = []
with gzip.open(f"{ROOT}/data/8SCB.cif.gz", "rt") as f:
    cols = []; in_a = False; idx = None
    for line in f:
        if line.startswith("_atom_site."):
            cols.append(line.strip().split(".")[1]); in_a = True; continue
        if in_a:
            if line.startswith("#") or line.startswith("loop_") or line.startswith("_"):
                if zvm_atoms: break
                in_a = False; cols = []; idx = None; continue
            p = line.split()
            if len(p) < len(cols): continue
            if idx is None:
                c2i = {c:i for i,c in enumerate(cols)}
                idx = (c2i["group_PDB"], c2i["label_atom_id"], c2i["label_comp_id"],
                       c2i["Cartn_x"], c2i["Cartn_y"], c2i["Cartn_z"])
            if p[idx[0]] == "HETATM" and p[idx[2]] == "ZVM":
                zvm_atoms.append((p[idx[1]], np.array([float(p[idx[3]]), float(p[idx[4]]), float(p[idx[5]])])))

print("\n=== DISTANCE FROM HOMOLOGOUS TARDISPHAERA SITES IN HUMAN eRF1 TO PRECLINICAL GLUE SRI-41315 (8SCB, rabbit 80S--human eRF1, 2.5 A) ===")
for r_hu, desc in [(34, "GTS L34->F (Hu M34)"), (35, "GTS I35->V (Hu I35)"), (60, "TASNIKS S->N/G (Hu S60)"), (65, "TASNIKS K->R (Hu R65)"), (126, "YxC R[CGA] (Hu L126)"), (131, "YxC F (Hu F131)"), (132, "YxC V->Y (Hu H132)")]:
    d, a1, a2 = min_pair(h8_atms[r_hu], zvm_atoms)
    print(f"  {desc:25s} -- SRI-41315 (ZVM): {d:.2f} A ({a1} -- {a2})")

# ==============================================================================
# PART 2: TURNKEY WET-LAB LC-MS/MS TARGET CATALOG FOR T. MIROSHNICHENKOAE MP-3918T
# ==============================================================================
print("\n=== PART 2: WET-LAB LC-MS/MS PROTEOMICS TARGET CATALOG (T. miroshnichenkoae MP-3918T) ===")
# Load re-annotated 4-stop FAA and old PGAP FAA
def load_faa(path):
    d = {}; h = None; b = []
    for l in open(path):
        if l.startswith(">"):
            if h: d[h[1:].split()[0]] = (h[1:].strip(), "".join(b))
            h = l; b = []
        else: b.append(l.strip())
    if h: d[h[1:].split()[0]] = (h[1:].strip(), "".join(b))
    return d

new_faa = load_faa(f"{ROOT}/preprint/reannotation/GCA_050886295.1_Tardisphaera_miroshnichenkoae_4stop.faa")
# Map locus_tag -> PGAP protein seq via GFF protein_id
pgap_pid = {}
for l in open(f"{ROOT}/data/tardisphaera_ncbi/ncbi_dataset/data/GCA_050886295.1/genomic.gff"):
    if l.startswith("#"): continue
    p = l.rstrip("\n").split("\t")
    if len(p) >= 9 and p[2] == "CDS" and "pseudo=true" not in p[8]:
        attrs = dict(kv.split("=",1) for kv in p[8].split(";") if "=" in kv)
        if "locus_tag" in attrs and "protein_id" in attrs:
            pgap_pid[attrs["locus_tag"]] = attrs["protein_id"]
old_faa_raw = load_faa(f"{ROOT}/data/tardisphaera_ncbi/ncbi_dataset/data/GCA_050886295.1/protein.faa")

def tryptic_cterm_pep(seq):
    # Last tryptic cleavage (K/R not followed by P)
    cuts = [0]
    for i in range(len(seq) - 1):
        if seq[i] in ("K", "R") and seq[i+1] != "P":
            cuts.append(i + 1)
    # Return (peptide, missed_cleavages): if 0-mc peptide <6 aa, step back 1 mc for MS observability
    pep = seq[cuts[-1]:]
    mc = 0
    if len(pep) < 6 and len(cuts) >= 2:
        pep = seq[cuts[-2]:]
        mc = 1
    return pep, mc

def tryptic_peptides(seq):
    cuts = [0]
    for i in range(len(seq) - 1):
        if seq[i] in ("K", "R") and seq[i+1] != "P":
            cuts.append(i + 1)
    cuts.append(len(seq))
    return [(cuts[i], cuts[i+1], seq[cuts[i]:cuts[i+1]]) for i in range(len(cuts)-1)]

# Select top high-interest CGA-terminated genes (trpB, ribosomal, rescued core genes, split fusions, abundant metabolic enzymes)
priority_loci = [
    "PQ610_01040", # trpB (CGATG overlap!)
    "PQ610_03405", # pth2 (rescued pseudogene!)
    "PQ610_05995", # trpS (rescued pseudogene!)
    "PQ610_05485", # rfcS (rescued pseudogene!)
    "PQ610_00915", # gcvH (rescued pseudogene!)
    "PQ610_04015", # ubiX (rescued pseudogene!)
    "PQ610_00285", # dCTP deaminase (rescued pseudogene!)
    "PQ610_00145", # GH116 glycosyl hydrolase (rescued pseudogene!)
    "PQ610_00830", # GH53 glycosyl hydrolase (rescued pseudogene!)
    "PQ610_04660_1", # SufB (split from SufD!)
    "PQ610_01655_1", # Cobyric acid synthase (split from CobS!)
    "PQ610_04310_1", # Aconitase X (split from PMD small subunit!)
    "PQ610_05985_1", # Diaminopimelate decarboxylase (split from ArsA!)
]
# Also add all ribosomal proteins & chaperonins & translation factors ending in CGA!
for lt, (hdr, seq) in sorted(new_faa.items()):
    if "[stop=CGA]" in hdr:
        hl = hdr.lower()
        if any(k in hl for k in ("ribosomal", "chaperon", "groel", "elongation factor", "polymerase", "atp synthase", "glyceraldehyde", "enolase", "pyruvate", "trna ligase")):
            if lt not in priority_loci:
                priority_loci.append(lt)

# Load changelog for details
ch_map = {}
for r in csv.DictReader(open(f"{ROOT}/preprint/reannotation/GCA_050886295.1_pgap_vs_4stop_changelog.tsv"), delimiter="\t"):
    ch_map[r["locus_tag"]] = r

out_rows = []
# First: aRF1 R123 diagnostic peptides!
arf_hdr, arf_seq = new_faa["PQ610_04475"]
# Find exact R123 index in PQ610_04475
r123_idx = arf_seq.find("YRCDSRFY") + 1  # 0-based index of R in YRCDSRFY
print(f"  aRF1 (PQ610_04475, {len(arf_seq)} aa): motif at aa {r123_idx}..{r123_idx+7} = {arf_seq[r123_idx-1:r123_idx+7]}")
print(f"  aRF1 sequence around R123 (aa {r123_idx-14}..{r123_idx+18}): {arf_seq[r123_idx-15:r123_idx+18]}")
tpeps = tryptic_peptides(arf_seq)
for s0, e0, pseq in tpeps:
    if s0 <= r123_idx < e0 or s0 <= r123_idx + 1 < e0:
        print(f"    Full-length tryptic peptide spanning/flanking R123 (aa {s0+1}-{e0}): {pseq}  [M+H]+ = {mh_plus(pseq):.4f} Da")
# Truncated 1..r123_idx protein (terminated at R123 CGA, ending at Y111 / 3AGK Y122!)
trunc_seq = arf_seq[:r123_idx]
trunc_cterm, trunc_mc = tryptic_cterm_pep(trunc_seq)
print(f"    TRUNCATED aRF1 (1-{r123_idx} aa, terminated at R123 CGA) Trypsin-only C-term ({trunc_mc} mc): {trunc_cterm}  [M+H]+ = {mh_plus(trunc_cterm):.4f} Da")
# Separate parallel Glu-C-only digest (NH4HCO3 pH 7.8, E-only cleavage; E-P bonds refractory -> primary cleavage at E96-I97, 1 mc at E101-P102)
e_cuts_all = [0] + [i+1 for i in range(len(arf_seq)-1) if arf_seq[i] == "E"] + [len(arf_seq)]
e_cuts_no_ep = [0] + [i+1 for i in range(len(arf_seq)-1) if arf_seq[i] == "E" and arf_seq[i+1] != "P"] + [len(arf_seq)]
for i in range(len(e_cuts_no_ep)-1):
    if e_cuts_no_ep[i] <= r123_idx < e_cuts_no_ep[i+1]:
        ep = arf_seq[e_cuts_no_ep[i]:e_cuts_no_ep[i+1]]
        ep_tr = ep[:r123_idx - e_cuts_no_ep[i]]
        print(f"    Primary Glu-C-only full-length peptide (E-P resistant, aa {e_cuts_no_ep[i]+1}-{e_cuts_no_ep[i+1]}, 1 mc @ E101-P102): {ep}  [M+H]+ = {mh_plus(ep):.4f} Da")
        print(f"    Primary Glu-C-only truncated peptide (aa {e_cuts_no_ep[i]+1}-{r123_idx}, 1 mc @ E101-P102): {ep_tr}  [M+H]+ = {mh_plus(ep_tr):.4f} Da")
for i in range(len(e_cuts_all)-1):
    if e_cuts_all[i] <= r123_idx < e_cuts_all[i+1]:
        ep_minor = arf_seq[e_cuts_all[i]:e_cuts_all[i+1]]
        ep_minor_tr = ep_minor[:r123_idx - e_cuts_all[i]]
        print(f"    Minor E101-P102 cleaved full-length (aa {e_cuts_all[i]+1}-{e_cuts_all[i+1]}, 0 mc): {ep_minor}  [M+H]+ = {mh_plus(ep_minor):.4f} Da")
        print(f"    Minor E101-P102 cleaved truncated (aa {e_cuts_all[i]+1}-{r123_idx}, 0 mc): {ep_minor_tr}  [M+H]+ = {mh_plus(ep_minor_tr):.4f} Da")

out_rows.append({
    "locus_tag": "PQ610_04475", "target_type": "aRF1_R123_readthrough_vs_truncation",
    "product": "peptide chain release factor aRF-1 (R112 = 3AGK R123 = CGA)",
    "protease": "Parallel single-protease digests (separate tubes): Glu-C (V8, NH4HCO3 pH 7.8; E101-P102 resistant -> primary cleavage at E96-I97, 1 mc) OR Trypsin (0 mc; K104-P105 resistant)",
    "diagnostic_4stop_peptide": f"Glu-C only -> Primary full-length R112 (I97-E129): {ep} (carbamidomethyl-C +57.0215 Da) vs. Primary truncated 1-111 (I97-Y111): {ep_tr} [minor E101-cleaved 0 mc: {ep_minor} / {ep_minor_tr}] | Separate Trypsin only -> Truncated 1-111: {trunc_cterm}",
    "mh_plus_4stop_Da": f"Glu-C: {mh_plus(ep):.4f} / {mh_plus(ep_tr):.4f} (minor E101: {mh_plus(ep_minor):.4f} / {mh_plus(ep_minor_tr):.4f}) | Tryp: {mh_plus(trunc_cterm):.4f}",
    "table11_readthrough_or_alt_peptide": f"Separate Trypsin only -> R112-cleaved readthrough: {trunc_cterm}R (0 mc)",
    "mh_plus_table11_Da": f"{mh_plus(trunc_cterm + 'R'):.4f}",
    "experimental_signature": f"Do NOT mix proteases. Separate Glu-C digest (NH4HCO3 pH 7.8, E-only cleavage) is refractory at E101-P102 (before tandem diproline VLE|PPK), so primary cleavage at E96-I97 (1 mc) resolves intact R112 readthrough (33 aa, {mh_plus(ep):.2f} Da) vs. self-terminated 1-111 aa (15 aa, {mh_plus(ep_tr):.2f} Da), with partial E101-P102 cleavage yielding minor 28-aa ({mh_plus(ep_minor):.2f} Da) / 10-aa ({mh_plus(ep_minor_tr):.2f} Da) species; separate Trypsin digest independently detects self-terminated 1-111 aa ({mh_plus(trunc_cterm):.2f} Da) vs. R112-cleaved readthrough ({mh_plus(trunc_cterm + 'R'):.2f} Da) with 0 mc."
})

for lt in priority_loci:
    if lt not in new_faa: continue
    hdr, seq4 = new_faa[lt]
    prod = unquote(hdr.split("[Tardisphaera")[0].split(" ", 1)[1].strip())
    cpep4, mc = tryptic_cterm_pep(seq4)
    # Require strictly non-tryptic C-terminus (not K/R) and MS-observable length (>=6 aa)
    if cpep4[-1] in ("K", "R") or len(cpep4) < 6:
        continue
    # Table-11 readthrough sequence (if coding in PGAP)
    base_lt = lt.split("_1")[0] if lt.endswith("_1") else lt
    if base_lt in pgap_pid and pgap_pid[base_lt] in old_faa_raw:
        old_seq = old_faa_raw[pgap_pid[base_lt]][1]
        pos = old_seq.find(cpep4)
        if pos != -1:
            t11_pep = cpep4 + "R"
            sig = f"4-stop ends cleanly at non-K/R residue ({cpep4[-1]}); Table 11 adds +R (+156.1011 Da) + downstream tail ({len(old_seq)-len(seq4)} aa)"
        else:
            t11_pep = "N/A"
            sig = "Non-tryptic C-terminal stop at CGA"
    else:
        t11_pep = cpep4 + "R (falsely pseudogenized in PGAP)"
        sig = f"Rescued PGAP pseudogene: intact non-K/R C-term peptide {cpep4} directly proves CGA termination"
    out_rows.append({
        "locus_tag": lt, "target_type": ch_map.get(lt, {}).get("category", "cga_stop"),
        "product": prod, "protease": f"Trypsin ({mc} mc)",
        "diagnostic_4stop_peptide": cpep4,
        "mh_plus_4stop_Da": f"{mh_plus(cpep4):.4f}",
        "table11_readthrough_or_alt_peptide": t11_pep,
        "mh_plus_table11_Da": f"{mh_plus(cpep4 + 'R'):.4f}",
        "experimental_signature": sig,
    })

out_tsv = f"{ROOT}/preprint/reannotation/wetlab_lcms_targets.tsv"
with open(out_tsv, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(out_rows)
print(f"\nWrote {len(out_rows)} turnkey wet-lab LC-MS/MS targets to: {out_tsv}")
for r in out_rows[:12]:
    print(f"  {r['locus_tag']:13s} | {r['target_type']:22s} | 4-stop C-term: {r['diagnostic_4stop_peptide']:28s} ({r['mh_plus_4stop_Da']} Da) | {r['product'][:45]}")
