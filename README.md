# Reassignment of the Arginine Codon `CGA` to a Translation Stop Coupled to Concerted `aRF1` Remodeling and Conserved Internal `R123` Selection in Cultured Thermoacidophilic Archaea (*Tardisphaera*)

**Author:** Pratik Koppikar ([ORCID: 0000-0001-5089-5584](https://orcid.org/0000-0001-5089-5584)) — University of Cambridge (`psk34@cam.ac.uk`)  
**Preprint PDF:** [`preprint/tardisphaera_preprint.pdf`](preprint/tardisphaera_preprint.pdf) (16 pages, compiled from [`preprint/tardisphaera_preprint.tex`](preprint/tardisphaera_preprint.tex))

<p align="center">
  <img src="preprint/figures/fig1_conceptual_overview.png" alt="Conceptual overview of CGA to Stop reassignment, aRF1 remodeling, tRNA attenuation, and proposed release-factor negative feedback in Tardisphaera" width="92%">
</p>

---

## Summary of Contributions

Through an alignment-based scan of **2,339 high-quality GTDB R232 prokaryotic genomes** (1,820 bacterial orders [1,843 genomes] and 494 archaeal families [496 genomes]), we characterize a pervasive **four-stop archaeal genetic code (`UAA`, `UAG`, `UGA`, `CGA`)** across the thermoacidophilic archaeal family **`f__UBA168`** (*Tardisphaeraceae*; order *Marsarchaeales* / *Tardisphaerales*, phylum *Thermoproteota*), including two pure-culture type strains, ***Tardisphaera miroshnichenkoae* MP-3918ᵀ** (`GCA_050886295.1`, circular chromosome `CP117708.1`; `VKM B-3629ᵀ = CGMCC 1.18048ᵀ`) and ***Tardisphaera saccharovorans* AK-3817ᵀ** (`GCA_046635845.1`; `VKM B-3679ᵀ = CGMCC 1.18047ᵀ`):

1. **Clade-wide `CGA → Stop` validation & first axenic archaeal experimental model:** Across all **13/13 high-quality `f__UBA168` genomes** (7 GTDB species; 7 independent BioProjects) vs. **0/19 sister `f__Marsarchaeaceae` genomes** (7 species; 4 genera), internal coding `CGA` collapses ~100-fold (`4.10%–10.57%`, median `7.52%`, down to `0.020%–0.140%` of Arg codons in 12/13 genomes; Mann–Whitney *P* = 2.4 × 10⁻⁶; `1/88,147` strict ≥40%-id internal codons on `CP117708.1`), while C-terminal `CGA` surges to **`11.6%–33.5%` of conserved stops** (up to `6,737×` enrichment; **#2 stop codon genome-wide** on `CP117708.1` at `22.7%`, `387/1,708` ORFs ≥100 aa).
2. **Four orthogonal genomic proofs of active termination:**
   - **Whole-chromosome ORF restoration:** Treating `CGA` as a fourth stop *increases* median ORF length on `CP117708.1` from `174 → 226 aa` while eliminating `676` out-of-frame shadow ORFs.
   - **Canonical archaeal poly-T transcription terminators:** `TTTT` within `+30 nt` occurs after `23.9%` (`11/46`) of conserved `CGA` stops vs. `6.3%` (`14/223`) internal sense background (Fisher *P* = 8.3 × 10⁻⁴), matching canonical `TAG`/`TAA`/`TGA`.
   - **Context-independent `+4` base usage:** All four bases occur robustly downstream of `CGA` stops.
   - **Operon-boundary proof:** Resolves a 1-nt overlapping **`CGATG`** stop–start coupling junction (`trpB` `PQ610_01040` → `trpA` `PQ610_01045`) and intra-genus ribosomal operon stop swaps (`rpl7ae → rps28e → rpl24e`, `CGA ↔ TAA/TGA`, where PGAP Table 11 reads `+249 bp` straight through `rps28e` in `GCA_049966815.1`).
3. **Archaeon-unique concerted triple-loop remodeling of single-copy `aRF1` & structural homology to human `eRF1` (`ETF1`):**
   - All `13/13` `f__UBA168` genomes (7/7 species) remodel all three decoding loops vs. `0/19` sisters (`0/7` species; genome Fisher *P* = 2.9 × 10⁻⁹, species *P* = 5.8 × 10⁻⁴): **GTS** (`GRGTELIS → GRGTEFVS`, `L34→F`, `I35→V`), **TASNIKS** (`TASNIKSK → TANNIKSR`/`TAGNIKSR`, `S60→N/G`, `K65→R`), and **YxCxxxF** (`YRCDSKFV → YRCDSRFY`, `V129→Y`).
   - Across `463` archaeal family aRF1s, `F34` occurs in `1/215` canonical `GxGTx` GTS motifs (`11/418` anchored GTS loops), and the **paired `F34 + N60/G60` triple-loop architecture is strictly unique across Archaea (`1/463`)**.
   - *T. miroshnichenkoae* `aRF1` shares **48.1% Domain-1 sequence identity with human `eRF1`** (`62/129`, including a nearly identical `TASNIKS[K/R]` loop). Superposition onto *A. pernix* `3AGK` (2.10 Å), `UGA`-bound rabbit (*O. cuniculus*) 80S–human `eRF1(AAQ)` `3JAI` (3.65 Å), and `SRI-41315`-bound rabbit 80S–human `eRF1` `8SCB` (2.50 Å) maps all substitutions one-to-one across the `U1/C1` decoding interface (`3.12–3.66 Å` inter-loop packing) immediately adjacent to the preclinical `SRI-41315` eRF1-degrader molecular glue pocket (`6.84 Å` from `L126`).
4. **Attenuated `tRNA-Arg(UCG)` retention (`G37 → A37`) instead of gene loss:** Unlike bacterial `UUA → Stop` and Asgard `JAMOTR01`, *Tardisphaera* retains `tRNA-Arg(UCG)` with a clade-wide `G37 → A37` substitution abolishing the Trm5 `m¹G37` modification site (`10/11` detected genomes vs. `0/15` sisters, Fisher *P* = 2.1 × 10⁻⁶; `4/5` vs. `0/6` species, *P* = 0.015; the 11th genome, `GCA_049966815.1`, carries a 3-nt shorter 74-nt `G37` copy alongside `TAGNIKSR` and `33.5%` `CGA` stops).
5. **Extreme purifying selection locking a sole internal `CGA` inside `aRF1` itself (`R123` / `PQ610_04475` `R112`) & testable negative-feedback model:**
   - Across the entire 13-genome pangenome, single-copy `aRF1` is the **sole conserved protein family** retaining an internal `CGA` (`13/13` vs. `≤3/13` for all other Swiss-Prot families; sole internal `CGA` among `88,147` strict `≥40%`-id codons on `CP117708.1`).
   - Acquired *de novo* at `R123` (`Y-[CGA]-CDS`; `0/19` in sisters), this `CGA` stays 100% locked across saturated silent divergence (*p*<sub>cod</sub> = `21.4%–58.6%`; 4-fold *p*<sub>4D</sub> = `26.4%–70.9%`, Jukes–Cantor *d*<sub>4D</sub> = `0.33–2.18`) while `aRF1`'s other 15–17 conserved Arg sites drift `17.6%–56.2%`.
   - Mass-action competition between self-terminating `aRF1` and attenuated `A37` `tRNA-Arg(UCG)` at `R123` supports a testable negative-feedback clamp analogous to (yet mechanistically distinct from) bacterial `RF2` `+1`-frameshift and eukaryotic `eRF1` 3′-UTR NMD autoregulation.
6. **Community four-stop genome re-annotations, formal NCBI genetic-code specification, & turnkey LC–MS/MS wet-lab targets:**
   - Repairs **`275/1,385` (`19.9%`)** and **`299/1,411` (`21.2%`)** official NCBI PGAP Table-11 loci in MP-3918ᵀ and AK-3817ᵀ with **0 internal stop errors**, splitting `17` chimeric fusions (`SufB`/`SufD`, cobyric acid synthase/`CobS`, transketolase N/C, phosphomevalonate dehydratase subunits, tandem lactate racemases, `ArsA`), rescuing `35` falsely pseudogenized "missing C-terminus" genes (`76.2%` and `79.2%`, incl. `pth2`, `trpS`, `eIF-5A`, `dph2`, `rfcS`, GH116, GH53, xylose isomerase), halving Swiss-Prot `>15 aa` C-terminal overshoots (`11.5% → 6.2%` and `10.2% → 4.8%`), and encoding `aRF1` `R112`/`R123` via explicit INSDC `/transl_except`.

---

## Community Deliverables & Repository Map

| Path | Description |
|---|---|
| [`preprint/tardisphaera_preprint.pdf`](preprint/tardisphaera_preprint.pdf) | Full 16-page journal-style preprint PDF (Helvetica + vector figures) |
| [`preprint/tardisphaera_preprint.tex`](preprint/tardisphaera_preprint.tex) | XeLaTeX / Tectonic LaTeX source |
| [`preprint/tardisphaera_supplement.pdf`](preprint/tardisphaera_supplement.pdf) | Compiled Supplementary Information PDF (Supplementary Tables S1–S6 & Note S1) |
| [`preprint/tardisphaera_supplement.tex`](preprint/tardisphaera_supplement.tex) | Supplementary Information LaTeX source (generated by `scripts/build_supplement.py`) |
| [`preprint/figures/`](preprint/figures/) | Publication vector (`PDF`, `SVG`) and 300-DPI raster (`PNG`) Figures 1–5 |
| [`preprint/reannotation/`](preprint/reannotation/) | Complete 4-stop `GFF3`/`FAA`/`FFN` re-annotations & gene-by-gene PGAP changelogs for both cultured *Tardisphaera* type strains ([reannotation README](preprint/reannotation/README.md)) |
| [`preprint/reannotation/tardisphaera_genetic_code_table.txt`](preprint/reannotation/tardisphaera_genetic_code_table.txt) | Formal NCBI `wprintgc.cgi` / ASN.1 `Genetic-code-table` 64-codon specification |
| [`preprint/reannotation/wetlab_lcms_targets.tsv`](preprint/reannotation/wetlab_lcms_targets.tsv) | 18 prioritized LC–MS/MS loci (17 strictly non-tryptic, non-K/R C-terminal ≥6-aa `CGA` targets plus `aRF1` `R112` Glu-C/trypsin masses) |
| [`preprint/data/`](preprint/data/) | Machine-readable summary tables (`all_2339_s2stop.tsv`, `marsarchaeales_32.tsv`, `cp117708_proof.json`, `arf1_archaea_summary.json`, `autoreg_proof.json`) |
| [`data/3AGK.cif`](data/3AGK.cif) | *Aeropyrum pernix* `aRF1` crystal structure (PDB `3AGK`, 2.10 Å; Saito et al., 2010) |
| [`scripts/`](scripts/) | Reproducible Python analysis, re-annotation, structural superposition, figure-generation, and audit scripts |

---

## Prior Art & Attribution

This work builds directly on four recent milestones:
- **Prokofeva et al. (*mSystems* 2025, [10.1128/msystems.00710-25](https://doi.org/10.1128/msystems.00710-25)):** Isolated and sequenced pure cultures of *T. miroshnichenkoae* MP-3918ᵀ (`GCA_050886295.1`) and *T. saccharovorans* AK-3817ᵀ (`GCA_046635845.1`), proposing family *Tardisphaeraceae* (= GTDB `f__UBA168`), under standard NCBI Table 11.
- **Melnykov (*bioRxiv* 2026a; *PNAS* 2026b, [10.1073/pnas.2610659123](https://doi.org/10.1073/pnas.2610659123)):** Proposed `CGA → Stop` (paired with `CGG → Trp`) in two uncultivated Asgard archaeal MAGs (*Njordarchaeales* `JAMOTR01`) via domain absence and `tRNA-Arg(UCG)` loss.
- **Xu (2026, [`ry-xu/genome-research`](https://github.com/ry-xu/genome-research)):** Discovered bacterial `UUA → Stop` in *Polyangiaceae* myxobacteria with `RF2` remodeling; two `g__UBA168` accessions appeared among 31 unclaimed non-`TTA` rows in his raw intermediate `arm_b_candidates.tsv`.
- **Dhillon (2026, [Opsbug](https://www.opsbug.com/posts/second-bacterial-lineage-ends-genes-at-tta/)):** Extended bacterial `UUA → Stop` to *Glycomycetaceae* / `QHBQ01` and noted `CGA` at gene ends in *Conexivisphaera* (which we verify retains wild-type `aRF1` loops), pointing briefly to `UBA168` in Xu's table.

---

## Reproducing Figures, Audit, & Preprint PDF

All five figures and the full quantitative audit run directly from the archived datasets in `preprint/data/` and `preprint/reannotation/`:

```bash
# 1. Regenerate all 5 publication figures (PDF / PNG / SVG)
uv run --with matplotlib --with numpy --with scipy python3 scripts/generate_preprint_figures_v3.py

# 2. Run the full quantitative audit across all summary tables and re-annotations
uv run --with numpy --with scipy python3 scripts/full_manuscript_audit.py

# 3. (Optional) Re-run human eRF1 (3JAI/8SCB) 3D superposition & LC-MS/MS target catalog
curl -fsSL https://files.rcsb.org/download/3JAI.cif.gz -o data/3JAI.cif.gz
curl -fsSL https://files.rcsb.org/download/8SCB.cif.gz -o data/8SCB.cif.gz
uv run --with numpy python3 scripts/human_erf1_superposition_and_wetlab.py

# 4. Recompile the LaTeX preprint PDF (requires Tectonic or XeLaTeX + Helvetica/Menlo)
cd preprint && tectonic tardisphaera_preprint.tex
```

---

## Citation

If you use the preprint, four-stop genome re-annotations, proposed genetic code table, or scripts, please cite:

```bibtex
@misc{koppikar2026tardisphaera,
  author       = {Koppikar, Pratik},
  title        = {Reassignment of the Arginine Codon CGA to a Translation Stop Coupled to Concerted aRF1 Remodeling and Conserved Internal R123 Selection in Cultured Thermoacidophilic Archaea (Tardisphaera)},
  year         = {2026},
  month        = nov,
  institution  = {University of Cambridge},
  url          = {https://github.com/koppikarp/tardisphaera-cga-stop}
}
```

## License

- **Code (`scripts/`):** MIT License.
- **Preprint, figures, datasets, and genome re-annotations (`preprint/`):** Creative Commons Attribution 4.0 International (CC-BY-4.0).
