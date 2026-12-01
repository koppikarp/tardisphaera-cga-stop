# Community 4-Stop Genome Re-Annotation for *Tardisphaera* (`o__Marsarchaeales; f__UBA168`)

This directory provides drop-in, validated 4-stop (`TAA`, `TAG`, `TGA`, `CGA`) genome re-annotations for both cultured type strains of the thermoacidophilic archaeal genus *Tardisphaera* (Prokofeva et al., *mSystems* 2025, BioProject `PRJNA931120`), correcting systematic misannotations introduced by NCBI PGAP under standard Translation Table 11 (`CGA = Arg`).

## Included Files

| File | Description |
|---|---|
| `GCA_050886295.1_Tardisphaera_miroshnichenkoae_4stop.gff3` | Complete GFF3 annotation for *T. miroshnichenkoae* MP-3918ᵀ (`CP117708.1`; 1,388 CDSs + preserved RNAs + 8 genuine pseudogenes) |
| `GCA_050886295.1_Tardisphaera_miroshnichenkoae_4stop.faa` | Corrected 4-stop proteome (1,388 proteins; 0 internal stop errors) |
| `GCA_050886295.1_Tardisphaera_miroshnichenkoae_4stop.ffn` | Corrected coding nucleotide sequences (1,388 CDSs) |
| `GCA_050886295.1_pgap_vs_4stop_changelog.tsv` | Gene-by-gene diff between official NCBI PGAP Table 11 and this 4-stop re-annotation (275 modified loci) |
| `GCA_046635845.1_Tardisphaera_saccharovorans_4stop.gff3` | Complete GFF3 annotation for *T. saccharovorans* AK-3817ᵀ (`JAQQXN01`; 1,407 CDSs + preserved RNAs + 10 genuine pseudogenes) |
| `GCA_046635845.1_Tardisphaera_saccharovorans_4stop.faa` | Corrected 4-stop proteome (1,407 proteins; 0 internal stop errors) |
| `GCA_046635845.1_Tardisphaera_saccharovorans_4stop.ffn` | Corrected coding nucleotide sequences (1,407 CDSs) |
| `GCA_046635845.1_pgap_vs_4stop_changelog.tsv` | Gene-by-gene diff between official NCBI PGAP Table 11 and this 4-stop re-annotation (299 modified loci) |
| `tardisphaera_genetic_code_table.txt` | Formal NCBI `wprintgc.cgi` / ASN.1 `Genetic-code-table` specification for the proposed 4-stop *Tardisphaera* archaeal genetic code |
| `reannotation_summary.json` | Machine-readable summary statistics, split fusion table, and rescued pseudogene catalog |
| `wetlab_lcms_targets.tsv` | 18 prioritized LC–MS/MS loci (17 strictly non-tryptic, non-K/R C-terminal ≥6-aa `CGA` targets plus `aRF1` `R112` Glu-C/trypsin masses) |

## Summary of Repaired NCBI PGAP Table-11 Errors

| Metric | *T. miroshnichenkoae* MP-3918ᵀ (`GCA_050886295.1`) | *T. saccharovorans* AK-3817ᵀ (`GCA_046635845.1`) |
|---|---:|---:|
| Official PGAP coding CDSs → Re-annotated 4-stop CDSs | 1,361 → **1,388** | 1,382 → **1,407** |
| Official PGAP pseudogenes → Retained genuine pseudogenes | 24 → **8** | 29 → **10** |
| **3' readthrough tails trimmed** to true `CGA` stop | **237** | **262** |
| **Chimeric two-gene fusions split** across `CGA` | **11** (→ 22 genes) | **6** (→ 12 genes) |
| **5' N-terminal over-extensions trimmed** past upstream `CGA` | **10** | **11** |
| **Falsely pseudogenized "missing C-terminus" genes rescued** | **16** (76.2% of 21) | **19** (79.2% of 24) |
| **Explicit `/transl_except` at `aRF1` R112 (`3AGK` R123)** | **1** (`PQ610_04475`) | **1** (`PRZ02_04800`) |
| **Total repaired PGAP loci** | **275** (19.9% of genome) | **299** (21.2% of genome) |
| **Internal stop validation errors** | **0** | **0** |
| **Swiss-Prot C-term >15 aa overshoot rate** (PGAP → 4-stop) | 45/390 (11.5%) → **25/400 (6.2%)** | 39/381 (10.2%) → **19/393 (4.8%)** |
| **Final stop codon usage** (`TGA` / `CGA` / `TAA` / `TAG`) | 608 / **269 (19.4%)** / 264 / 247 | 572 / **290 (20.7%)** / 285 / 251 |

In both genomes, **`CGA` is the second most abundant stop codon** across the complete proteome—ahead of both `TAA` and `TAG`.

## Notable Repaired Loci

- **Split chimeric fusions (validated against Swiss-Prot):**
  - `PQ610_01655` & `PRZ02_01310`: Cobyric acid synthase + **Adenosylcobinamide-GDP ribazoletransferase (CobS)** (242/258 aa & 245/253 aa Swiss-Prot hits).
  - `PQ610_04310` & `PRZ02_04630`: Aconitase X / Phosphomevalonate dehydratase large subunit + **Phosphomevalonate dehydratase small subunit** (53.2–53.9% id, 112–132/130 aa).
  - `PQ610_04660`: **Fe–S cluster assembly SufB + SufD** (split at `CGA@460`).
  - `PQ610_05985`: **Diaminopimelate decarboxylase + Arsenical pump-driving ATPase (ArsA)** (36.0% id, 383/396 aa).
  - `PQ610_00495`: Tandem **Lactate racemase** paralogs fused across `CGA@451` (451 aa + 415 aa).
  - `PRZ02_02510`: **Transketolase N-terminal + C-terminal subunits** (split at `CGA@297`: 297 aa + 317 aa; C-terminal subunit Swiss-Prot hit 46.6% id, 317/316 aa).
- **Rescued "missing C-terminus" pseudogenes:**
  - Core translation/replication/housekeeping genes: **peptidyl-tRNA hydrolase `pth2`** (`PQ610_03405`, +0 aa to `CGA`), **tryptophan–tRNA ligase `trpS`** (`PQ610_05995`, +1 aa), **translation initiation factor `eIF-5A`** (`PRZ02_04275`, +0 aa), **diphthamide biosynthesis `dph2`** (`PRZ02_04265`), **replication factor C small subunit `rfcS`** (`PQ610_05485`, `PRZ02_06280`), **`gcvH`**, **`ubiX`**, **`dCTP deaminase`**, **`pyruvate synthase`**.
  - Signature saccharolytic CAZymes of *Tardisphaera*: **GH116 glycosyl hydrolase** (`PQ610_00145`), **GH53 glycosyl hydrolase** (`PQ610_00830`), **xylose isomerase** (`PRZ02_02060`), and **D-lyxose/D-mannose sugar isomerase** (`PQ610_05110`, `PRZ02_05390`).
- **Explicit INSDC `/transl_except` exception:**
  - *T. miroshnichenkoae* `PQ610_04475` (`CP117708.1:838322..839497(+)`): `/transl_except=(pos:838655..838657,aa:Arg)`
  - *T. saccharovorans* `PRZ02_04800` (`JAQQXN010000002.1:261474..262679(+)`): `/transl_except=(pos:261837..261839,aa:Arg)`

## Reproducibility

Generated directly from official NCBI Datasets RefSeq/GenBank assemblies (`GCA_050886295.1`, `GCA_046635845.1`) using `scripts/reannotate_tardisphaera.py` with Swiss-Prot DIAMOND BLASTP validation.
