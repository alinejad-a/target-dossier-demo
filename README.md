# Target dossier that rebuilds itself: working demo

A target dossier is one page per drug target: the evidence, how robust it is, and its history.
This demo generates that page from raw spatial transcriptomics files, and can say for every number
where it came from and why it changed.

**Live demo:** https://alinejad-a.github.io/target-dossier-demo/#ERBB2

[![ERBB2 moves from rank 240 to 17, 134 and 20, and the page names the cause of each move](docs/preview.png)](https://alinejad-a.github.io/target-dossier-demo/#ERBB2)

Built by Alireza Alinejad.

It runs on three public breast cancer datasets:

| Cohort | Data | Unit | What it adds |
|---|---|---|---|
| Spot cohort | 10x Visium, 6 patients (Wu et al. 2021) | spot | data arrivals, a method change, a patient-level test |
| Single-cell cohort | 10x Xenium, 2 HER2-positive patients (Janesick et al. 2023) | cell | two segmentations built from the same raw transcripts |
| Independent segmentation | 10x Xenium, one 450 um crop of a third tumour (SegTraQ tutorial data) | cell | the instrument's cells against cells drawn by an independent model, Proseg |

Each ends with a build that ranks surface proteins only, and every target carries its expression in normal tissue (GTEx) as context.

## What it demonstrates

| Decision | In this demo |
|---|---|
| Identity spine | `patient -> sample -> section -> unit`, IDs minted from natural keys; a spot or cell is `section_id:barcode`, never a bare barcode |
| Immutable raw | every input file is registered by sha256 in a content-addressed, read-only `raw/` zone; the pipeline reads only from there |
| Derived data per segmentation | transcripts are stored once; each segmentation gets its own cells, count matrix, labels and effects, keyed by `section + segmentation` |
| One store per shape | DuckDB catalog (a single-file stand-in for PostgreSQL), Parquet for unit, label and effect tables, Zarr (AnnData) for count matrices, joined by ID |
| Lineage by default | each build stores a manifest: input hashes, label-rule hashes, parameters, surface-list hash, code hash. Build IDs are derived from that manifest |
| Consent per query | the cohort of a build is a SQL query that joins the `consent` table every time |
| The dossier | every gene ranked under 12 to 24 pipeline variants, incremental rebuilds, and `explain(build_a, build_b)` that names the cause of a rank change |

Adding the third cohort and the normal-tissue annotation changed the code but no input and no method of the first two cohorts,
so their build IDs and every rank are the same as before.

## Results in short

**Spot cohort.** ERBB2 (primary variant): rank 240 with four patients, 17 after two more patients arrive, 134 when the
method changes from mean to median across patients, and 20 of 1,013 once only surface proteins are ranked.
The surface-only top 15: F11R, EPCAM, DDR1, PLPP2, CLDN4, SDC1, TMEM9, TMEM132A, SLC5A6, CDH1, CXCL16, IGF2R, CLDN3, EFNA1, CLDN7.
PTK7 is 16th, ERBB2 20th, CD47 21st, NECTIN4 28th, ERBB3 30th.

**Single-cell cohort.** Counting quality-passed transcripts per cell from the raw transcript table reproduces the instrument's
count matrix exactly in both sections. Under the two segmentations (expanded cell, nucleus only):

- ERBB2 ranks 1st under both. TACSTD2 (TROP2) ranks 2nd and 3rd.
- 18 of the top 20 genes are the same. MYO5B and JUP are in the top 20 only with expanded cells, CTTN and ENAH only with nuclei.
- Rank correlation over 253 genes is 0.98, but 75 genes move more than 10 places and 25 move more than 20. The largest move is TOMM7, from 204 to 109.
- Surface-only top 10: ERBB2, TACSTD2, ABCC11, CD9, LYPD3, SLC5A6, CEACAM6, DSC2, ADAM9, SDC4.

**Independent segmentation.** One crop of 205,697 transcripts, counted three ways. Proseg finds 1,992 cells where the instrument finds 2,002,
keeps 94% of the quality-passed gene transcripts, and a Proseg cell shares a median 69% of its transcripts with its best-matching
instrument cell. So these are different cells. The ranking of 188 genes barely notices:

| Pair | Top 20 in common | Rank correlation | Genes moving more than 10 places |
|---|---|---|---|
| Expanded cell vs Proseg | 20 | 0.99 | 17 |
| Nucleus only vs Proseg | 18 | 0.98 | 41 |
| Expanded cell vs nucleus only | 18 | 0.98 | 43 |

Switching to an independent segmentation model moved this ranking less than switching from whole cells to nuclei.
ERBB2 ranks 11th with expanded cells and 13th with Proseg's, and 3rd of 38 surface proteins.
Surface-only top 10: TACSTD2, SDC4, ERBB2, CEACAM6, CD9, ADAM9, AQP3, LYPD3, DSC2, NCAM1.

Across the two Xenium datasets the top of the list survives re-segmentation and the middle moves. With three tumours and one
kind of score (tumour cells against the other cells of the same section) that is an observation, not a finding.

**Normal tissue.** GTEx median expression reaches 10 TPM in 36 of 52 normal tissues for ERBB2, 14 for TACSTD2, 7 for NECTIN4,
46 for F3 and 6 for FOLR1. A filter that allowed at most 5 such tissues would remove all five of these antigens of approved
antibody-drug conjugates, all 25 of the spot cohort's surface-only top 25, 7 of the single-cell top 10 and 8 of the crop's top 10.
That is why normal-tissue expression is a column on every target and not a filter.

## Run it

```
pip install -r requirements.txt
```

1. Spot cohort: download `filtered_count_matrices.tar.gz`, `spatial.tar.gz` and `metadata.tar.gz` from Zenodo record 4739739
   (doi:10.5281/zenodo.4739739, CC-BY-4.0) and unpack each into `data/visium/x_<archive name>/`
   (for example `data/visium/x_spatial/spatial/CID4290_spatial/...`).
2. Single-cell cohort: download `Xenium_human_breast_samples.zip` (2.1 GB) from Zenodo record 18149456
   (doi:10.5281/zenodo.18149456, CC-BY-4.0) and unpack it into `data/xenium/`.
3. Independent segmentation: download `xenium_breast_crop.zarr.zip` and `proseg_breast_crop.zarr.zip` from Zenodo record 24906910
   (doi:10.5281/zenodo.24906910, CC-BY-4.0) into `data/crop/`. Leave them zipped.
4. Surface proteins: download `triage-runs-genome-with-reasoning.tsv` from Zenodo record 24853723
   (doi:10.5281/zenodo.24853723, CC0) into `data/`.
5. Run:

```
python target_dossier.py --hub hub demo \
    --visium data/visium \
    --xenium data/xenium/Xenium_human_breast_samples \
    --crop data/crop \
    --surface data/triage-runs-genome-with-reasoning.tsv \
    --out docs
```

This takes about four minutes on two cores and rewrites `docs/data.js`, `results/` and `lineage/`.
Then serve the page: `python -m http.server --directory docs`.

`--crop` is optional. So is `--normal <table>`, a tab-separated table with the columns `gene`, `tissue`, `median_tpm`:
without it everything runs and the normal-tissue column stays empty. The table used here is not in this repository.
It holds GTEx median TPM for 1,245 genes (every ranked surface protein of the spot cohort, every gene ranked in the single-cell
cohort, the crop's whole panel and every gene with a dossier) in 54 tissue sites, read from the GTEx Portal API (v2, median gene expression, release `gtex_v8`) on 2026-12-23;
its sha256 starts `b6269b9b8745` and is recorded in `lineage/raw_objects.csv`. The two cultured cell lines are dropped on loading.

Other commands: `top <cohort> <build>`, `explain <cohort> <build_a> <build_b> GENE...`.

## Choices made for the demo (each is a parameter or one function)

All cohorts

- Score per patient: is the gene higher in tumour units than in reference units of the same section.
  Two statistics: AUC (Mann-Whitney) and difference of means. Two normalisations: log CP10k and analytic Pearson residuals.
- Robustness of a gene = in how many variants it ranks in the top N of its build.
- Surface filter: a gene counts as a surface protein if at least 3 of 5 databases (UniProt, GO, SURFY, CSPA, HPA) list it,
  using the five database columns of the table in Zenodo 24853723 and none of its other columns.
  With a threshold of 2 the spot-cohort list also contained P4HB (endoplasmic reticulum) and CTTN (cytoskeleton),
  and ERBB2 ranked 28th instead of 20th. The list's hash is recorded in every surface build.
- Normal tissue: a tissue counts as expressing a gene at a GTEx median of 10 TPM or more (`NORMAL_TPM`). No rank uses it.

Spot cohort

- Tumour and reference spots come from the pathologist annotation shipped with the data. Three label versions
  (invasive cancer vs all non-malignant tissue; invasive cancer + DCIS vs non-malignant; invasive cancer vs stroma only).
- 12 variants = 2 normalisations x 2 statistics x 3 label versions. Primary: log CP10k, invasive vs non-malignant, AUC.
- Combined across patients by mean (release 1.0) or median (1.1, 1.2). Release 1.2 ranks surface proteins only.
- Gene universe: measured in every section, detected in at least 5% of spots in at least one patient, mitochondrial and ribosomal genes excluded.
- Arrival 1 = the four `CID*` sections, arrival 2 = the two `*F` sections (split by ID prefix, not by result).

Single-cell cohort

- Segmentations, both built here from `transcripts.csv.gz` (quality value 20 or more, assigned to a cell):
  `cell` = the instrument's cells (each DAPI nucleus expanded by up to 15 um), all assigned transcripts;
  `nucleus` = the same cells, counting only transcripts that lie inside the nucleus.
- Tumour and reference cells come from a marker rule, applied per segmentation. Tumour: luminal-epithelial marker transcripts
  (EPCAM, KRT8, KRT7, CDH1) outnumber non-tumour markers (LUM, POSTN, PDGFRB, PDGFRA, PTPRC, CD3E, CD68, MS4A1, PECAM1, VWF,
  KRT5, KRT14, MYH11, ACTA2); reference: the mirror rule. Two label versions: strict (at least 3 transcripts and a 3-fold margin)
  and lenient (at least 1 and more). Marker genes are not ranked.
- The rule was revised once. The first version had no basal or myoepithelial markers, and 11% of the cells it called tumour
  were annotated myoepithelial in the cell-type table shipped with the data (88% agreement with expanded cells, 87% with nuclei).
  After adding KRT5, KRT14, MYH11 and ACTA2 to the non-tumour side the agreement is 94% and 93%. Cells that table leaves
  unassigned are not counted. The table exists for one section only; the second section has no such check.
- 16 variants = 2 segmentations x 2 normalisations x 2 statistics x 2 label versions.
- Releases: 1.0 primary segmentation `cell`; 1.1 primary `nucleus`; 1.2 surface proteins only. Combined across patients by mean
  (a median of two patients is their mean).
- Gene universe: in both panels (313 and 280 genes), detected in at least 2% of cells in at least one patient and segmentation.
- Subtypes (ER+/HER2+/PR- and ER-/HER2+/PR-) are taken from Janesick et al. 2023.

Independent segmentation

- The two archives hold the same 205,697 transcripts with the same IDs. One carries the instrument's cell for each transcript,
  the other the cell Proseg 3.2.0 gave it. Proseg was run by the data's authors, not here. Only the Parquet transcript table inside
  each archive is read; the archives are never unpacked or opened as Zarr stores.
- Three segmentations: `cell` and `nucleus` as above, and `proseg`. Proseg's cells are their own units, with their own labels
  from the same marker rule. A transcript Proseg leaves unassigned is counted nowhere.
- 24 variants = 3 segmentations x 2 normalisations x 2 statistics x 2 label versions.
- Releases: 1.0 primary segmentation `cell`; 1.1 primary `proseg`; 1.2 surface proteins only.
- The tumour's subtype is not given with the crop. GATA3, FOXA1 and ESR1 rank first, which is what an oestrogen-receptor-positive
  tumour would show, but that is a reading of this ranking and not a label from the source.

## What this run produced

```
  surface annotation: 19324 genes, 1612 called surface by >= 3 of 5 databases
  normal tissue: 1245 genes x 52 tissues (gtex_v8)
  CID4290: patient PT-6DA875A1 / sample SA-0DFE836F / section SE-4932E449  2432 spots x 19237 genes, 25087057 counts, subtype ER
  CID4465: patient PT-BF1EED93 / sample SA-D84F2728 / section SE-51CDD0A9  1211 spots x 19237 genes, 16375879 counts, subtype TNBC
  CID44971: patient PT-78809C75 / sample SA-9B6B1D61 / section SE-0DC76BEB  1162 spots x 19237 genes, 13179990 counts, subtype TNBC
  CID4535: patient PT-3A6F75B6 / sample SA-9247AF68 / section SE-57754692  1127 spots x 19237 genes, 15118528 counts, subtype ER
build B-67F0BD8F: visium config 1.0 (mean, universe all, primary segmentation spot), 4 patients, 13740 genes, 12 variants; per-patient effects: 24 computed, 0 reused; 30.6 s
  1142243F: patient PT-D59C12A1 / sample SA-AA5D58EE / section SE-7D3BD2F2  4784 spots x 28402 genes, 28787563 counts, subtype TNBC
  1160920F: patient PT-43F0E357 / sample SA-0AE7232E / section SE-C30C8236  4895 spots x 28402 genes, 58593463 counts, subtype TNBC
build B-1813AD3C: visium config 1.0 (mean, universe all, primary segmentation spot), 6 patients, 13866 genes, 12 variants; per-patient effects: 12 computed, 24 reused; 34.6 s
build B-257CD40A: visium config 1.1 (median, universe all, primary segmentation spot), 6 patients, 13866 genes, 12 variants; per-patient effects: 0 computed, 36 reused; 0.6 s
build B-F63F794F: visium config 1.2 (median, universe surface, primary segmentation spot), 6 patients, 1013 genes, 12 variants; per-patient effects: 0 computed, 36 reused; 0.4 s
PASS  Epithelial markers rank at the top -- EPCAM, KRT8, KRT18, KRT19 and CDH1 all rank within the top 0.5% of 13,866 genes (build B-257CD40A, all genes, primary variant). Threshold: top 5%.
PASS  Stromal and immune markers rank at the bottom -- COL1A1, COL1A2, DCN, LUM, PTPRC and CD3E all rank below the 96.6th percentile (build B-257CD40A). Threshold: below the 90th.
PASS  Shuffled labels give no signal -- With tumour and reference labels shuffled among the spots of each section, the best gene scores 0.525. The real rank-100 score is 0.621 (0.5 means no difference).
PASS  Recomputing a cached step gives the same numbers -- One per-patient step recomputed from the stored counts and compared with its cached result: largest difference 0.
PASS  Same inputs and method give the same build -- Rebuilding with identical input hashes and method returned build B-257CD40A without recomputing anything.
PASS  The surface filter keeps membrane proteins and drops intracellular ones -- Build B-F63F794F ranks 1,013 genes that at least 3 of 5 surface-protein databases list. EPCAM, ERBB2, CDH1 are in; KRT8, KRT18, KRT19, GAPDH are out.
LIMIT A strict normal-tissue filter would remove approved targets -- GTEx (gtex_v8) median expression reaches 10 TPM in 36 of 52 normal tissues for ERBB2, 14 for TACSTD2, 7 for NECTIN4, 46 for F3, 6 for FOLR1. A filter that allowed at most 5 such tissues would remove 5 of these 5 antigens of approved antibody-drug conjugates, and 25 of the 25 top-ranked surface proteins of build B-F63F794F. Normal-tissue expression is therefore shown as a column and not used as a filter.
LIMIT Patients as the unit: same direction, too few patients -- Paired pseudobulk test, tumour vs reference, 6 patients (build B-257CD40A): the direction agrees with the dossier score (Spearman 0.71; 100 of the top 100 genes are higher in tumour), but 0 of 13,453 genes pass adjusted p < 0.05. This cohort is too small to prove any single target.
  surface annotation: 19324 genes, 1612 called surface by >= 3 of 5 databases
  normal tissue: 1245 genes x 52 tissues (gtex_v8)
  Sample1: patient PT-0C2D00E0 / section SE-047B01B7  167780 cells x 313 genes; 42638083 transcripts read, cell matrix 32102954 counts, nucleus matrix 13094803 (41%); vendor matrix reproduced: True; nucleus within cell: True; 36 s
build B-8CDAA4D7: xenium config 1.0 (mean, universe all, primary segmentation cell), 1 patient, 263 genes, 16 variants; per-patient effects: 8 computed, 0 reused; 15.6 s
  Sample2: patient PT-C123518C / section SE-DACE911D  142272 cells x 280 genes; 15643054 transcripts read, cell matrix 12711895 counts, nucleus matrix 5112964 (40%); vendor matrix reproduced: True; nucleus within cell: True; 20 s
build B-D294019A: xenium config 1.0 (mean, universe all, primary segmentation cell), 2 patients, 253 genes, 16 variants; per-patient effects: 8 computed, 8 reused; 11.3 s
build B-38D2F37F: xenium config 1.1 (mean, universe all, primary segmentation nucleus), 2 patients, 253 genes, 16 variants; per-patient effects: 0 computed, 16 reused; 0.1 s
build B-0786A721: xenium config 1.2 (mean, universe surface, primary segmentation nucleus), 2 patients, 62 genes, 16 variants; per-patient effects: 0 computed, 16 reused; 0.1 s
PASS  Our cell matrix reproduces the instrument's -- Counting quality-passed transcripts per cell from the raw transcript table gives exactly the count matrix the instrument shipped, in 2 of 2 sections.
PASS  Nucleus counts never exceed cell counts -- For every cell and gene the nucleus-only count is at most the whole-cell count. The nucleus holds 40% to 41% of a section's assigned transcripts.
PASS  The cell-label rule agrees with the annotation shipped with the data -- In Sample1, of the cells the rule calls tumour, 94% (expanded cell) and 93% (nucleus only) are annotated cancer or DCIS; of those it calls reference, 99.9% and 99.5% are annotated immune, fibroblast, smooth muscle, adipocyte or myoepithelial. Cells the annotation leaves unassigned are not counted. Threshold: 90%.
PASS  ERBB2 ranks high in HER2-positive tumours -- Both tumours are reported HER2-positive. ERBB2 ranks #1 of 253 genes (primary variant). Threshold: top 10%.
PASS  Shuffled labels give no signal -- With tumour and reference labels shuffled among the cells of each section, the best gene scores 0.504. The real rank-20 score is 0.694 (0.5 means no difference).
PASS  Recomputing a cached step gives the same numbers -- One per-patient step recomputed from the stored counts and compared with its cached result: largest difference 0.
PASS  Same inputs and method give the same build -- Rebuilding with identical input hashes and method returned build B-38D2F37F without recomputing anything.
LIMIT A strict normal-tissue filter would remove approved targets -- GTEx (gtex_v8) median expression reaches 10 TPM in 36 of 52 normal tissues for ERBB2, 14 for TACSTD2, 7 for NECTIN4, 46 for F3, 6 for FOLR1. A filter that allowed at most 5 such tissues would remove 5 of these 5 antigens of approved antibody-drug conjugates, and 7 of the 10 top-ranked surface proteins of build B-0786A721. Normal-tissue expression is therefore shown as a column and not used as a filter.
LIMIT Patients as the unit: not testable -- This cohort has 2 patients, too few for any patient-level test. Every rank here is descriptive.
  surface annotation: 19324 genes, 1612 called surface by >= 3 of 5 databases
  normal tissue: 1245 genes x 52 tissues (gtex_v8)
  Crop1: patient PT-0583C3BC / section SE-A368B805  205697 transcripts, 280 genes; cell: 2002 cells, 100% of gene transcripts; nucleus: 2002 cells, 51% of gene transcripts; proseg: 1992 cells, 94% of gene transcripts; a Proseg cell shares a median 69% of its transcripts with one instrument cell
build B-0CDDB0E4: crop config 1.0 (mean, universe all, primary segmentation cell), 1 patient, 188 genes, 24 variants; per-patient effects: 12 computed, 0 reused; 0.6 s
build B-58850207: crop config 1.1 (mean, universe all, primary segmentation proseg), 1 patient, 188 genes, 24 variants; per-patient effects: 0 computed, 12 reused; 0.1 s
build B-E4B9E371: crop config 1.2 (mean, universe surface, primary segmentation proseg), 1 patient, 38 genes, 24 variants; per-patient effects: 0 computed, 12 reused; 0.1 s
PASS  All three segmentations count the same transcripts -- 205,697 transcripts appear in both archives under the same IDs. Of the 169,459 quality-passed gene transcripts, the instrument's cells hold 100%, their nuclei 51% and Proseg's cells 94%.
PASS  Proseg draws different cells, not the same cells renamed -- Proseg finds 1,992 cells and the instrument 2,002. A Proseg cell shares a median 69% of its transcripts with its best-matching instrument cell, and 9,466 transcripts are assigned by one and left out by the other. Threshold: below 90%.
PASS  Nucleus counts never exceed cell counts -- For every cell and gene the nucleus-only count is at most the whole-cell count.
PASS  Shuffled labels give no signal -- With tumour and reference labels shuffled among the cells of each section, the best gene scores 0.526. The real rank-20 score is 0.692 (0.5 means no difference).
PASS  Recomputing a cached step gives the same numbers -- One per-patient step recomputed from the stored counts and compared with its cached result: largest difference 0.
PASS  Same inputs and method give the same build -- Rebuilding with identical input hashes and method returned build B-58850207 without recomputing anything.
LIMIT A strict normal-tissue filter would remove approved targets -- GTEx (gtex_v8) median expression reaches 10 TPM in 36 of 52 normal tissues for ERBB2, 14 for TACSTD2, 7 for NECTIN4, 46 for F3, 6 for FOLR1. A filter that allowed at most 5 such tissues would remove 5 of these 5 antigens of approved antibody-drug conjugates, and 8 of the 10 top-ranked surface proteins of build B-E4B9E371. Normal-tissue expression is therefore shown as a column and not used as a filter.
LIMIT Patients as the unit: not testable -- This cohort has 1 patient, too few for any patient-level test. Every rank here is descriptive.
```

Builds, spot cohort:

```
  build_id config  n_patients  n_genes  computed  reused  secs     code_sha                                                     note
B-67F0BD8F    1.0           4    13740        24       0  30.6 94b6fd4db053                                 arrival 1: four patients
B-1813AD3C    1.0           6    13866        12      24  34.6 94b6fd4db053                                  arrival 2: six patients
B-257CD40A    1.1           6    13866         0      36   0.6 94b6fd4db053               method release 1.1: median across patients
B-F63F794F    1.2           6     1013         0      36   0.4 94b6fd4db053                method release 1.2: surface proteins only
B-E1B2CBAB    1.1           4    13740         0      24   0.4 94b6fd4db053 counterfactual: data of B-67F0BD8F, method of B-257CD40A
```

Builds, single-cell cohort:

```
  build_id config  n_patients  n_genes  computed  reused  secs     code_sha                                                     note
B-8CDAA4D7    1.0           1      263         8       0  15.6 94b6fd4db053                arrival 1: one patient, cell segmentation
B-D294019A    1.0           2      253         8       8  11.3 94b6fd4db053                                  arrival 2: two patients
B-38D2F37F    1.1           2      253         0      16   0.1 94b6fd4db053                  method release 1.1: nucleus-only counts
B-0786A721    1.2           2       62         0      16   0.1 94b6fd4db053                method release 1.2: surface proteins only
B-CDE7CC43    1.1           1      263         0       8   0.1 94b6fd4db053 counterfactual: data of B-8CDAA4D7, method of B-38D2F37F
```

Builds, independent segmentation:

```
  build_id config  n_patients  n_genes  computed  reused  secs     code_sha                                      note
B-0CDDB0E4    1.0           1      188        12       0   0.6 94b6fd4db053       first build: the instrument's cells
B-58850207    1.1           1      188         0      12   0.1 94b6fd4db053        method release 1.1: Proseg's cells
B-E4B9E371    1.2           1       38         0      12   0.1 94b6fd4db053 method release 1.2: surface proteins only
```

The last row of the first two tables is the counterfactual build (old data, new method) that `explain` made to split a rank change
into its data part and its method part.

Robustness: of the 100 genes in the spot cohort's all-gene top 100 (build 3), 10 are in the top 100 under all 12 variants,
25 under at least 10, and 37 under 3 or fewer. Of its surface-only top 25 (build 4), 5 hold under all 12 and 9 under at least 10.
Of the single-cell top 20 (build 3), 17 hold under all 16 variants.

## Limits

- Six patients, two patients and one crop. In the spot cohort, with patients as the unit of replication, no gene passes adjusted p < 0.05.
  The other two are too small for any patient-level test. Every ranking here is descriptive.
- Expanded cell and nucleus only share the same nuclei. Proseg is an independent model, but it is tested on one 450 um crop of about
  2,000 cells, with the parameters its authors chose.
- The score compares tumour cells with the other cells of a section. A readout that depends on each cell's exact content
  (cell typing of rare populations, co-expression, neighbourhood analysis) can react to segmentation far more than this one does.
- Switching the primary segmentation recomputes nothing, because every segmentation is scored in every build.
  Adding a further segmentation would recompute only that segmentation's steps.
- The Xenium panels are targeted (253 and 188 ranked genes), so ERBB2 and TROP2 near the top partly reflect how the panel was designed.
- Visium spots mix several cells. In the Xenium data the marker rule counts normal luminal epithelium as tumour.
- GTEx values are RNA in bulk tissue from deceased donors. They say nothing about protein on the cell surface or about which cells
  in a tissue carry the transcript, and a count of tissues at 10 TPM is a crude summary.
- The score finds tumour-enriched RNA. EPCAM, claudins and CDH1 rank high and are expressed in normal epithelium throughout the body;
  the normal-tissue column shows that, and nothing here weighs it.
- Robustness across pipeline variants is not biological validity.
- The watchlist gene symbols were mapped by hand from ChEMBL mechanism-of-action records of antibody-drug conjugates.

## Files

- `target_dossier.py`: the hub and the pipeline.
- `docs/`: the dossier page (`index.html`), its data (`data.js`) and low-resolution H&E thumbnails. Served by GitHub Pages.
- `results/target_ranks.csv`: spot cohort, every gene's rank in the four builds, its robustness in build 3, its surface-database count
  and, where fetched, the number of normal tissues at 10 TPM.
- `results/target_ranks_single_cell.csv`, `results/target_ranks_independent_segmentation.csv`: the same for the other two,
  plus the rank under each segmentation.
- `lineage/build_manifests.json`, `lineage/raw_objects.csv`: what each build was made from.

## Data

- Wu and Swarbrick (2021), spatial transcriptomics data of "A single-cell and spatially resolved atlas of human breast cancers".
  Zenodo, doi:10.5281/zenodo.4739739, CC-BY-4.0.
- Janesick et al. (2023), 10x Genomics Xenium FFPE human breast cancer preview data, taken from the mirror by Jin et al.,
  "Spatial Transcriptomics Data for jazzPanda". Zenodo, doi:10.5281/zenodo.18149456, CC-BY-4.0.
- Lazic, "SegTraQ tutorial data": a crop of a Xenium human breast cancer section (GEO GSM9509160, Bilous et al.) with a Proseg 3.2.0
  segmentation. Zenodo, doi:10.5281/zenodo.24906910, CC-BY-4.0.
- Carlson and Smallegan, "The accessible human surfaceome", release 1.4.0. Zenodo, doi:10.5281/zenodo.24853723, CC0.
- GTEx Portal, release `gtex_v8` (GTEx Analysis Release V8), median gene expression by tissue. It is used only as
  normal-tissue context; no rank uses it.
  The data used for the analyses described in this manuscript were obtained from: the GTEx Portal on 12/23/26.
  The values shown on the page and stored in `docs/data.js` do not reflect the most current data available from the
  GTEx Portal: newer releases have been published since V8.
  The GTEx Portal has not endorsed this project. Licence: https://www.gtexportal.org/home/license.

No raw data is included here. The page holds derived values only.

## Licence

The code and the page are under the MIT licence, see `LICENSE`. The derived values in `docs/data.js` and `results/`, and the tissue images in `docs/`,
come from the sources above and keep their terms: CC BY 4.0 for the Visium, Xenium and crop data, CC0 for the surface-protein table,
and the GTEx Portal Data License for the normal-tissue values.

To cite this work, use the "Cite this repository" button on GitHub or the file `CITATION.cff`.
