# Target dossier that rebuilds itself: working demo

A target dossier is one page per drug target: the evidence, how robust it is, and its history.
This demo generates that page from raw spatial transcriptomics files, and can say for every number
where it came from and why it changed.

**Live demo:** https://alinejad-a.github.io/target-dossier-demo/#ERBB2

Built by Alireza Alinejad.

It runs on two public breast cancer cohorts:

| Cohort | Data | Unit | What it adds |
|---|---|---|---|
| Spot cohort | 10x Visium, 6 patients (Wu et al. 2021) | spot | data arrivals, a method change, a patient-level test |
| Single-cell cohort | 10x Xenium, 2 HER2-positive patients (Janesick et al. 2023) | cell | two segmentations built from the same raw transcripts |

Both end with a build that ranks surface proteins only, so the list reads like candidate targets.

## What it demonstrates

| Decision | In this demo |
|---|---|
| Identity spine | `patient -> sample -> section -> unit`, IDs minted from natural keys; a spot or cell is `section_id:barcode`, never a bare barcode |
| Immutable raw | every input file is registered by sha256 in a content-addressed, read-only `raw/` zone; the pipeline reads only from there |
| Derived data per segmentation | the Xenium transcript table is stored once; each segmentation gets its own count matrix, labels and effects, keyed by `section + segmentation` |
| One store per shape | DuckDB catalog (a single-file stand-in for PostgreSQL), Parquet for unit, label and effect tables, Zarr (AnnData) for count matrices, joined by ID |
| Lineage by default | each build stores a manifest: input hashes, label-rule hashes, parameters, surface-list hash, code hash. Build IDs are derived from that manifest |
| Consent per query | the cohort of a build is a SQL query that joins the `consent` table every time |
| The dossier | every gene ranked under 12 or 16 pipeline variants, incremental rebuilds, and `explain(build_a, build_b)` that names the cause of a rank change |

## Results in short

Spot cohort, ERBB2 (primary variant): rank 240 with four patients, 17 after two more patients arrive, 134 when the
method changes from mean to median across patients, and 20 of 1,013 once only surface proteins are ranked.
The surface-only top 15: F11R, EPCAM, DDR1, PLPP2, CLDN4, SDC1, TMEM9, TMEM132A, SLC5A6, CDH1, CXCL16, IGF2R, CLDN3, EFNA1, CLDN7.
PTK7 is 16th, ERBB2 20th, CD47 21st, NECTIN4 28th, ERBB3 30th.
The ranks of the first three builds are identical to the first release of this demo.

Single-cell cohort: counting quality-passed transcripts per cell from the raw transcript table reproduces the instrument's
count matrix exactly in both sections. Under the two segmentations (expanded cell, nucleus only):

- ERBB2 ranks 1st under both. TACSTD2 (TROP2) ranks 2nd and 3rd.
- 18 of the top 20 genes are the same. MYO5B and JUP are in the top 20 only with expanded cells, CTTN and ENAH only with nuclei.
- Rank correlation over 253 genes is 0.98, but 75 genes move more than 10 places and 25 move more than 20. The largest move is TOMM7, from 204 to 109.
- Surface-only top 10: ERBB2, TACSTD2, ABCC11, CD9, LYPD3, SLC5A6, CEACAM6, DSC2, ADAM9, SDC4. Nine of them are in the top 10 under all 16 variants.

So in this data the top of the list survives re-segmentation and the middle does not. With two patients that is an observation, not a finding.

## Run it

```
pip install -r requirements.txt
```

1. Spot cohort: download `filtered_count_matrices.tar.gz`, `spatial.tar.gz` and `metadata.tar.gz` from Zenodo record 4739739
   (doi:10.5281/zenodo.4739739, CC-BY-4.0) and unpack each into `data/visium/x_<archive name>/`
   (for example `data/visium/x_spatial/spatial/CID4290_spatial/...`).
2. Single-cell cohort: download `Xenium_human_breast_samples.zip` (2.1 GB) from Zenodo record 18149456
   (doi:10.5281/zenodo.18149456, CC-BY-4.0) and unpack it into `data/xenium/`.
3. Surface proteins: download `triage-runs-genome-with-reasoning.tsv` from Zenodo record 24853723
   (doi:10.5281/zenodo.24853723, CC0) into `data/`.
4. Run:

```
python target_dossier.py --hub hub demo \
    --visium data/visium \
    --xenium data/xenium/Xenium_human_breast_samples \
    --surface data/triage-runs-genome-with-reasoning.tsv \
    --out docs
```

This takes about three minutes on two cores and rewrites `docs/data.js`, `results/` and `lineage/`.
Then serve the page: `python -m http.server --directory docs`.

Other commands: `top <cohort> <build>`, `explain <cohort> <build_a> <build_b> GENE...`.

## Choices made for the demo (each is a parameter or one function)

Both cohorts

- Score per patient: is the gene higher in tumour units than in reference units of the same section.
  Two statistics: AUC (Mann-Whitney) and difference of means. Two normalisations: log CP10k and analytic Pearson residuals.
- Robustness of a gene = in how many variants it ranks in the top N of its build.
- Surface filter: a gene counts as a surface protein if at least 3 of 5 databases (UniProt, GO, SURFY, CSPA, HPA) list it,
  using the five database columns of the table in Zenodo 24853723 and none of its other columns.
  With a threshold of 2 the spot-cohort list also contained P4HB (endoplasmic reticulum) and CTTN (cytoskeleton),
  and ERBB2 ranked 28th instead of 20th. The list's hash is recorded in every surface build.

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

## What this run produced

```
  surface annotation: 19324 genes, 1612 called surface by >= 3 of 5 databases
  CID4290: patient PT-6DA875A1 / sample SA-0DFE836F / section SE-4932E449  2432 spots x 19237 genes, 25087057 counts, subtype ER
  CID4465: patient PT-BF1EED93 / sample SA-D84F2728 / section SE-51CDD0A9  1211 spots x 19237 genes, 16375879 counts, subtype TNBC
  CID44971: patient PT-78809C75 / sample SA-9B6B1D61 / section SE-0DC76BEB  1162 spots x 19237 genes, 13179990 counts, subtype TNBC
  CID4535: patient PT-3A6F75B6 / sample SA-9247AF68 / section SE-57754692  1127 spots x 19237 genes, 15118528 counts, subtype ER
build B-67F0BD8F: visium config 1.0 (mean, universe all, primary segmentation spot), 4 patients, 13740 genes, 12 variants; per-patient effects: 24 computed, 0 reused; 30.3 s
  1142243F: patient PT-D59C12A1 / sample SA-AA5D58EE / section SE-7D3BD2F2  4784 spots x 28402 genes, 28787563 counts, subtype TNBC
  1160920F: patient PT-43F0E357 / sample SA-0AE7232E / section SE-C30C8236  4895 spots x 28402 genes, 58593463 counts, subtype TNBC
build B-1813AD3C: visium config 1.0 (mean, universe all, primary segmentation spot), 6 patients, 13866 genes, 12 variants; per-patient effects: 12 computed, 24 reused; 35.2 s
build B-257CD40A: visium config 1.1 (median, universe all, primary segmentation spot), 6 patients, 13866 genes, 12 variants; per-patient effects: 0 computed, 36 reused; 0.6 s
build B-F63F794F: visium config 1.2 (median, universe surface, primary segmentation spot), 6 patients, 1013 genes, 12 variants; per-patient effects: 0 computed, 36 reused; 0.4 s
PASS  Epithelial markers rank at the top -- EPCAM, KRT8, KRT18, KRT19 and CDH1 all rank within the top 0.5% of 13,866 genes (build B-257CD40A, all genes, primary variant). Threshold: top 5%.
PASS  Stromal and immune markers rank at the bottom -- COL1A1, COL1A2, DCN, LUM, PTPRC and CD3E all rank below the 96.6th percentile (build B-257CD40A). Threshold: below the 90th.
PASS  Shuffled labels give no signal -- With tumour and reference labels shuffled among the spots of each section, the best gene scores 0.525. The real rank-100 score is 0.621 (0.5 means no difference).
PASS  Recomputing a cached step gives the same numbers -- One per-patient step recomputed from the stored counts and compared with its cached result: largest difference 0.
PASS  Same inputs and method give the same build -- Rebuilding with identical input hashes and method returned build B-257CD40A without recomputing anything.
PASS  The surface filter keeps membrane proteins and drops intracellular ones -- Build B-F63F794F ranks 1,013 genes that at least 3 of 5 surface-protein databases list. EPCAM, ERBB2, CDH1 are in; KRT8, KRT18, KRT19, GAPDH are out.
LIMIT Patients as the unit: same direction, too few patients -- Paired pseudobulk test, tumour vs reference, 6 patients (build B-257CD40A): the direction agrees with the dossier score (Spearman 0.71; 100 of the top 100 genes are higher in tumour), but 0 of 13,453 genes pass adjusted p < 0.05. This cohort is too small to prove any single target.
  surface annotation: 19324 genes, 1612 called surface by >= 3 of 5 databases
  Sample1: patient PT-0C2D00E0 / section SE-047B01B7  167780 cells x 313 genes; 42638083 transcripts read, cell matrix 32102954 counts, nucleus matrix 13094803 (41%); vendor matrix reproduced: True; nucleus within cell: True; 36 s
build B-8CDAA4D7: xenium config 1.0 (mean, universe all, primary segmentation cell), 1 patients, 263 genes, 16 variants; per-patient effects: 8 computed, 0 reused; 16.2 s
  Sample2: patient PT-C123518C / section SE-DACE911D  142272 cells x 280 genes; 15643054 transcripts read, cell matrix 12711895 counts, nucleus matrix 5112964 (40%); vendor matrix reproduced: True; nucleus within cell: True; 20 s
build B-D294019A: xenium config 1.0 (mean, universe all, primary segmentation cell), 2 patients, 253 genes, 16 variants; per-patient effects: 8 computed, 8 reused; 12.6 s
build B-38D2F37F: xenium config 1.1 (mean, universe all, primary segmentation nucleus), 2 patients, 253 genes, 16 variants; per-patient effects: 0 computed, 16 reused; 0.1 s
build B-0786A721: xenium config 1.2 (mean, universe surface, primary segmentation nucleus), 2 patients, 62 genes, 16 variants; per-patient effects: 0 computed, 16 reused; 0.1 s
PASS  Our cell matrix reproduces the instrument's -- Counting quality-passed transcripts per cell from the raw transcript table gives exactly the count matrix the instrument shipped, in 2 of 2 sections.
PASS  Nucleus counts never exceed cell counts -- For every cell and gene the nucleus-only count is at most the whole-cell count. The nucleus holds 40% to 41% of a section's assigned transcripts.
PASS  The cell-label rule agrees with the annotation shipped with the data -- In Sample1, of the cells the rule calls tumour, 94% (expanded cell) and 93% (nucleus only) are annotated cancer or DCIS; of those it calls reference, 99.9% and 99.5% are annotated immune, fibroblast, smooth muscle, adipocyte or myoepithelial. Cells the annotation leaves unassigned are not counted. Threshold: 90%.
PASS  ERBB2 ranks high in HER2-positive tumours -- Both tumours are reported HER2-positive. ERBB2 ranks #1 of 253 genes (primary variant). Threshold: top 10%.
PASS  Shuffled labels give no signal -- With tumour and reference labels shuffled among the cells of each section, the best gene scores 0.504. The real rank-20 score is 0.694 (0.5 means no difference).
PASS  Recomputing a cached step gives the same numbers -- One per-patient step recomputed from the stored counts and compared with its cached result: largest difference 0.
PASS  Same inputs and method give the same build -- Rebuilding with identical input hashes and method returned build B-38D2F37F without recomputing anything.
LIMIT Patients as the unit: not testable -- This cohort has 2 patients, too few for any patient-level test. Every rank here is descriptive.
```

Builds, spot cohort:

```
  build_id config  n_patients  n_genes  computed  reused  secs     code_sha                                                     note
B-67F0BD8F    1.0           4    13740        24       0  30.3 16c8ea97dc89                                 arrival 1: four patients
B-1813AD3C    1.0           6    13866        12      24  35.2 16c8ea97dc89                                  arrival 2: six patients
B-257CD40A    1.1           6    13866         0      36   0.6 16c8ea97dc89               method release 1.1: median across patients
B-F63F794F    1.2           6     1013         0      36   0.4 16c8ea97dc89                method release 1.2: surface proteins only
B-E1B2CBAB    1.1           4    13740         0      24   0.5 16c8ea97dc89 counterfactual: data of B-67F0BD8F, method of B-257CD40A
```

Builds, single-cell cohort:

```
  build_id config  n_patients  n_genes  computed  reused  secs     code_sha                                                     note
B-8CDAA4D7    1.0           1      263         8       0  16.2 16c8ea97dc89                arrival 1: one patient, cell segmentation
B-D294019A    1.0           2      253         8       8  12.6 16c8ea97dc89                                  arrival 2: two patients
B-38D2F37F    1.1           2      253         0      16   0.1 16c8ea97dc89                  method release 1.1: nucleus-only counts
B-0786A721    1.2           2       62         0      16   0.1 16c8ea97dc89                method release 1.2: surface proteins only
B-CDE7CC43    1.1           1      263         0       8   0.1 16c8ea97dc89 counterfactual: data of B-8CDAA4D7, method of B-38D2F37F
```

The last row of each table is the counterfactual build (old data, new method) that `explain` made to split a rank change
into its data part and its method part.

Robustness: of the 100 genes in the spot cohort's all-gene top 100 (build 3), 10 are in the top 100 under all 12 variants,
25 under at least 10, and 37 under 3 or fewer. Of its surface-only top 25 (build 4), 5 hold under all 12 and 9 under at least 10.
Of the single-cell top 20 (build 3), 17 hold under all 16 variants.

## Limits

- Six patients and two patients. In the spot cohort, with patients as the unit of replication, no gene passes adjusted p < 0.05.
  The single-cell cohort is too small for any patient-level test. Every ranking here is descriptive.
- The two segmentations are the two unit definitions the instrument ships, expanded cell and nucleus only. They share the same
  nuclei. Two independent segmentation models (for example a transcript-based one) would differ more.
- Switching the primary segmentation recomputes nothing, because both segmentations are scored in every build.
  Adding a third segmentation would recompute only that segmentation's steps.
- The Xenium panel is targeted (253 ranked genes), so ERBB2 and TROP2 at the top partly reflect how the panel was designed.
- Visium spots mix several cells. In the single-cell cohort the marker rule counts normal luminal epithelium as tumour.
- The score finds tumour-enriched RNA. The surface filter removes intracellular genes, but there is no normal-tissue filter:
  EPCAM, claudins and CDH1 rank high and are expressed in normal epithelium throughout the body.
- Robustness across pipeline variants is not biological validity.
- The watchlist gene symbols were mapped by hand from ChEMBL mechanism-of-action records of antibody-drug conjugates.

## Files

- `target_dossier.py`: the hub and the pipeline.
- `docs/`: the dossier page (`index.html`), its data (`data.js`) and low-resolution H&E thumbnails. Served by GitHub Pages.
- `results/target_ranks.csv`: spot cohort, every gene's rank in the four builds, its robustness in build 3 and its surface-database count.
- `results/target_ranks_single_cell.csv`: single-cell cohort, the same plus the rank under each segmentation.
- `lineage/build_manifests.json`, `lineage/raw_objects.csv`: what each build was made from.

## Data

- Wu and Swarbrick (2021), spatial transcriptomics data of "A single-cell and spatially resolved atlas of human breast cancers".
  Zenodo, doi:10.5281/zenodo.4739739, CC-BY-4.0.
- Janesick et al. (2023), 10x Genomics Xenium FFPE human breast cancer preview data, taken from the mirror by Jin et al.,
  "Spatial Transcriptomics Data for jazzPanda". Zenodo, doi:10.5281/zenodo.18149456, CC-BY-4.0.
- Carlson and Smallegan, "The accessible human surfaceome", release 1.4.0. Zenodo, doi:10.5281/zenodo.24853723, CC0.

No raw data is included here. The page holds derived values only.
