# Target dossier that rebuilds itself

A working demo of one idea: a drug-target dossier should be a page that is rebuilt from raw files by one command,
and that can say for every number where it came from and why it changed.

**Live demo:** https://alinejad-a.github.io/target-dossier-demo/#ERBB2

One Python file (`target_dossier.py`) turns raw spatial transcriptomics files into a ranked list of tumour-enriched genes
under 12 pipeline variants, keeps the lineage of every build, and explains each rank change as a data change or a method change.
The demo runs on six public breast cancer Visium sections.

Built by Alireza Alinejad.

## What it demonstrates

| Decision | In this demo |
|---|---|
| Identity spine | `patient -> sample -> section -> spot`, IDs minted from natural keys; a spot is `section_id:barcode`, never a bare barcode |
| Immutable raw | every input file is registered by sha256 in a content-addressed, read-only `raw/` zone; the pipeline reads only from there |
| One store per shape | DuckDB catalog (a single-file stand-in for PostgreSQL), Parquet for spot, label and effect tables, Zarr (AnnData) for count matrices, joined by ID |
| Lineage by default | each build stores a manifest: input hashes, label-rule hashes, parameters, code hash. Build IDs are derived from that manifest |
| Consent per query | the cohort of a build is a SQL query that joins the `consent` table every time |
| The dossier | 12 pipeline variants per build, incremental rebuilds, and `explain(build_a, build_b)` that names the cause of a rank change |

## Run it

Needs Python 3.10+, numpy, scipy, pandas, pyarrow, duckdb, anndata, zarr, pillow.

1. Download `filtered_count_matrices.tar.gz`, `spatial.tar.gz` and `metadata.tar.gz` from Zenodo record 4739739
   (doi:10.5281/zenodo.4739739, CC-BY-4.0) and unpack each into `data/x_<archive name>/`
   (for example `data/x_spatial/spatial/CID4290_spatial/...`).
2. `pip install -r requirements.txt`
3. `python target_dossier.py --hub hub demo --raw data --out docs`

Other commands: `ingest`, `build --config 1.1`, `top <build>`, `explain <build_a> <build_b> GENE...`.

## Choices made for the demo (each is a parameter or one function)

- Score per patient: is the gene higher in pathologist-annotated tumour spots than in reference spots of the same section.
  Two statistics: AUC (Mann-Whitney) and difference of means. Combined across patients by mean (release 1.0) or median (release 1.1).
- 12 variants = 2 normalisations (log CP10k, analytic Pearson residuals) x 2 statistics x 3 region-label versions
  (invasive cancer vs all non-malignant tissue; invasive cancer + DCIS vs non-malignant; invasive cancer vs stroma only).
  Primary variant: log CP10k, invasive vs non-malignant, AUC.
- Robustness of a gene = in how many of the 12 variants it ranks in the top 100.
- Gene universe: measured in every section of the cohort, detected in at least 5% of spots in at least one patient, mitochondrial and ribosomal genes excluded.
- Arrival 1 = the four `CID*` sections, arrival 2 = the two `*F` sections (split by ID prefix, not by result).

## What this run produced

```
  CID4290: patient PT-6DA875A1 / sample SA-0DFE836F / section SE-4932E449  2432 spots x 19237 genes, 25087057 counts, subtype ER
  CID4465: patient PT-BF1EED93 / sample SA-D84F2728 / section SE-51CDD0A9  1211 spots x 19237 genes, 16375879 counts, subtype TNBC
  CID44971: patient PT-78809C75 / sample SA-9B6B1D61 / section SE-0DC76BEB  1162 spots x 19237 genes, 13179990 counts, subtype TNBC
  CID4535: patient PT-3A6F75B6 / sample SA-9247AF68 / section SE-57754692  1127 spots x 19237 genes, 15118528 counts, subtype ER
build B-0B6DAF5F: config 1.0 (mean), 4 patients, 13740 genes, 12 variants; per-patient effects: 24 computed, 0 reused; 28.4 s
  1142243F: patient PT-D59C12A1 / sample SA-AA5D58EE / section SE-7D3BD2F2  4784 spots x 28402 genes, 28787563 counts, subtype TNBC
  1160920F: patient PT-43F0E357 / sample SA-0AE7232E / section SE-C30C8236  4895 spots x 28402 genes, 58593463 counts, subtype TNBC
build B-9D641096: config 1.0 (mean), 6 patients, 13866 genes, 12 variants; per-patient effects: 12 computed, 24 reused; 36.1 s
build B-A2943B31: config 1.1 (median), 6 patients, 13866 genes, 12 variants; per-patient effects: 0 computed, 36 reused; 0.7 s
PASS  Epithelial markers rank at the top -- EPCAM, KRT8, KRT18, KRT19 and CDH1 all rank within the top 0.5% of 13,866 genes (primary variant). Threshold: top 5%.
PASS  Stromal and immune markers rank at the bottom -- COL1A1, COL1A2, DCN, LUM, PTPRC and CD3E all rank below the 96.6th percentile. Threshold: below the 90th.
PASS  Shuffled region labels give no signal -- With tumour and reference labels shuffled inside each section, the best gene scores 0.525. The real rank-100 score is 0.621 (0.5 means no difference).
PASS  Recomputing a cached step gives the same numbers -- One per-patient step recomputed from the stored counts and compared with its cached result: largest difference 0.
PASS  Same inputs and method give the same build -- Rebuilding with identical input hashes and method returned build B-A2943B31 without recomputing anything.
LIMIT Patients as the unit: same direction, too few patients -- Paired pseudobulk test, tumour vs reference, 6 patients: the direction agrees with the dossier score (Spearman 0.71; 100 of the top 100 genes are higher in tumour), but 0 of 13,453 genes pass adjusted p < 0.05. This cohort is too small to prove any single target.
```

Builds:

```
  build_id config  n_patients  n_genes  computed  reused  secs     code_sha
B-0B6DAF5F    1.0           4    13740        24       0  28.4 291a5e801ef5
B-9D641096    1.0           6    13866        12      24  36.1 291a5e801ef5
B-A2943B31    1.1           6    13866         0      36   0.7 291a5e801ef5
B-BBB47F66    1.1           4    13740         0      24   0.4 291a5e801ef5
```

The fourth row is the counterfactual build (old data, new method) that `explain` made to split a rank change into its data part and its method part.

Example, ERBB2 (primary variant): rank 240 in build 1, 17 in build 2, 134 in build 3;
in the top 100 under 1 of 12 variants in build 3.
Of the 100 genes in the primary top 100 of build 3, 10 are in the top 100 under all 12 variants,
25 under at least 10, and 37 under 3 or fewer.

## Limits

- Six patients. With patients as the unit of replication no gene passes adjusted p < 0.05 (see the last check above). The ranking is descriptive.
- Visium spots mix several cells; "tumour" spots contain stroma and immune cells.
- No segmentation variants: there is no cell segmentation in spot data. Variants here are the cheap ones (normalisation, statistic, label version).
- The score finds tumour-enriched RNA. Housekeeping and epithelial genes rank high; a real target screen would add surface-protein and normal-tissue filters.
- Robustness across pipeline variants is not biological validity.
- The watchlist gene symbols were mapped by hand from ChEMBL mechanism-of-action records of antibody-drug conjugates.

## Files

- `target_dossier.py`: the hub and the pipeline.
- `docs/`: the dossier page (`index.html`), its data (`data.js`) and low-resolution H&E thumbnails. GitHub Pages serves this folder.
- `results/target_ranks.csv`: every gene's rank in the three builds and its robustness in build 3.
- `lineage/build_manifests.json`, `lineage/raw_objects.csv`: what each build was made from.

To view the page locally: `python -m http.server --directory docs`, then open `http://localhost:8000/#ERBB2`.

Data: Wu and Swarbrick (2021), spatial transcriptomics data of "A single-cell and spatially resolved atlas of human breast cancers",
Zenodo, doi:10.5281/zenodo.4739739, CC-BY-4.0. No raw data is included here.
