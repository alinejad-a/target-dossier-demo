#!/usr/bin/env python3
"""target_dossier.py -- a target dossier that rebuilds itself (demo).

A small "hub" for spatial transcriptomics sections plus a scoring pipeline whose
every number can be traced back to raw inputs, segmentation, label version and parameters.

  identity spine   patient -> sample -> section -> unit (spot or cell); IDs are minted, a barcode is not an identity
  raw zone         content-addressed, read-only copies of every input file (sha256)
  derived data     one count matrix per section AND segmentation; raw transcripts are never edited
  stores           DuckDB catalog (stand-in for PostgreSQL), Parquet unit/label/effect tables,
                   Zarr (AnnData) count matrices -- joined by ID
  lineage          every build records its inputs by hash, label rules, parameters and code hash
  consent          checked in the cohort query of every build

Three cohorts are supported (see PROFILES):
  visium   Wu et al., spatial transcriptomics of human breast cancers (Zenodo 4739739, CC-BY-4.0); spots
  xenium   Janesick et al. 2023, Xenium human breast cancer, as mirrored in Zenodo 18149456 (CC-BY-4.0); cells,
           under two segmentations of the same transcripts
  crop     a 450 um Xenium breast cancer crop with the instrument's and a Proseg segmentation of the same
           transcripts (SegTraQ tutorial data, Zenodo 24906910, CC-BY-4.0)
"""
from __future__ import annotations
import argparse, datetime as dt, gzip, hashlib, inspect, io, json, os, pathlib, re, sys, time, zipfile
import numpy as np, pandas as pd, scipy.io, scipy.sparse as sp, scipy.stats as ss
import duckdb

EFFECT_CODE = "effects-1"          # bump when compute_effects changes: invalidates cached per-patient effects
SEGMENT_CODE = "segment-1"         # bump when the transcript-to-unit assignment changes
NORMS = ("logcp10k", "pearson")
STATS = ("auc", "meandiff")
PARAMS = {"min_compute_detect": 0.01, "min_units_per_group": 20, "exclude_gene_regex": r"^(?:MT-|RP[SL]\d)",
          "pearson_theta": 100.0, "surface_min_databases": 3, "transcript_min_qv": 20}
NORMAL_TPM = 10.0                  # a normal tissue "expresses" a gene at this median TPM or more (annotation only; ranks do not use it)
CONTROL_FEATURES = r"^(?:NegControl|BLANK|Unassigned|Deprecated|Intergenic|antisense)"

# marker genes of the cell-label rule (single-cell cohort); they are left out of the ranking, because a gene
# that defines the groups cannot also be scored between them
MARKERS = {"epithelial": ["EPCAM", "KRT8", "KRT7", "CDH1"],                                         # luminal epithelium
           "other": ["LUM", "POSTN", "PDGFRB", "PDGFRA", "PTPRC", "CD3E", "CD68", "MS4A1", "PECAM1", "VWF",   # stroma, immune, endothelium
                     "KRT5", "KRT14", "MYH11", "ACTA2"]}                                             # basal / myoepithelial, smooth muscle

PROFILES = {
    "visium": {
        "title": "Spot cohort", "assay": "10x Visium", "unit": "spot", "source": "zenodo:4739739",
        "dataset": "Wu and Swarbrick (2021), A single-cell and spatially resolved atlas of human breast cancers, spatial "
                   "transcriptomics data. Zenodo, doi:10.5281/zenodo.4739739, CC-BY-4.0.",
        "segmentations": {"spot": "capture spots as delivered (spot data has no cells to segment)"},
        "label_versions": {
            "invasive_vs_nonmalignant": "tumour = pathologist 'invasive cancer' spots; reference = all non-malignant tissue; DCIS excluded",
            "malignant_vs_nonmalignant": "tumour = invasive cancer + DCIS spots; reference = all non-malignant tissue",
            "invasive_vs_stroma": "tumour = invasive cancer spots; reference = stroma spots only",
        },
        "label_short": {"invasive_vs_nonmalignant": "Invasive cancer vs all non-malignant tissue",
                        "malignant_vs_nonmalignant": "Invasive cancer + DCIS vs non-malignant",
                        "invasive_vs_stroma": "Invasive cancer vs stroma only"},
        "seg_short": {"spot": "Spots"},
        "primary": {"norm": "logcp10k", "label": "invasive_vs_nonmalignant", "stat": "auc"},
        "min_detect_frac": 0.05, "exclude_genes": [], "lineage_inputs": ["matrix", "annotation"],
        "configs": {"1.0": {"aggregate": "mean", "universe": "all", "primary_seg": "spot", "top_n": 100},
                    "1.1": {"aggregate": "median", "universe": "all", "primary_seg": "spot", "top_n": 100},
                    "1.2": {"aggregate": "median", "universe": "surface", "primary_seg": "spot", "top_n": 25}},
        "caveat": "Six patients, Visium spots (each spot mixes several cells), and a score that only asks whether a gene is higher in "
                  "tumour regions than in the reference tissue of the same section. A high rank means tumour-enriched RNA in this cohort. "
                  "It does not make a gene a validated drug target, and robustness across pipeline variants is not biological validity.",
    },
    "xenium": {
        "title": "Single-cell cohort", "assay": "10x Xenium", "unit": "cell", "source": "zenodo:18149456",
        "dataset": "Janesick et al. (2023), 10x Genomics Xenium FFPE human breast cancer preview data (two HER2-positive tumours), taken from "
                   "the mirror by Jin et al., Spatial Transcriptomics Data for jazzPanda. Zenodo, doi:10.5281/zenodo.18149456, CC-BY-4.0.",
        "segmentations": {"cell": "the instrument's cells (each DAPI nucleus expanded by up to 15 um), with every transcript assigned to the cell",
                          "nucleus": "the same cells, with only the transcripts that lie inside the DAPI nucleus"},
        "label_versions": {
            "markers_strict": "tumour = cells with >= 3 luminal-epithelial marker transcripts and >= 3x more than non-tumour markers "
                              "(stroma, immune, endothelium, basal/myoepithelial); reference = the mirror rule; other cells excluded",
            "markers_lenient": "tumour = cells with >= 1 luminal-epithelial marker transcript and more than non-tumour markers; "
                               "reference = the mirror rule; other cells excluded",
        },
        "label_short": {"markers_strict": "strict cell labels", "markers_lenient": "lenient cell labels"},
        "seg_short": {"cell": "Expanded cell", "nucleus": "Nucleus only"},
        "primary": {"norm": "logcp10k", "label": "markers_strict", "stat": "auc"},
        "min_detect_frac": 0.02, "exclude_genes": MARKERS["epithelial"] + MARKERS["other"], "lineage_inputs": ["transcripts", "cells"],
        "configs": {"1.0": {"aggregate": "mean", "universe": "all", "primary_seg": "cell", "top_n": 20},
                    "1.1": {"aggregate": "mean", "universe": "all", "primary_seg": "nucleus", "top_n": 20},
                    "1.2": {"aggregate": "mean", "universe": "surface", "primary_seg": "nucleus", "top_n": 10}},
        "caveat": "Two patients and a targeted gene panel (313 genes in one section, 280 in the other; only shared genes are ranked). The two "
                  "segmentations are the two unit definitions the instrument ships (expanded cell and nucleus only), not two independent "
                  "segmentation models. Tumour cells are called by a marker rule, so normal luminal epithelium counts as tumour, and the marker "
                  "genes themselves are not ranked. Robustness is not biological validity.",
    },
    "crop": {
        "title": "Independent segmentation", "assay": "10x Xenium", "unit": "cell", "source": "zenodo:24906910",
        "dataset": "Lazic, SegTraQ tutorial data: a 450 um crop of a Xenium human breast cancer section (GEO GSM9509160, Bilous et al.), "
                   "with the instrument's segmentation and a Proseg 3.2.0 segmentation. Zenodo, doi:10.5281/zenodo.24906910, CC-BY-4.0.",
        "segmentations": {"cell": "the instrument's cells (each DAPI nucleus expanded by up to 15 um), with every transcript assigned to the cell",
                          "nucleus": "the instrument's cells, with only the transcripts that lie inside the DAPI nucleus",
                          "proseg": "cells drawn by Proseg 3.2.0, a model that segments from the transcripts themselves; it was run by the "
                                    "data's authors and leaves transcripts it reads as background unassigned"},
        "label_versions": {
            "markers_strict": "tumour = cells with >= 3 luminal-epithelial marker transcripts and >= 3x more than non-tumour markers "
                              "(stroma, immune, endothelium, basal/myoepithelial); reference = the mirror rule; other cells excluded",
            "markers_lenient": "tumour = cells with >= 1 luminal-epithelial marker transcript and more than non-tumour markers; "
                               "reference = the mirror rule; other cells excluded",
        },
        "label_short": {"markers_strict": "strict cell labels", "markers_lenient": "lenient cell labels"},
        "seg_short": {"cell": "Expanded cell", "nucleus": "Nucleus only", "proseg": "Proseg"},
        "primary": {"norm": "logcp10k", "label": "markers_strict", "stat": "auc"},
        "min_detect_frac": 0.02, "exclude_genes": MARKERS["epithelial"] + MARKERS["other"], "lineage_inputs": ["xenium_archive", "proseg_archive"],
        "configs": {"1.0": {"aggregate": "mean", "universe": "all", "primary_seg": "cell", "top_n": 20},
                    "1.1": {"aggregate": "mean", "universe": "all", "primary_seg": "proseg", "top_n": 20},
                    "1.2": {"aggregate": "mean", "universe": "surface", "primary_seg": "proseg", "top_n": 10}},
        "caveat": "One patient and one 450 um crop of about 2,000 cells, so this shows what an independent segmentation model does to a "
                  "ranking and nothing about the tumour type. Proseg was run by the data's authors; here its assignment of each transcript is "
                  "only re-counted. Tumour cells are called by a marker rule, and the marker genes themselves are not ranked. Robustness is "
                  "not biological validity.",
    },
}


def sha256_file(path, buf=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            b = fh.read(buf)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def jhash(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, default=str).encode()).hexdigest()


def mint(prefix, *natural_key):
    """Deterministic, idempotent ID from a natural key (re-ingesting returns the same ID)."""
    return prefix + "-" + hashlib.sha256("|".join(natural_key).encode()).hexdigest()[:8].upper()


def is_gzip(path):
    with open(path, "rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def open_raw(path):
    """Open a raw-zone file for reading bytes, gzip or plain (file names in the raw zone are hashes)."""
    return gzip.open(path, "rb") if is_gzip(path) else open(path, "rb")


def read_table(path, **kw):
    """pandas.read_csv on a raw-zone file (no extension): compression is sniffed from the first bytes."""
    return pd.read_csv(path, compression="gzip" if is_gzip(path) else None, **kw)


def classify_region(label, version):
    """Spot cohort: map a pathologist annotation string to tumour / reference / excluded under one label version."""
    l = "" if label is None or (isinstance(label, float) and np.isnan(label)) else str(label).lower()
    if l in ("", "nan", "na") or "artefact" in l or "uncertain" in l or "necrosis" in l:
        return "excluded"
    invasive = "invasive cancer" in l or "cancer trapped" in l
    dcis = "dcis" in l
    if version == "invasive_vs_nonmalignant":
        return "tumour" if invasive else ("excluded" if dcis else "reference")
    if version == "malignant_vs_nonmalignant":
        return "tumour" if (invasive or dcis) else "reference"
    if version == "invasive_vs_stroma":
        if invasive:
            return "tumour"
        return "reference" if l.startswith("stroma") else "excluded"
    raise ValueError(version)


def classify_cells(epi, other, version):
    """Single-cell cohort: label cells from marker-transcript counts (luminal epithelial vs all non-tumour markers)."""
    if version == "markers_strict":
        t, r = (epi >= 3) & (epi >= 3 * other), (other >= 3) & (other >= 3 * epi)
    elif version == "markers_lenient":
        t, r = (epi >= 1) & (epi > other), (other >= 1) & (other > epi)
    else:
        raise ValueError(version)
    out = np.full(len(epi), "excluded", dtype=object)
    out[t], out[r] = "tumour", "reference"
    return out


def _rule_sha(version):
    src = inspect.getsource(classify_region) + inspect.getsource(classify_cells) + json.dumps(MARKERS, sort_keys=True)
    return hashlib.sha256((src + version).encode()).hexdigest()[:12]


LABEL_RULE_SHA = {v: _rule_sha(v) for p in PROFILES.values() for v in p["label_versions"]}


def compute_effects(X, detect_frac, groups_by_label, norm, params, shuffle_seed=None):
    """Per-gene tumour-vs-reference effects inside ONE section, for several label versions at once.

    auc      = P(random tumour unit > random reference unit) on normalised values (Mann-Whitney U / n1 n2)
    meandiff = mean(normalised, tumour) - mean(normalised, reference)
    Genes detected in < min_compute_detect of the section's units are left at no effect (auc 0.5, diff 0).
    """
    n, g = X.shape
    tot = np.maximum(np.asarray(X.sum(1)).ravel().astype(np.float64), 1.0)
    gsum = np.asarray(X.sum(0)).ravel().astype(np.float64)
    keep = np.flatnonzero(detect_frac >= params["min_compute_detect"])
    Xc = X.tocsc()
    rng = np.random.default_rng(shuffle_seed) if shuffle_seed is not None else None
    masks, out = {}, {}
    for lv, grp in groups_by_label.items():
        t, r = np.flatnonzero(grp == "tumour"), np.flatnonzero(grp == "reference")
        if rng is not None:                      # known-answer test: break the label/expression link
            both = rng.permutation(np.concatenate([t, r]))
            t, r = np.sort(both[:len(t)]), np.sort(both[len(t):])
        masks[lv] = (t, r)
        out[lv] = {"auc": np.full(g, 0.5), "meandiff": np.zeros(g), "det_tumour": np.zeros(g), "det_reference": np.zeros(g)}
    clip, theta = np.sqrt(n), params["pearson_theta"]
    step = max(50, int(6e6 // max(n, 1)))        # keep a dense block near 6 million values
    for i0 in range(0, len(keep), step):
        idx = keep[i0:i0 + step]
        D = Xc[:, idx].toarray().astype(np.float32)
        if norm == "logcp10k":
            Z = np.log1p(D * (1e4 / tot)[:, None]).astype(np.float32)
        elif norm == "pearson":                  # analytic Pearson residuals (Lause et al. 2021)
            mu = np.outer(tot, gsum[idx]) / tot.sum()
            Z = np.clip((D - mu) / np.sqrt(mu + mu ** 2 / theta), -clip, clip).astype(np.float32)
        else:
            raise ValueError(norm)
        for lv, (t, r) in masks.items():
            nt, nr = len(t), len(r)
            if min(nt, nr) < params["min_units_per_group"]:
                continue
            Zt, Zr = Z[t], Z[r]
            R = ss.rankdata(np.concatenate([Zt, Zr], 0), axis=0)
            out[lv]["auc"][idx] = (R[:nt].sum(0) - nt * (nt + 1) / 2.0) / (float(nt) * nr)
            out[lv]["meandiff"][idx] = Zt.mean(0) - Zr.mean(0)
            out[lv]["det_tumour"][idx] = (D[t] > 0).mean(0)
            out[lv]["det_reference"][idx] = (D[r] > 0).mean(0)
    return out, {lv: (len(t), len(r)) for lv, (t, r) in masks.items()}


def now():
    return dt.datetime.now(dt.timezone.utc).replace(tzinfo=None)


class Hub:
    def __init__(self, root, profile):
        self.root, self.profile, self.p = pathlib.Path(root), profile, PROFILES[profile]
        for d in ("raw", "units", "labels", "expr", "genes", "effects"):
            (self.root / d).mkdir(parents=True, exist_ok=True)
        self.db = duckdb.connect(str(self.root / "catalog.duckdb"))
        self._adata = {}
        self.db.execute("""
        CREATE TABLE IF NOT EXISTS raw_object(sha256 TEXT PRIMARY KEY, bytes BIGINT, kind TEXT, source_uri TEXT, registered_at TIMESTAMP);
        CREATE TABLE IF NOT EXISTS patient(patient_id TEXT PRIMARY KEY, source TEXT, source_patient_id TEXT, subtype TEXT);
        CREATE TABLE IF NOT EXISTS consent(patient_id TEXT, scope TEXT, status TEXT, basis TEXT, PRIMARY KEY(patient_id, scope));
        CREATE TABLE IF NOT EXISTS sample(sample_id TEXT PRIMARY KEY, patient_id TEXT, tissue TEXT);
        CREATE TABLE IF NOT EXISTS section(section_id TEXT PRIMARY KEY, sample_id TEXT, assay TEXT, n_genes INT, inputs TEXT, registered_at TIMESTAMP);
        CREATE TABLE IF NOT EXISTS segmentation(section_id TEXT, seg TEXT, description TEXT, n_units INT, n_counts BIGINT, segment_code TEXT,
            qc TEXT, created_at TIMESTAMP, PRIMARY KEY(section_id, seg));
        CREATE TABLE IF NOT EXISTS label_version(label_version TEXT PRIMARY KEY, description TEXT, rule_sha TEXT);
        CREATE TABLE IF NOT EXISTS gene_annotation(gene TEXT PRIMARY KEY, db_uniprot INT, db_go INT, db_surfy INT, db_cspa INT, db_hpa INT,
            n_db_surface INT, source_sha TEXT);
        CREATE TABLE IF NOT EXISTS effect_run(effect_key TEXT PRIMARY KEY, section_id TEXT, seg TEXT, norm TEXT, label_version TEXT, rule_sha TEXT,
            effect_code TEXT, n_tumour INT, n_reference INT, seconds DOUBLE, created_at TIMESTAMP);
        CREATE TABLE IF NOT EXISTS build(build_id TEXT PRIMARY KEY, created_at TIMESTAMP, config TEXT, cohort_sha TEXT, method_sha TEXT,
            code_sha TEXT, manifest TEXT, n_patients INT, n_genes INT, cache_hits INT, cache_misses INT, seconds DOUBLE, note TEXT);
        CREATE TABLE IF NOT EXISTS target_rank(build_id TEXT, seg TEXT, norm TEXT, label_version TEXT, stat TEXT, gene TEXT, score DOUBLE, rank INT);
        """)
        for v, d in self.p["label_versions"].items():
            self.db.execute("INSERT OR REPLACE INTO label_version VALUES (?,?,?)", [v, d, LABEL_RULE_SHA[v]])
        self._views()

    def _views(self):
        if any((self.root / "units").glob("*.parquet")):
            self.db.execute(f"CREATE OR REPLACE VIEW unit AS SELECT * FROM read_parquet('{self.root}/units/*.parquet')")
            self.db.execute(f"CREATE OR REPLACE VIEW region_label AS SELECT * FROM read_parquet('{self.root}/labels/*/*.parquet')")

    # ---------------------------------------------------------------- raw zone
    def register_raw(self, path, kind, source_uri):
        sha = sha256_file(path)
        dest = self.root / "raw" / sha[:2] / sha
        if not dest.exists():
            dest.parent.mkdir(parents=True, exist_ok=True)
            try:
                os.link(path, dest)
            except OSError:
                import shutil
                shutil.copy2(path, dest)
            os.chmod(dest, 0o444)                # immutable: nothing in the pipeline ever writes here again
        self.db.execute("INSERT OR IGNORE INTO raw_object VALUES (?,?,?,?,?)", [sha, os.path.getsize(dest), kind, source_uri, now()])
        return sha

    def raw(self, sha):
        return self.root / "raw" / sha[:2] / sha

    # ---------------------------------------------------------------- ingest: shared pieces
    def _same_inputs(self, section_id, sha):
        old = self.db.execute("SELECT inputs FROM section WHERE section_id=?", [section_id]).fetchone()
        return bool(old) and json.loads(old[0]) == sha

    def _register_identity(self, patient_id, sample_id, section_id, source_patient_id, subtype, basis, n_genes, sha):
        self.db.execute("INSERT OR REPLACE INTO patient VALUES (?,?,?,?)", [patient_id, self.p["source"], source_patient_id, subtype])
        self.db.execute("INSERT OR REPLACE INTO consent VALUES (?,?,?,?)", [patient_id, "research", "granted", basis])
        self.db.execute("INSERT OR REPLACE INTO sample VALUES (?,?,?)", [sample_id, patient_id, "breast primary tumour"])
        self.db.execute("INSERT OR REPLACE INTO section VALUES (?,?,?,?,?,?)",
                        [section_id, sample_id, self.p["assay"], int(n_genes), json.dumps(sha, sort_keys=True), now()])

    def _store_units(self, section_id, seg, df):
        """Units (spots or cells) belong to a segmentation: one table per section and segmentation."""
        df.assign(seg=seg).to_parquet(self.root / "units" / f"{section_id}__{seg}.parquet", index=False)

    def units(self, section_id, seg):
        return pd.read_parquet(self.root / "units" / f"{section_id}__{seg}.parquet")

    def _store_matrix(self, section_id, seg, X, unit_ids, genes, qc=None):
        import anndata as ad
        ad.AnnData(X=sp.csr_matrix(X), obs=pd.DataFrame(index=unit_ids), var=pd.DataFrame(index=genes)
                   ).write_zarr(self.root / "expr" / f"{section_id}__{seg}.zarr")
        pd.DataFrame({"gene": genes, "detect_frac": np.asarray((X > 0).mean(0)).ravel(), "total_counts": np.asarray(X.sum(0)).ravel()}
                     ).to_parquet(self.root / "genes" / f"{section_id}__{seg}.parquet", index=False)
        self.db.execute("INSERT OR REPLACE INTO segmentation VALUES (?,?,?,?,?,?,?,?)",
                        [section_id, seg, self.p["segmentations"][seg], int(X.shape[0]), int(X.sum()), SEGMENT_CODE, json.dumps(qc or {}), now()])

    def _store_labels(self, section_id, seg, unit_ids, regions_by_version):
        for v, reg in regions_by_version.items():
            d = self.root / "labels" / v
            d.mkdir(exist_ok=True)
            pd.DataFrame({"unit_id": unit_ids, "seg": seg, "label_version": v, "rule_sha": LABEL_RULE_SHA[v], "region": reg}
                         ).to_parquet(d / f"{section_id}__{seg}.parquet", index=False)

    # ---------------------------------------------------------------- ingest: Visium spots
    def ingest_visium(self, raw_dir, source_patient_id, log=print):
        raw_dir, s = pathlib.Path(raw_dir), source_patient_id
        m = raw_dir / "x_filtered_count_matrices/filtered_count_matrices" / f"{s}_filtered_count_matrix"
        files = {"matrix": m / "matrix.mtx.gz", "features": m / "features.tsv.gz", "barcodes": m / "barcodes.tsv.gz",
                 "annotation": raw_dir / "x_metadata/metadata" / f"{s}_metadata.csv",
                 "positions": raw_dir / "x_spatial/spatial" / f"{s}_spatial/tissue_positions_list.csv",
                 "scalefactors": raw_dir / "x_spatial/spatial" / f"{s}_spatial/scalefactors_json.json",
                 "image": raw_dir / "x_spatial/spatial" / f"{s}_spatial/tissue_lowres_image.png"}
        sha = {k: self.register_raw(p, k, f"{self.p['source']}/{p.relative_to(raw_dir)}") for k, p in files.items()}
        patient_id = mint("PT", self.p["source"], s)
        sample_id = mint("SA", patient_id, "primary-tumour", "1")
        section_id = mint("SE", sample_id, "visium", "1")
        if self._same_inputs(section_id, sha):
            log(f"  {s}: already registered as {section_id} with identical raw inputs -- nothing to do")
            return section_id
        # read from the raw zone only (these files are plain text despite their .gz names)
        with open_raw(self.raw(sha["matrix"])) as fh:
            X = sp.csr_matrix(scipy.io.mmread(fh).T).astype(np.int32)
        genes = read_table(self.raw(sha["features"]), header=None, sep="\t")[0].astype(str).values
        bcs = read_table(self.raw(sha["barcodes"]), header=None, sep="\t")[0].astype(str).values
        assert X.shape == (len(bcs), len(genes)), (X.shape, len(bcs), len(genes))
        assert (X.data == np.round(X.data)).all() and X.data.min() >= 0
        ann = pd.read_csv(self.raw(sha["annotation"]), index_col=0).reindex(bcs)
        pos = pd.read_csv(self.raw(sha["positions"]), header=None, index_col=0).reindex(bcs)
        unit_id = np.array([f"{section_id}:{b}" for b in bcs])
        source_ann = ann["Classification"].astype(object).where(ann["Classification"].notna(), None).values
        self._store_units(section_id, "spot", pd.DataFrame({
            "unit_id": unit_id, "section_id": section_id, "barcode": bcs, "x": pos[5].values.astype(float),
            "y": pos[4].values.astype(float), "n_counts": np.asarray(X.sum(1)).ravel(), "source_annotation": source_ann}))
        self._store_matrix(section_id, "spot", X, unit_id, genes)
        self._store_labels(section_id, "spot", unit_id, {v: [classify_region(a, v) for a in source_ann] for v in self.p["label_versions"]})
        subtype = str(ann["subtype"].dropna().iloc[0])
        self._register_identity(patient_id, sample_id, section_id, s, subtype, "public dataset, CC-BY-4.0 (Zenodo 4739739)", X.shape[1], sha)
        self._views()
        log(f"  {s}: patient {patient_id} / sample {sample_id} / section {section_id}  {X.shape[0]} spots x {X.shape[1]} genes, "
            f"{int(X.sum())} counts, subtype {subtype}")
        return section_id

    # ---------------------------------------------------------------- ingest: Xenium transcripts -> two segmentations
    def ingest_xenium(self, raw_dir, sample_dir, source_patient_id, subtype, log=print, chunk=4_000_000):
        raw_dir = pathlib.Path(raw_dir)
        d = raw_dir / sample_dir
        files = {"transcripts": d / "transcripts.csv.gz", "cells": d / "cells.csv.gz", "features": d / "cell_feature_matrix/features.tsv.gz",
                 "barcodes": d / "cell_feature_matrix/barcodes.tsv.gz", "matrix": d / "cell_feature_matrix/matrix.mtx.gz"}
        sha = {k: self.register_raw(p, k, f"{self.p['source']}/{p.relative_to(raw_dir)}") for k, p in files.items()}
        patient_id = mint("PT", self.p["source"], source_patient_id)
        sample_id = mint("SA", patient_id, "primary-tumour", "1")
        section_id = mint("SE", sample_id, "xenium", "1")
        if self._same_inputs(section_id, sha):
            log(f"  {source_patient_id}: already registered as {section_id} with identical raw inputs -- nothing to do")
            return section_id
        t0 = time.time()
        feats = read_table(self.raw(sha["features"]), header=None, sep="\t")
        all_features = feats[1].astype(str).values
        is_gene = ((feats[2] == "Gene Expression") & ~feats[1].astype(str).str.startswith("antisense_")).values   # antisense probes are controls
        genes = all_features[is_gene]
        cells = read_table(self.raw(sha["cells"]))
        cell_ids = cells["cell_id"].values
        row_of = pd.Series(np.arange(len(cell_ids)), index=cell_ids)
        col_of = pd.Series(np.arange(len(genes)), index=genes)
        shape = (len(cell_ids), len(genes))
        M = {"cell": sp.csr_matrix(shape, dtype=np.int32), "nucleus": sp.csr_matrix(shape, dtype=np.int32)}
        n_rows = n_lowq = n_unassigned = 0
        # the raw transcript table is read once, in chunks; each transcript goes to its cell, and to its nucleus if it lies inside it
        for ch in read_table(self.raw(sha["transcripts"]), usecols=["cell_id", "overlaps_nucleus", "feature_name", "qv"], chunksize=chunk):
            n_rows += len(ch)
            good = ch["qv"].values >= PARAMS["transcript_min_qv"]
            n_lowq += int((~good).sum())
            r = row_of.reindex(ch["cell_id"].values).values
            c = col_of.reindex(ch["feature_name"].astype(str).values).values
            n_unassigned += int((good & np.isnan(r)).sum())
            ok = good & ~np.isnan(r) & ~np.isnan(c)
            r, c, nuc = r[ok].astype(np.int64), c[ok].astype(np.int64), ch["overlaps_nucleus"].values[ok] == 1
            M["cell"] = M["cell"] + sp.coo_matrix((np.ones(len(r), np.int32), (r, c)), shape=shape).tocsr()
            M["nucleus"] = M["nucleus"] + sp.coo_matrix((np.ones(int(nuc.sum()), np.int32), (r[nuc], c[nuc])), shape=shape).tocsr()
        # known-answer checks on the derived matrices
        with open_raw(self.raw(sha["matrix"])) as fh:
            V = sp.csr_matrix(scipy.io.mmread(fh).T).astype(np.int32)[:, np.flatnonzero(is_gene)]
        vbc = read_table(self.raw(sha["barcodes"]), header=None, sep="\t")[0].values
        vendor_same = bool(len(vbc) == len(cell_ids) and (vbc == cell_ids).all() and (V != M["cell"]).nnz == 0)
        subset_ok = bool((M["nucleus"] > M["cell"]).nnz == 0)
        qc = {"transcripts_read": n_rows, "below_qv": n_lowq, "unassigned": n_unassigned, "vendor_matrix_reproduced": vendor_same,
              "vendor_cells_differing": int(np.unique((V != M["cell"]).nonzero()[0]).size) if not vendor_same and V.shape == M["cell"].shape else 0,
              "nucleus_within_cell": subset_ok, "nucleus_share_of_counts": float(M["nucleus"].sum() / max(M["cell"].sum(), 1))}
        unit_id = np.array([f"{section_id}:{c}" for c in cell_ids])
        for seg in M:                            # the nucleus counts belong to the same cells, so both segmentations share these units
            self._store_units(section_id, seg, pd.DataFrame({
                "unit_id": unit_id, "section_id": section_id, "barcode": cell_ids.astype(str), "x": cells["x_centroid"].values.astype(float),
                "y": cells["y_centroid"].values.astype(float), "n_counts": np.asarray(M[seg].sum(1)).ravel()}))
        missing = [g for g in MARKERS["epithelial"] + MARKERS["other"] if g not in col_of.index]
        if missing:                              # the label rule must be the same rule in every section
            raise ValueError(f"{source_patient_id}: marker genes not in this section's panel: {missing}")
        epi_i, oth_i = [int(col_of[g]) for g in MARKERS["epithelial"]], [int(col_of[g]) for g in MARKERS["other"]]
        for seg, X in M.items():
            self._store_matrix(section_id, seg, X, unit_id, genes, qc)
            epi, oth = np.asarray(X[:, epi_i].sum(1)).ravel(), np.asarray(X[:, oth_i].sum(1)).ravel()
            self._store_labels(section_id, seg, unit_id, {v: classify_cells(epi, oth, v) for v in self.p["label_versions"]})
        self._register_identity(patient_id, sample_id, section_id, source_patient_id, subtype, "public dataset, CC-BY-4.0 (Zenodo 18149456)",
                                len(genes), sha)
        self._views()
        log(f"  {source_patient_id}: patient {patient_id} / section {section_id}  {shape[0]} cells x {shape[1]} genes; {n_rows} transcripts read, "
            f"cell matrix {int(M['cell'].sum())} counts, nucleus matrix {int(M['nucleus'].sum())} ({qc['nucleus_share_of_counts']:.0%}); "
            f"vendor matrix reproduced: {vendor_same}; nucleus within cell: {subset_ok}; {time.time() - t0:.0f} s")
        return section_id

    # ---------------------------------------------------------------- ingest: Xenium crop, instrument and Proseg segmentations
    def ingest_crop(self, raw_dir, source_patient_id="Crop1", subtype="not reported", log=print):
        """One transcript table, three ways to turn it into cells. Only the two Parquet transcript tables inside the archives are read."""
        import pyarrow.parquet as pq
        raw_dir = pathlib.Path(raw_dir)
        files = {"xenium_archive": raw_dir / "xenium_breast_crop.zarr.zip", "proseg_archive": raw_dir / "proseg_breast_crop.zarr.zip"}
        sha = {k: self.register_raw(p, k, f"{self.p['source']}/{p.name}") for k, p in files.items()}
        patient_id = mint("PT", self.p["source"], source_patient_id)
        sample_id = mint("SA", patient_id, "primary-tumour", "1")
        section_id = mint("SE", sample_id, "xenium-crop", "1")
        if self._same_inputs(section_id, sha):
            log(f"  {source_patient_id}: already registered as {section_id} with identical raw inputs -- nothing to do")
            return section_id

        def member(key, stem, columns):
            with zipfile.ZipFile(self.raw(sha[key])) as z:
                return pq.read_table(io.BytesIO(z.read(f"{stem}.zarr/points/transcripts/points.parquet/part.0.parquet")), columns=columns).to_pandas()
        tx = member("xenium_archive", "xenium_breast_crop", ["transcript_id", "feature_name", "cell_id", "overlaps_nucleus", "qv", "x", "y"])
        tp = member("proseg_archive", "proseg_breast_crop", ["transcript_id", "assignment"])
        t = tx.merge(tp, on="transcript_id", how="outer", indicator=True)
        same_transcripts = bool((t["_merge"] == "both").all() and t.transcript_id.is_unique)
        if not same_transcripts:
            raise ValueError("the two archives do not hold the same transcripts")
        name = t.feature_name.astype(str)
        genes = np.array(sorted(g for g in name.unique() if not re.match(CONTROL_FEATURES, g)))
        missing = [g for g in MARKERS["epithelial"] + MARKERS["other"] if g not in set(genes)]
        if missing:
            raise ValueError(f"{source_patient_id}: marker genes not in this section's panel: {missing}")
        col_of = pd.Series(np.arange(len(genes)), index=genes)
        good = (t.qv.values >= PARAMS["transcript_min_qv"]) & name.isin(genes).values
        cell = t.cell_id.astype(str).where(t.cell_id.astype(str) != "UNASSIGNED")
        owner = {"cell": cell, "nucleus": cell.where(t.overlaps_nucleus == 1),
                 "proseg": t.assignment.map(lambda a: None if pd.isna(a) else f"proseg-{int(a)}")}
        M, ids, n_units = {}, {}, {}
        for seg, own in owner.items():
            base = owner["cell"] if seg == "nucleus" else own      # nucleus counts stay attached to the instrument's cells
            ids[seg] = np.array(sorted(base.dropna().unique()))
            row_of = pd.Series(np.arange(len(ids[seg])), index=ids[seg])
            ok = good & own.notna().values
            M[seg] = sp.coo_matrix((np.ones(int(ok.sum()), np.int32), (row_of[own[ok]].values, col_of[name[ok]].values)),
                                   shape=(len(ids[seg]), len(genes))).tocsr()
            cen = t[base.notna().values].groupby(base.dropna().values)[["x", "y"]].mean().reindex(ids[seg])
            unit_id = np.array([f"{section_id}:{b}" for b in ids[seg]])
            self._store_units(section_id, seg, pd.DataFrame({"unit_id": unit_id, "section_id": section_id, "barcode": ids[seg], "x": cen.x.values,
                                                             "y": cen.y.values, "n_counts": np.asarray(M[seg].sum(1)).ravel()}))
            n_units[seg] = len(ids[seg])
        # how different are the two sets of cells? per Proseg cell, the share of its transcripts that one instrument cell holds
        both = pd.DataFrame({"c": owner["cell"], "p": owner["proseg"]})[good].dropna()
        pair = both.groupby(["p", "c"]).size()
        overlap = float((pair.groupby(level=0).max() / both.groupby("p").size()).median())
        n_good = int(good.sum())
        qc = {"transcripts_read": int(len(t)), "below_qv": int((t.qv.values < PARAMS["transcript_min_qv"]).sum()), "gene_transcripts": n_good,
              "same_transcripts": same_transcripts, "nucleus_within_cell": bool((M["nucleus"] > M["cell"]).nnz == 0),
              "assigned_share": {seg: float(M[seg].sum() / n_good) for seg in M}, "n_units": n_units,
              "proseg_cell_in_one_instrument_cell": overlap,
              "changed_assignment": int((owner["cell"].notna().values != owner["proseg"].notna().values)[good].sum())}
        epi_i, oth_i = [int(col_of[g]) for g in MARKERS["epithelial"]], [int(col_of[g]) for g in MARKERS["other"]]
        for seg, X in M.items():
            unit_id = np.array([f"{section_id}:{b}" for b in ids[seg]])
            self._store_matrix(section_id, seg, X, unit_id, genes, qc)
            epi, oth = np.asarray(X[:, epi_i].sum(1)).ravel(), np.asarray(X[:, oth_i].sum(1)).ravel()
            self._store_labels(section_id, seg, unit_id, {v: classify_cells(epi, oth, v) for v in self.p["label_versions"]})
        self._register_identity(patient_id, sample_id, section_id, source_patient_id, subtype, "public dataset, CC-BY-4.0 (Zenodo 24906910)",
                                len(genes), sha)
        self._views()
        log(f"  {source_patient_id}: patient {patient_id} / section {section_id}  {len(t)} transcripts, {len(genes)} genes; "
            + "; ".join(f"{seg}: {n_units[seg]} cells, {qc['assigned_share'][seg]:.0%} of gene transcripts" for seg in M)
            + f"; a Proseg cell shares a median {overlap:.0%} of its transcripts with one instrument cell")
        return section_id

    # ---------------------------------------------------------------- gene annotation: surface proteins
    def load_surface(self, tsv_path, source_uri="zenodo:24853723/triage-runs-genome-with-reasoning.tsv", log=print):
        """Per gene: do UniProt, GO, SURFY, CSPA and HPA call it a surface protein (0/1 each)."""
        sha = self.register_raw(tsv_path, "surface_annotation", source_uri)
        cols = ["gene_symbol", "db_uniprot", "db_go", "db_surfy", "db_cspa", "db_hpa", "n_db_surface"]
        g = pd.read_csv(self.raw(sha), sep="\t", usecols=cols).dropna(subset=["gene_symbol"]).drop_duplicates("gene_symbol")
        g = g.rename(columns={"gene_symbol": "gene"}).assign(source_sha=sha)
        self.db.execute("DELETE FROM gene_annotation")
        self.db.execute("INSERT INTO gene_annotation SELECT gene, db_uniprot, db_go, db_surfy, db_cspa, db_hpa, n_db_surface, source_sha FROM g")
        k = PARAMS["surface_min_databases"]
        log(f"  surface annotation: {len(g)} genes, {int((g.n_db_surface >= k).sum())} called surface by >= {k} of 5 databases")
        return sha

    def surface_table(self):
        return self.db.execute("SELECT gene, n_db_surface, source_sha FROM gene_annotation").df().set_index("gene")

    # ---------------------------------------------------------------- gene annotation: expression in normal tissue
    def load_normal(self, tsv_path, release="gtex_v8", source_uri="gtexportal:api-v2/expression/medianGeneExpression", log=print):
        """Median expression by normal tissue (columns gene, tissue, median_tpm). An annotation: no rank uses it."""
        sha = self.register_raw(tsv_path, "normal_tissue_expression", f"{source_uri}?datasetId={release}")
        g = pd.read_csv(self.raw(sha), sep="\t", usecols=["gene", "tissue", "median_tpm"])
        g = g[~g.tissue.str.startswith("Cells_")].assign(source_sha=sha, release=release)     # cultured cell lines are not tissues
        self.db.execute("DROP TABLE IF EXISTS gene_normal")
        self.db.execute("CREATE TABLE gene_normal AS SELECT gene, tissue, median_tpm, source_sha, release FROM g")
        log(f"  normal tissue: {g.gene.nunique()} genes x {g.tissue.nunique()} tissues ({release})")
        return sha

    def normal_table(self):
        """genes x tissues median TPM, or None when no normal-tissue table was loaded."""
        if not self.db.execute("SELECT 1 FROM information_schema.tables WHERE table_name='gene_normal'").fetchone():
            return None
        d = self.db.execute("SELECT gene, tissue, median_tpm FROM gene_normal").df()
        return d.pivot(index="gene", columns="tissue", values="median_tpm")

    def normal_meta(self):
        if self.normal_table() is None:
            return None
        sha, release, n = self.db.execute("SELECT any_value(source_sha), any_value(release), count(DISTINCT tissue) FROM gene_normal").fetchone()
        return {"release": release, "sha": sha[:12], "n_tissues": int(n), "threshold": NORMAL_TPM}

    # ---------------------------------------------------------------- data access
    def counts(self, section_id, seg):
        import anndata as ad
        k = (section_id, seg)
        if k not in self._adata:
            self._adata[k] = ad.read_zarr(self.root / "expr" / f"{section_id}__{seg}.zarr")
        return self._adata[k]

    def cohort(self, patient_ids=None):
        """The cohort of a build: every section whose patient has research consent (checked here, per query)."""
        q = """SELECT p.patient_id, p.source_patient_id, p.subtype, se.section_id, se.inputs
               FROM section se JOIN sample sa USING(sample_id) JOIN patient p USING(patient_id)
               JOIN consent c ON c.patient_id = p.patient_id AND c.scope = 'research' AND c.status = 'granted'
               ORDER BY p.patient_id"""
        df = self.db.execute(q).df()
        if patient_ids is not None:
            df = df[df.patient_id.isin(list(patient_ids))].reset_index(drop=True)
        return df

    def regions(self, section_id, seg, label_version):
        return pd.read_parquet(self.root / "labels" / label_version / f"{section_id}__{seg}.parquet")["region"].values

    # ---------------------------------------------------------------- per-patient effects (content-addressed cache)
    def effect_key(self, row, seg, norm, label_version):
        return jhash({"inputs": json.loads(row.inputs), "seg": seg, "segment_code": SEGMENT_CODE, "norm": norm, "label_version": label_version,
                      "rule": LABEL_RULE_SHA[label_version], "code": EFFECT_CODE, "theta": PARAMS["pearson_theta"],
                      "min_compute_detect": PARAMS["min_compute_detect"], "min_units": PARAMS["min_units_per_group"]})[:24]

    def effects(self, row, seg, norm):
        """Effects of one section under one segmentation and normalisation, all label versions: ({label: DataFrame}, hits, misses)."""
        lvs = list(self.p["label_versions"])
        keys = {lv: self.effect_key(row, seg, norm, lv) for lv in lvs}
        paths = {lv: self.root / "effects" / f"{k}.parquet" for lv, k in keys.items()}
        missing = [lv for lv in lvs if not paths[lv].exists()]
        if missing:
            t0 = time.time()
            A = self.counts(row.section_id, seg)
            detect = pd.read_parquet(self.root / "genes" / f"{row.section_id}__{seg}.parquet")["detect_frac"].values
            out, ns = compute_effects(sp.csr_matrix(A.X), detect, {lv: self.regions(row.section_id, seg, lv) for lv in missing}, norm, PARAMS)
            secs = (time.time() - t0) / len(missing)
            for lv in missing:
                df = pd.DataFrame({"gene": np.asarray(A.var_names), **{k: v.astype(np.float32) for k, v in out[lv].items()}})
                df.to_parquet(paths[lv], index=False)
                self.db.execute("INSERT OR REPLACE INTO effect_run VALUES (?,?,?,?,?,?,?,?,?,?,?)",
                                [keys[lv], row.section_id, seg, norm, lv, LABEL_RULE_SHA[lv], EFFECT_CODE, ns[lv][0], ns[lv][1], secs, now()])
        return {lv: pd.read_parquet(paths[lv]) for lv in lvs}, len(lvs) - len(missing), len(missing)

    # ---------------------------------------------------------------- build
    def variants(self):
        return [(sg, n, l, s) for sg in self.p["segmentations"] for n in NORMS for l in self.p["label_versions"] for s in STATS]

    def manifest(self, config, cohort):
        cfg = self.p["configs"][config]
        inputs = [{"patient_id": r.patient_id, "section_id": r.section_id, "inputs": json.loads(r.inputs)} for r in cohort.itertuples()]
        method = {"profile": self.profile, "config": config, **cfg, "params": PARAMS, "min_detect_frac": self.p["min_detect_frac"],
                  "effect_code": EFFECT_CODE, "segment_code": SEGMENT_CODE, "segmentations": list(self.p["segmentations"]),
                  "label_rules": {v: LABEL_RULE_SHA[v] for v in self.p["label_versions"]}, "norms": NORMS, "stats": STATS,
                  "primary": {**self.p["primary"], "seg": cfg["primary_seg"]}, "exclude_genes": self.p["exclude_genes"]}
        if cfg["universe"] == "surface":
            st = self.surface_table()
            method["surface_list_sha"] = str(st.source_sha.iloc[0])[:12] if len(st) else None
        return {"inputs": inputs, "method": method, "cohort_sha": jhash(inputs)[:12], "method_sha": jhash(method)[:12]}

    def build(self, config, patient_ids=None, note="", log=print):
        t0 = time.time()
        cfg = self.p["configs"][config]
        cohort = self.cohort(patient_ids)
        man = self.manifest(config, cohort)
        build_id = "B-" + jhash([man["cohort_sha"], man["method_sha"]])[:8].upper()
        if self.db.execute("SELECT 1 FROM build WHERE build_id=?", [build_id]).fetchone():
            log(f"build {build_id}: identical inputs and method already built -- reusing")
            return build_id
        segs = list(self.p["segmentations"])
        # gene universe: measured in every section, detected in >= min_detect_frac of units in >= 1 patient (any segmentation)
        det = pd.concat([pd.read_parquet(self.root / "genes" / f"{s}__{sg}.parquet").set_index("gene")["detect_frac"]
                         for s in cohort.section_id for sg in segs], axis=1, join="inner")
        ok = (det.max(1) >= self.p["min_detect_frac"]) & ~det.index.str.contains(PARAMS["exclude_gene_regex"], regex=True) \
            & ~det.index.isin(self.p["exclude_genes"])
        if cfg["universe"] == "surface":
            st = self.surface_table()
            ok &= det.index.isin(st.index[st.n_db_surface >= PARAMS["surface_min_databases"]])
        genes = det.index[ok].values
        hits = misses = 0
        E = {}
        for sg in segs:
            for norm in NORMS:
                per = []
                for row in cohort.itertuples():
                    eff, h, m = self.effects(row, sg, norm)
                    hits += h; misses += m
                    per.append(eff)
                for lv in self.p["label_versions"]:
                    for stat in STATS:
                        E[(sg, norm, lv, stat)] = np.vstack([p[lv].set_index("gene")[stat].reindex(genes).values for p in per])
        agg = np.mean if cfg["aggregate"] == "mean" else np.median
        rows = []
        for (sg, norm, lv, stat), M in E.items():
            score = agg(M, axis=0)
            rows.append(pd.DataFrame({"build_id": build_id, "seg": sg, "norm": norm, "label_version": lv, "stat": stat, "gene": genes,
                                      "score": score, "rank": ss.rankdata(-score, method="min").astype(int)}))
        ranks = pd.concat(rows, ignore_index=True)
        self.db.execute("INSERT INTO target_rank SELECT * FROM ranks")
        man["code_sha"] = sha256_file(__file__)[:12]
        secs = time.time() - t0
        self.db.execute("INSERT INTO build VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)",
                        [build_id, now(), config, man["cohort_sha"], man["method_sha"], man["code_sha"], json.dumps(man), len(cohort), len(genes),
                         hits, misses, secs, note])
        log(f"build {build_id}: {self.profile} config {config} ({cfg['aggregate']}, universe {cfg['universe']}, primary segmentation "
            f"{cfg['primary_seg']}), {len(cohort)} patient{'s' if len(cohort) != 1 else ''}, {len(genes)} genes, {len(E)} variants; "
            f"per-patient effects: {misses} computed, "
            f"{hits} reused; {secs:.1f} s")
        return build_id

    # ---------------------------------------------------------------- read side
    def man(self, build_id):
        return json.loads(self.db.execute("SELECT manifest FROM build WHERE build_id=?", [build_id]).fetchone()[0])

    def primary(self, build_id):
        p = self.man(build_id)["method"]["primary"]
        return (p["seg"], p["norm"], p["label"], p["stat"])

    def ranks(self, build_id, variant=None):
        variant = variant or self.primary(build_id)
        return self.db.execute("SELECT gene, score, rank FROM target_rank WHERE build_id=? AND seg=? AND norm=? AND label_version=? AND stat=? "
                               "ORDER BY rank, gene", [build_id, *variant]).df()

    def robustness(self, build_id):
        top_n = self.man(build_id)["method"]["top_n"]
        df = self.db.execute("SELECT gene, seg || '|' || norm || '|' || label_version || '|' || stat AS variant, rank FROM target_rank "
                             "WHERE build_id=?", [build_id]).df()
        piv = df.pivot(index="gene", columns="variant", values="rank")
        out = pd.DataFrame({"primary_rank": piv["|".join(self.primary(build_id))], "n_top": (piv <= top_n).sum(1), "n_variants": piv.shape[1],
                            "best_rank": piv.min(1), "median_rank": piv.median(1), "worst_rank": piv.max(1)})
        return out.rename_axis("gene").reset_index().sort_values(["primary_rank", "gene"]).set_index("gene"), piv

    def explain(self, build_a, build_b, genes, log=print):
        """Why did ranks move between two builds? Diff the manifests; if both data and method changed, build the counterfactuals."""
        ma, mb = self.man(build_a), self.man(build_b)
        pa, pb = {i["patient_id"] for i in ma["inputs"]}, {i["patient_id"] for i in mb["inputs"]}
        sa, sb = {i["patient_id"]: i["inputs"] for i in ma["inputs"]}, {i["patient_id"]: i["inputs"] for i in mb["inputs"]}
        data = {"added": sorted(pb - pa), "removed": sorted(pa - pb), "reprocessed": sorted(p for p in pa & pb if sa[p] != sb[p])}
        method = {k: (ma["method"].get(k), mb["method"].get(k)) for k in sorted(set(ma["method"]) | set(mb["method"]))
                  if ma["method"].get(k) != mb["method"].get(k)}
        data_changed, method_changed = any(data.values()), bool(method)
        cause = "data + method" if data_changed and method_changed else "data" if data_changed else "method" if method_changed else "none"
        ra, rb = self.ranks(build_a).set_index("gene")["rank"], self.ranks(build_b).set_index("gene")["rank"]
        tab = pd.DataFrame({"rank_a": ra.reindex(genes), "rank_b": rb.reindex(genes)})
        res = {"a": build_a, "b": build_b, "cause": cause, "data": data, "method": method, "change": describe_change(method)}
        if cause == "data + method":             # counterfactual builds; cheap because per-patient effects are cached
            cf1 = self.build(ma["method"]["config"], patient_ids=pb, note=f"counterfactual: data of {build_b}, method of {build_a}", log=log)
            cf2 = self.build(mb["method"]["config"], patient_ids=pa, note=f"counterfactual: data of {build_a}, method of {build_b}", log=log)
            tab["new_data_old_method"] = self.ranks(cf1).set_index("gene")["rank"].reindex(genes)
            tab["old_data_new_method"] = self.ranks(cf2).set_index("gene")["rank"].reindex(genes)
            tab["due_to_data"] = 0.5 * ((tab.new_data_old_method - tab.rank_a) + (tab.rank_b - tab.old_data_new_method))
            tab["due_to_method"] = 0.5 * ((tab.old_data_new_method - tab.rank_a) + (tab.rank_b - tab.new_data_old_method))
            res["counterfactuals"] = {"new_data_old_method": cf1, "old_data_new_method": cf2}
        res["table"] = tab
        return res


def describe_change(method_diff):
    """Plain words for the method keys that differ between two builds."""
    out = []
    if "aggregate" in method_diff:
        out.append(f"{method_diff['aggregate'][0]} to {method_diff['aggregate'][1]} across patients")
    if "primary_seg" in method_diff:
        out.append(f"primary segmentation: {method_diff['primary_seg'][0]} to {method_diff['primary_seg'][1]}")
    if "universe" in method_diff:
        names = {"all": "all genes", "surface": "surface proteins only"}
        out.append(f"gene universe: {names[method_diff['universe'][0]]} to {names[method_diff['universe'][1]]}")
    if "top_n" in method_diff:
        out.append(f"top list: {method_diff['top_n'][0]} to {method_diff['top_n'][1]} genes")
    return "; ".join(out)


CONTROLS = {"positive": ["EPCAM", "KRT8", "KRT18", "KRT19", "CDH1"],                 # epithelial markers
            "negative": ["COL1A1", "COL1A2", "DCN", "LUM", "PTPRC", "CD3E"]}         # stromal and immune markers
# antigens of antibody-drug conjugates, from ChEMBL mechanism-of-action records (gene symbols mapped by hand)
WATCHLIST = {
    "ERBB2": "Antigen of trastuzumab deruxtecan (approved; ChEMBL: erbB-2 binding agent).",
    "TACSTD2": "Antigen (TROP2) of sacituzumab govitecan (approved) and datopotamab deruxtecan (ChEMBL: binding agent).",
    "NECTIN4": "Antigen of enfortumab vedotin (approved; ChEMBL: Nectin-4 binding agent).",
    "F3": "Antigen (tissue factor) of tisotumab vedotin (approved; ChEMBL: coagulation factor III binding agent).",
    "FOLR1": "Antigen of mirvetuximab soravtansine (approved; ChEMBL: folate receptor alpha binding agent).",
    "ERBB3": "Antigen of patritumab deruxtecan (phase 3 in ChEMBL; erbB-3 binding agent).",
    "SLC39A6": "Antigen (LIV-1, ZIP6) of ladiratuzumab vedotin (phase 2 in ChEMBL; ZIP6 binding agent).",
}


def selftest(hub, build_id, marker_build=None, seed=0):
    """Known-answer checks for one build. Returns a list of {title, pass, text}."""
    man = hub.man(build_id)
    pids = [i["patient_id"] for i in man["inputs"]]
    cohort = hub.cohort(pids)
    rk = hub.ranks(build_id).set_index("gene")
    top_n = man["method"]["top_n"]
    seg, norm, lv, stat = hub.primary(build_id)
    checks = []
    if hub.profile == "visium":
        mb = marker_build or build_id
        mk = hub.ranks(mb).set_index("gene")
        n = len(mk)
        pos = {g: 100.0 * mk["rank"][g] / n for g in CONTROLS["positive"]}
        neg = {g: 100.0 * mk["rank"][g] / n for g in CONTROLS["negative"]}
        checks += [
            {"title": "Epithelial markers rank at the top", "pass": bool(max(pos.values()) <= 5.0),
             "text": f"EPCAM, KRT8, KRT18, KRT19 and CDH1 all rank within the top {max(pos.values()):.1f}% of {n:,} genes "
                     f"(build {mb}, all genes, primary variant). Threshold: top 5%."},
            {"title": "Stromal and immune markers rank at the bottom", "pass": bool(min(neg.values()) >= 90.0),
             "text": f"COL1A1, COL1A2, DCN, LUM, PTPRC and CD3E all rank below the {min(neg.values()):.1f}th percentile "
                     f"(build {mb}). Threshold: below the 90th."},
        ]
    elif hub.profile == "crop":
        q = json.loads(hub.db.execute("SELECT qc FROM segmentation WHERE seg='cell'").fetchone()[0])
        sh, nu = q["assigned_share"], q["n_units"]
        checks += [
            {"title": "All three segmentations count the same transcripts", "pass": bool(q["same_transcripts"]),
             "text": f"{q['transcripts_read']:,} transcripts appear in both archives under the same IDs. Of the {q['gene_transcripts']:,} "
                     f"quality-passed gene transcripts, the instrument's cells hold {sh['cell']:.0%}, their nuclei {sh['nucleus']:.0%} and "
                     f"Proseg's cells {sh['proseg']:.0%}."},
            {"title": "Proseg draws different cells, not the same cells renamed", "pass": bool(q["proseg_cell_in_one_instrument_cell"] < 0.9),
             "text": f"Proseg finds {nu['proseg']:,} cells and the instrument {nu['cell']:,}. A Proseg cell shares a median "
                     f"{q['proseg_cell_in_one_instrument_cell']:.0%} of its transcripts with its best-matching instrument cell, and "
                     f"{q['changed_assignment']:,} transcripts are assigned by one and left out by the other. Threshold: below 90%."},
            {"title": "Nucleus counts never exceed cell counts", "pass": bool(q["nucleus_within_cell"]),
             "text": "For every cell and gene the nucleus-only count is at most the whole-cell count."},
        ]
    else:
        qc = [json.loads(q) for (q,) in hub.db.execute("SELECT qc FROM segmentation WHERE seg='cell' AND section_id IN (SELECT section_id FROM section)").fetchall()]
        same = all(q.get("vendor_matrix_reproduced") for q in qc)
        checks.append({"title": "Our cell matrix reproduces the instrument's", "pass": bool(same),
                       "text": f"Counting quality-passed transcripts per cell from the raw transcript table gives "
                               f"{'exactly' if same else 'not exactly'} the count matrix the instrument shipped, in {sum(bool(q.get('vendor_matrix_reproduced')) for q in qc)} of {len(qc)} sections."})
        sub = all(q.get("nucleus_within_cell") for q in qc)
        share = [q.get("nucleus_share_of_counts", float("nan")) for q in qc]
        checks.append({"title": "Nucleus counts never exceed cell counts", "pass": bool(sub),
                       "text": f"For every cell and gene the nucleus-only count is at most the whole-cell count. The nucleus holds "
                               f"{min(share):.0%} to {max(share):.0%} of a section's assigned transcripts."})
        if "ERBB2" in rk.index:
            pct = 100.0 * rk["rank"]["ERBB2"] / len(rk)
            checks.append({"title": "ERBB2 ranks high in HER2-positive tumours", "pass": bool(pct <= 10.0),
                           "text": f"Both tumours are reported HER2-positive. ERBB2 ranks #{int(rk['rank']['ERBB2'])} of {len(rk)} genes "
                                   f"(primary variant). Threshold: top 10%."})
    agg = np.mean if man["method"]["aggregate"] == "mean" else np.median
    M, redo = [], None
    for i, row in enumerate(cohort.itertuples()):
        A = hub.counts(row.section_id, seg)
        X = sp.csr_matrix(A.X)
        detect = pd.read_parquet(hub.root / "genes" / f"{row.section_id}__{seg}.parquet")["detect_frac"].values
        reg = {lv: hub.regions(row.section_id, seg, lv)}
        out, _ = compute_effects(X, detect, reg, norm, PARAMS, shuffle_seed=seed + i)
        M.append(pd.Series(out[lv][stat], index=np.asarray(A.var_names)).reindex(rk.index).values)
        if i == 0:
            again, _ = compute_effects(X, detect, reg, norm, PARAMS)
            cached = pd.read_parquet(hub.root / "effects" / f"{hub.effect_key(row, seg, norm, lv)}.parquet")[stat].values
            redo = float(np.abs(again[lv][stat].astype(np.float32) - cached).max())
    null_best = float(np.max(agg(np.vstack(M), axis=0)))
    real_n = float(rk["score"].iloc[min(top_n, len(rk)) - 1])
    unit = hub.p["unit"]
    checks.append({"title": "Shuffled labels give no signal", "pass": bool(null_best < real_n),
                   "text": f"With tumour and reference labels shuffled among the {unit}s of each section, the best gene scores {null_best:.3f}. "
                           f"The real rank-{top_n} score is {real_n:.3f} (0.5 means no difference)."})
    checks.append({"title": "Recomputing a cached step gives the same numbers", "pass": redo == 0.0,
                   "text": f"One per-patient step recomputed from the stored counts and compared with its cached result: largest difference {redo:g}."})
    same = hub.build(man["method"]["config"], pids, log=lambda *a: None)
    checks.append({"title": "Same inputs and method give the same build", "pass": same == build_id,
                   "text": f"Rebuilding with identical input hashes and method returned build {same} without recomputing anything."})
    return checks


def annotation_agreement(hub, section_id, csv_path, tumour, reference, unassigned=("EXC",), label_version=None):
    """Compare the cell-label rule with the per-cell annotation that ships with the data (columns cells, cell_type).
    Cells the annotation leaves unassigned are not counted on either side."""
    ann = pd.read_csv(csv_path)
    ann = pd.Series(ann["cell_type"].astype(str).values, index=ann["cells"].astype(str).str.replace(r"_\d+$", "", regex=True))
    lv = label_version or hub.p["primary"]["label"]
    out = {}
    for seg in hub.p["segmentations"]:
        pub = ann.reindex(hub.units(section_id, seg)["barcode"].astype(str).values)
        has, is_t, is_r = (pub.notna() & ~pub.isin(unassigned)).values, pub.isin(tumour).values, pub.isin(reference).values
        reg = hub.regions(section_id, seg, lv)
        t, r = reg == "tumour", reg == "reference"
        out[seg] = {"n_tumour": int(t.sum()), "n_reference": int(r.sum()), "annotated": int(has.sum()),
                    "tumour_precision": float(is_t[t].sum() / max(has[t].sum(), 1)),
                    "reference_precision": float(is_r[r].sum() / max(has[r].sum(), 1)),
                    "tumour_recall": float(t[is_t].mean()), "reference_recall": float(r[is_r].mean()),
                    "tumour_called_as": pub[t].value_counts().to_dict(), "reference_called_as": pub[r].value_counts().to_dict()}
    return out


def patient_level(hub, build_id):
    """Independent check with patients as the unit: paired t-test on pseudobulk log2 CPM, tumour vs reference units."""
    man = hub.man(build_id)
    cohort = hub.cohort([i["patient_id"] for i in man["inputs"]])
    if len(cohort) < 3:
        return None, {"title": "Patients as the unit: not testable", "pass": None,
                      "text": f"This cohort has {len(cohort)} patient{'s' if len(cohort) != 1 else ''}, too few for any patient-level test. "
                              "Every rank here is descriptive."}
    rk = hub.ranks(build_id).set_index("gene")
    seg, _, lv, _ = hub.primary(build_id)
    genes = rk.index.values
    T, R, LT, LR = [], [], [], []
    for row in cohort.itertuples():
        A = hub.counts(row.section_id, seg)
        reg = hub.regions(row.section_id, seg, lv)
        lib = np.asarray(sp.csr_matrix(A.X).sum(1)).ravel()
        X = sp.csr_matrix(A[:, genes].X)
        for side, C, L in (("tumour", T, LT), ("reference", R, LR)):
            C.append(np.asarray(X[reg == side].sum(0)).ravel())
            L.append(lib[reg == side].sum())
    T, R = np.array(T, float), np.array(R, float)
    LT, LR = np.array(LT, float)[:, None], np.array(LR, float)[:, None]
    keep = ((T / LT * 1e6 >= 1).sum(0) + (R / LR * 1e6 >= 1).sum(0)) >= len(cohort)
    lt, lr = np.log2((T + 0.5) / (LT + 1.0) * 1e6)[:, keep], np.log2((R + 0.5) / (LR + 1.0) * 1e6)[:, keep]
    t, pv = ss.ttest_rel(lt, lr, axis=0)
    res = pd.DataFrame({"logFC": (lt - lr).mean(0), "t": t, "P.Value": pv, "adj.P.Val": ss.false_discovery_control(pv, method="bh")}, index=genes[keep])
    rho = float(ss.spearmanr(rk.score[res.index], res.logFC).statistic)
    top = [g for g in rk.index[:man["method"]["top_n"]] if g in res.index]
    n_sig = int((res["adj.P.Val"] < 0.05).sum())
    text = (f"Paired pseudobulk test, tumour vs reference, {len(cohort)} patients (build {build_id}): the direction agrees with the dossier score "
            f"(Spearman {rho:.2f}; {int((res.logFC[top] > 0).sum())} of the top {len(top)} genes are higher in tumour), but {n_sig} of {len(res):,} genes "
            f"pass adjusted p < 0.05. This cohort is too small to prove any single target.")
    return res, {"title": "Patients as the unit: same direction, too few patients", "pass": None, "text": text}


def segmentation_comparison(hub, build_id):
    """Rank of every gene under each segmentation, all else as in the build's primary variant, and every pair compared."""
    segs = list(hub.p["segmentations"])
    if len(segs) < 2:
        return None
    pseg, norm, lv, stat = hub.primary(build_id)
    r = {sg: hub.ranks(build_id, (sg, norm, lv, stat)).set_index("gene")["rank"] for sg in segs}
    idx = r[segs[0]].index
    r = {sg: v.reindex(idx) for sg, v in r.items()}
    top_n = hub.man(build_id)["method"]["top_n"]
    order = [pseg] + [sg for sg in segs if sg != pseg]             # the primary segmentation is one side of the first pairs
    pairs = []
    for i, a in enumerate(order):
        for b in order[i + 1:]:
            x, y = (r[b], r[a]) if a == pseg else (r[a], r[b])     # the primary segmentation goes second (the vertical axis)
            pairs.append({"a": x.name if False else (b if a == pseg else a), "b": a if a == pseg else b,
                          "rho": float(ss.spearmanr(x, y).statistic),
                          "top_overlap": int(((x <= top_n) & (y <= top_n)).sum()), "moved10": int(((x - y).abs() > 10).sum()),
                          "moved20": int(((x - y).abs() > 20).sum())})
    return {"build": build_id, "segs": segs, "top_n": int(top_n), "n_genes": int(len(idx)), "pairs": pairs, "ranks": r,
            "top_all": int(np.all([v <= top_n for v in r.values()], axis=0).sum())}


def export_cohort(hub, build_ids, out_dir, watch=None, n_list=15, checks=None, patient=None, table_build=None, extra=None, max_units=10000):
    """One cohort's page data (a dict) plus its image files. Only derived values leave the hub."""
    import base64
    from PIL import Image
    out_dir = pathlib.Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    watch = WATCHLIST if watch is None else watch
    quiet = lambda *a: None
    brow = {b: hub.db.execute("SELECT * FROM build WHERE build_id=?", [b]).df().iloc[0] for b in build_ids}
    mans = {b: hub.man(b) for b in build_ids}
    rob = {b: hub.robustness(b) for b in build_ids}
    last = build_ids[-1]
    table_build = table_build or last
    variants = hub.variants()
    seg, norm, lv, stat = hub.primary(last)
    tops = [list(rob[b][0].head(n_list).index) for b in build_ids]
    top = tops[-1]
    known = set().union(*[set(rob[b][0].index) for b in build_ids])
    fell = list(dict.fromkeys(g for s in tops[:-1] for g in s if g not in top))
    wl = [g for g in watch if g not in top and g not in fell and g in known]
    genes = top + fell + wl
    group = {**{g: "watch" for g in wl}, **{g: "fell" for g in fell}, **{g: "top" for g in top}}
    builds = []
    for i, b in enumerate(build_ids):
        r, m = brow[b], mans[b]["method"]
        ex = hub.explain(build_ids[i - 1], b, genes[:1], log=quiet) if i else None
        builds.append({"id": b, "config": str(r.config), "aggregate": m["aggregate"], "universe": m["universe"], "primary_seg": m["primary_seg"],
                       "top_n": int(m["top_n"]), "n_patients": int(r.n_patients), "n_genes": int(r.n_genes), "computed": int(r.cache_misses),
                       "reused": int(r.cache_hits), "seconds": float(r.seconds), "created": str(r.created_at)[:19] + " UTC",
                       "cohort_sha": r.cohort_sha, "method_sha": r.method_sha, "code_sha": r.code_sha,
                       "surface_list_sha": m.get("surface_list_sha"), "cause": ex["cause"] if ex else "first",
                       "added": ex["data"]["added"] if ex else [], "change": ex["change"] if ex else ""})
    whole = hub.explain(build_ids[0], table_build, genes, log=quiet)
    cohort = hub.cohort([i["patient_id"] for i in mans[last]["inputs"]])
    since = {pid: 1 + min(i for i, b in enumerate(build_ids) if pid in {x["patient_id"] for x in mans[b]["inputs"]}) for pid in cohort.patient_id}
    cohort = cohort.assign(since=cohort.patient_id.map(since)).sort_values(["since", "source_patient_id"]).reset_index(drop=True)
    st = hub.surface_table()
    nt = hub.normal_table()

    def normal_of(g):
        if nt is None or g not in nt.index:
            return None
        v = nt.loc[g].sort_values(ascending=False)
        return {"n": int(v.notna().sum()), "n_expr": int((v >= NORMAL_TPM).sum()), "top": [[k, round(float(x), 1)] for k, x in v.head(8).items()],
                "breast": None if "Breast_Mammary_Tissue" not in v else round(float(v["Breast_Mammary_Tissue"]), 1)}
    patients, expr, eff = [], {}, {}
    code = {"tumour": "t", "reference": "r", "excluded": "x"}
    rng = np.random.default_rng(0)
    for row in cohort.itertuples():
        inputs = json.loads(row.inputs)
        units = hub.units(row.section_id, seg)
        reg = hub.regions(row.section_id, seg, lv)
        pick = np.arange(len(units)) if len(units) <= max_units else np.sort(rng.choice(len(units), max_units, replace=False))
        if "image" in inputs:                    # Visium: low-resolution H&E, unit positions in its pixels
            sf = json.load(open(hub.raw(inputs["scalefactors"])))
            im = Image.open(hub.raw(inputs["image"])).convert("RGB")
            im.save(out_dir / f"he_{row.patient_id}.jpg", quality=82)
            x, y, w, h, img = units.x.values * sf["tissue_lowres_scalef"], units.y.values * sf["tissue_lowres_scalef"], im.width, im.height, f"he_{row.patient_id}.jpg"
            radius = round(sf["spot_diameter_fullres"] * sf["tissue_lowres_scalef"] * 0.65, 2)
        else:                                    # Xenium: cell centroids in micrometres, scaled to a 600-pixel-wide frame
            sc = 600.0 / (units.x.max() - units.x.min())
            x, y = (units.x.values - units.x.min()) * sc, (units.y.values - units.y.min()) * sc
            w, h, img = 600, int(np.ceil(y.max())) + 1, None
            radius = round(float(np.clip(0.42 * np.sqrt(w * h / len(pick)), 1.3, 6.0)), 2)
        patients.append({"patient_id": row.patient_id, "source_id": row.source_patient_id, "subtype": row.subtype, "section_id": row.section_id,
                         "since": int(row.since), "n_units": int(len(units)), "n_shown": int(len(pick)), "n_tumour": int((reg == "tumour").sum()),
                         "n_reference": int((reg == "reference").sum()), "inputs": {k: v[:12] for k, v in inputs.items()}, "w": int(w), "h": int(h),
                         "img": img, "spot_r": radius, "x": [round(float(v), 1) for v in x[pick]], "y": [round(float(v), 1) for v in y[pick]],
                         "region": "".join(code[r] for r in reg[pick])})
        A = hub.counts(row.section_id, seg)
        tot = np.maximum(np.asarray(sp.csr_matrix(A.X).sum(1)).ravel(), 1.0)
        have = [g for g in genes if g in A.var_names]
        sub = np.zeros((len(pick), len(genes)), np.float32)
        sub[:, [genes.index(g) for g in have]] = np.log1p(sp.csr_matrix(A[:, have].X)[pick].toarray() * (1e4 / tot[pick])[:, None])
        expr[row.patient_id] = sub
        eff[row.patient_id] = hub.effects(row, seg, norm)[0][lv].set_index("gene")
    targets = []
    for j, g in enumerate(genes):
        vmax = max(0.5, float(np.percentile(np.concatenate([expr[p][:, j] for p in expr]), 99.5)))
        t = {"gene": g, "group": group[g], "watch": watch.get(g), "expr_max": vmax,
             "surface_n": int(st.n_db_surface[g]) if g in st.index else None, "normal": normal_of(g),
             "primary": [None if g not in rob[b][0].index else int(rob[b][0].primary_rank[g]) for b in build_ids],
             "n_top": [None if g not in rob[b][0].index else int(rob[b][0].n_top[g]) for b in build_ids],
             "ranks": [[None if g not in rob[b][1].index else int(rob[b][1].loc[g, "|".join(v)]) for v in variants] for b in build_ids],
             "per_patient": [{"patient_id": p, "auc": float(eff[p].auc[g]), "meandiff": float(eff[p].meandiff[g]),
                              "det_t": float(eff[p].det_tumour[g]), "det_r": float(eff[p].det_reference[g])} for p in cohort.patient_id],
             "expr": {p: base64.b64encode(np.clip(expr[p][:, j] / vmax * 255, 0, 255).astype(np.uint8).tobytes()).decode() for p in expr},
             "split": None,
             "patient": None if patient is None or g not in patient.index else {
                 "lfc": float(patient.logFC[g]), "p": float(patient["P.Value"][g]), "adj": float(patient["adj.P.Val"][g])}}
        tab = whole["table"]
        if "due_to_data" in tab and pd.notna(tab.due_to_data[g]):
            t["split"] = {"data": float(tab.due_to_data[g]), "method": float(tab.due_to_method[g]),
                          "old_data_new_method": int(tab.old_data_new_method[g]), "new_data_old_method": int(tab.new_data_old_method[g])}
        targets.append(t)
    # every ranked gene (the page's gene table): primary rank in each build, surface calls, and ranks per segmentation
    names = list(rob[table_build][0].index)
    data = {"key": hub.profile, "title": hub.p["title"], "assay": hub.p["assay"], "unit": hub.p["unit"],
            "meta": {"top_n": int(mans[last]["method"]["top_n"]), "generated": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
                     "dataset": hub.p["dataset"] + " This page holds derived values only.", "caveat": hub.p["caveat"],
                     "label_versions": [{"id": k, "short": hub.p["label_short"][k], "desc": v, "rule_sha": LABEL_RULE_SHA[k]}
                                        for k, v in hub.p["label_versions"].items()],
                     "segmentations": [{"id": k, "short": hub.p["seg_short"][k], "desc": v} for k, v in hub.p["segmentations"].items()],
                     "lineage_inputs": hub.p["lineage_inputs"], "surface_min_databases": PARAMS["surface_min_databases"],
                     "markers": MARKERS if hub.p["unit"] == "cell" else None, "table_build": build_ids.index(table_build),
                     "normal": hub.normal_meta()},
            "variants": [{"seg": sg, "norm": n, "label": l, "stat": s, "primary": (sg, n, l, s) == (seg, norm, lv, stat)} for sg, n, l, s in variants],
            "builds": builds, "patients": patients, "targets": targets, "checks": checks or [],
            "genes": {"names": [str(g) for g in names],
                      "r": [[None if pd.isna(v) else int(v) for v in rob[b][0].primary_rank.reindex(names)] for b in build_ids],
                      "surface": [int(st.n_db_surface[g]) if g in st.index else -1 for g in names],
                      "normal": None if nt is None else [int((nt.loc[g] >= NORMAL_TPM).sum()) if g in nt.index else -1 for g in names]},
            "volcano": None, "segcompare": None}
    if patient is not None:                      # the patient-level test for every tested gene (the page's volcano)
        pos = {g: i for i, g in enumerate(names)}
        pt = patient[patient.index.isin(names)]
        data["volcano"] = {"gi": [pos[g] for g in pt.index], "lfc": [round(float(v), 3) for v in pt.logFC],
                           "nlp": [round(float(-np.log10(v)), 3) for v in pt["P.Value"]], "adj": [round(float(v), 3) for v in pt["adj.P.Val"]],
                           "min_adj": float(pt["adj.P.Val"].min()), "n_sig": int((pt["adj.P.Val"] < 0.05).sum()), "n_patients": int(len(cohort))}
    sc = segmentation_comparison(hub, table_build)
    if sc is not None:
        data["segcompare"] = {"segs": sc["segs"], "top_n": sc["top_n"], "n_genes": sc["n_genes"], "build": build_ids.index(table_build),
                              "pairs": sc["pairs"], "top_all": sc["top_all"],
                              "ranks": {sg: [None if pd.isna(v) else int(v) for v in sc["ranks"][sg].reindex(names)] for sg in sc["segs"]}}
    if extra:
        data.update(extra)
    return data


def write_page_data(cohorts, out_dir):
    out_dir = pathlib.Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "data.js").write_text("window.DOSSIER = " + json.dumps({"cohorts": cohorts}, separators=(",", ":")) + ";\n")


def rank_table(hub, build_ids, table_build):
    """Every ranked gene: primary rank in each build, robustness in the last all-genes build, surface-database count."""
    rob, _ = hub.robustness(table_build)
    out = pd.DataFrame(index=rob.index)
    for i, b in enumerate(build_ids):
        out[f"rank_build{i + 1}"] = hub.ranks(b).set_index("gene")["rank"].reindex(out.index).astype("Int64")
    n, k = hub.man(table_build)["method"]["top_n"], build_ids.index(table_build) + 1
    out[f"variants_in_top{n}_build{k}"], out[f"best_rank_build{k}"] = rob.n_top, rob.best_rank
    out[f"median_rank_build{k}"], out[f"worst_rank_build{k}"] = rob.median_rank, rob.worst_rank
    out["surface_databases_of_5"] = hub.surface_table().n_db_surface.reindex(out.index).astype("Int64")
    nt, meta = hub.normal_table(), hub.normal_meta()
    if nt is not None:
        out[f"normal_tissues_at_{NORMAL_TPM:g}tpm_of_{meta['n_tissues']}"] = (nt >= NORMAL_TPM).sum(axis=1).reindex(out.index).astype("Int64")
    sc = segmentation_comparison(hub, table_build)
    if sc is not None:
        for sg in sc["segs"]:
            out[f"rank_{sg}_segmentation_build{k}"] = sc["ranks"][sg].reindex(out.index)
    return out


def write_records(runs, tables_dir, lineage_dir):
    """Rank tables and lineage records. runs = {name: (hub, build_ids, last all-genes build, file name of the rank table)}."""
    tables_dir, lineage_dir = pathlib.Path(tables_dir), pathlib.Path(lineage_dir)
    tables_dir.mkdir(parents=True, exist_ok=True)
    lineage_dir.mkdir(parents=True, exist_ok=True)
    manifests, raws = {}, []
    for name, (hub, build_ids, table_build, fname) in runs.items():
        rank_table(hub, build_ids, table_build).to_csv(tables_dir / fname)
        bd = hub.db.execute("SELECT build_id, created_at, config, n_patients, n_genes, cache_misses AS computed, cache_hits AS reused, "
                            "seconds AS secs, code_sha, note, manifest FROM build ORDER BY created_at").df()
        manifests[name] = [{"build_id": r.build_id, "created_at": str(r.created_at), "config": r.config, "n_patients": int(r.n_patients),
                            "n_genes": int(r.n_genes), "computed": int(r.computed), "reused": int(r.reused), "secs": round(float(r.secs), 1),
                            "code_sha": r.code_sha, "note": r.note, "manifest": json.loads(r.manifest)} for r in bd.itertuples()]
        ro = hub.db.execute("SELECT sha256, bytes, kind, source_uri FROM raw_object ORDER BY source_uri").df()
        ro.insert(0, "cohort", name)
        raws.append(ro)
    json.dump(manifests, open(lineage_dir / "build_manifests.json", "w"), indent=1)
    pd.concat(raws).to_csv(lineage_dir / "raw_objects.csv", index=False)
    return manifests


APPROVED_ADC_ANTIGENS = ["ERBB2", "TACSTD2", "NECTIN4", "F3", "FOLR1"]     # the approved entries of WATCHLIST


def normal_note(hub, surface_build, max_tissues=5):
    """What a strict normal-tissue filter would do to approved targets and to the surface-only top list. None without a normal table."""
    nt, meta = hub.normal_table(), hub.normal_meta()
    if nt is None:
        return None
    n_expr = (nt >= NORMAL_TPM).sum(axis=1)
    known = [g for g in APPROVED_ADC_ANTIGENS if g in n_expr.index]
    top_n = hub.man(surface_build)["method"]["top_n"]
    top = [g for g in hub.ranks(surface_build).gene.head(top_n) if g in n_expr.index]
    return {"title": "A strict normal-tissue filter would remove approved targets", "pass": None,
            "text": f"GTEx ({meta['release']}) median expression reaches {NORMAL_TPM:g} TPM in "
                    + ", ".join(f"{int(n_expr[g])} of {meta['n_tissues']} normal tissues for {g}" if i == 0 else f"{int(n_expr[g])} for {g}"
                                for i, g in enumerate(known))
                    + f". A filter that allowed at most {max_tissues} such tissues would remove {int((n_expr[known] > max_tissues).sum())} of these "
                    f"{len(known)} antigens of approved antibody-drug conjugates, and {int((n_expr[top] > max_tissues).sum())} of the {len(top)} "
                    f"top-ranked surface proteins of build {surface_build}. Normal-tissue expression is therefore shown as a column and not used as a filter."}


def log_checks(checks, log):
    for c in checks:
        log(("LIMIT " if c["pass"] is None else "PASS  " if c["pass"] else "FAIL  ") + c["title"] + " -- " + c["text"])


def run_visium(hub_dir, raw, surface_tsv, out_dir, normal_tsv=None, log=print):
    """Spot cohort: two data arrivals, two method releases, four builds."""
    hub = Hub(hub_dir, "visium")
    hub.load_surface(surface_tsv, log=log)
    if normal_tsv:
        hub.load_normal(normal_tsv, log=log)
    for s in ("CID4290", "CID4465", "CID44971", "CID4535"):
        hub.ingest_visium(raw, s, log=log)
    b1 = hub.build("1.0", note="arrival 1: four patients", log=log)
    for s in ("1142243F", "1160920F"):
        hub.ingest_visium(raw, s, log=log)
    b2 = hub.build("1.0", note="arrival 2: six patients", log=log)
    b3 = hub.build("1.1", note="method release 1.1: median across patients", log=log)
    b4 = hub.build("1.2", note="method release 1.2: surface proteins only", log=log)
    checks = selftest(hub, b3)
    r4 = set(hub.ranks(b4).gene)
    keep, drop = ["EPCAM", "ERBB2", "CDH1"], ["KRT8", "KRT18", "KRT19", "GAPDH"]
    checks.append({"title": "The surface filter keeps membrane proteins and drops intracellular ones",
                   "pass": all(g in r4 for g in keep) and not any(g in r4 for g in drop),
                   "text": f"Build {b4} ranks {len(r4):,} genes that at least {PARAMS['surface_min_databases']} of 5 surface-protein databases list. "
                           f"{', '.join(keep)} are in; {', '.join(drop)} are out."})
    patient, limit = patient_level(hub, b3)
    checks += [c for c in (normal_note(hub, b4), limit) if c]
    log_checks(checks, log)
    data = export_cohort(hub, [b1, b2, b3, b4], out_dir, checks=checks, patient=patient, table_build=b3)
    return hub, [b1, b2, b3, b4], data


def run_xenium(hub_dir, raw, surface_tsv, out_dir, normal_tsv=None, log=print):
    """Single-cell cohort: two data arrivals, then the primary segmentation changes, then the surface filter."""
    hub = Hub(hub_dir, "xenium")
    hub.load_surface(surface_tsv, log=log)
    if normal_tsv:
        hub.load_normal(normal_tsv, log=log)
    s1 = hub.ingest_xenium(raw, "Xenium_hbreast_sample1", "Sample1", "ER+/HER2+/PR-", log=log)
    b1 = hub.build("1.0", note="arrival 1: one patient, cell segmentation", log=log)
    hub.ingest_xenium(raw, "Xenium_hbreast_sample2", "Sample2", "ER-/HER2+/PR-", log=log)
    b2 = hub.build("1.0", note="arrival 2: two patients", log=log)
    b3 = hub.build("1.1", note="method release 1.1: nucleus-only counts", log=log)
    b4 = hub.build("1.2", note="method release 1.2: surface proteins only", log=log)
    checks = selftest(hub, b3)
    pub = pathlib.Path(raw) / "Xenium_hbreast_sample1" / "rep1_clusters.csv"
    extra = {}
    if pub.exists():
        ag = annotation_agreement(hub, s1, pub, ["Cancer", "DCIS"],
                                  ["T_and_B", "Fibroblasts", "Macrophages", "Smooth_muscle", "Adipocytes", "Myoepithelial"])
        extra["annotation_agreement"] = ag
        worst = min(min(v["tumour_precision"], v["reference_precision"]) for v in ag.values())
        checks.insert(2, {"title": "The cell-label rule agrees with the annotation shipped with the data", "pass": bool(worst >= 0.9),
                          "text": "In Sample1, of the cells the rule calls tumour, " + " and ".join(
                              f"{ag[sg]['tumour_precision']:.0%} ({hub.p['seg_short'][sg].lower()})" for sg in ag)
                          + " are annotated cancer or DCIS; of those it calls reference, " + " and ".join(
                              f"{ag[sg]['reference_precision']:.1%}" for sg in ag) + " are annotated immune, fibroblast, smooth muscle, adipocyte or myoepithelial. "
                          "Cells the annotation leaves unassigned are not counted. Threshold: 90%."})
    _, limit = patient_level(hub, b3)
    checks += [c for c in (normal_note(hub, b4), limit) if c]
    log_checks(checks, log)
    data = export_cohort(hub, [b1, b2, b3, b4], out_dir, checks=checks, table_build=b3, extra=extra)
    return hub, [b1, b2, b3, b4], data


def run_crop(hub_dir, raw, surface_tsv, out_dir, normal_tsv=None, log=print):
    """Independent segmentation: one crop, the instrument's cells first, then Proseg's cells as primary, then the surface filter."""
    hub = Hub(hub_dir, "crop")
    hub.load_surface(surface_tsv, log=log)
    if normal_tsv:
        hub.load_normal(normal_tsv, log=log)
    hub.ingest_crop(raw, log=log)
    b1 = hub.build("1.0", note="first build: the instrument's cells", log=log)
    b2 = hub.build("1.1", note="method release 1.1: Proseg's cells", log=log)
    b3 = hub.build("1.2", note="method release 1.2: surface proteins only", log=log)
    checks = selftest(hub, b2)
    _, limit = patient_level(hub, b2)
    checks += [c for c in (normal_note(hub, b3), limit) if c]
    log_checks(checks, log)
    data = export_cohort(hub, [b1, b2, b3], out_dir, checks=checks, table_build=b2)
    return hub, [b1, b2, b3], data


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hub", required=True, help="folder for the hubs, one per cohort (created)")
    sub = ap.add_subparsers(dest="cmd", required=True)
    e = sub.add_parser("demo", help="run the cohorts and write the page data")
    e.add_argument("--visium", required=True, help="folder with the unpacked Zenodo 4739739 archives")
    e.add_argument("--xenium", required=True, help="folder Xenium_human_breast_samples from Zenodo 18149456")
    e.add_argument("--crop", help="optional: folder with xenium_breast_crop.zarr.zip and proseg_breast_crop.zarr.zip from Zenodo 24906910")
    e.add_argument("--surface", required=True, help="triage-runs-genome-with-reasoning.tsv from Zenodo 24853723")
    e.add_argument("--normal", help="optional: table of normal-tissue expression with columns gene, tissue, median_tpm (tab-separated)")
    e.add_argument("--out", default="docs", help="folder for the page data (data.js and tissue thumbnails)")
    e.add_argument("--tables", default="results"); e.add_argument("--lineage", default="lineage")
    d = sub.add_parser("top", help="top genes of a build")
    d.add_argument("profile", choices=sorted(PROFILES)); d.add_argument("build"); d.add_argument("-n", type=int, default=20)
    c = sub.add_parser("explain", help="why ranks moved between two builds")
    c.add_argument("profile", choices=sorted(PROFILES)); c.add_argument("build_a"); c.add_argument("build_b"); c.add_argument("genes", nargs="+")
    args = ap.parse_args(argv)
    root = pathlib.Path(args.hub)
    if args.cmd == "demo":
        vh, vb, v = run_visium(root / "visium", args.visium, args.surface, args.out, args.normal)
        xh, xb, x = run_xenium(root / "xenium", args.xenium, args.surface, args.out, args.normal)
        pages = [v, x]
        runs = {"spot_cohort": (vh, vb, vb[2], "target_ranks.csv"), "single_cell_cohort": (xh, xb, xb[2], "target_ranks_single_cell.csv")}
        if args.crop:
            ch, cb, c = run_crop(root / "crop", args.crop, args.surface, args.out, args.normal)
            pages.append(c)
            runs["independent_segmentation"] = (ch, cb, cb[1], "target_ranks_independent_segmentation.csv")
        write_page_data(pages, args.out)
        write_records(runs, args.tables, args.lineage)
    elif args.cmd == "top":
        print(Hub(root / args.profile, args.profile).robustness(args.build)[0].head(args.n).to_string())
    elif args.cmd == "explain":
        r = Hub(root / args.profile, args.profile).explain(args.build_a, args.build_b, args.genes)
        print(r["cause"], json.dumps(r["data"]), r["change"])
        print(r["table"].to_string())


if __name__ == "__main__":
    main()
