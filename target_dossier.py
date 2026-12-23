#!/usr/bin/env python3
"""target_dossier.py -- a target dossier that rebuilds itself (demo).

A small "hub" for spatial transcriptomics sections plus a scoring pipeline whose
every number can be traced back to raw inputs, label version and parameters.

  identity spine   patient -> sample -> section -> spot   (minted IDs; a barcode is not an identity)
  raw zone         content-addressed, read-only copies of every input file (sha256)
  stores           DuckDB catalog (stand-in for PostgreSQL), Parquet spot/label/effect tables,
                   Zarr (AnnData) expression matrices -- joined by ID
  lineage          every build records its inputs by hash, label rules, parameters and code hash
  consent          checked in the cohort query of every build

Demo data: Wu et al., spatial transcriptomics of human breast cancers (Zenodo 4739739, CC-BY-4.0).
"""
from __future__ import annotations
import argparse, datetime as dt, hashlib, inspect, json, os, pathlib, re, sys, time
import numpy as np, pandas as pd, scipy.io, scipy.sparse as sp, scipy.stats as ss
import duckdb

SOURCE = "zenodo:4739739"
EFFECT_CODE = "effects-1"          # bump when compute_effects changes: invalidates cached per-patient effects
NORMS = ("logcp10k", "pearson")
STATS = ("auc", "meandiff")
LABEL_VERSIONS = {
    "invasive_vs_nonmalignant": "tumour = pathologist 'invasive cancer' spots; reference = all non-malignant tissue; DCIS excluded",
    "malignant_vs_nonmalignant": "tumour = invasive cancer + DCIS spots; reference = all non-malignant tissue",
    "invasive_vs_stroma": "tumour = invasive cancer spots; reference = stroma spots only",
}
PRIMARY = ("logcp10k", "invasive_vs_nonmalignant", "auc")
CONFIGS = {"1.0": {"aggregate": "mean"}, "1.1": {"aggregate": "median"}}
PARAMS = {"min_detect_frac": 0.05, "min_compute_detect": 0.01, "min_spots_per_group": 20,
          "exclude_gene_regex": r"^(?:MT-|RP[SL]\d)", "pearson_theta": 100.0, "top_n": 100}


def sha256_file(path, buf=1 << 20):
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


def classify_region(label, version):
    """Map a pathologist annotation string to tumour / reference / excluded under one label version."""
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


LABEL_RULE_SHA = {v: hashlib.sha256((inspect.getsource(classify_region) + v).encode()).hexdigest()[:12]
                  for v in LABEL_VERSIONS}


def compute_effects(X, detect_frac, groups_by_label, norm, params, shuffle_seed=None):
    """Per-gene tumour-vs-reference effects inside ONE section, for several label versions at once.

    auc      = P(random tumour spot > random reference spot) on normalised values (Mann-Whitney U / n1 n2)
    meandiff = mean(normalised, tumour) - mean(normalised, reference)
    Genes detected in < min_compute_detect of the section's spots are left at no effect (auc 0.5, diff 0).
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
    for i0 in range(0, len(keep), 1500):
        idx = keep[i0:i0 + 1500]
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
            if min(nt, nr) < params["min_spots_per_group"]:
                continue
            Zt, Zr = Z[t], Z[r]
            R = ss.rankdata(np.concatenate([Zt, Zr], 0), axis=0)
            out[lv]["auc"][idx] = (R[:nt].sum(0) - nt * (nt + 1) / 2.0) / (nt * nr)
            out[lv]["meandiff"][idx] = Zt.mean(0) - Zr.mean(0)
            out[lv]["det_tumour"][idx] = (D[t] > 0).mean(0)
            out[lv]["det_reference"][idx] = (D[r] > 0).mean(0)
    return out, {lv: (len(t), len(r)) for lv, (t, r) in masks.items()}


class Hub:
    def __init__(self, root):
        self.root = pathlib.Path(root)
        for d in ("raw", "spots", "labels", "expr", "genes", "effects"):
            (self.root / d).mkdir(parents=True, exist_ok=True)
        self.db = duckdb.connect(str(self.root / "catalog.duckdb"))
        self._adata = {}
        self.db.execute("""
        CREATE TABLE IF NOT EXISTS raw_object(sha256 TEXT PRIMARY KEY, bytes BIGINT, kind TEXT, source_uri TEXT, registered_at TIMESTAMP);
        CREATE TABLE IF NOT EXISTS patient(patient_id TEXT PRIMARY KEY, source TEXT, source_patient_id TEXT, subtype TEXT);
        CREATE TABLE IF NOT EXISTS consent(patient_id TEXT, scope TEXT, status TEXT, basis TEXT, PRIMARY KEY(patient_id, scope));
        CREATE TABLE IF NOT EXISTS sample(sample_id TEXT PRIMARY KEY, patient_id TEXT, tissue TEXT);
        CREATE TABLE IF NOT EXISTS section(section_id TEXT PRIMARY KEY, sample_id TEXT, assay TEXT, n_spots INT, n_genes INT,
            matrix_sha TEXT, features_sha TEXT, barcodes_sha TEXT, annotation_sha TEXT, positions_sha TEXT, scalefactors_sha TEXT,
            image_sha TEXT, scalef_lowres DOUBLE, registered_at TIMESTAMP);
        CREATE TABLE IF NOT EXISTS label_version(label_version TEXT PRIMARY KEY, description TEXT, rule_sha TEXT);
        CREATE TABLE IF NOT EXISTS effect_run(effect_key TEXT PRIMARY KEY, section_id TEXT, norm TEXT, label_version TEXT, rule_sha TEXT,
            effect_code TEXT, n_tumour INT, n_reference INT, seconds DOUBLE, created_at TIMESTAMP);
        CREATE TABLE IF NOT EXISTS build(build_id TEXT PRIMARY KEY, created_at TIMESTAMP, config TEXT, cohort_sha TEXT, method_sha TEXT,
            code_sha TEXT, manifest TEXT, n_patients INT, n_genes INT, cache_hits INT, cache_misses INT, seconds DOUBLE, note TEXT);
        CREATE TABLE IF NOT EXISTS target_rank(build_id TEXT, norm TEXT, label_version TEXT, stat TEXT, gene TEXT, score DOUBLE, rank INT);
        """)
        for v, d in LABEL_VERSIONS.items():
            self.db.execute("INSERT OR REPLACE INTO label_version VALUES (?,?,?)", [v, d, LABEL_RULE_SHA[v]])
        self._views()

    def _views(self):
        if any((self.root / "spots").glob("*.parquet")):
            self.db.execute(f"CREATE OR REPLACE VIEW spot AS SELECT * FROM read_parquet('{self.root}/spots/*.parquet')")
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
        self.db.execute("INSERT OR IGNORE INTO raw_object VALUES (?,?,?,?,?)",
                        [sha, os.path.getsize(dest), kind, source_uri, dt.datetime.now(dt.timezone.utc).replace(tzinfo=None)])
        return sha

    def raw(self, sha):
        return self.root / "raw" / sha[:2] / sha

    # ---------------------------------------------------------------- ingest
    def ingest(self, raw_dir, source_patient_id, log=print):
        import anndata as ad
        raw_dir = pathlib.Path(raw_dir)
        s = source_patient_id
        files = {
            "matrix": raw_dir / "x_filtered_count_matrices/filtered_count_matrices" / f"{s}_filtered_count_matrix/matrix.mtx.gz",
            "features": raw_dir / "x_filtered_count_matrices/filtered_count_matrices" / f"{s}_filtered_count_matrix/features.tsv.gz",
            "barcodes": raw_dir / "x_filtered_count_matrices/filtered_count_matrices" / f"{s}_filtered_count_matrix/barcodes.tsv.gz",
            "annotation": raw_dir / "x_metadata/metadata" / f"{s}_metadata.csv",
            "positions": raw_dir / "x_spatial/spatial" / f"{s}_spatial/tissue_positions_list.csv",
            "scalefactors": raw_dir / "x_spatial/spatial" / f"{s}_spatial/scalefactors_json.json",
            "image": raw_dir / "x_spatial/spatial" / f"{s}_spatial/tissue_lowres_image.png",
        }
        sha = {k: self.register_raw(p, k, f"{SOURCE}/{p.relative_to(raw_dir)}") for k, p in files.items()}
        patient_id = mint("PT", SOURCE, s)
        sample_id = mint("SA", patient_id, "primary-tumour", "1")
        section_id = mint("SE", sample_id, "visium", "1")
        old = self.db.execute("SELECT matrix_sha, annotation_sha FROM section WHERE section_id=?", [section_id]).fetchone()
        if old and old == (sha["matrix"], sha["annotation"]):
            log(f"  {s}: already registered as {section_id} with identical raw inputs -- nothing to do")
            return section_id
        # read from the raw zone only (the files are plain text despite their .gz names)
        with open(self.raw(sha["matrix"]), "rb") as fh:
            X = sp.csr_matrix(scipy.io.mmread(fh).T).astype(np.int32)
        genes = pd.read_csv(self.raw(sha["features"]), header=None, sep="\t", compression=None)[0].astype(str).values
        bcs = pd.read_csv(self.raw(sha["barcodes"]), header=None, sep="\t", compression=None)[0].astype(str).values
        assert X.shape == (len(bcs), len(genes)), (X.shape, len(bcs), len(genes))
        assert (X.data == np.round(X.data)).all() and X.data.min() >= 0
        ann = pd.read_csv(self.raw(sha["annotation"]), index_col=0).reindex(bcs)
        pos = pd.read_csv(self.raw(sha["positions"]), header=None, index_col=0).reindex(bcs)
        scalef = json.load(open(self.raw(sha["scalefactors"])))["tissue_lowres_scalef"]
        spot_id = np.array([f"{section_id}:{b}" for b in bcs])
        spots = pd.DataFrame({"spot_id": spot_id, "section_id": section_id, "barcode": bcs,
                              "array_row": pos[2].values, "array_col": pos[3].values,
                              "px_row": pos[4].values, "px_col": pos[5].values,
                              "n_counts": np.asarray(X.sum(1)).ravel(), "n_genes": np.asarray((X > 0).sum(1)).ravel(),
                              "source_annotation": ann["Classification"].astype(object).where(ann["Classification"].notna(), None).values})
        spots.to_parquet(self.root / "spots" / f"{section_id}.parquet", index=False)
        for v in LABEL_VERSIONS:
            d = self.root / "labels" / v
            d.mkdir(exist_ok=True)
            pd.DataFrame({"spot_id": spot_id, "label_version": v, "rule_sha": LABEL_RULE_SHA[v],
                          "region": [classify_region(a, v) for a in spots["source_annotation"]]}
                         ).to_parquet(d / f"{section_id}.parquet", index=False)
        detect = np.asarray((X > 0).mean(0)).ravel()
        pd.DataFrame({"gene": genes, "detect_frac": detect, "total_counts": np.asarray(X.sum(0)).ravel()}
                     ).to_parquet(self.root / "genes" / f"{section_id}.parquet", index=False)
        A = ad.AnnData(X=X, obs=pd.DataFrame(index=spot_id), var=pd.DataFrame(index=genes))
        A.write_zarr(self.root / "expr" / f"{section_id}.zarr")
        now = dt.datetime.now(dt.timezone.utc).replace(tzinfo=None)
        subtype = str(ann["subtype"].dropna().iloc[0])
        self.db.execute("INSERT OR REPLACE INTO patient VALUES (?,?,?,?)", [patient_id, SOURCE, s, subtype])
        self.db.execute("INSERT OR REPLACE INTO consent VALUES (?,?,?,?)",
                        [patient_id, "research", "granted", "public dataset, CC-BY-4.0 (Zenodo 4739739)"])
        self.db.execute("INSERT OR REPLACE INTO sample VALUES (?,?,?)", [sample_id, patient_id, "breast primary tumour"])
        self.db.execute("INSERT OR REPLACE INTO section VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                        [section_id, sample_id, "10x Visium", int(X.shape[0]), int(X.shape[1]), sha["matrix"], sha["features"],
                         sha["barcodes"], sha["annotation"], sha["positions"], sha["scalefactors"], sha["image"], float(scalef), now])
        self._views()
        log(f"  {s}: patient {patient_id} / sample {sample_id} / section {section_id}  {X.shape[0]} spots x {X.shape[1]} genes, "
            f"{int(X.sum())} counts, subtype {subtype}")
        return section_id

    # ---------------------------------------------------------------- data access
    def counts(self, section_id):
        import anndata as ad
        if section_id not in self._adata:
            self._adata[section_id] = ad.read_zarr(self.root / "expr" / f"{section_id}.zarr")
        return self._adata[section_id]

    def cohort(self, patient_ids=None):
        """The cohort of a build: every section whose patient has research consent (checked here, per query)."""
        q = """SELECT p.patient_id, p.source_patient_id, p.subtype, se.section_id, se.n_spots, se.matrix_sha, se.features_sha,
                      se.barcodes_sha, se.annotation_sha, se.positions_sha, se.image_sha
               FROM section se JOIN sample sa USING(sample_id) JOIN patient p USING(patient_id)
               JOIN consent c ON c.patient_id = p.patient_id AND c.scope = 'research' AND c.status = 'granted'
               ORDER BY p.patient_id"""
        df = self.db.execute(q).df()
        if patient_ids is not None:
            df = df[df.patient_id.isin(list(patient_ids))].reset_index(drop=True)
        return df

    def regions(self, section_id, label_version):
        return pd.read_parquet(self.root / "labels" / label_version / f"{section_id}.parquet")["region"].values

    # ---------------------------------------------------------------- per-patient effects (content-addressed cache)
    def effect_key(self, row, norm, label_version):
        return jhash({"matrix": row.matrix_sha, "features": row.features_sha, "barcodes": row.barcodes_sha,
                      "annotation": row.annotation_sha, "norm": norm, "label_version": label_version,
                      "rule": LABEL_RULE_SHA[label_version], "code": EFFECT_CODE,
                      "theta": PARAMS["pearson_theta"], "min_compute_detect": PARAMS["min_compute_detect"],
                      "min_spots": PARAMS["min_spots_per_group"]})[:24]

    def effects(self, row, norm, stats=None):
        """Effects of one section under one normalisation, all label versions. Returns ({label: DataFrame}, hits, misses)."""
        keys = {lv: self.effect_key(row, norm, lv) for lv in LABEL_VERSIONS}
        paths = {lv: self.root / "effects" / f"{k}.parquet" for lv, k in keys.items()}
        missing = [lv for lv in LABEL_VERSIONS if not paths[lv].exists()]
        if missing:
            t0 = time.time()
            A = self.counts(row.section_id)
            detect = pd.read_parquet(self.root / "genes" / f"{row.section_id}.parquet")["detect_frac"].values
            out, ns = compute_effects(sp.csr_matrix(A.X), detect, {lv: self.regions(row.section_id, lv) for lv in missing}, norm, PARAMS)
            secs = (time.time() - t0) / len(missing)
            for lv in missing:
                df = pd.DataFrame({"gene": np.asarray(A.var_names), **{k: v.astype(np.float32) for k, v in out[lv].items()}})
                df.to_parquet(paths[lv], index=False)
                self.db.execute("INSERT OR REPLACE INTO effect_run VALUES (?,?,?,?,?,?,?,?,?,?)",
                                [keys[lv], row.section_id, norm, lv, LABEL_RULE_SHA[lv], EFFECT_CODE, ns[lv][0], ns[lv][1], secs,
                                 dt.datetime.now(dt.timezone.utc).replace(tzinfo=None)])
        return {lv: pd.read_parquet(paths[lv]) for lv in LABEL_VERSIONS}, len(LABEL_VERSIONS) - len(missing), len(missing)

    # ---------------------------------------------------------------- build
    def manifest(self, config, cohort):
        inputs = cohort[["patient_id", "section_id", "matrix_sha", "features_sha", "barcodes_sha", "annotation_sha"]].to_dict("records")
        method = {"config": config, **CONFIGS[config], "params": PARAMS, "effect_code": EFFECT_CODE,
                  "label_rules": LABEL_RULE_SHA, "norms": NORMS, "stats": STATS}
        return {"inputs": inputs, "method": method, "cohort_sha": jhash(inputs)[:12], "method_sha": jhash(method)[:12]}

    def build(self, config="1.0", patient_ids=None, note="", log=print):
        t0 = time.time()
        cohort = self.cohort(patient_ids)
        man = self.manifest(config, cohort)
        build_id = "B-" + jhash([man["cohort_sha"], man["method_sha"]])[:8].upper()
        if self.db.execute("SELECT 1 FROM build WHERE build_id=?", [build_id]).fetchone():
            log(f"build {build_id}: identical inputs and method already built -- reusing")
            return build_id
        # gene universe: measured in every section of the cohort, detected in >= min_detect_frac of spots in >= 1 patient
        gdf = [pd.read_parquet(self.root / "genes" / f"{s}.parquet").set_index("gene")["detect_frac"] for s in cohort.section_id]
        det = pd.concat(gdf, axis=1, join="inner")
        ok = (det.max(1) >= PARAMS["min_detect_frac"]) & ~det.index.str.contains(PARAMS["exclude_gene_regex"], regex=True)
        genes = det.index[ok].values
        hits = misses = 0
        E = {}
        for norm in NORMS:
            per = []
            for row in cohort.itertuples():
                eff, h, m = self.effects(row, norm)
                hits += h; misses += m
                per.append(eff)
            for lv in LABEL_VERSIONS:
                for stat in STATS:
                    E[(norm, lv, stat)] = np.vstack([p[lv].set_index("gene")[stat].reindex(genes).values for p in per])
        agg = np.mean if CONFIGS[config]["aggregate"] == "mean" else np.median
        rows = []
        for (norm, lv, stat), M in E.items():
            score = agg(M, axis=0)
            rows.append(pd.DataFrame({"build_id": build_id, "norm": norm, "label_version": lv, "stat": stat, "gene": genes,
                                      "score": score, "rank": ss.rankdata(-score, method="min").astype(int)}))
        ranks = pd.concat(rows, ignore_index=True)
        self.db.execute("INSERT INTO target_rank SELECT * FROM ranks")
        man["code_sha"] = sha256_file(__file__)[:12]
        secs = time.time() - t0
        self.db.execute("INSERT INTO build VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)",
                        [build_id, dt.datetime.now(dt.timezone.utc).replace(tzinfo=None), config, man["cohort_sha"], man["method_sha"],
                         man["code_sha"], json.dumps(man), len(cohort), len(genes), hits, misses, secs, note])
        log(f"build {build_id}: config {config} ({CONFIGS[config]['aggregate']}), {len(cohort)} patients, {len(genes)} genes, "
            f"{len(E)} variants; per-patient effects: {misses} computed, {hits} reused; {secs:.1f} s")
        return build_id

    # ---------------------------------------------------------------- read side
    def ranks(self, build_id, variant=PRIMARY):
        return self.db.execute("SELECT gene, score, rank FROM target_rank WHERE build_id=? AND norm=? AND label_version=? AND stat=? ORDER BY rank",
                               [build_id, *variant]).df()

    def robustness(self, build_id, top_n=None):
        top_n = top_n or PARAMS["top_n"]
        df = self.db.execute("SELECT gene, norm || '|' || label_version || '|' || stat AS variant, rank FROM target_rank WHERE build_id=?",
                             [build_id]).df()
        piv = df.pivot(index="gene", columns="variant", values="rank")
        out = pd.DataFrame({"primary_rank": piv["|".join(PRIMARY)], "n_top": (piv <= top_n).sum(1), "n_variants": piv.shape[1],
                            "best_rank": piv.min(1), "median_rank": piv.median(1), "worst_rank": piv.max(1)})
        return out.sort_values("primary_rank"), piv

    def explain(self, build_a, build_b, genes, log=print):
        """Why did ranks move between two builds? Diff the manifests; if both data and method changed, build the counterfactuals."""
        ma, mb = (json.loads(self.db.execute("SELECT manifest FROM build WHERE build_id=?", [b]).fetchone()[0]) for b in (build_a, build_b))
        pa, pb = {i["patient_id"] for i in ma["inputs"]}, {i["patient_id"] for i in mb["inputs"]}
        sa = {i["patient_id"]: (i["matrix_sha"], i["annotation_sha"]) for i in ma["inputs"]}
        sb = {i["patient_id"]: (i["matrix_sha"], i["annotation_sha"]) for i in mb["inputs"]}
        data = {"added": sorted(pb - pa), "removed": sorted(pa - pb), "reprocessed": sorted(p for p in pa & pb if sa[p] != sb[p])}
        method = {k: (ma["method"].get(k), mb["method"].get(k)) for k in set(ma["method"]) | set(mb["method"]) if ma["method"].get(k) != mb["method"].get(k)}
        data_changed, method_changed = any(data.values()), bool(method)
        cause = "data + method" if data_changed and method_changed else "data" if data_changed else "method" if method_changed else "none"
        ra, rb = self.ranks(build_a).set_index("gene")["rank"], self.ranks(build_b).set_index("gene")["rank"]
        tab = pd.DataFrame({"rank_a": ra.reindex(genes), "rank_b": rb.reindex(genes)})
        res = {"a": build_a, "b": build_b, "cause": cause, "data": data, "method": method}
        if cause == "data + method":             # counterfactual builds; cheap because per-patient effects are cached
            cf1 = self.build(ma["method"]["config"], patient_ids=pb, note=f"counterfactual: data of {build_b}, method of {build_a}", log=log)
            cf2 = self.build(mb["method"]["config"], patient_ids=pa, note=f"counterfactual: data of {build_a}, method of {build_b}", log=log)
            tab["new_data_old_method"] = self.ranks(cf1).set_index("gene")["rank"].reindex(genes)
            tab["old_data_new_method"] = self.ranks(cf2).set_index("gene")["rank"].reindex(genes)
            d = 0.5 * ((tab.new_data_old_method - tab.rank_a) + (tab.rank_b - tab.old_data_new_method))
            m = 0.5 * ((tab.old_data_new_method - tab.rank_a) + (tab.rank_b - tab.new_data_old_method))
            tab["due_to_data"], tab["due_to_method"] = d, m
            res["counterfactuals"] = {"new_data_old_method": cf1, "old_data_new_method": cf2}
        res["table"] = tab
        return res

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


def selftest(hub, build_id, seed=0):
    """Known-answer checks for one build. Returns a list of {title, pass, text}."""
    man = json.loads(hub.db.execute("SELECT manifest FROM build WHERE build_id=?", [build_id]).fetchone()[0])
    pids = [i["patient_id"] for i in man["inputs"]]
    cohort = hub.cohort(pids)
    rk = hub.ranks(build_id).set_index("gene")
    n = len(rk)
    pos = {g: 100.0 * rk["rank"][g] / n for g in CONTROLS["positive"]}
    neg = {g: 100.0 * rk["rank"][g] / n for g in CONTROLS["negative"]}
    checks = [
        {"title": "Epithelial markers rank at the top", "pass": bool(max(pos.values()) <= 5.0),
         "text": f"EPCAM, KRT8, KRT18, KRT19 and CDH1 all rank within the top {max(pos.values()):.1f}% of {n:,} genes (primary variant). Threshold: top 5%."},
        {"title": "Stromal and immune markers rank at the bottom", "pass": bool(min(neg.values()) >= 90.0),
         "text": f"COL1A1, COL1A2, DCN, LUM, PTPRC and CD3E all rank below the {min(neg.values()):.1f}th percentile. Threshold: below the 90th."},
    ]
    norm, lv, stat = PRIMARY
    agg = np.mean if man["method"]["aggregate"] == "mean" else np.median
    M, redo = [], None
    for i, row in enumerate(cohort.itertuples()):
        A = hub.counts(row.section_id)
        X = sp.csr_matrix(A.X)
        detect = pd.read_parquet(hub.root / "genes" / f"{row.section_id}.parquet")["detect_frac"].values
        reg = {lv: hub.regions(row.section_id, lv)}
        out, _ = compute_effects(X, detect, reg, norm, PARAMS, shuffle_seed=seed + i)
        M.append(pd.Series(out[lv][stat], index=np.asarray(A.var_names)).reindex(rk.index).values)
        if i == 0:
            again, _ = compute_effects(X, detect, reg, norm, PARAMS)
            cached = pd.read_parquet(hub.root / "effects" / f"{hub.effect_key(row, norm, lv)}.parquet")[stat].values
            redo = float(np.abs(again[lv][stat].astype(np.float32) - cached).max())
    null_best = float(np.max(agg(np.vstack(M), axis=0)))
    real_n = float(rk["score"].iloc[PARAMS["top_n"] - 1])
    checks.append({"title": "Shuffled region labels give no signal", "pass": bool(null_best < real_n),
                   "text": f"With tumour and reference labels shuffled inside each section, the best gene scores {null_best:.3f}. "
                           f"The real rank-{PARAMS['top_n']} score is {real_n:.3f} (0.5 means no difference)."})
    checks.append({"title": "Recomputing a cached step gives the same numbers", "pass": redo == 0.0,
                   "text": f"One per-patient step recomputed from the stored counts and compared with its cached result: largest difference {redo:g}."})
    same = hub.build(man["method"]["config"], pids, log=lambda *a: None)
    checks.append({"title": "Same inputs and method give the same build", "pass": same == build_id,
                   "text": f"Rebuilding with identical input hashes and method returned build {same} without recomputing anything."})
    return checks


def patient_level(hub, build_id):
    """Independent check with patients as the unit: paired t-test on pseudobulk log2 CPM, tumour vs reference spots."""
    man = json.loads(hub.db.execute("SELECT manifest FROM build WHERE build_id=?", [build_id]).fetchone()[0])
    cohort = hub.cohort([i["patient_id"] for i in man["inputs"]])
    rk = hub.ranks(build_id).set_index("gene")
    genes, lv = rk.index.values, PRIMARY[1]
    T, R, LT, LR = [], [], [], []
    for row in cohort.itertuples():
        A = hub.counts(row.section_id)
        reg = hub.regions(row.section_id, lv)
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
    top = [g for g in rk.index[:PARAMS["top_n"]] if g in res.index]
    n_sig = int((res["adj.P.Val"] < 0.05).sum())
    text = (f"Paired pseudobulk test, tumour vs reference, {len(cohort)} patients: the direction agrees with the dossier score "
            f"(Spearman {rho:.2f}; {int((res.logFC[top] > 0).sum())} of the top {len(top)} genes are higher in tumour), but {n_sig} of {len(res):,} genes "
            f"pass adjusted p < 0.05. This cohort is too small to prove any single target.")
    return res, {"title": "Patients as the unit: same direction, too few patients", "pass": None, "text": text}


def export_page(hub, build_ids, out_dir, watch=None, n_list=15, checks=None, patient=None):
    """Write data.js and the H&E thumbnails that page/index.html reads. Only derived values leave the hub."""
    import base64
    from PIL import Image
    out_dir = pathlib.Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    watch = WATCHLIST if watch is None else watch
    norm, lv, stat = PRIMARY
    variants = [(n, l, s) for n in NORMS for l in LABEL_VERSIONS for s in STATS]
    quiet = lambda *a: None
    brow = {b: hub.db.execute("SELECT * FROM build WHERE build_id=?", [b]).df().iloc[0] for b in build_ids}
    mans = {b: json.loads(brow[b].manifest) for b in build_ids}
    rob = {b: hub.robustness(b) for b in build_ids}
    last = build_ids[-1]
    tops = [list(rob[b][0].head(n_list).index) for b in build_ids]
    top = tops[-1]
    fell = list(dict.fromkeys(g for s in tops[:-1] for g in s if g not in top and g in rob[last][0].index))
    wl = [g for g in watch if g not in top and g not in fell and g in rob[last][0].index]
    genes = top + fell + wl
    group = {**{g: "watch" for g in wl}, **{g: "fell" for g in fell}, **{g: "top" for g in top}}
    builds = []
    for i, b in enumerate(build_ids):
        r, m = brow[b], mans[b]
        ex = hub.explain(build_ids[i - 1], b, genes[:1], log=quiet) if i else None
        builds.append({"id": b, "config": str(r.config), "aggregate": m["method"]["aggregate"], "n_patients": int(r.n_patients),
                       "n_genes": int(r.n_genes), "computed": int(r.cache_misses), "reused": int(r.cache_hits), "seconds": float(r.seconds),
                       "created": str(r.created_at)[:19] + " UTC", "cohort_sha": r.cohort_sha, "method_sha": r.method_sha, "code_sha": r.code_sha,
                       "cause": ex["cause"] if ex else "first", "added": ex["data"]["added"] if ex else []})
    whole = hub.explain(build_ids[0], last, genes, log=quiet)
    cohort = hub.cohort([i["patient_id"] for i in mans[last]["inputs"]])
    since = {pid: 1 + min(i for i, b in enumerate(build_ids) if pid in {x["patient_id"] for x in mans[b]["inputs"]}) for pid in cohort.patient_id}
    cohort = cohort.assign(since=cohort.patient_id.map(since)).sort_values(["since", "source_patient_id"]).reset_index(drop=True)
    patients, expr, eff = [], {}, {}
    code = {"tumour": "t", "reference": "r", "excluded": "x"}
    for row in cohort.itertuples():
        img_sha, sf_sha = hub.db.execute("SELECT image_sha, scalefactors_sha FROM section WHERE section_id=?", [row.section_id]).fetchone()
        sf = json.load(open(hub.raw(sf_sha)))
        im = Image.open(hub.raw(img_sha)).convert("RGB")
        im.save(out_dir / f"he_{row.patient_id}.jpg", quality=82)
        spots = pd.read_parquet(hub.root / "spots" / f"{row.section_id}.parquet")
        reg = hub.regions(row.section_id, lv)
        patients.append({"patient_id": row.patient_id, "source_id": row.source_patient_id, "subtype": row.subtype, "section_id": row.section_id,
                         "since": int(row.since), "n_tumour": int((reg == "tumour").sum()), "n_reference": int((reg == "reference").sum()),
                         "matrix_sha": row.matrix_sha[:12], "annotation_sha": row.annotation_sha[:12], "w": im.width, "h": im.height,
                         "img": f"he_{row.patient_id}.jpg", "spot_r": round(sf["spot_diameter_fullres"] * sf["tissue_lowres_scalef"] * 0.65, 2),
                         "x": [round(float(v), 1) for v in spots.px_col * sf["tissue_lowres_scalef"]],
                         "y": [round(float(v), 1) for v in spots.px_row * sf["tissue_lowres_scalef"]],
                         "region": "".join(code[r] for r in reg)})
        A = hub.counts(row.section_id)
        tot = np.maximum(np.asarray(A.X.sum(1)).ravel(), 1.0)
        expr[row.patient_id] = np.log1p(sp.csr_matrix(A[:, genes].X).toarray() * (1e4 / tot)[:, None])
        eff[row.patient_id] = hub.effects(row, norm)[0][lv].set_index("gene")
    targets = []
    for j, g in enumerate(genes):
        vmax = max(0.5, float(np.percentile(np.concatenate([expr[p][:, j] for p in expr]), 99.5)))
        t = {"gene": g, "group": group[g], "watch": watch.get(g), "expr_max": vmax,
             "primary": [None if g not in rob[b][0].index else int(rob[b][0].primary_rank[g]) for b in build_ids],
             "n_top": [None if g not in rob[b][0].index else int(rob[b][0].n_top[g]) for b in build_ids],
             "ranks": [[None if g not in rob[b][1].index else int(rob[b][1].loc[g, "|".join(v)]) for v in variants] for b in build_ids],
             "per_patient": [{"patient_id": p, "auc": float(eff[p].auc[g]), "meandiff": float(eff[p].meandiff[g]),
                              "det_t": float(eff[p].det_tumour[g]), "det_r": float(eff[p].det_reference[g])} for p in cohort.patient_id],
             "expr": {p: base64.b64encode(np.clip(expr[p][:, j] / vmax * 255, 0, 255).astype(np.uint8).tobytes()).decode() for p in expr},
             "split": None}
        tab = whole["table"]
        if "due_to_data" in tab and pd.notna(tab.due_to_data[g]):
            t["split"] = {"data": float(tab.due_to_data[g]), "method": float(tab.due_to_method[g]),
                          "old_data_new_method": int(tab.old_data_new_method[g]), "new_data_old_method": int(tab.new_data_old_method[g])}
        t["patient"] = None if patient is None or g not in patient.index else {
            "lfc": float(patient.logFC[g]), "p": float(patient["P.Value"][g]), "adj": float(patient["adj.P.Val"][g])}
        targets.append(t)
    short = {"invasive_vs_nonmalignant": "Invasive cancer vs all non-malignant tissue", "malignant_vs_nonmalignant": "Invasive cancer + DCIS vs non-malignant",
             "invasive_vs_stroma": "Invasive cancer vs stroma only"}
    data = {"meta": {"top_n": PARAMS["top_n"], "generated": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
                     "dataset": "Wu and Swarbrick (2021), A single-cell and spatially resolved atlas of human breast cancers, spatial transcriptomics data. "
                                "Zenodo, doi:10.5281/zenodo.4739739, CC-BY-4.0. This page holds derived values only (ranks, scores, quantised expression of the listed genes, spot positions, low-resolution H&E).",
                     "label_versions": [{"id": k, "short": short[k], "desc": v, "rule_sha": LABEL_RULE_SHA[k]} for k, v in LABEL_VERSIONS.items()],
                     "params": PARAMS},
            "variants": [{"norm": n, "label": l, "stat": s, "primary": (n, l, s) == PRIMARY} for n, l, s in variants],
            "builds": builds, "patients": patients, "targets": targets, "checks": checks or []}
    # every ranked gene: primary rank in each build and robustness in the last one (the page's gene table)
    names = list(rob[last][0].index)
    data["genes"] = {"names": [str(g) for g in names],
                     "r": [[None if pd.isna(v) else int(v) for v in rob[b][0].primary_rank.reindex(names)] for b in build_ids],
                     "n_top": [int(v) for v in rob[last][0].n_top]}
    if patient is not None:                  # the patient-level test for every tested gene (the page's volcano)
        pos = {g: i for i, g in enumerate(names)}
        data["volcano"] = {"gi": [pos[g] for g in patient.index], "lfc": [round(float(v), 3) for v in patient.logFC],
                           "nlp": [round(float(-np.log10(v)), 3) for v in patient["P.Value"]],
                           "adj": [round(float(v), 3) for v in patient["adj.P.Val"]],
                           "min_adj": float(patient["adj.P.Val"].min()), "n_sig": int((patient["adj.P.Val"] < 0.05).sum()),
                           "n_patients": int(len(cohort))}
    (out_dir / "data.js").write_text("window.DOSSIER = " + json.dumps(data, separators=(",", ":")) + ";\n")
    return data


def run_demo(hub, raw, out_dir, log=print):
    """The whole demo: two data arrivals, one method release, three builds, checks, page data."""
    for s in ("CID4290", "CID4465", "CID44971", "CID4535"):
        hub.ingest(raw, s, log=log)
    b1 = hub.build("1.0", note="arrival 1: four patients", log=log)
    for s in ("1142243F", "1160920F"):
        hub.ingest(raw, s, log=log)
    b2 = hub.build("1.0", note="arrival 2: six patients", log=log)
    b3 = hub.build("1.1", note="method release 1.1: median across patients", log=log)
    checks = selftest(hub, b3)
    patient, limit = patient_level(hub, b3)
    checks.append(limit)
    for c in checks:
        log(("LIMIT " if c["pass"] is None else "PASS  " if c["pass"] else "FAIL  ") + c["title"] + " -- " + c["text"])
    export_page(hub, [b1, b2, b3], out_dir, checks=checks, patient=patient)
    return [b1, b2, b3], checks


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hub", required=True)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("ingest"); a.add_argument("--raw", required=True); a.add_argument("patients", nargs="+")
    b = sub.add_parser("build"); b.add_argument("--config", default="1.1", choices=sorted(CONFIGS))
    c = sub.add_parser("explain"); c.add_argument("build_a"); c.add_argument("build_b"); c.add_argument("genes", nargs="+")
    d = sub.add_parser("top"); d.add_argument("build"); d.add_argument("-n", type=int, default=20)
    e = sub.add_parser("demo"); e.add_argument("--raw", required=True); e.add_argument("--out", default="page")
    args = ap.parse_args(argv)
    hub = Hub(args.hub)
    if args.cmd == "ingest":
        for p in args.patients:
            hub.ingest(args.raw, p)
    elif args.cmd == "build":
        hub.build(args.config)
    elif args.cmd == "explain":
        r = hub.explain(args.build_a, args.build_b, args.genes)
        print(r["cause"], json.dumps(r["data"]), json.dumps(r["method"], default=str)); print(r["table"].to_string())
    elif args.cmd == "demo":
        run_demo(hub, args.raw, args.out)
    elif args.cmd == "top":
        print(hub.robustness(args.build)[0].head(args.n).to_string())


if __name__ == "__main__":
    main()
