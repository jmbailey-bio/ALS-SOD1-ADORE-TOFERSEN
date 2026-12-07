"""Live multi-cohort postmortem human ALS RNA-seq transcriptomics audit across NCBI GEO
GSE124439 (Tam et al., Cell Reports 2019, PMID:31665631; n=176 cortex samples, 95 donors)
and GSE153960 (Prudencio et al., J Clin Invest 2020, PMID:32790644; NYGC ALS Consortium
RSEM count matrix across Spinal Cord, Motor Cortex, Frontal Cortex, and Cerebellum).

Methodological rigor:
  - Exact default DESeq2 median-of-ratios size-factor normalization (matching
    DESeq2::estimateSizeFactorsForMatrix: strictly using genes with strictly positive
    counts across all samples, excluding transposable-element rows in GSE124439)
  - Exact quantification of donor (subject_id) and sample (CGND-HRA) overlap between
    GSE124439 and GSE153960 + strictly non-overlapping donor sensitivity analyses across
    ALL regions (Spinal Cord, Motor Cortex, Frontal Cortex)
  - Explicit detection and HC3-robust OLS covariate adjustment for the GSE153960 platform /
    library-prep (GPL16791 Manual KAPA Total vs GPL24676 Automated KAPA Total; symmetrically
    handling dual-platform sample CGND-HRA-01288-2) and brain-bank project (Target ALS PM Core
    vs NYGC ALS Consortium) batch imbalance, benchmarked against Cerebellum as an anatomical
    comparator region (transparently reporting residual Cerebellum oxidative/UNC13A signals)
  - Batch-residualized, Control-standardized (exact Control mean=0.0, SD=1.0) donor-level
    Oxidative/NRF2 vs Neuroinflammation/Glia vs Axonal/TDP-43 pathway Z-scores quantifying
    regional cortical-vs-spinal heterogeneity as a testable biomarker-stratification hypothesis
    following the negative Phase 3 ADORE oral edaravone trial (PMID:43051186)

Exports:
  - geo_als_audit_results.csv
  - geo_als_cohort_summary.csv
  - geo_als_donor_subtypes.csv
"""

from __future__ import annotations

import csv
import gzip
import math
import tarfile
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm
from scipy.stats import spearmanr, ttest_ind
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "geo"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

URLS = {
    "GSE124439_RAW.tar": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE124nnn/GSE124439/suppl/GSE124439_RAW.tar",
    "GSE124439_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE124nnn/GSE124439/matrix/GSE124439_series_matrix.txt.gz",
    "GSE153960-GPL16791_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE153nnn/GSE153960/matrix/GSE153960-GPL16791_series_matrix.txt.gz",
    "GSE153960-GPL24676_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE153nnn/GSE153960/matrix/GSE153960-GPL24676_series_matrix.txt.gz",
    "GSE153960_Gene_counts_matrix_RSEM_Prudencio_et_al_2020.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE153nnn/GSE153960/suppl/GSE153960_Gene_counts_matrix_RSEM_Prudencio_et_al_2020.txt.gz",
}

PANEL_GENES = [
    # Axis 1: Oxidative Stress / NRF2 (Edaravone target axis)
    ("NFE2L2", "ENSG00000116044", "Oxidative_NRF2"),
    ("NQO1",   "ENSG00000181019", "Oxidative_NRF2"),
    ("HMOX1",  "ENSG00000100292", "Oxidative_NRF2"),
    ("GCLM",   "ENSG00000023909", "Oxidative_NRF2"),
    ("GPX4",   "ENSG00000167468", "Oxidative_NRF2"),
    ("TXNRD1", "ENSG00000198431", "Oxidative_NRF2"),
    ("SOD1",   "ENSG00000142168", "Oxidative_NRF2"),
    ("PRDX1",  "ENSG00000117450", "Oxidative_NRF2"),
    # Axis 2: Neuroinflammation / Microglial-Astrocyte Activation
    ("CHIT1",  "ENSG00000133063", "Neuroinflammation_Glia"),
    ("TREM2",  "ENSG00000095970", "Neuroinflammation_Glia"),
    ("TYROBP", "ENSG00000011600", "Neuroinflammation_Glia"),
    ("CD68",   "ENSG00000129226", "Neuroinflammation_Glia"),
    ("C1QA",   "ENSG00000173372", "Neuroinflammation_Glia"),
    ("GFAP",   "ENSG00000131095", "Neuroinflammation_Glia"),
    ("SPP1",   "ENSG00000118785", "Neuroinflammation_Glia"),
    ("AIF1",   "ENSG00000204472", "Neuroinflammation_Glia"),
    # Axis 3: TDP-43 / Axonal Integrity / Glutamatergic (Riluzole/Tofersen axis)
    ("STMN2",  "ENSG00000104435", "TDP43_Axonal_Glutamatergic"),
    ("UNC13A", "ENSG00000130477", "TDP43_Axonal_Glutamatergic"),
    ("NEFL",   "ENSG00000277586", "TDP43_Axonal_Glutamatergic"),
    ("NEFH",   "ENSG00000100285", "TDP43_Axonal_Glutamatergic"),
    ("SLC1A2", "ENSG00000110436", "TDP43_Axonal_Glutamatergic"),
    ("GRIA2",  "ENSG00000120251", "TDP43_Axonal_Glutamatergic"),
    ("TARDBP", "ENSG00000120948", "TDP43_Axonal_Glutamatergic"),
    ("FUS",    "ENSG00000089280", "TDP43_Axonal_Glutamatergic"),
]

GENE_SYMBOLS = [g[0] for g in PANEL_GENES]
ENS_TO_SYM = {g[1]: g[0] for g in PANEL_GENES}
SYM_TO_AXIS = {g[0]: g[2] for g in PANEL_GENES}

OX_CORE_GENES = ["NFE2L2", "NQO1", "HMOX1", "GCLM", "GPX4", "TXNRD1", "PRDX1"]
GLIA_GENES = ["CHIT1", "TREM2", "TYROBP", "CD68", "C1QA", "GFAP", "SPP1", "AIF1"]
AXON_GENES = ["STMN2", "UNC13A", "NEFL", "NEFH", "SLC1A2", "GRIA2"]


def clean_zero(val: float, ndigits: int = 4) -> float:
    r = round(float(val), ndigits)
    return 0.0 if abs(r) < 1e-12 else r


def ensure_file(fn: str) -> Path:
    fp = CACHE_DIR / fn
    if not fp.exists():
        print(f"  Downloading {fn}...")
        r = requests.get(URLS[fn], timeout=300, stream=True)
        r.raise_for_status()
        with fp.open("wb") as f:
            for chunk in r.iter_content(1024 * 1024):
                f.write(chunk)
    return fp


def parse_series_matrix(fp: Path, platform_label: str = "") -> List[dict]:
    txt = gzip.decompress(fp.read_bytes()).decode("utf-8", errors="replace")
    rows = {}
    chars = []
    for line in txt.splitlines():
        if line.startswith("!Sample_geo_accession"):
            rows["gsm"] = [x.strip('"') for x in line.split("\t")[1:]]
        elif line.startswith("!Sample_title"):
            rows["title"] = [x.strip('"') for x in line.split("\t")[1:]]
        elif line.startswith("!Sample_source_name_ch1"):
            rows["source"] = [x.strip('"') for x in line.split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            chars.append([x.strip('"') for x in line.split("\t")[1:]])
    n = len(rows["gsm"])
    recs = []
    for i in range(n):
        d = {
            "gsm": rows["gsm"][i],
            "title": rows["title"][i],
            "source": rows["source"][i],
            "platform": platform_label,
        }
        for ch in chars:
            val = ch[i] if i < len(ch) else ""
            if ":" in val:
                k, v = val.split(":", 1)
                d[k.strip().lower()] = v.strip()
        recs.append(d)
    return recs


def load_gse124439() -> Tuple[pd.DataFrame, pd.DataFrame, int]:
    """Load GSE124439 with DESeq2 median-of-ratios normalization across ubiquitous gene-only rows."""
    sm_fp = ensure_file("GSE124439_series_matrix.txt.gz")
    tar_fp = ensure_file("GSE124439_RAW.tar")
    meta = pd.DataFrame(parse_series_matrix(sm_fp, "GPL16791_HiSeq2500"))
    meta["sample_id"] = meta["title"].astype(str)
    meta["subject_id"] = meta["subject id"].astype(str)
    meta["group"] = meta["sample group"].astype(str)
    meta["region_raw"] = meta["cns subregion"].astype(str)
    meta["region_cat"] = meta["region_raw"].apply(
        lambda x: "Motor_Cortex" if "Motor" in x else ("Frontal_Cortex" if "Frontal" in x else "Other")
    )

    cache_fp = CACHE_DIR / "gse124439_deseq2_exact_24gene.csv.gz"
    n_ref_fp = CACHE_DIR / "gse124439_deseq2_exact_nref.txt"
    if cache_fp.exists() and n_ref_fp.exists():
        expr_df = pd.read_csv(cache_fp, index_col=0)
        n_ref = int(n_ref_fp.read_text().strip())
    else:
        print("  Parsing GSE124439_RAW.tar & computing exact default DESeq2 median-of-ratios size factors...")
        gsms = []
        gene_order = None
        col_arrays = []
        with tarfile.open(tar_fp, "r") as tf:
            for m in tf.getmembers():
                if not m.isfile():
                    continue
                gsm = Path(m.name).name.split("_")[0]
                raw_bytes = tf.extractfile(m).read()
                txt = gzip.decompress(raw_bytes).decode("utf-8", errors="replace") if m.name.endswith(".gz") else raw_bytes.decode("utf-8", errors="replace")
                feats = []
                vals = []
                for line in txt.splitlines()[1:]:
                    if not line:
                        continue
                    tab = line.find("\t")
                    if tab < 0:
                        continue
                    feat = line[:tab].strip('"')
                    if ":" in feat:
                        continue
                    feats.append(feat)
                    vals.append(float(line[tab + 1 :].strip()))
                if gene_order is None:
                    gene_order = feats
                gsms.append(gsm)
                col_arrays.append(np.array(vals, dtype=np.float64))

        mat = np.column_stack(col_arrays)  # genes x samples
        # Exact default DESeq2::estimateSizeFactorsForMatrix: strictly positive counts in ALL samples
        ref_mask = (mat > 0.0).all(axis=1)
        n_ref = int(ref_mask.sum())
        log_ref = np.log(mat[ref_mask])
        geo_means = np.mean(log_ref, axis=1, keepdims=True)
        size_factors = np.exp(np.median(log_ref - geo_means, axis=0))

        gene_idx = {g: i for i, g in enumerate(gene_order)}
        data = {g: np.log2(mat[gene_idx[g]] / size_factors + 1.0) for g in GENE_SYMBOLS}
        expr_df = pd.DataFrame(data, index=gsms)
        expr_df.index.name = "gsm"
        expr_df.to_csv(cache_fp, compression="gzip")
        n_ref_fp.write_text(str(n_ref))

    meta = meta.set_index("gsm").loc[expr_df.index].reset_index()
    grp_s = meta["group"].value_counts().to_dict()
    grp_d = meta.groupby("group")["subject_id"].nunique().to_dict()
    print(f"  Loaded GSE124439 (exact DESeq2 strictly-positive n_ref={n_ref:,}): {len(meta)} samples, {meta['subject_id'].nunique()} unique donors")
    print(f"    GSE124439 group breakdown (samples): {grp_s} | (donors): {grp_d}")
    return meta, expr_df, n_ref


def load_gse153960() -> Tuple[pd.DataFrame, pd.DataFrame, int]:
    """Stream-load GSE153960 RSEM count matrix with exact default DESeq2 median-of-ratios size-factor normalization."""
    sm1 = ensure_file("GSE153960-GPL16791_series_matrix.txt.gz")
    sm2 = ensure_file("GSE153960-GPL24676_series_matrix.txt.gz")
    mat_fp = ensure_file("GSE153960_Gene_counts_matrix_RSEM_Prudencio_et_al_2020.txt.gz")

    meta_raw = pd.DataFrame(
        parse_series_matrix(sm1, "GPL16791_Manual_HiSeq2500")
        + parse_series_matrix(sm2, "GPL24676_Auto_NovaSeq6000")
    )
    meta_raw["sample_id"] = meta_raw["sample id alt"].astype(str)
    meta_raw["subject_id"] = meta_raw["subject id"].astype(str)
    meta_raw["region_raw"] = meta_raw["tissue"].astype(str)
    meta_raw["is_auto_novaseq"] = (meta_raw["platform"] == "GPL24676_Auto_NovaSeq6000").astype(float)
    meta_raw["is_target_als"] = (meta_raw["project"] == "Target ALS PM core").astype(float)

    # Identify and symmetrically resolve dual-platform sample IDs (CGND-HRA-01288-2: GSM4659638 HiSeq & GSM4660034 NovaSeq)
    dup_sids = sorted(meta_raw[meta_raw.duplicated("sample_id", keep=False)]["sample_id"].unique().tolist())
    meta_by_sid = meta_raw.drop_duplicates(subset=["sample_id"], keep="first").set_index("sample_id").copy()
    for dsid in dup_sids:
        sub_d = meta_raw[meta_raw["sample_id"] == dsid]
        meta_by_sid.loc[dsid, "is_auto_novaseq"] = float(sub_d["is_auto_novaseq"].mean())
        meta_by_sid.loc[dsid, "is_target_als"] = float(sub_d["is_target_als"].mean())
        meta_by_sid.loc[dsid, "platform"] = "DUAL_PLATFORM_" + "+".join(sorted(sub_d["platform"].unique()))
    if dup_sids:
        print(f"  Symmetrically resolved dual-platform GSE153960 sample_id(s): {dup_sids} (set is_auto_novaseq=mean across GSMs)")

    cache_fp = CACHE_DIR / "gse153960_deseq2_exact_24gene.csv.gz"
    n_ref_fp = CACHE_DIR / "gse153960_deseq2_exact_nref.txt"
    if cache_fp.exists() and n_ref_fp.exists():
        expr_df = pd.read_csv(cache_fp, index_col=0)
        n_ref = int(n_ref_fp.read_text().strip())
    else:
        print("  Streaming GSE153960 RSEM matrix for exact default DESeq2 median-of-ratios normalization...")
        with gzip.open(mat_fp, "rt") as f:
            hdr = [x.strip('"') for x in f.readline().strip().split("\t")]
            sample_cols = hdr[1:]
            n_samp = len(sample_cols)
            log_rows = []
            panel_raw: Dict[str, np.ndarray] = {}
            for line in f:
                parts = line.rstrip("\n").split("\t")
                ens_base = parts[1].strip('"').split(".")[0]
                arr = np.fromiter((float(v) for v in parts[2:]), dtype=np.float64, count=n_samp)
                if ens_base in ENS_TO_SYM:
                    panel_raw[ENS_TO_SYM[ens_base]] = arr
                if np.all(arr > 0.0):
                    log_rows.append(np.log(arr))

        log_mat = np.vstack(log_rows)
        n_ref = int(log_mat.shape[0])
        geo_means = np.mean(log_mat, axis=1, keepdims=True)
        size_factors = np.exp(np.median(log_mat - geo_means, axis=0))
        expr_df = pd.DataFrame(
            {g: np.log2(panel_raw[g] / size_factors + 1.0) for g in GENE_SYMBOLS},
            index=sample_cols,
        )
        expr_df.index.name = "sample_id"
        expr_df.to_csv(cache_fp, compression="gzip")
        n_ref_fp.write_text(str(n_ref))

    common_sids = [s for s in expr_df.index if s in meta_by_sid.index]
    expr_df = expr_df.loc[common_sids]
    meta = meta_by_sid.loc[common_sids].reset_index()

    def map_region(t: str) -> str:
        if t.startswith("Spinal Cord"):
            return "Spinal_Cord"
        if t.startswith("Cortex Motor"):
            return "Motor_Cortex"
        if t == "Cortex Frontal":
            return "Frontal_Cortex"
        if t == "Cerebellum":
            return "Cerebellum"
        return "Other_CNS"

    meta["region_cat"] = meta["region_raw"].apply(map_region)
    grp_s = meta["group"].value_counts().to_dict()
    grp_d = meta.groupby("group")["subject_id"].nunique().to_dict()
    print(f"  Loaded GSE153960 (exact DESeq2 strictly-positive n_ref={n_ref:,}): {len(meta)} matched samples, {meta['subject_id'].nunique()} unique donors")
    print(f"    GSE153960 group breakdown (samples): {grp_s}")
    print(f"    GSE153960 group breakdown (donors):  {grp_d}")

    # Log exact batch percentages strictly on matched RSEM cohort (n=1,640) & mixed-covariate donors
    sub_ac = meta[meta["group"].isin(["ALS Spectrum MND", "Non-Neurological Control"])]
    for grp in ["ALS Spectrum MND", "Non-Neurological Control"]:
        g = sub_ac[sub_ac["group"] == grp]
        man_pct = 100.0 * (1.0 - g["is_auto_novaseq"]).mean()
        targ_pct = 100.0 * g["is_target_als"].mean()
        print(f"    Matched RSEM (n={len(meta)}) {grp:24s} (n={len(g):3d} samp): Manual_HiSeq={man_pct:.1f}%, Target_ALS={targ_pct:.1f}%")
    for reg in ["Spinal_Cord", "Motor_Cortex", "Frontal_Cortex", "Cerebellum"]:
        rsub = sub_ac[sub_ac["region_cat"] == reg]
        n_mix_plat = int((rsub.groupby("subject_id")["is_auto_novaseq"].nunique() > 1).sum())
        n_mix_proj = int((rsub.groupby("subject_id")["is_target_als"].nunique() > 1).sum())
        # Also include dual-platform single-sample donor if its is_auto_novaseq is fractional (0.5)
        n_frac_plat = int(rsub.groupby("subject_id")["is_auto_novaseq"].mean().apply(lambda x: 0.0 < x < 1.0).sum())
        n_frac_proj = int(rsub.groupby("subject_id")["is_target_als"].mean().apply(lambda x: 0.0 < x < 1.0).sum())
        a_r = rsub[rsub["group"] == "ALS Spectrum MND"]
        c_r = rsub[rsub["group"] == "Non-Neurological Control"]
        print(
            f"    Matched RSEM {reg:14s}: ALS Manual={100*(1-a_r['is_auto_novaseq']).mean():.1f}% vs Ctrl {100*(1-c_r['is_auto_novaseq']).mean():.1f}% | "
            f"TargetALS={100*a_r['is_target_als'].mean():.1f}% vs {100*c_r['is_target_als'].mean():.1f}% | "
            f"fractional-donor covs: platform={n_frac_plat} (multi-plat={n_mix_plat}), project={n_frac_proj} (multi-proj={n_mix_proj})"
        )
    return meta, expr_df, n_ref


def run_de_comparison(
    cohort_id: str,
    expr_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    id_col: str,
    als_mask: pd.Series,
    ctrl_mask: pd.Series,
    collapse_by_donor: bool,
    adjust_batch: bool = False,
) -> Tuple[List[dict], dict]:
    """Run Welch two-sided t-test OR HC3-robust batch-adjusted OLS (~ is_als + platform + project) + BH-FDR."""
    sub = meta_df[als_mask | ctrl_mask].copy()
    sub["is_als"] = als_mask[als_mask | ctrl_mask].astype(float).values
    x_sub = expr_df.loc[sub[id_col].values].copy()
    x_sub["is_als"] = sub["is_als"].values
    if adjust_batch:
        x_sub["is_auto_novaseq"] = sub["is_auto_novaseq"].values
        x_sub["is_target_als"] = sub["is_target_als"].values

    n_als_samples = int((sub["is_als"] == 1.0).sum())
    n_ctrl_samples = int((sub["is_als"] == 0.0).sum())

    if collapse_by_donor:
        x_sub["subject_id"] = sub["subject_id"].values
        df_unit = x_sub.groupby("subject_id", sort=True).mean()
        # Ensure strict binary diagnosis per donor
        df_unit["is_als"] = (df_unit["is_als"] >= 0.5).astype(float)
    else:
        df_unit = x_sub

    df_als = df_unit[df_unit["is_als"] == 1.0]
    df_ctrl = df_unit[df_unit["is_als"] == 0.0]
    n_als = len(df_als)
    n_ctrl = len(df_ctrl)

    pvals = []
    raw_rows = []
    for g in GENE_SYMBOLS:
        va = df_als[g].values
        vc = df_ctrl[g].values
        ma = float(np.mean(va))
        mc = float(np.mean(vc))
        sda = float(np.std(va, ddof=1)) if len(va) > 1 else 0.0
        sdc = float(np.std(vc, ddof=1)) if len(vc) > 1 else 0.0

        if adjust_batch:
            cov_cols = ["is_als"]
            for cc in ["is_auto_novaseq", "is_target_als"]:
                if df_unit[cc].nunique() > 1:
                    cov_cols.append(cc)
            X = sm.add_constant(df_unit[cov_cols])
            fit = sm.OLS(df_unit[g], X).fit(cov_type="HC3")
            eff = float(fit.params["is_als"])
            stat = float(fit.tvalues["is_als"])
            pval = float(fit.pvalues["is_als"])
            method_lbl = "DESeq2_BatchAdjusted_OLS_HC3"
        else:
            eff = ma - mc
            stat, pval = ttest_ind(va, vc, equal_var=False, nan_policy="omit")
            stat = float(stat) if not math.isnan(stat) else 0.0
            pval = float(pval) if not math.isnan(pval) else 1.0
            method_lbl = "DESeq2_Welch_t"

        pvals.append(pval)
        raw_rows.append({
            "cohort_comparison": cohort_id,
            "gene": g,
            "axis": SYM_TO_AXIS[g],
            "level": "Donor_Collapsed" if collapse_by_donor else "Sample_Level",
            "stat_method": method_lbl,
            "n_als": n_als,
            "n_ctrl": n_ctrl,
            "n_als_samples": n_als_samples,
            "n_ctrl_samples": n_ctrl_samples,
            "mean_als_log2norm": f"{clean_zero(ma, 3):.3f}",
            "sd_als": f"{clean_zero(sda, 3):.3f}",
            "mean_ctrl_log2norm": f"{clean_zero(mc, 3):.3f}",
            "sd_ctrl": f"{clean_zero(sdc, 3):.3f}",
            "log2FC": f"{clean_zero(eff, 3):.3f}",
            "test_stat": f"{clean_zero(stat, 3):.3f}",
            "p_value": f"{pval:.4e}",
        })

    _, qvals, _, _ = multipletests(pvals, method="fdr_bh")
    for row, qv in zip(raw_rows, qvals):
        row["bh_fdr_q"] = f"{qv:.4e}"
        row["sig_fdr_0p05"] = "True" if qv < 0.05 else "False"

    q_map = {r["gene"]: float(r["bh_fdr_q"]) for r in raw_rows}
    lfc_map = {r["gene"]: float(r["log2FC"]) for r in raw_rows}
    summary = {
        "cohort_comparison": cohort_id,
        "level": "Donor_Collapsed" if collapse_by_donor else "Sample_Level",
        "stat_method": raw_rows[0]["stat_method"],
        "n_als_units": n_als,
        "n_ctrl_units": n_ctrl,
        "n_als_samples": n_als_samples,
        "n_ctrl_samples": n_ctrl_samples,
        "n_sig_fdr05_total": sum(1 for q in q_map.values() if q < 0.05),
        "n_sig_oxidative": sum(1 for g in OX_CORE_GENES + ["SOD1"] if q_map[g] < 0.05),
        "n_sig_glia": sum(1 for g in GLIA_GENES if q_map[g] < 0.05),
        "n_sig_axonal": sum(1 for g in AXON_GENES + ["TARDBP", "FUS"] if q_map[g] < 0.05),
        "mean_lfc_ox_core": f"{clean_zero(np.mean([lfc_map[g] for g in OX_CORE_GENES]), 3):.3f}",
        "lfc_SOD1": f"{clean_zero(lfc_map['SOD1'], 3):.3f}",
        "mean_lfc_glia": f"{clean_zero(np.mean([lfc_map[g] for g in GLIA_GENES]), 3):.3f}",
        "lfc_CHIT1": f"{clean_zero(lfc_map['CHIT1'], 3):.3f}",
        "lfc_UNC13A": f"{clean_zero(lfc_map['UNC13A'], 3):.3f}",
        "lfc_STMN2": f"{clean_zero(lfc_map['STMN2'], 3):.3f}",
        "lfc_NEFL": f"{clean_zero(lfc_map['NEFL'], 3):.3f}",
    }
    return raw_rows, summary


def compute_donor_axis_subtypes(
    cohort_label: str,
    expr_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    id_col: str,
    als_mask: pd.Series,
    ctrl_mask: pd.Series,
    residualize_batch: bool = False,
) -> Tuple[List[dict], dict]:
    """Compute donor-collapsed standardized Z-scores (relative to region-matched Controls,
    optionally batch-residualizing platform/libprep + project covariates first while preserving
    the diagnosis effect) for Oxidative/NRF2 Core (7g), Neuroinflammation/Glia (8g),
    Axonal/TDP-43 (6g), and SOD1."""
    sub = meta_df[als_mask | ctrl_mask].copy()
    sub["is_als"] = als_mask[als_mask | ctrl_mask].astype(float).values
    x_sub = expr_df.loc[sub[id_col].values].copy()
    x_sub["subject_id"] = sub["subject_id"].values
    x_sub["is_als"] = sub["is_als"].values
    if residualize_batch:
        x_sub["is_auto_novaseq"] = sub["is_auto_novaseq"].values
        x_sub["is_target_als"] = sub["is_target_als"].values

    df_d = x_sub.groupby("subject_id", sort=True).mean()
    df_d["is_als"] = (df_d["is_als"] >= 0.5).astype(float)

    # Remove technical batch covariate slopes estimated jointly with diagnosis (preserving is_als signal!)
    if residualize_batch:
        cov_cols = ["is_als"]
        batch_cols = [c for c in ["is_auto_novaseq", "is_target_als"] if df_d[c].nunique() > 1]
        if batch_cols:
            X = sm.add_constant(df_d[cov_cols + batch_cols])
            for g in GENE_SYMBOLS:
                fit = sm.OLS(df_d[g], X).fit()
                adj = np.zeros(len(df_d))
                for bc in batch_cols:
                    adj += fit.params[bc] * (df_d[bc].values - df_d[bc].mean())
                df_d[g] = df_d[g].values - adj

    xa = df_d[df_d["is_als"] == 1.0][GENE_SYMBOLS]
    xc = df_d[df_d["is_als"] == 0.0][GENE_SYMBOLS]

    mu_c = xc.mean(axis=0)
    sd_c = xc.std(axis=0, ddof=1).replace(0.0, 1.0)
    za = (xa - mu_c) / sd_c
    zc = (xc - mu_c) / sd_c

    # Properly re-standardize multi-gene pathway scores against region-matched Controls
    # so Controls have EXACT mean = 0.0 and SD = 1.0 on every composite pathway Z-score!
    def _std_pathway(z_ctrl: pd.DataFrame, z_als: pd.DataFrame, genes: List[str]) -> Tuple[pd.Series, pd.Series]:
        raw_c = z_ctrl[genes].mean(axis=1)
        raw_a = z_als[genes].mean(axis=1)
        mu = float(raw_c.mean())
        sd = float(raw_c.std(ddof=1))
        if sd <= 0.0:
            sd = 1.0
        std_c = (raw_c - mu) / sd
        std_a = (raw_a - mu) / sd
        assert abs(float(std_c.mean())) < 1e-9, f"Control mean not 0: {std_c.mean()}"
        assert abs(float(std_c.std(ddof=1)) - 1.0) < 1e-9, f"Control SD not 1: {std_c.std(ddof=1)}"
        return std_c, std_a

    z_ox_c, z_ox_a = _std_pathway(zc, za, OX_CORE_GENES)
    z_gl_c, z_gl_a = _std_pathway(zc, za, GLIA_GENES)
    z_ax_c, z_ax_a = _std_pathway(zc, za, AXON_GENES)

    ctrl_ox_p90 = float(np.percentile(z_ox_c, 90))

    donor_rows = []
    for grp_lbl, zdf, s_ox, s_gl, s_ax in [
        ("Control", zc, z_ox_c, z_gl_c, z_ax_c),
        ("ALS", za, z_ox_a, z_gl_a, z_ax_a),
    ]:
        for subj, row in zdf.iterrows():
            z_ox = float(s_ox.loc[subj])
            z_glia = float(s_gl.loc[subj])
            z_axon = float(s_ax.loc[subj])
            z_sod1 = float(row["SOD1"])
            z_unc13a = float(row["UNC13A"])
            z_chit1 = float(row["CHIT1"])

            ox_hi = z_ox > 1.0
            glia_hi = z_glia > 1.0
            axon_lo = z_axon < -1.0
            if ox_hi and glia_hi:
                subtype = "OxHigh_GliaHigh"
            elif ox_hi:
                subtype = "OxHigh_GliaLow"
            elif glia_hi:
                subtype = "OxLow_GliaHigh"
            elif axon_lo:
                subtype = "OxLow_AxonLossOnly"
            else:
                subtype = "LowSignature_BaselineLike"

            donor_rows.append({
                "cohort_region": cohort_label,
                "subject_id": subj,
                "diagnosis": grp_lbl,
                "batch_residualized": str(residualize_batch),
                "z_oxidative_nrf2_7g": f"{clean_zero(z_ox, 3):.3f}",
                "z_neuroinflam_glia_8g": f"{clean_zero(z_glia, 3):.3f}",
                "z_axonal_tdp43_6g": f"{clean_zero(z_axon, 3):.3f}",
                "z_SOD1": f"{clean_zero(z_sod1, 3):.3f}",
                "z_UNC13A": f"{clean_zero(z_unc13a, 3):.3f}",
                "z_CHIT1": f"{clean_zero(z_chit1, 3):.3f}",
                "ox_above_Z1": str(ox_hi),
                "ox_above_ctrl_p90": str(z_ox > ctrl_ox_p90),
                "glia_above_Z1": str(glia_hi),
                "axon_below_negZ1": str(axon_lo),
                "molecular_axis_profile": subtype,
            })

    als_only = [r for r in donor_rows if r["diagnosis"] == "ALS"]
    ctrl_only = [r for r in donor_rows if r["diagnosis"] == "Control"]
    n_a = len(als_only)
    ox_vals = np.array([float(r["z_oxidative_nrf2_7g"]) for r in als_only])
    gl_vals = np.array([float(r["z_neuroinflam_glia_8g"]) for r in als_only])
    ax_vals = np.array([float(r["z_axonal_tdp43_6g"]) for r in als_only])
    s1_vals = np.array([float(r["z_SOD1"]) for r in als_only])

    rho_ox_gl, p_ox_gl = spearmanr(ox_vals, gl_vals)
    rho_s1_ax, p_s1_ax = spearmanr(s1_vals, ax_vals)
    rho_ctrl_s1_ax, p_ctrl_s1_ax = spearmanr(
        [float(r["z_SOD1"]) for r in ctrl_only],
        [float(r["z_axonal_tdp43_6g"]) for r in ctrl_only],
    )

    stats = {
        "cohort_region": cohort_label,
        "n_als_donors": n_a,
        "n_ctrl_donors": len(ctrl_only),
        "als_median_z_ox": round(float(np.median(ox_vals)), 3),
        "als_median_z_glia": round(float(np.median(gl_vals)), 3),
        "pct_als_ox_gt_Z1": round(100.0 * sum(r["ox_above_Z1"] == "True" for r in als_only) / n_a, 1),
        "pct_als_ox_gt_ctrlP90": round(100.0 * sum(r["ox_above_ctrl_p90"] == "True" for r in als_only) / n_a, 1),
        "pct_als_glia_gt_Z1": round(100.0 * sum(r["glia_above_Z1"] == "True" for r in als_only) / n_a, 1),
        "pct_als_axon_lt_negZ1": round(100.0 * sum(r["axon_below_negZ1"] == "True" for r in als_only) / n_a, 1),
        "pct_oxLow_gliaHigh": round(100.0 * sum(r["molecular_axis_profile"] == "OxLow_GliaHigh" for r in als_only) / n_a, 1),
        "pct_oxHigh_gliaHigh": round(100.0 * sum(r["molecular_axis_profile"] == "OxHigh_GliaHigh" for r in als_only) / n_a, 1),
        "rho_ox_glia": round(float(rho_ox_gl), 3),
        "p_ox_glia": f"{p_ox_gl:.2e}",
        "rho_sod1_axon_ALS": round(float(rho_s1_ax), 3),
        "rho_sod1_axon_CTRL": round(float(rho_ctrl_s1_ax), 3),
    }
    return donor_rows, stats


def main():
    print("=== Module 2: Multi-Cohort Postmortem Human ALS Transcriptomics (DESeq2 + Batch-Adjusted) ===")
    meta124, expr124, nref124 = load_gse124439()
    meta153, expr153, nref153 = load_gse153960()

    subjs_124 = set(meta124["subject_id"])
    subjs_153 = set(meta153["subject_id"])
    overlap_subjs = subjs_124 & subjs_153
    overlap_samps = set(meta124["sample_id"]) & set(meta153["sample_id"])
    print(f"  Donor overlap: {len(overlap_subjs)}/{len(subjs_124)} GSE124439 donors appear in GSE153960 ({len(subjs_153 - subjs_124)} strictly non-overlapping GSE153960 donors); {len(overlap_samps)} shared sample IDs")

    m124_als = meta124["group"] == "ALS Spectrum MND"
    m124_ctrl = meta124["group"] == "Non-Neurological Control"
    m153_als = meta153["group"] == "ALS Spectrum MND"
    m153_ctrl = meta153["group"] == "Non-Neurological Control"
    m153_nonov = ~meta153["subject_id"].isin(subjs_124)

    comparisons = [
        ("GSE124439_AllCortex_Sample",              meta124, expr124, "gsm",       m124_als, m124_ctrl, False, False),
        ("GSE124439_AllCortex_Donor",               meta124, expr124, "gsm",       m124_als, m124_ctrl, True,  False),
        ("GSE124439_MotorCortex_Donor",             meta124, expr124, "gsm",       m124_als & (meta124["region_cat"] == "Motor_Cortex"), m124_ctrl & (meta124["region_cat"] == "Motor_Cortex"), True, False),
        ("GSE124439_FrontalCortex_Donor",           meta124, expr124, "gsm",       m124_als & (meta124["region_cat"] == "Frontal_Cortex"), m124_ctrl & (meta124["region_cat"] == "Frontal_Cortex"), True, False),

        ("GSE153960_SpinalCord_Donor_Unadj",        meta153, expr153, "sample_id", m153_als & (meta153["region_cat"] == "Spinal_Cord"), m153_ctrl & (meta153["region_cat"] == "Spinal_Cord"), True, False),
        ("GSE153960_SpinalCord_Donor_BatchAdj",     meta153, expr153, "sample_id", m153_als & (meta153["region_cat"] == "Spinal_Cord"), m153_ctrl & (meta153["region_cat"] == "Spinal_Cord"), True, True),
        ("GSE153960_SpinalCord_NonOverlap_BatchAdj",meta153, expr153, "sample_id", m153_als & m153_nonov & (meta153["region_cat"] == "Spinal_Cord"), m153_ctrl & m153_nonov & (meta153["region_cat"] == "Spinal_Cord"), True, True),
        ("GSE153960_CervicalSC_Donor_BatchAdj",     meta153, expr153, "sample_id", m153_als & (meta153["region_raw"] == "Spinal Cord Cervical"), m153_ctrl & (meta153["region_raw"] == "Spinal Cord Cervical"), True, True),
        ("GSE153960_LumbarSC_Donor_BatchAdj",       meta153, expr153, "sample_id", m153_als & (meta153["region_raw"] == "Spinal Cord Lumbar"), m153_ctrl & (meta153["region_raw"] == "Spinal Cord Lumbar"), True, True),

        ("GSE153960_MotorCortex_Donor_BatchAdj",    meta153, expr153, "sample_id", m153_als & (meta153["region_cat"] == "Motor_Cortex"), m153_ctrl & (meta153["region_cat"] == "Motor_Cortex"), True, True),
        ("GSE153960_MotorCortex_NonOverlap_BatchAdj",meta153,expr153, "sample_id", m153_als & m153_nonov & (meta153["region_cat"] == "Motor_Cortex"), m153_ctrl & m153_nonov & (meta153["region_cat"] == "Motor_Cortex"), True, True),
        ("GSE153960_FrontalCortex_Donor_BatchAdj",  meta153, expr153, "sample_id", m153_als & (meta153["region_cat"] == "Frontal_Cortex"), m153_ctrl & (meta153["region_cat"] == "Frontal_Cortex"), True, True),
        ("GSE153960_FrontalCortex_NonOverlap_BatchAdj",meta153,expr153,"sample_id",m153_als & m153_nonov & (meta153["region_cat"] == "Frontal_Cortex"), m153_ctrl & m153_nonov & (meta153["region_cat"] == "Frontal_Cortex"), True, True),
        ("GSE153960_Cerebellum_Donor_BatchAdj",     meta153, expr153, "sample_id", m153_als & (meta153["region_cat"] == "Cerebellum"), m153_ctrl & (meta153["region_cat"] == "Cerebellum"), True, True),
    ]

    all_gene_rows = []
    all_summaries = []
    for cid, mdf, edf, idc, amask, cmask, col_d, adj_b in comparisons:
        g_rows, summ = run_de_comparison(cid, edf, mdf, idc, amask, cmask, col_d, adj_b)
        all_gene_rows.extend(g_rows)
        all_summaries.append(summ)
        print(
            f"  {cid:44s} | ALS={summ['n_als_units']:3d} vs Ctrl={summ['n_ctrl_units']:2d} | "
            f"sig={summ['n_sig_fdr05_total']:2d}/24 | Ox={summ['mean_lfc_ox_core']:>6s} | "
            f"SOD1={summ['lfc_SOD1']:>6s} | Glia={summ['mean_lfc_glia']:>6s} | "
            f"CHIT1={summ['lfc_CHIT1']:>6s} | UNC13A={summ['lfc_UNC13A']:>6s}"
        )

    subtype_targets = [
        ("GSE124439_AllCortex_Donor",                    meta124, expr124, "gsm",       m124_als, m124_ctrl, False),
        ("GSE153960_SpinalCord_Donor_BatchAdj",          meta153, expr153, "sample_id", m153_als & (meta153["region_cat"] == "Spinal_Cord"), m153_ctrl & (meta153["region_cat"] == "Spinal_Cord"), True),
        ("GSE153960_SpinalCord_NonOverlap_BatchAdj",     meta153, expr153, "sample_id", m153_als & m153_nonov & (meta153["region_cat"] == "Spinal_Cord"), m153_ctrl & m153_nonov & (meta153["region_cat"] == "Spinal_Cord"), True),
        ("GSE153960_MotorCortex_Donor_BatchAdj",         meta153, expr153, "sample_id", m153_als & (meta153["region_cat"] == "Motor_Cortex"), m153_ctrl & (meta153["region_cat"] == "Motor_Cortex"), True),
        ("GSE153960_MotorCortex_NonOverlap_BatchAdj",    meta153, expr153, "sample_id", m153_als & m153_nonov & (meta153["region_cat"] == "Motor_Cortex"), m153_ctrl & m153_nonov & (meta153["region_cat"] == "Motor_Cortex"), True),
        ("GSE153960_FrontalCortex_Donor_BatchAdj",       meta153, expr153, "sample_id", m153_als & (meta153["region_cat"] == "Frontal_Cortex"), m153_ctrl & (meta153["region_cat"] == "Frontal_Cortex"), True),
        ("GSE153960_FrontalCortex_NonOverlap_BatchAdj",  meta153, expr153, "sample_id", m153_als & m153_nonov & (meta153["region_cat"] == "Frontal_Cortex"), m153_ctrl & m153_nonov & (meta153["region_cat"] == "Frontal_Cortex"), True),
    ]
    all_donor_rows = []
    subtype_stats_map = {}
    print("\n=== BATCH-RESIDUALIZED DONOR-LEVEL OXIDATIVE / GLIAL / AXONAL HETEROGENEITY ===")
    for clbl, mdf, edf, idc, amask, cmask, res_b in subtype_targets:
        drows, st = compute_donor_axis_subtypes(clbl, edf, mdf, idc, amask, cmask, res_b)
        all_donor_rows.extend(drows)
        subtype_stats_map[clbl] = st
        print(
            f"  {clbl:42s} | ALS={st['n_als_donors']:3d}, Ctrl={st['n_ctrl_donors']:2d} | "
            f"Ox>Z+1: {st['pct_als_ox_gt_Z1']:5.1f}% (>CtrlP90: {st['pct_als_ox_gt_ctrlP90']:5.1f}%) | "
            f"Glia>Z+1: {st['pct_als_glia_gt_Z1']:5.1f}% (OxLo+GliaHi: {st['pct_oxLow_gliaHigh']:4.1f}%, OxHi+GliaHi: {st['pct_oxHigh_gliaHigh']:4.1f}%) | "
            f"Axon<Z-1: {st['pct_als_axon_lt_negZ1']:4.1f}% | rho(Ox,Glia)={st['rho_ox_glia']} | rho(SOD1,Axon) ALS={st['rho_sod1_axon_ALS']} vs Ctrl={st['rho_sod1_axon_CTRL']}"
        )

    for s in all_summaries:
        st = subtype_stats_map.get(s["cohort_comparison"])
        s["gse124439_gse153960_donor_overlap_n"] = len(overlap_subjs)
        s["gse124439_gse153960_sample_overlap_n"] = len(overlap_samps)
        s["pct_als_ox_gt_Z1"] = str(st["pct_als_ox_gt_Z1"]) if st else ""
        s["pct_als_ox_gt_ctrlP90"] = str(st["pct_als_ox_gt_ctrlP90"]) if st else ""
        s["pct_als_glia_gt_Z1"] = str(st["pct_als_glia_gt_Z1"]) if st else ""
        s["pct_oxLow_gliaHigh"] = str(st["pct_oxLow_gliaHigh"]) if st else ""
        s["pct_oxHigh_gliaHigh"] = str(st["pct_oxHigh_gliaHigh"]) if st else ""
        s["pct_als_axon_lt_negZ1"] = str(st["pct_als_axon_lt_negZ1"]) if st else ""
        s["rho_ox_glia"] = str(st["rho_ox_glia"]) if st else ""
        s["rho_sod1_axon_ALS"] = str(st["rho_sod1_axon_ALS"]) if st else ""
        s["rho_sod1_axon_CTRL"] = str(st["rho_sod1_axon_CTRL"]) if st else ""

    for fp, rows in [
        (BASE_DIR / "geo_als_audit_results.csv", all_gene_rows),
        (BASE_DIR / "geo_als_cohort_summary.csv", all_summaries),
        (BASE_DIR / "geo_als_donor_subtypes.csv", all_donor_rows),
    ]:
        with fp.open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"  Wrote {fp.name} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
