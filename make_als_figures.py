"""Generate four 300-DPI publication figures for the ALS-SOD1-ADORE-TOFERSEN translational audit,
reading EXCLUSIVELY from tracked CSV files (never .cache/).

Exports:
  - figures/Figure1_SOD1_23WU_Interface_and_Variants.png
  - figures/Figure2_ALS_MultiCohort_Transcriptomics_Subtypes.png
  - figures/Figure3_ALS_FAERS_Safety_and_DDI_Forest.png
  - figures/Figure4_ALS_CNS_MPO_and_2D_Structures.png
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Draw, rdCoordGen

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

MINUS = "\u2212"
SUP_MAP = str.maketrans("0123456789+-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻")


def fmt_num(val: float, decimals: int = 2, signed: bool = False) -> str:
    if abs(val) < 0.5 * (10 ** (-decimals)):
        val = 0.0
    s = f"{val:+.{decimals}f}" if signed else f"{val:.{decimals}f}"
    return s.replace("-", MINUS)


def fmt_sci(p: float) -> str:
    if p >= 0.01:
        return f"{p:.3f}" if p < 0.1 else f"{p:.2f}"
    s = f"{p:.1e}"
    mant, exp = s.split("e")
    exp_i = int(exp)
    return f"{mant}×10{str(exp_i).translate(SUP_MAP)}"


def set_pub_style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
        "axes.unicode_minus": True,
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.8,
        "xtick.color": "#1e293b",
        "ytick.color": "#1e293b",
        "text.color": "#0f172a",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })


# ==============================================================================
# FIGURE 1: PDB 23WU SOD1 Interface SASA, Structural Overlaps & Variant Escape
# ==============================================================================
def make_figure1():
    set_pub_style()
    df_sasa = pd.read_csv(BASE_DIR / "sod1_pdb_interface_sasa.csv")
    df_comp = pd.read_csv(BASE_DIR / "sod1_complex_comparison.csv")
    df_var = pd.read_csv(BASE_DIR / "sod1_variant_contact_audit.csv")

    ac = df_sasa[df_sasa["complex_id"] == "23WU_A_C_NCS1_SOD1"].copy()
    ac["bsa_A2"] = ac["bsa_A2"].astype(float)
    ac = ac[ac["bsa_A2"] >= 1.0].sort_values("bsa_A2", ascending=False).reset_index(drop=True)

    bd = df_sasa[df_sasa["complex_id"] == "23WU_B_D_NCS2_SOD1"].copy()
    bd_map = dict(zip(bd["resnum"].astype(int), bd["bsa_A2"].astype(float)))

    # Identify pathogenic direct contact positions from df_var
    path_direct_pos = set(
        df_var[
            (df_var["biophysical_hypothesis_class"] == "DIRECT_INTERFACE_CONTACT_ESCAPE_HYPOTHESIS")
        ]["mature_pos"].astype(int)
    )
    construct_mut_pos = set(
        df_var[
            (df_var["biophysical_hypothesis_class"] == "ENGINEERED_CONSTRUCT_SUBSTITUTION")
        ]["mature_pos"].astype(int)
    )

    fig = plt.figure(figsize=(12.6, 5.5), dpi=300)
    gs = gridspec.GridSpec(2, 2, width_ratios=[1.36, 1.0], height_ratios=[1.05, 1.0], wspace=0.35, hspace=0.42)

    # Panel A: Per-residue BSA across all 22 mature 23WU_A_C SOD1 epitope residues
    axA = fig.add_subplot(gs[:, 0])
    x = np.arange(len(ac))
    colors = []
    labels = []
    for _, r in ac.iterrows():
        rn = int(r["resnum"])
        aa = r["aa1"]
        in_dim = str(r["in_2C9V_WT_dimer_interface"]) == "True"
        tag = ""
        if rn in path_direct_pos:
            colors.append("#b91c1c")
            tag = "*"
        elif rn in construct_mut_pos:
            colors.append("#d97706")
            tag = "†"
        elif in_dim:
            colors.append("#1d4ed8")
        else:
            colors.append("#0f766e")
        labels.append(f"{aa}{rn}{tag}")

    bars = axA.bar(x, ac["bsa_A2"].values, width=0.72, color=colors, edgecolor="#0f172a", linewidth=0.55, zorder=3)
    # Plot NCS2 diamonds ONLY for residues resolved in Chain B (Q153 is disordered/unmodeled in Chain B!)
    ncs2_x, ncs2_y = [], []
    ncs2_lookup_for_label = []
    for i, r in ac.iterrows():
        rn = int(r["resnum"])
        if rn == 153:
            ncs2_lookup_for_label.append(0.0)
            continue
        yv = bd_map.get(rn, 0.0)
        ncs2_x.append(i)
        ncs2_y.append(yv)
        ncs2_lookup_for_label.append(yv)
    axA.scatter(ncs2_x, ncs2_y, marker="D", s=24, color="#f8fafc", edgecolor="#0f172a", linewidth=0.9, zorder=5, clip_on=False)

    for i, r in ac.iterrows():
        v = float(r["bsa_A2"])
        if v >= 16.0:
            y_top = max(v, ncs2_lookup_for_label[i]) + 3.6
            axA.text(
                i, y_top, f"{v:.0f}", ha="center", va="bottom", fontsize=6.5, color="#1e293b", fontweight="bold",
                zorder=6, bbox=dict(boxstyle="square,pad=0.05", facecolor="white", edgecolor="none", alpha=0.85),
            )

    axA.set_xticks(x)
    axA.set_xticklabels(labels, rotation=52, ha="right", fontsize=7.6)
    axA.set_ylabel("SOD1 Buried Surface Area ΔSASA (Å²)", fontsize=8.8, fontweight="bold")
    axA.set_ylim(-3.0, 154)
    axA.axhline(0.0, color="#334155", linewidth=0.7, zorder=2)
    axA.set_xlim(-0.7, len(ac) - 0.3)
    axA.grid(axis="y", linestyle="--", alpha=0.35, zorder=0)
    axA.spines["top"].set_visible(False)
    axA.spines["right"].set_visible(False)
    axA.set_title("A. PDB 23WU (#313-604) Per-Residue SOD1 Epitope BSA (160-pt Shrake–Rupley)", fontsize=9.3, fontweight="bold", loc="left", pad=8)

    # Summary callout box inside Panel A upper right
    axA.text(
        0.98, 0.96,
        "23WU_A_C (NCS1): 22 res, 728.7 Å² SOD1 / 1,412.3 Å² total\n"
        "23WU_B_D (NCS2): 20 res, 619.6 Å² SOD1 (Q153 unmodeled)\n"
        "Native WT dimer (2C9V) Jaccard = 0.5000 (14/22: 2 red + 12 blue)\n"
        "7VZF amyloid fibril core capture = 22/22 (100.0%)\n"
        "8IHV H46R fibril core capture = 14/22 (63.6%)\n"
        "*ClinVar fALS direct contact (V148, I113)  †Construct mut (C111S, C146S)",
        transform=axA.transAxes, ha="right", va="top", fontsize=6.6,
        bbox=dict(boxstyle="round,pad=0.4", facecolor="#f8fafc", edgecolor="#cbd5e1", linewidth=0.8),
    )

    leg_handles = [
        mpatches.Patch(color="#b91c1c", label="ClinVar fALS direct contact & 2C9V dimer (V148, I113)"),
        mpatches.Patch(color="#d97706", label="23WU engineered mut at interface (C111S, C146S)"),
        mpatches.Patch(color="#1d4ed8", label="Other native WT homodimer overlap (2C9V, 12 res)"),
        mpatches.Patch(color="#0f766e", label="Monomer-exposed non-dimer contact"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="#f8fafc", markeredgecolor="#0f172a", markersize=5.5, label="NCS2 resolved (23WU B/D; Q153 unmodeled)"),
    ]
    axA.legend(handles=leg_handles, loc="upper right", bbox_to_anchor=(0.985, 0.66), fontsize=6.4, frameon=True, facecolor="white", edgecolor="#e2e8f0")

    # Panel B (top right): 11 ClinVar-Annotated ALS SOD1 Variants — Distance to #313-604 vs 23WU BSA
    axB = fig.add_subplot(gs[0, 1])
    v_path = df_var[df_var["clinvar_variation_id"] != "ENGINEERED_CONSTRUCT"].copy()
    v_path["d_min"] = v_path["min_dist_23WU_NCS1_A"].astype(float)
    v_path["bsa"] = v_path["bsa_23WU_NCS1_A2"].astype(float)
    v_path["dim_bsa"] = v_path["bsa_2C9V_WT_dimer_A2"].astype(float)

    cls_col = {
        "DIRECT_INTERFACE_CONTACT_ESCAPE_HYPOTHESIS": "#b91c1c",
        "PROXIMAL_SECOND_SHELL_ALLOSTERIC_HYPOTHESIS": "#d97706",
        "DISTAL_FOLDING_DESTABILIZATION_HYPOTHESIS": "#475569",
    }
    axB.axvspan(0, 4.0, color="#fee2e2", alpha=0.55, zorder=0)
    axB.axvspan(4.0, 8.0, color="#fef3c7", alpha=0.45, zorder=0)
    axB.axvline(4.0, color="#b91c1c", linestyle="--", linewidth=0.8, zorder=1)
    axB.axvline(8.0, color="#d97706", linestyle=":", linewidth=0.8, zorder=1)

    for _, r in v_path.iterrows():
        c = cls_col[r["biophysical_hypothesis_class"]]
        axB.scatter(r["d_min"], r["bsa"], s=48, color=c, edgecolor="#0f172a", linewidth=0.7, zorder=4)

    # Non-overlapping absolute label target positions cleanly CLEAR of x=4.0 and x=8.0 lines, with opaque white bbox
    abs_pos = {
        "V148G": (9.2, 74.5, "V148G / V148I\n(67.2 Å², 3.64 Å to Y24)"),
        "V148I": None,  # combined with V148G
        "I113T": (9.2, 50.5, "I113T\n(50.9 Å², 3.35 Å to R6)"),
        "A4V":   (9.2, 29.0, "A4V (7.01 Å,\n2nd shell)"),
        "L144F": (9.6, 12.5, "L144F"),
        "G37R":  (11.6, 20.5, "G37R"),
        "H46R":  (14.3, 34.5, "H46R"),
        "G93A":  (14.5, 13.0, "G93A"),
        "D90A":  (16.6, 23.5, "D90A"),
        "E100G": (17.5, 36.0, "E100G"),
        "G85R":  (19.6, 13.5, "G85R"),
    }
    for _, r in v_path.iterrows():
        lbl = r["variant_mature"]
        cfg = abs_pos.get(lbl)
        if cfg is None:
            continue
        tx, ty, txt = cfg
        is_hi = lbl in ("V148G", "I113T", "A4V")
        axB.annotate(
            txt, xy=(r["d_min"], r["bsa"]), xytext=(tx, ty),
            fontsize=6.3, color="#0f172a", fontweight="bold" if is_hi else "normal",
            zorder=6,
            bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#cbd5e1" if is_hi else "none", linewidth=0.6, alpha=0.96),
            arrowprops=dict(arrowstyle="-", color="#64748b", lw=0.65, shrinkA=2, shrinkB=3),
        )

    axB.set_xlim(1.8, 22.4)
    axB.set_ylim(-6, 94)
    axB.set_xlabel("Min Heavy-Atom Distance to #313-604 in 23WU (Å)", fontsize=8.0, fontweight="bold")
    axB.set_ylabel("23WU BSA (Å²)", fontsize=8.0, fontweight="bold")
    axB.grid(axis="y", linestyle="--", alpha=0.3)
    axB.spines["top"].set_visible(False)
    axB.spines["right"].set_visible(False)
    axB.set_title("B. 11 ClinVar-Annotated ALS SOD1 Variants vs. #313-604", fontsize=9.0, fontweight="bold", loc="left", pad=6)

    # Panel C (bottom right): Structural interface Jaccard overlap vs 23WU_A_C across orthogonal modalities (4-dp)
    axC = fig.add_subplot(gs[1, 1])
    keep_ids = [
        ("23WU_B_D_NCS2", "23WU NCS2 (B/D)", "#0284c7"),
        ("9XJ0_A_B_WT2026", "9XJ0 WT Dimer (2026 RT)", "#1d4ed8"),
        ("1UXM_A_B_A4V", "1UXM A4V Dimer", "#2563eb"),
        ("2C9V_A_F_WT", "2C9V WT Dimer (1.07 Å)", "#1e40af"),
        ("1OZT_M_N_H46R", "1OZT apo-H46R Dimer", "#3b82f6"),
        ("5O40_Ebselen_Cys111", "5O40 Ebselen Dual (Cys111)", "#d97706"),
        ("5O40_Ebselen_SingleChainA_Cys111", "5O40 Ebselen Chain-A Only", "#f59e0b"),
        ("8CCX_SXL6_Cys111", "8CCX S-XL6 (Cys111)", "#ea580c"),
    ]
    comp_lu = df_comp.set_index("comparison_id")
    y_pos = np.arange(len(keep_ids))
    j_vals = [float(comp_lu.loc[k, "jaccard_vs_23WU_NCS1"]) for k, _, _ in keep_ids]
    y_lbls = [lbl for _, lbl, _ in keep_ids]
    b_cols = [col for _, _, col in keep_ids]

    axC.barh(y_pos, j_vals, height=0.66, color=b_cols, edgecolor="#0f172a", linewidth=0.5, zorder=3)
    for yi, jv in enumerate(j_vals):
        axC.text(jv + 0.018, yi, f"{jv:.4f}", va="center", ha="left", fontsize=6.7, fontweight="bold", color="#0f172a")
    axC.set_yticks(y_pos)
    axC.set_yticklabels(y_lbls, fontsize=7.0)
    axC.invert_yaxis()
    axC.set_xlim(0, 1.05)
    axC.set_xlabel("Interface Residue Jaccard Overlap vs. 23WU_A_C (#313-604)", fontsize=7.8, fontweight="bold")
    axC.grid(axis="x", linestyle="--", alpha=0.35, zorder=0)
    axC.spines["top"].set_visible(False)
    axC.spines["right"].set_visible(False)
    axC.set_title("C. Homodimer Cap & Cys111 Rigid-Overlay Overlap", fontsize=9.0, fontweight="bold", loc="left", pad=6)

    out_fp = FIG_DIR / "Figure1_SOD1_23WU_Interface_and_Variants.png"
    fig.savefig(out_fp, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  Saved {out_fp.name}")


# ==============================================================================
# FIGURE 2: Multi-Cohort ALS Transcriptomics & ADORE Stratification Subtypes
# ==============================================================================
def make_figure2():
    set_pub_style()
    df_res = pd.read_csv(BASE_DIR / "geo_als_audit_results.csv")
    df_sum = pd.read_csv(BASE_DIR / "geo_als_cohort_summary.csv")
    df_sub = pd.read_csv(BASE_DIR / "geo_als_donor_subtypes.csv")

    cols = [
        ("GSE124439_AllCortex_Donor",               "GSE124439\nCortex\n(76v12)"),
        ("GSE153960_SpinalCord_Donor_BatchAdj",     "GSE153960\nSpinal Cord\n(163v56)"),
        ("GSE153960_SpinalCord_NonOverlap_BatchAdj","GSE153960\nSC Non-Ov\n(109v46)"),
        ("GSE153960_MotorCortex_Donor_BatchAdj",    "GSE153960\nMotor Ctx\n(140v30)"),
        ("GSE153960_FrontalCortex_Donor_BatchAdj",  "GSE153960\nFrontal Ctx\n(154v56)"),
        ("GSE153960_Cerebellum_Donor_BatchAdj",     "GSE153960\nCerebellum*\n(147v38)"),
    ]
    genes = df_res["gene"].drop_duplicates().tolist()
    sub = df_res[df_res["cohort_comparison"].isin([c[0] for c in cols])]
    piv_lfc = sub.pivot(index="gene", columns="cohort_comparison", values="log2FC").loc[genes, [c[0] for c in cols]].astype(float)
    piv_q = sub.pivot(index="gene", columns="cohort_comparison", values="bh_fdr_q").loc[genes, [c[0] for c in cols]].astype(float)

    fig = plt.figure(figsize=(13.2, 7.2), dpi=300)
    gs = gridspec.GridSpec(2, 2, width_ratios=[1.22, 1.0], height_ratios=[1.15, 1.0], wspace=0.48, hspace=0.40)

    # Panel A: 24-gene DESeq2 differential expression heatmap
    axA = fig.add_subplot(gs[:, 0])
    mat = piv_lfc.values
    im = axA.imshow(mat, cmap="RdBu_r", vmin=-1.5, vmax=1.5, aspect="auto")

    for i in range(len(genes)):
        for j in range(len(cols)):
            v = mat[i, j]
            q = float(piv_q.iloc[i, j])
            star = "***" if q < 1e-3 else ("**" if q < 1e-2 else ("*" if q < 0.05 else ""))
            txt = f"{fmt_num(v, 2, signed=True)}{star}"
            txt_col = "white" if abs(v) > 0.82 else "#0f172a"
            axA.text(j, i, txt, ha="center", va="center", fontsize=6.4, color=txt_col, fontweight="bold" if star else "normal")

    # Axis group separators (8 Oxidative, 8 Glia, 8 Axonal/TDP-43)
    axA.axhline(7.5, color="#0f172a", linewidth=1.6)
    axA.axhline(15.5, color="#0f172a", linewidth=1.6)
    axA.axvline(4.5, color="#475569", linewidth=1.1, linestyle="--")

    axA.set_xticks(range(len(cols)))
    axA.set_xticklabels([c[1] for c in cols], fontsize=7.4, fontweight="bold")
    axA.set_yticks(range(len(genes)))
    axA.set_yticklabels(genes, fontsize=7.6, fontweight="bold")

    # Subtle axis group tags on far left
    for y_mid, grp_lbl, col in [
        (3.5, "Oxidative /\nNRF2 Axis", "#b45309"),
        (11.5, "Neuroinflam /\nGlial Axis", "#b91c1c"),
        (19.5, "TDP-43 / Axonal /\nGlutamatergic", "#1d4ed8"),
    ]:
        axA.text(-1.42, y_mid, grp_lbl, ha="center", va="center", rotation=90, fontsize=7.4, fontweight="bold", color=col)

    chit1_sc = float(piv_lfc.loc["CHIT1", "GSE153960_SpinalCord_Donor_BatchAdj"])
    cbar = fig.colorbar(im, ax=axA, orientation="horizontal", fraction=0.036, pad=0.09, aspect=30)
    cbar.set_label(f"DESeq2 Batch-Adjusted log₂FC (clipped ±1.5; CHIT1 SC = +{chit1_sc:.2f}***)", fontsize=7.4)
    cbar.ax.tick_params(labelsize=7.0)
    axA.set_title("A. 24-Gene ALS Postmortem Audit (*q<0.05, **q<0.01, ***q<0.001)", fontsize=8.8, fontweight="bold", loc="left", pad=8)

    # Panel B (top right): Batch-residualized GSE153960 Spinal Cord donor-level scatter (True Standardized Ox vs Glia Z)
    axB = fig.add_subplot(gs[0, 1])
    sc = df_sub[df_sub["cohort_region"] == "GSE153960_SpinalCord_Donor_BatchAdj"].copy()
    sc["z_ox"] = sc["z_oxidative_nrf2_7g"].astype(float)
    sc["z_gl"] = sc["z_neuroinflam_glia_8g"].astype(float)
    sc_ctrl = sc[sc["diagnosis"] == "Control"]
    sc_als = sc[sc["diagnosis"] == "ALS"]
    sum_lu = df_sum.set_index("cohort_comparison")
    rho_sc = float(sum_lu.loc["GSE153960_SpinalCord_Donor_BatchAdj", "rho_ox_glia"])

    x_lo = min(-3.2, float(sc["z_ox"].min()) - 0.4)
    x_hi = max(5.2, float(sc["z_ox"].max()) + 0.5)
    y_lo = min(-2.8, float(sc["z_gl"].min()) - 0.4)
    y_hi = max(5.4, float(sc["z_gl"].max()) + 1.6)

    axB.axvspan(1.0, x_hi + 1.0, ymin=0, ymax=1, color="#fef3c7", alpha=0.35, zorder=0)
    axB.axvline(1.0, color="#b45309", linestyle="--", linewidth=1.0, zorder=1)
    axB.axhline(1.0, color="#b91c1c", linestyle="--", linewidth=1.0, zorder=1)

    axB.scatter(sc_ctrl["z_ox"], sc_ctrl["z_gl"], s=20, color="#94a3b8", alpha=0.72, edgecolor="#334155", linewidth=0.4, label=f"Control (n={len(sc_ctrl)}; μ=0, SD=1)", zorder=2)

    als_oxhi = sc_als[sc_als["z_ox"] > 1.0]
    als_oxlo_glhi = sc_als[(sc_als["z_ox"] <= 1.0) & (sc_als["z_gl"] > 1.0)]
    als_low = sc_als[(sc_als["z_ox"] <= 1.0) & (sc_als["z_gl"] <= 1.0)]
    n_sc_als = len(sc_als)

    axB.scatter(als_oxhi["z_ox"], als_oxhi["z_gl"], s=25, color="#d97706", alpha=0.88, edgecolor="#0f172a", linewidth=0.45, label=f"ALS Ox-High (n={len(als_oxhi)}, {100*len(als_oxhi)/n_sc_als:.1f}%)", zorder=4)
    axB.scatter(als_oxlo_glhi["z_ox"], als_oxlo_glhi["z_gl"], s=25, color="#dc2626", alpha=0.88, edgecolor="#0f172a", linewidth=0.45, label=f"ALS Ox-Low/Glia-High (n={len(als_oxlo_glhi)}, {100*len(als_oxlo_glhi)/n_sc_als:.1f}%)", zorder=4)
    axB.scatter(als_low["z_ox"], als_low["z_gl"], s=23, color="#2563eb", alpha=0.78, edgecolor="#0f172a", linewidth=0.45, label=f"ALS Low-Sig (n={len(als_low)}, {100*len(als_low)/n_sc_als:.1f}%)", zorder=3)

    axB.set_xlim(x_lo, x_hi)
    axB.set_ylim(y_lo, y_hi)
    axB.set_xlabel("Control-Standardized Oxidative / NRF2 Pathway Z (7g)", fontsize=7.8, fontweight="bold")
    axB.set_ylabel("Control-Standardized Glial Pathway Z (8g)", fontsize=7.8, fontweight="bold")
    axB.grid(linestyle="--", alpha=0.3, zorder=0)
    axB.spines["top"].set_visible(False)
    axB.spines["right"].set_visible(False)
    axB.legend(loc="upper left", fontsize=6.2, frameon=True, facecolor="white", edgecolor="#e2e8f0")
    axB.text(
        0.98, 0.04, f"Spearman ρ = +{rho_sc:.3f}\n(n = {n_sc_als} ALS SC donors)",
        transform=axB.transAxes, ha="right", va="bottom", fontsize=6.6,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#cbd5e1"),
    )
    axB.set_title("B. Spinal Cord Donor Heterogeneity (GSE153960 Batch-Res.)", fontsize=8.8, fontweight="bold", loc="left", pad=6)

    # Panel C (bottom right): Cortical vs. Spinal Cord True Standardized Pathway Z > +1.0 Prevalences (incl. all Non-Overlap checks)
    axC = fig.add_subplot(gs[1, 1])
    reg_items = [
        ("GSE153960_SpinalCord_Donor_BatchAdj",          "SC All (n=163)"),
        ("GSE153960_SpinalCord_NonOverlap_BatchAdj",     "SC Non-Ov (n=109)"),
        ("GSE153960_MotorCortex_Donor_BatchAdj",         "Motor Ctx (n=140)"),
        ("GSE153960_MotorCortex_NonOverlap_BatchAdj",    "Motor Ctx Non-Ov (n=89)"),
        ("GSE153960_FrontalCortex_Donor_BatchAdj",       "Frontal Ctx (n=154)"),
        ("GSE153960_FrontalCortex_NonOverlap_BatchAdj",  "Frontal Ctx Non-Ov (n=99)"),
        ("GSE124439_AllCortex_Donor",                    "GSE124439 Ctx (n=76)"),
    ]
    ox_pcts = [float(sum_lu.loc[k, "pct_als_ox_gt_Z1"]) for k, _ in reg_items]
    gl_pcts = [float(sum_lu.loc[k, "pct_als_glia_gt_Z1"]) for k, _ in reg_items]
    y = np.arange(len(reg_items))
    h = 0.37
    axC.barh(y - h / 2, ox_pcts, height=h, color="#d97706", edgecolor="#0f172a", linewidth=0.5, label="Oxidative / NRF2 Core Z > +1.0")
    axC.barh(y + h / 2, gl_pcts, height=h, color="#dc2626", edgecolor="#0f172a", linewidth=0.5, label="Neuroinflammation / Glia Z > +1.0")
    for yi, (op, gp) in enumerate(zip(ox_pcts, gl_pcts)):
        axC.text(op + 1.3, yi - h / 2, f"{op:.1f}%", va="center", ha="left", fontsize=6.5, fontweight="bold", color="#92400e")
        axC.text(gp + 1.3, yi + h / 2, f"{gp:.1f}%", va="center", ha="left", fontsize=6.5, fontweight="bold", color="#991b1b")

    axC.set_yticks(y)
    axC.set_yticklabels([lbl for _, lbl in reg_items], fontsize=6.9)
    axC.invert_yaxis()
    axC.set_xlim(0, 96)
    axC.set_xlabel("% of Human ALS Donors Above Control Threshold (True Pathway Z > +1.0)", fontsize=7.4, fontweight="bold")
    axC.grid(axis="x", linestyle="--", alpha=0.35, zorder=0)
    axC.spines["top"].set_visible(False)
    axC.spines["right"].set_visible(False)
    axC.legend(loc="lower right", fontsize=6.4, frameon=True, facecolor="white", edgecolor="#e2e8f0")
    axC.set_title("C. Cortical vs. Spinal Cord Oxidative/NRF2 & Glia Subtype Prevalences (True Pathway Z > +1.0)", fontsize=7.8, fontweight="bold", loc="left", pad=6)

    out_fp = FIG_DIR / "Figure2_ALS_MultiCohort_Transcriptomics_Subtypes.png"
    fig.savefig(out_fp, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  Saved {out_fp.name}")


# ==============================================================================
# FIGURE 3: FDA FAERS ALS-Stratified Safety & Exact Fisher DDI Forest Plot
# ==============================================================================
def make_figure3():
    set_pub_style()
    df_f = pd.read_csv(BASE_DIR / "faers_als_results.csv")
    df_d = pd.read_csv(BASE_DIR / "faers_als_ddi_results.csv")

    fig = plt.figure(figsize=(15.4, 6.4), dpi=300)
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.15, 1.0], wspace=1.18)

    # Panel A: Dual-stratum Forest Plot (Global FAERS vs Strictly ALS-Stratified; Suspect role)
    axA = fig.add_subplot(gs[0, 0])
    sub_als = df_f[(df_f["stratum"] == "ALS_Stratified_ReportLevel") & (df_f["role"] == "Suspect")].copy()
    sub_glb = df_f[(df_f["stratum"] == "Global_FAERS_2017Q1_2026Q3") & (df_f["role"] == "Suspect")].copy()

    n_glb_tot = int(sub_glb["n_bg_cohort_total"].iloc[0])
    n_als_tot = int(sub_als["n_bg_cohort_total"].iloc[0])

    pick_a = [
        ("tofersen", "Single_PT_Myelitis", "Tofersen: Myelitis [Pure]"),
        ("tofersen", "Single_PT_Radiculopathy", "Tofersen: Radiculopathy [Pure]"),
        ("tofersen", "Narrow_Papilloedema_ICP", "Tofersen: Papilloedema/ICP [Narrow]"),
        ("tofersen", "Single_PT_Meningitis_Aseptic", "Tofersen: Aseptic Meningitis [Pure]"),
        ("tofersen", "Single_PT_CSF_Protein_Increased", "Tofersen: CSF Protein Incr. [Pure]"),
        ("tofersen", "Single_PT_Post_LP_Syndrome", "Tofersen: Post-LP Synd. [Pure]"),
        ("tofersen", "Narrow_Intrinsic_CNS_Inflam_ICP", "Tofersen: Intrinsic CNS Inflam/ICP"),
        ("tofersen", "Broad_Composite_Neuro_Inflam_CSF", "Tofersen: Neuro-Inflam/CSF [Broad]"),
        ("edaravone", "Narrow_Anaphylaxis_3PT", "Edaravone: Anaphylaxis [Narrow 3PT]"),
        ("edaravone", "Broad_Hypersensitivity", "Edaravone: Hypersensitivity [Clean*]"),
        ("edaravone", "Broad_AKI_Renal", "Edaravone: AKI / Renal [Broad]"),
        ("riluzole", "Broad_DILI_Hepatotoxicity", "Riluzole: DILI / Hepatotox. [Broad]"),
        ("riluzole", "Narrow_Neutropenia_Agranulocytosis", "Riluzole: Neutropenia [Narrow]"),
        ("riluzole", "Broad_ILD_Pneumonitis", "Riluzole: ILD / Pneumonitis [Broad]"),
    ]
    rows_a = []
    for d, ep, lbl in pick_a:
        ma = sub_als[(sub_als["drug"] == d) & (sub_als["endpoint_id"] == ep)]
        mg = sub_glb[(sub_glb["drug"] == d) & (sub_glb["endpoint_id"] == ep)]
        if len(ma) == 1 and len(mg) == 1 and int(ma.iloc[0]["n_ae_cases"]) > 0:
            rows_a.append((d, lbl, ma.iloc[0], mg.iloc[0]))

    drug_cols = {"tofersen": "#7c3aed", "edaravone": "#d97706", "riluzole": "#0f766e"}
    y_a = np.arange(len(rows_a))
    axA.axvline(1.0, color="#64748b", linestyle="--", linewidth=0.9, zorder=1)
    # Dynamically place group separators between tofersen / edaravone / riluzole
    n_tof_rows = sum(1 for x in rows_a if x[0] == "tofersen")
    n_eda_rows = sum(1 for x in rows_a if x[0] == "edaravone")
    axA.axhline(n_tof_rows - 0.5, color="#cbd5e1", linestyle=":", linewidth=0.9)
    axA.axhline(n_tof_rows + n_eda_rows - 0.5, color="#cbd5e1", linestyle=":", linewidth=0.9)

    XMAX_A = 60000.0
    any_clipped = False
    for yi, (d, lbl, ra, rg) in enumerate(rows_a):
        col = drug_cols[d]
        # Global FAERS (upper offset -0.17, hollow diamond, tight non-Haldane CI)
        g_ror = float(rg["ROR"])
        g_lo = max(0.12, float(rg["ROR_95CI_lo"]))
        g_hi_raw = float(rg["ROR_95CI_hi"])
        g_hi = min(XMAX_A, g_hi_raw)
        axA.errorbar(
            g_ror, yi - 0.17, xerr=[[max(0.0, g_ror - g_lo)], [max(0.0, g_hi - g_ror)]],
            fmt="D", markersize=3.7, markerfacecolor="white", markeredgecolor=col,
            ecolor=col, elinewidth=0.95, alpha=0.82, capsize=2.0, zorder=3
        )
        # ALS-Stratified (lower offset +0.17, solid circle)
        a_ror = float(ra["ROR"])
        a_lo = max(0.12, float(ra["ROR_95CI_lo"]))
        a_hi_raw = float(ra["ROR_95CI_hi"])
        clipped = a_hi_raw > XMAX_A
        if clipped:
            any_clipped = True
        a_hi = min(XMAX_A, a_hi_raw)
        axA.errorbar(
            min(a_ror, XMAX_A), yi + 0.17, xerr=[[max(0.0, min(a_ror, XMAX_A) - a_lo)], [max(0.0, a_hi - min(a_ror, XMAX_A))]],
            fmt="o", markersize=4.5, color=col, ecolor=col, elinewidth=1.4, capsize=2.2 if not clipped else 0.0, zorder=4
        )
        if clipped:
            axA.plot(XMAX_A, yi + 0.17, marker=">", markersize=5.2, color=col, zorder=5)
        n_c = int(ra["n_ae_cases"])
        pct = float(ra["pct_of_drug"])
        zero_bg = int(ra["n_bg_ae_total"]) == n_c
        if zero_bg:
            ann = f"G:{g_ror:.0f} | ALS:{a_ror:.0f}† ({n_c}, {pct:.1f}%)"
        else:
            ann = f"G:{g_ror:.2f} | ALS:{a_ror:.2f} ({n_c}, {pct:.1f}%)"
        axA.text(
            1.02, yi, ann, transform=axA.get_yaxis_transform(),
            va="center", ha="left", fontsize=6.0, color="#0f172a",
            fontweight="bold" if float(ra["IC025"]) > 0 else "normal",
            clip_on=False,
        )

    axA.set_xscale("log")
    axA.set_xlim(0.12, 75000.0)
    axA.set_yticks(y_a)
    axA.set_yticklabels([x[1] for x in rows_a], fontsize=6.9)
    axA.invert_yaxis()
    clip_note = "; > CI > 60k" if any_clipped else ""
    axA.set_xlabel(f"Suspect ROR (95% CI, log scale; †0 non-tofersen ALS cases{clip_note}; *excl. DYSPNOEA)", fontsize=6.9, fontweight="bold")
    axA.grid(axis="x", linestyle="--", alpha=0.35, zorder=0)
    axA.spines["top"].set_visible(False)
    axA.spines["right"].set_visible(False)
    leg_a = [
        plt.Line2D([0], [0], marker="D", color="#334155", markerfacecolor="white", markersize=4.4, lw=1.0, label=f"Global FAERS (N={n_glb_tot/1e6:.2f}M)"),
        plt.Line2D([0], [0], marker="o", color="#334155", markerfacecolor="#334155", markersize=4.8, lw=1.4, label=f"ALS-Stratified (N={n_als_tot:,})"),
    ]
    axA.legend(handles=leg_a, loc="upper center", bbox_to_anchor=(0.48, -0.14), ncol=2, fontsize=6.5, frameon=True, facecolor="white", edgecolor="#e2e8f0")
    axA.set_title("A. Global vs. ALS-Stratified FDA FAERS Suspect ROR", fontsize=8.8, fontweight="bold", loc="left", pad=8)

    # Panel B: Exact Two-Sided Fisher DDI Forest Plot — strictly OMIT undefined 0-event NA rows!
    axB = fig.add_subplot(gs[0, 1])
    pick_b = [
        ("Global_Riluzole", "Broad_DILI_Hepatotoxicity", "Ril+CYP1A2i‡: DILI (Glb)"),
        ("ALS_Entry_Riluzole", "Broad_DILI_Hepatotoxicity", "Ril+CYP1A2i‡: DILI (ALS)"),
        ("Global_Riluzole", "Narrow_Neutropenia_Agranulocytosis", "Ril+CYP1A2i‡: Neutr. (Glb)"),
        ("Global_Riluzole", "Broad_ILD_Pneumonitis", "Ril+CYP1A2i‡: ILD (Glb)"),
        ("Global_Riluzole", "Fatal_Outcome", "Ril+CYP1A2i‡: Fatal (Glb)"),
        ("ALS_Entry_Riluzole", "Fatal_Outcome", "Ril+CYP1A2i‡: Fatal (ALS)"),
        ("ALS_Entry_Riluzole_Anchor", "Broad_DILI_Hepatotoxicity", "Ril+Eda vs Ril: DILI (ALS)"),
        ("ALS_Entry_Riluzole_Anchor", "Broad_Hypersensitivity", "Ril+Eda vs Ril: Hyp.* (ALS)"),
        ("ALS_Entry_Riluzole_Anchor", "Broad_AKI_Renal", "Ril+Eda vs Ril: AKI (ALS)"),
        ("ALS_Entry_Riluzole_Anchor", "Fatal_Outcome", "Ril+Eda vs Ril: Fatal (ALS)"),
        ("ALS_Entry_Edaravone_Anchor", "Broad_DILI_Hepatotoxicity", "Eda+Ril vs Eda: DILI (ALS)"),
        ("ALS_Entry_Edaravone_Anchor", "Broad_Hypersensitivity", "Eda+Ril vs Eda: Hyp.* (ALS)"),
        ("ALS_Entry_Edaravone_Anchor", "Broad_AKI_Renal", "Eda+Ril vs Eda: AKI (ALS)"),
        ("ALS_Entry_Edaravone_Anchor", "Fatal_Outcome", "Eda+Ril vs Eda: Fatal (ALS)"),
        ("ALS_Entry_Tofersen", "Broad_Composite_Neuro_Inflam_CSF", "Tof+Ril/Eda: Neuro (ALS)"),
        ("ALS_Entry_Tofersen", "Single_PT_Myelitis", "Tof+Ril/Eda: Myelitis (ALS)"),
        ("ALS_Entry_Tofersen", "Fatal_Outcome", "Tof+Ril/Eda: Fatal (ALS)"),
    ]
    rows_b = []
    for scope, ep, lbl in pick_b:
        m = df_d[(df_d["cohort_scope"] == scope) & (df_d["endpoint"] == ep)]
        if len(m) == 1:
            r0 = m.iloc[0]
            # Strictly omit undefined zero-event rows (fisher_OR == NA / NaN)
            if pd.notna(r0["fisher_OR"]) and str(r0["fisher_OR"]).strip().upper() != "NA":
                rows_b.append((scope, lbl, r0))

    y_b = np.arange(len(rows_b))
    axB.axvline(1.0, color="#64748b", linestyle="--", linewidth=0.9, zorder=1)
    # Add clean horizontal dividers between DDI families (Ril+CYP1A2i | Ril+Eda | Eda+Ril | Tof+Ril/Eda)
    def _fam_key(sc: str) -> str:
        if "Riluzole_Anchor" in sc:
            return "ril_eda"
        if "Edaravone_Anchor" in sc:
            return "eda_ril"
        if "Tofersen" in sc:
            return "tof"
        return "cyp"

    for idx_b in range(1, len(rows_b)):
        if _fam_key(rows_b[idx_b][0]) != _fam_key(rows_b[idx_b - 1][0]):
            axB.axhline(idx_b - 0.5, color="#cbd5e1", linestyle=":", linewidth=0.9)

    for yi, (_, lbl, r) in enumerate(rows_b):
        or_v = float(r["fisher_OR"])
        lo = max(0.03, float(r["OR_95CI_lo"]))
        hi = min(35.0, float(r["OR_95CI_hi"]))
        pr_str = f"{float(r['proportion_ratio']):.2f}" if pd.notna(r["proportion_ratio"]) and str(r["proportion_ratio"]).upper() != "NA" else "NA"
        pv = float(r["fisher_p_two_sided"])
        qv = float(r["bh_fdr_q"])
        if qv < 0.05:
            col = "#b91c1c"
        elif pv < 0.05:
            col = "#d97706"
        else:
            col = "#475569"
        axB.errorbar(
            or_v, yi, xerr=[[max(0.0, or_v - lo)], [max(0.0, hi - or_v)]],
            fmt="s", markersize=4.5, color=col, ecolor=col, elinewidth=1.4, capsize=2.2, zorder=4
        )
        txt = f"OR {or_v:.2f} | PR {pr_str} (q={fmt_sci(qv)})"
        axB.text(1.02, yi, txt, transform=axB.get_yaxis_transform(), va="center", ha="left", fontsize=5.9, color=col, fontweight="bold" if qv < 0.05 else "normal", clip_on=False)

    axB.set_xscale("log")
    axB.set_xlim(0.03, 45.0)
    axB.set_yticks(y_b)
    axB.set_yticklabels([x[1] for x in rows_b], fontsize=6.9)
    axB.invert_yaxis()
    axB.set_xlabel("Exact Two-Sided Fisher DDI OR (95% CI; zero-event NA rows omitted)\n‡Excl. non-sys. routes (Glb n=32: 5 oral, 2 other, 7 unk., 18 blank)", fontsize=6.5, fontweight="bold")
    axB.grid(axis="x", linestyle="--", alpha=0.35, zorder=0)
    axB.spines["top"].set_visible(False)
    axB.spines["right"].set_visible(False)
    leg_b = [
        mpatches.Patch(color="#b91c1c", label="BH-FDR q < 0.05"),
        mpatches.Patch(color="#d97706", label="Nominal p < 0.05 only"),
        mpatches.Patch(color="#475569", label="Non-significant"),
    ]
    axB.legend(handles=leg_b, loc="upper center", bbox_to_anchor=(0.50, -0.175), ncol=3, fontsize=6.4, frameon=True, facecolor="white", edgecolor="#e2e8f0")
    axB.set_title("B. Deduplicated Exact Fisher DDI Audit (OR & PR)", fontsize=8.8, fontweight="bold", loc="left", pad=8)

    out_fp = FIG_DIR / "Figure3_ALS_FAERS_Safety_and_DDI_Forest.png"
    fig.savefig(out_fp, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  Saved {out_fp.name}")


# ==============================================================================
# FIGURE 4: RDKit Proxy Pfizer CNS MPO Space & 2D Structures
# ==============================================================================
def make_figure4():
    set_pub_style()
    df = pd.read_csv(BASE_DIR / "als_cns_chemistry.csv")
    df["TPSA"] = df["TPSA_A2"].astype(float)
    df["cLogP"] = df["Crippen_cLogP"].astype(float)
    df["MPO"] = df["proxy_CNS_MPO"].astype(float)

    fig = plt.figure(figsize=(12.6, 8.9), dpi=300)
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.08, 1.0], width_ratios=[1.08, 1.12], wspace=0.36, hspace=0.38)

    # Panel A (top left): TPSA vs Crippen cLogP CNS chemical space
    axA = fig.add_subplot(gs[0, 0])
    # Shaded Pfizer CNS optimal zone: TPSA 40-90 Å², cLogP <= 4.0
    rect = mpatches.Rectangle((40.0, -0.2), 50.0, 4.2, facecolor="#dcfce7", edgecolor="#16a34a", linestyle="--", linewidth=1.0, alpha=0.55, zorder=0)
    axA.add_patch(rect)
    axA.text(65.0, 0.05, "Pfizer CNS Zone\n(TPSA 40–90 Å²,\ncLogP ≤ 4.0)", ha="center", va="bottom", fontsize=6.1, color="#15803d", fontweight="bold", zorder=2)

    clin = df[df["category"] == "Clinical_Benchmark"]
    hyp_ox = df[df["compound"].str.startswith("ALS-OX")]
    hyp_gl = df[df["compound"].str.startswith("ALS-GLU")]

    axA.scatter(clin["TPSA"], clin["cLogP"], s=58, marker="o", color="#475569", edgecolor="#0f172a", linewidth=0.7, label="Clinical ALS Benchmarks (n=8)", zorder=3)
    # Highlight Edaravone & Riluzole distinctly (Riluzole at high zorder=7 so it sits cleanly above GLU-1/2!)
    eda = df[df["compound"] == "Edaravone"].iloc[0]
    ril = df[df["compound"] == "Riluzole"].iloc[0]
    axA.scatter([eda["TPSA"]], [eda["cLogP"]], s=84, marker="o", color="#dc2626", edgecolor="#0f172a", linewidth=0.9, label=f"Edaravone (MPO {float(eda['MPO']):.2f}; ADORE neg.)", zorder=6)
    axA.scatter([ril["TPSA"]], [ril["cLogP"]], s=72, marker="s", color="#1d4ed8", edgecolor="#0f172a", linewidth=0.9, label=f"Riluzole (MPO {float(ril['MPO']):.2f}; CYP1A2 SoC)", zorder=7)
    axA.scatter(hyp_ox["TPSA"], hyp_ox["cLogP"], s=66, marker="^", color="#d97706", edgecolor="#0f172a", linewidth=0.8, label="ALS-OX-1..3 (2D Hypotheses)", zorder=5)
    axA.scatter(hyp_gl["TPSA"], hyp_gl["cLogP"], s=58, marker="D", color="#0f766e", edgecolor="#0f172a", linewidth=0.8, label="ALS-GLU-1..3 (2D Hypotheses)", zorder=5)

    # Non-overlapping absolute label target positions (Edaravone & Ebselen cleanly rerouted clear of all leader lines!)
    tudca_mpo = float(df[df["compound"] == "Taurursodiol (TUDCA)"].iloc[0]["MPO"])
    lbl_abs = {
        "Edaravone":            (21.5, 0.22, f"Edaravone\n(MPO {float(eda['MPO']):.2f})"),
        "Riluzole":             (68.0, 3.18, "Riluzole"),
        "Troriluzole":          (105.0, 1.15, "Troriluzole\n(prodrug)"),
        "Ebselen":              (11.0, 1.32, "Ebselen (Se*)"),
        "Masitinib":            (54.0, 5.20, "Masitinib"),
        "Taurursodiol (TUDCA)": (104.0, 3.82, f"TUDCA\n(MPO {tudca_mpo:.2f})"),
        "4-Phenylbutyric acid": (14.0, 3.25, "4-PBA"),
        "Pridopidine":          (14.0, 4.30, "Pridopidine"),
        "ALS-OX-1":             (72.0, 0.90, "OX-1"),
        "ALS-OX-2":             (43.0, 2.18, "OX-2"),
        "ALS-OX-3":             (73.5, 1.55, "OX-3"),
        "ALS-GLU-1":            (54.0, 3.68, "GLU-1"),
        "ALS-GLU-2":            (69.5, 2.65, "GLU-2"),
        "ALS-GLU-3":            (74.5, 2.12, "GLU-3"),
    }
    for _, r in df.iterrows():
        nm = r["compound"]
        tx, ty, txt = lbl_abs[nm]
        axA.annotate(
            txt, xy=(r["TPSA"], r["cLogP"]), xytext=(tx, ty),
            fontsize=6.4, color="#0f172a", fontweight="bold" if nm in ("Edaravone", "Riluzole") else "normal",
            zorder=8,
            bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.88),
            arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.65, shrinkA=1, shrinkB=3),
        )

    axA.set_xlim(10, 144)
    axA.set_ylim(-0.2, 6.05)
    axA.set_xlabel("Topological Polar Surface Area TPSA (Å²)", fontsize=8.0, fontweight="bold")
    axA.set_ylabel("RDKit Crippen cLogP", fontsize=8.0, fontweight="bold")
    axA.grid(linestyle="--", alpha=0.3, zorder=0)
    axA.spines["top"].set_visible(False)
    axA.spines["right"].set_visible(False)
    axA.legend(loc="upper right", fontsize=5.9, markerscale=0.62, labelspacing=0.65, handletextpad=0.5, frameon=True, facecolor="white", edgecolor="#e2e8f0")
    axA.set_title("A. ALS Clinical Benchmarks & 2D Hypotheses in CNS Chemical Space", fontsize=8.8, fontweight="bold", loc="left", pad=6)

    # Panel B (top right): Stacked 6-component proxy Pfizer CNS MPO breakdown (exact Wager 2010 Table 1 0.5/3.5 HBD)
    axB = fig.add_subplot(gs[0, 1])
    y = np.arange(len(df))
    comp_cols = [
        ("mpo_mw",    "MW",     "#1d4ed8"),
        ("mpo_clogp", "cLogP",  "#0284c7"),
        ("mpo_clogd", "cLogD*", "#0f766e"),
        ("mpo_tpsa",  "TPSA",   "#16a34a"),
        ("mpo_hbd",   "HBD",    "#d97706"),
        ("mpo_pka",   "pKa*",   "#7c3aed"),
    ]
    left = np.zeros(len(df))
    for col_k, lbl, c_hex in comp_cols:
        vals = df[col_k].astype(float).values
        axB.barh(y, vals, left=left, height=0.68, color=c_hex, edgecolor="white", linewidth=0.35, label=lbl, zorder=3)
        left += vals

    # Place x=4.0 threshold line at zorder=2 (BEHIND bars & opaque white-boxed labels so it never cuts text!)
    axB.axvline(4.0, color="#dc2626", linestyle="--", linewidth=1.0, zorder=2)
    for yi, (_, r) in enumerate(df.iterrows()):
        mpo_v = float(r["proxy_CNS_MPO"])
        brenk = int(r["Brenk_count"])
        badge = f" [Brenk={brenk}]" if brenk > 0 else ""
        axB.text(
            mpo_v + 0.09, yi, f"{mpo_v:.2f}{badge}", va="center", ha="left", fontsize=6.6,
            fontweight="bold", color="#b91c1c" if brenk > 0 else "#0f172a", zorder=6,
            bbox=dict(boxstyle="square,pad=0.10", facecolor="white", edgecolor="none", alpha=0.96),
        )

    axB.set_yticks(y)
    axB.set_yticklabels(df["compound"].tolist(), fontsize=7.2)
    axB.invert_yaxis()
    axB.set_xlim(0, 7.25)
    axB.set_xticks([0, 1, 2, 3, 4, 5, 6])
    axB.spines["bottom"].set_bounds(0, 6)
    axB.set_xlabel("Proxy Pfizer 6-Component CNS MPO Score (0–6 scale; Wager 0.5/3.5 HBD)", fontsize=7.6, fontweight="bold")
    axB.grid(axis="x", linestyle="--", alpha=0.35, zorder=0)
    axB.spines["top"].set_visible(False)
    axB.spines["right"].set_visible(False)
    axB.legend(loc="upper center", bbox_to_anchor=(0.48, -0.16), ncol=6, fontsize=6.2, frameon=True, facecolor="white", edgecolor="#e2e8f0")
    axB.set_title("B. Component-Wise Proxy CNS MPO & Brenk Structural Alert Audit", fontsize=8.8, fontweight="bold", loc="left", pad=6)

    # Panel C (bottom, spanning both columns): Crisp RDKit rdCoordGen 2x4 2D Structure Grid
    axC = fig.add_subplot(gs[1, :])
    grid_names = ["Edaravone", "ALS-OX-1", "ALS-OX-2", "ALS-OX-3", "Riluzole", "ALS-GLU-1", "ALS-GLU-2", "ALS-GLU-3"]
    df_lu = df.set_index("compound")
    mols = []
    legends = []
    for nm in grid_names:
        r = df_lu.loc[nm]
        m = Chem.MolFromSmiles(str(r["canonical_isomeric_smiles"]))
        rdCoordGen.AddCoords(m)
        mols.append(m)
        tag = "(Clinical)" if nm in ("Edaravone", "Riluzole") else "(2D Hyp.)"
        legends.append(f"{nm} {tag}\nMW {float(r['MW']):.1f} | cLogP {float(r['Crippen_cLogP']):.2f} | MPO {float(r['proxy_CNS_MPO']):.2f}")

    dopts = Draw.MolDrawOptions()
    dopts.legendFontSize = 19
    dopts.legendFraction = 0.22
    img = Draw.MolsToGridImage(
        mols, molsPerRow=4, subImgSize=(450, 270), legends=legends,
        useSVG=False, returnPNG=False, drawOptions=dopts,
    )
    axC.imshow(img)
    axC.axis("off")
    axC.set_title(
        "C. RDKit rdCoordGen 2D Structures: Edaravone & Riluzole vs. Six Zero-PAINS / Zero-Brenk 2D Ligand-Based Hypotheses",
        fontsize=9.0, fontweight="bold", loc="left", pad=6
    )

    out_fp = FIG_DIR / "Figure4_ALS_CNS_MPO_and_2D_Structures.png"
    fig.savefig(out_fp, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  Saved {out_fp.name}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="1,2,3,4", help="Comma-separated figure numbers to render")
    args = ap.parse_args()
    sel = {x.strip() for x in args.only.split(",") if x.strip()}
    print("=== Rendering Publication Figures (300 DPI, reading strictly from tracked CSVs) ===")
    if "1" in sel:
        make_figure1()
    if "2" in sel:
        make_figure2()
    if "3" in sel:
        make_figure3()
    if "4" in sel:
        make_figure4()


if __name__ == "__main__":
    main()
