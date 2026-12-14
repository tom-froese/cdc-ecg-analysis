#!/usr/bin/env python3
"""
Generate all updated & extended publication figures for the Cardiac Duty Cycle study:
  - Fig1.pdf     (3-panel aging trajectories: ΔCDC, Electrical diastole RR(1−CDC), and Heart rate vs Age)
  - Fig2.pdf     (2-panel mortality: adult age-stratum |CDC−1/e| tertiles + continuous RCS hazard curve)
  - Fig3.pdf     (4-panel main figure: HC CDC vs RTc/QTc aging dissociation & fiducial comparison)
  - SI_Fig2.pdf  (2-panel CDC-HR empirical crossing across 4 DBs + within-HR-stratum NPE mortality)
  - SI_Fig3.pdf  (2-panel RT interval (ms) & RR interval (ms) vs Age)
  - SI_Fig9.pdf  (4-panel supplementary figure: profile likelihood scan, LODO/rhythm robustness,
                  cross-sectional HC quantile dispersion, and stationary-HR hysteresis check)
  - SI_Fig10.pdf (4-panel supplementary figure: longitudinal within-individual CDC trajectories,
                  subject-fixed-effects incident shifts, and 12-lead QTc/JTc mortality comparison)

Reads directly from saved .mat/.csv outputs and results/r1_revision_receipts.json
(with CSV fallback for Fig. 2a and Fig. S2 when MATLAB .mat outputs are absent).
Invoke with:
  python code/visualization/build_r1_figures.py
"""

from __future__ import annotations

import json
import math
import os
import shutil
import sys
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm

REPO_ROOT = Path(__file__).resolve().parents[2]
RESULTS_DIR = REPO_ROOT / "results"
FIG_OUT_DIR = RESULTS_DIR / "figures"
_ENV_LATEX_DIR = os.environ.get("CDC_LATEX_FIG_DIR", "").strip()
LATEX_FIG_DIR = Path(_ENV_LATEX_DIR) if _ENV_LATEX_DIR else None


def save_pub_pdf(fig: plt.Figure, out_pdf_name: str, mirror_pdf_name: str, out_png_name: str) -> None:
    FIG_OUT_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_OUT_DIR / out_pdf_name, format="pdf", dpi=300, metadata={"CreationDate": None})
    if LATEX_FIG_DIR is not None and LATEX_FIG_DIR.exists():
        shutil.copyfile(FIG_OUT_DIR / out_pdf_name, LATEX_FIG_DIR / mirror_pdf_name)
    fig.savefig(FIG_OUT_DIR / out_png_name, dpi=300)

INV_E = 1.0 / math.e
ONE_THIRD = 1.0 / 3.0

COL_HC = (0.20, 0.55, 0.85)
COL_NPE = (0.25, 0.70, 0.35)
COL_PE = (0.85, 0.25, 0.20)
COL_NEAR = (0.30, 0.65, 0.40)
COL_MOD = (0.85, 0.65, 0.13)
COL_FAR = (0.80, 0.30, 0.25)
COL_PURPLE = (0.48, 0.32, 0.68)
COL_TEAL = (0.12, 0.58, 0.62)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 8,
    "axes.labelsize": 8.5,
    "axes.titlesize": 8.5,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "legend.fontsize": 6.8,
    "axes.linewidth": 0.6,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def cm_to_in(cm: float) -> float:
    return cm / 2.54


def ols_band(x: np.ndarray, y: np.ndarray, xgrid: np.ndarray):
    mask = np.isfinite(x) & np.isfinite(y)
    X = sm.add_constant(x[mask])
    res = sm.OLS(y[mask], X).fit()
    Xg = sm.add_constant(xgrid)
    pred = res.get_prediction(Xg).summary_frame(alpha=0.05)
    return pred["mean"].to_numpy(), pred["mean_ci_lower"].to_numpy(), pred["mean_ci_upper"].to_numpy(), res


# ============================================================================
# FIGURE 1: 3-PANEL AGING TRAJECTORIES (ΔCDC, ELECTRICAL DIASTOLE, HEART RATE)
# ============================================================================

def load_aging_cohort(receipts: dict) -> pd.DataFrame:
    """Reuse the analysis filters and measured RT medians for Figures 1 and S3."""
    sys.path.insert(0, str(REPO_ROOT / "code" / "analysis"))
    try:
        from run_r1_revisions import aggregate_beats_to_subjects
    finally:
        sys.path.pop(0)
    subjects = []
    for stem, label, options in [
        ("ludb", "LUDB", {"apply_filters": False}),
        ("ptb", "PTB", {}),
        ("ptbxl", "PTB-XL", {"group_mode": "clinical", "clamp_age": (300, 90)}),
        ("fantasia", "Fantasia", {"group_mode": "healthy_only"}),
        ("autonomic_aging", "AutonomicAging", {"group_mode": "healthy_only"}),
    ]:
        beats = pd.read_csv(REPO_ROOT / "data" / "preprocessed" / f"{stem}_beats.csv")
        cohort, _ = aggregate_beats_to_subjects(beats, label, **options)
        subjects.append(cohort[["Group", "Age", "CDC", "RT_ms", "RR_ms", "HR", "Dias_ms"]])
    df = pd.concat(subjects, ignore_index=True)
    df["delta_CDC"] = df["CDC"] - INV_E
    # Stop if either figure would plot slopes different from the manuscript's.
    trajectories = receipts["ws0_and_ws3_aging_lmm"]["ols_group_trajectories"]
    for group, rows in df.groupby("Group"):
        for metric in ("CDC", "RT_ms", "RR_ms", "HR", "Dias_ms"):
            fit = trajectories[group][metric]
            slope = np.polyfit(rows["Age"], rows[metric], 1)[0]
            if len(rows) != fit["n"] or not np.isclose(slope, fit["slope_per_yr"], atol=1e-10):
                raise ValueError(f"Age regression mismatch for {group} {metric}")
    return df


def build_fig1(receipts: dict, df: pd.DataFrame) -> None:
    estimates = receipts["ws0_and_ws3_aging_lmm"]["group_distributions"]
    fig_w, fig_h = cm_to_in(18.3), cm_to_in(9.1)
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(fig_w, fig_h))

    groups = [
        ("HealthyControl", "Healthy Control", COL_HC, 0.20),
        ("NonPathECG", "Patients (non-path. ECG)", COL_NPE, 0.07),
        ("PathECG", "Patients (pathological ECG)", COL_PE, 0.07),
    ]

    # Back-to-front scatter so HC blue is visible on top
    for g_code, _, col, a_dot in reversed(groups):
        sub = df[df["Group"] == g_code]
        ax1.scatter(sub["Age"], sub["delta_CDC"], s=4, color=col, alpha=a_dot, edgecolors="none", rasterized=True, zorder=2)
        ax2.scatter(sub["Age"], sub["Dias_ms"], s=4, color=col, alpha=a_dot, edgecolors="none", rasterized=True, zorder=2)
        ax3.scatter(sub["Age"], sub["HR"], s=4, color=col, alpha=a_dot, edgecolors="none", rasterized=True, zorder=2)

    ax1.axhline(0.0, color="black", linestyle="--", linewidth=1.0, zorder=3)
    ax1.text(93.0, -0.008, "1/e", fontsize=7, ha="right", va="top")

    for g_code, g_disp, col, _ in groups:
        sub = df[df["Group"] == g_code]
        n_g = len(sub)
        xgrid = np.linspace(sub["Age"].min(), sub["Age"].max(), 300)
        est = estimates[f"{g_code}_{n_g}"]
        m_val, lo_val, hi_val = est["mode"], est["ci_lo"], est["ci_hi"]
        lbl_a = f"{g_disp} (n={n_g:,})\nMode {m_val:.3f} [{lo_val:.3f}, {hi_val:.3f}]"
        dark_col = tuple(c * 0.78 for c in col)

        ym1, ylo1, yhi1, _ = ols_band(sub["Age"].to_numpy(), sub["delta_CDC"].to_numpy(), xgrid)
        ax1.fill_between(xgrid, ylo1, yhi1, color=col, alpha=0.14, edgecolor="none", zorder=3)
        ax1.plot(xgrid, ym1, color=dark_col, linewidth=1.9, label=lbl_a, zorder=4)

        ym2, ylo2, yhi2, _ = ols_band(sub["Age"].to_numpy(), sub["Dias_ms"].to_numpy(), xgrid)
        ax2.fill_between(xgrid, ylo2, yhi2, color=col, alpha=0.14, edgecolor="none", zorder=3)
        ax2.plot(xgrid, ym2, color=dark_col, linewidth=1.9, zorder=4)

        ym3, ylo3, yhi3, _ = ols_band(sub["Age"].to_numpy(), sub["HR"].to_numpy(), xgrid)
        ax3.fill_between(xgrid, ylo3, yhi3, color=col, alpha=0.14, edgecolor="none", zorder=3)
        ax3.plot(xgrid, ym3, color=dark_col, linewidth=1.9, zorder=4)

    # Include every point, with the legend outside the data area.
    for panel, letter, label in [
        (ax1, "a", "ΔCDC from 1/e"),
        (ax2, "b", "Electrical diastole, RR(1 − CDC) (ms)"),
        (ax3, "c", "Heart rate (bpm)"),
    ]:
        panel.margins(y=0.045)
        panel.set_xlim(0, 95)
        panel.set_xlabel("Age (years)")
        panel.set_ylabel(label)
        panel.text(-0.19, 1.08, letter, transform=panel.transAxes, fontsize=11, fontweight="bold", va="top")
    fig.legend(*ax1.get_legend_handles_labels(), loc="upper center", ncol=3, frameon=False,
               bbox_to_anchor=(0.52, 1.0), fontsize=7.2, columnspacing=1.6, handlelength=1.6)
    fig.subplots_adjust(left=0.090, right=0.988, bottom=0.16, top=0.79, wspace=0.39)
    save_pub_pdf(fig, "Fig1_cdc_aging.pdf", "Fig1.pdf", "Fig1_cdc_aging.png")
    plt.close(fig)
    print("  Saved Fig1.pdf")


# ============================================================================
# FIGURE 2: 2-PANEL MORTALITY (PANEL A: AGE TERTILES; PANEL B: CONTINUOUS RCS)
# ============================================================================

_CODE15_MORT_CACHE: pd.DataFrame | None = None


def _load_code15_mortality_subjects() -> pd.DataFrame:
    """Replicate MATLAB CODE-15% subject aggregation when .mat outputs are absent."""
    global _CODE15_MORT_CACHE
    if _CODE15_MORT_CACHE is not None:
        return _CODE15_MORT_CACHE
    beats = pd.read_csv(
        REPO_ROOT / "data" / "preprocessed" / "code15_beats.csv",
        usecols=[
            "unique_subject_id", "record_id", "fs", "r_sample",
            "t_end_sample", "next_r_sample", "age", "source_subset",
        ],
    )
    fs_col = beats["fs"].to_numpy(dtype=float)
    r_s = beats["r_sample"].to_numpy(dtype=float)
    te_s = beats["t_end_sample"].to_numpy(dtype=float)
    nr_s = beats["next_r_sample"].to_numpy(dtype=float)
    rt_s = (te_s - r_s) / fs_col
    rr_s = (nr_s - r_s) / fs_col
    cdc_s = rt_s / rr_s
    valid = (
        (rr_s > 0.3) & (rr_s < 3.0)
        & (rt_s > 0.15) & (rt_s < 0.6)
        & (rt_s < rr_s) & (cdc_s > 0.0) & (cdc_s < 1.0)
    )
    b = beats.loc[valid].copy()
    fs0 = float(b["fs"].iloc[0])
    rt_ms = (b["t_end_sample"].to_numpy(dtype=float) - b["r_sample"].to_numpy(dtype=float)) / fs0 * 1000.0
    rr_ms = (b["next_r_sample"].to_numpy(dtype=float) - b["r_sample"].to_numpy(dtype=float)) / fs0 * 1000.0
    b["beat_cdc"] = rt_ms / rr_ms
    b["rr_ms"] = rr_ms
    b["is_normal"] = (b["source_subset"] == "normal").astype(int)

    g = b.groupby("unique_subject_id", sort=False)
    subj = pd.DataFrame({
        "CDC": g["beat_cdc"].median(),
        "HR": 60000.0 / g["rr_ms"].median(),
        "Age": g["age"].first().astype(float),
        "n_total": g["is_normal"].count(),
        "n_norm": g["is_normal"].sum(),
    }).reset_index()
    subj["is_npe"] = subj["n_total"] == subj["n_norm"]
    subj["pid"] = subj["unique_subject_id"].str.removeprefix("CODE15_").astype(int)

    exams = pd.read_csv(
        REPO_ROOT / "data" / "preprocessed" / "code15_exams.csv",
        usecols=["exam_id", "patient_id", "death", "timey"],
    )
    exams["pid"] = pd.to_numeric(exams["patient_id"], errors="coerce")
    exams["eid"] = pd.to_numeric(exams["exam_id"], errors="coerce")
    exams = exams.sort_values(["pid", "eid"], ascending=[True, True]).drop_duplicates("pid", keep="first")

    merged = subj.merge(exams[["pid", "death", "timey"]], on="pid", how="inner")
    death_str = merged["death"].astype(str).str.lower()
    merged["Deceased"] = (death_str == "true") | (death_str == "1") | (death_str == "1.0")
    merged["FollowUp_yrs"] = pd.to_numeric(merged["timey"], errors="coerce")
    valid_m = (
        merged["FollowUp_yrs"].notna() & (merged["FollowUp_yrs"] > 0)
        & merged["CDC"].notna() & merged["Age"].notna()
        & (merged["Age"] > 0) & merged["HR"].notna()
    )
    data = merged.loc[valid_m].copy()
    data["CDC_dev"] = np.abs(data["CDC"] - INV_E)
    _CODE15_MORT_CACHE = data
    return data


def _load_age_tertile_mortality():
    mat_path = RESULTS_DIR / "age_stratified_mortality_results.mat"
    if mat_path.is_file():
        with h5py.File(mat_path, "r") as f:
            return (
                np.array(f["tertile/mort_rate"]).T,
                np.array(f["tertile/mort_n"]).T,
                np.array(f["tertile/mort_d"]).T,
            )
    data = _load_code15_mortality_subjects()
    age_edges = [18.0, 40.0, 50.0, 60.0, 70.0, 80.0, np.inf]
    mort_rate = np.zeros((6, 3), dtype=float)
    mort_n = np.zeros((6, 3), dtype=float)
    mort_d = np.zeros((6, 3), dtype=float)
    for ai in range(6):
        sub = data[(data["Age"] >= age_edges[ai]) & (data["Age"] < age_edges[ai + 1])]
        dev = sub["CDC_dev"].to_numpy()
        dec = sub["Deceased"].to_numpy(dtype=float)
        q33, q67 = np.quantile(dev, [1.0 / 3.0, 2.0 / 3.0], method="hazen")
        t = np.ones(len(dev), dtype=int)
        t[dev >= q33] = 2
        t[dev >= q67] = 3
        for ti in (1, 2, 3):
            m = t == ti
            mort_n[ai, ti - 1] = float(np.sum(m))
            mort_d[ai, ti - 1] = float(np.sum(dec[m]))
            mort_rate[ai, ti - 1] = float(np.mean(dec[m]))
    return mort_rate, mort_n, mort_d


def build_fig2(receipts: dict) -> None:
    fig_w, fig_h = cm_to_in(18.3), cm_to_in(8.2)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(fig_w, fig_h), gridspec_kw={"width_ratios": [1.06, 1.0]})

    age_labels = ["18–39", "40–49", "50–59", "60–69", "70–79", "80+"]
    mort_rate, mort_n, mort_d = _load_age_tertile_mortality()

    x_pos = np.arange(len(age_labels))
    width = 0.25
    tert_cols = [COL_NEAR, COL_MOD, COL_FAR]
    tert_names = ["Nearest third to 1/e", "Middle third", "Farthest third from 1/e"]

    for di in range(3):
        rates_pct = mort_rate[:, di] * 100.0
        ns = mort_n[:, di]
        se_pct = np.sqrt(mort_rate[:, di] * (1.0 - mort_rate[:, di]) / np.maximum(ns, 1.0)) * 100.0
        offs = x_pos + (di - 1) * width
        ax1.bar(offs, rates_pct, width=width * 0.92, color=tert_cols[di], edgecolor="black", linewidth=0.45, label=tert_names[di], zorder=3)
        ax1.errorbar(offs, rates_pct, yerr=1.96 * se_pct, fmt="none", ecolor="black", elinewidth=0.6, capsize=2.0, zorder=4)

    for ai in range(len(age_labels)):
        fold = mort_rate[ai, 2] / mort_rate[ai, 0]
        p_top = mort_rate[ai, 2]
        se_top = math.sqrt(p_top * (1.0 - p_top) / max(mort_n[ai, 2], 1.0))
        y_top = (p_top + 1.96 * se_top) * 100.0
        ax1.text(x_pos[ai], y_top + 0.55, f"{fold:.1f}×", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color=(0.45, 0.1, 0.1))
        n_bin = int(np.sum(mort_n[ai, :]))
        ax1.text(x_pos[ai], -0.85, f"n={n_bin:,}", ha="center", va="top", fontsize=5.9, color=(0.35, 0.35, 0.35))

    ax1.set_xticks(x_pos)
    ax1.set_xticklabels(age_labels)
    ax1.set_xlabel(f"Age (years), {int(mort_n.sum()):,} adults, {int(mort_d.sum()):,} deaths", fontsize=7.7)
    ax1.set_ylabel("All-cause mortality (%)")
    ax1.set_ylim(-2.1, 22.8)
    ax1.legend(loc="upper left", frameon=False, handlelength=1.2)
    ax1.text(0.97, 0.95, "CMH p < 0.001", transform=ax1.transAxes, ha="right", va="top", fontsize=7.1, fontweight="bold",
             bbox=dict(boxstyle="square,pad=0.25", facecolor="white", edgecolor=(0.6, 0.6, 0.6), linewidth=0.5))
    ax1.text(-0.14, 1.06, "a", transform=ax1.transAxes, fontsize=11, fontweight="bold", va="top")

    # Panel b: Continuous fully-adjusted restricted-cubic-spline hazard curve vs CDC
    sp = pd.read_csv(RESULTS_DIR / "r1_mortality_spline_curve.csv")
    sp_sub = sp[(sp["CDC"] >= 0.27) & (sp["CDC"] <= 0.58)].copy()

    ax2.fill_between(sp_sub["CDC"], sp_sub["CI_lo"], sp_sub["CI_hi"], color=COL_PE, alpha=0.16, edgecolor="none", zorder=2)
    ax2.plot(sp_sub["CDC"], sp_sub["HR_vs_1e"], color=(0.70, 0.16, 0.14), linewidth=1.9, label="Adjusted spline HR (95% CI)", zorder=3)
    ax2.axhline(1.0, color="gray", linestyle=":", linewidth=0.8, zorder=1)
    ax2.axvline(INV_E, color="black", linestyle="--", linewidth=1.1, zorder=2)
    ax2.axvline(ONE_THIRD, color=COL_PURPLE, linestyle="-.", linewidth=0.9, alpha=0.85, zorder=2)

    cal = receipts["ws1_and_ws5_mortality"]["ws1_reference_constant_calibration"]
    x_asym = cal["asymmetric_hinge_with_saturation_best_M3"]["x_hat"]
    ci_asym = cal["asymmetric_hinge_with_saturation_best_M3"]["wilks_95ci"]
    nadir_rcs = cal["restricted_cubic_spline_M3"]["nadir_cdc"]

    ax2.axvspan(ci_asym[0], ci_asym[1], ymin=0.0, ymax=0.11, color=COL_HC, alpha=0.30, zorder=2)
    ax2.plot([x_asym], [0.83], marker="^", markersize=5.5, color=COL_HC, markeredgecolor="black", markeredgewidth=0.5, zorder=5)

    ax2.text(INV_E + 0.004, 2.18, "1/e (0.368)", fontsize=7.0, fontweight="bold", ha="left", va="top")
    ax2.text(ONE_THIRD - 0.004, 2.18, "1/3\n(0.333)", fontsize=6.6, color=COL_PURPLE, ha="right", va="top")
    ax2.text(
        0.573, 0.80,
        f"Spline nadir {nadir_rcs:.3f}\n"
        f"Free slope change at 0.51\n"
        f"Hinge {x_asym:.3f} [{ci_asym[0]:.3f}, {ci_asym[1]:.3f}]",
        fontsize=6.7, ha="right", va="bottom",
        bbox=dict(boxstyle="square,pad=0.26", facecolor="white", edgecolor=(0.75, 0.75, 0.75), linewidth=0.5),
    )

    ax2.set_xlim(0.27, 0.58)
    ax2.set_ylim(0.75, 2.65)
    ax2.set_xlabel("Cardiac duty cycle, CDC = RT/RR")
    ax2.set_ylabel("Adjusted hazard ratio (ref: CDC = 1/e)")
    ax2.legend(loc="upper right", frameon=False, handlelength=1.4)
    ax2.text(-0.14, 1.06, "b", transform=ax2.transAxes, fontsize=11, fontweight="bold", va="top")

    fig.subplots_adjust(left=0.072, right=0.985, bottom=0.18, top=0.91, wspace=0.25)
    save_pub_pdf(fig, "Fig2_mortality_tertiles.pdf", "Fig2.pdf", "Fig2_mortality_tertiles.png")
    plt.close(fig)
    print("  Saved Fig2.pdf")


# ============================================================================
# FIGURE 3 (NEW MAIN FIGURE): HC CDC vs RTc/QTc AGING DISSOCIATION & FIDUCIALS
# ============================================================================

def build_fig3(receipts: dict) -> None:
    hc = pd.read_csv(RESULTS_DIR / "r1_hc_comparators.csv")
    fid = pd.read_csv(RESULTS_DIR / "r1_fiducial_qt_jt_subjects.csv")
    slp = receipts["ws2_hc_and_fiducial_comparators"]["hc_1177_age_slopes"]
    tost = receipts["ws2_hc_and_fiducial_comparators"]["hc_1177_cdc_tost_equivalence"]["bound_0.002_per_dec"]

    fig_w, fig_h = cm_to_in(18.3), cm_to_in(13.4)
    fig = plt.figure(figsize=(fig_w, fig_h))
    # Explicit collision-free bounding boxes [left, bottom, width, height]
    ax_a = fig.add_axes([0.080, 0.565, 0.385, 0.375])
    ax_b = fig.add_axes([0.575, 0.565, 0.395, 0.375])
    ax_c = fig.add_axes([0.080, 0.095, 0.345, 0.375])
    ax_d = fig.add_axes([0.620, 0.095, 0.350, 0.375])

    xgrid = np.linspace(hc["Age"].min(), hc["Age"].max(), 200)

    # --- Panel a: CDC = RT/RR across age in Healthy Controls (n = 1,177) ---
    ax_a.scatter(hc["Age"], hc["CDC"], s=8, color=COL_HC, alpha=0.22, edgecolors="none", rasterized=True, zorder=2)
    ym, ylo, yhi, _ = ols_band(hc["Age"].to_numpy(), hc["CDC"].to_numpy(), xgrid)
    ax_a.fill_between(xgrid, ylo, yhi, color=COL_HC, alpha=0.18, edgecolor="none", zorder=3)
    ax_a.plot(xgrid, ym, color=(0.12, 0.38, 0.65), linewidth=2.0,
              label=f"Observed CDC ({slp['CDC']['slope_per_dec']:+.4f}/dec, p = {slp['CDC']['p_value']:.2f})", zorder=4)
    ax_a.axhline(INV_E, color="black", linestyle="--", linewidth=1.1, zorder=3)
    ax_a.axhline(ONE_THIRD, color=COL_PURPLE, linestyle="-.", linewidth=0.9, alpha=0.85, zorder=3)
    ax_a.text(91.0, INV_E - 0.004, "1/e (0.368)", ha="right", va="top", fontsize=6.8, fontweight="bold")
    ax_a.text(91.0, ONE_THIRD - 0.004, "1/3 (0.333)", ha="right", va="top", fontsize=6.5, color=COL_PURPLE)
    ax_a.text(
        0.03, 0.95,
        f"Healthy controls (n = {len(hc):,}, 4 databases)\n"
        f"90% CI: [{tost['ci90_lo_per_dec']:+.4f}, {tost['ci90_hi_per_dec']:+.4f}]/dec\n"
        f"TOST (±0.002/dec): p = {tost['p_tost']:.3g}",
        transform=ax_a.transAxes, ha="left", va="top", fontsize=6.4,
        bbox=dict(boxstyle="square,pad=0.25", facecolor="white", edgecolor=(0.75, 0.75, 0.75), linewidth=0.5),
    )
    ax_a.set_xlim(8, 93)
    ax_a.set_ylim(0.18, 0.72)
    ax_a.set_xlabel("Age (years)")
    ax_a.set_ylabel("Cardiac duty cycle, CDC = RT/RR")
    ax_a.legend(loc="lower left", frameon=False)
    ax_a.text(-0.15, 1.07, "a", transform=ax_a.transAxes, fontsize=11, fontweight="bold", va="top")

    # --- Panel b: Rate-corrected RTc-Bazett & RTc-Fridericia on exact same n = 1,177 HC ---
    ax_b.scatter(hc["Age"], hc["RTc_Bazett"], s=7, color=COL_PE, alpha=0.16, edgecolors="none", rasterized=True, zorder=2)
    ax_b.scatter(hc["Age"], hc["RTc_Frid"], s=7, color=COL_TEAL, alpha=0.16, edgecolors="none", rasterized=True, zorder=2)

    ym_b, ylo_b, yhi_b, _ = ols_band(hc["Age"].to_numpy(), hc["RTc_Bazett"].to_numpy(), xgrid)
    ym_f, ylo_f, yhi_f, _ = ols_band(hc["Age"].to_numpy(), hc["RTc_Frid"].to_numpy(), xgrid)
    ax_b.fill_between(xgrid, ylo_b, yhi_b, color=COL_PE, alpha=0.15, edgecolor="none", zorder=3)
    ax_b.plot(
        xgrid, ym_b, color=(0.72, 0.18, 0.15), linewidth=2.0,
        label=f"RTc-Bazett ({slp['RTc_Bazett']['slope_per_dec']:+.1f} ms/dec, p = {slp['RTc_Bazett']['p_value']:.1e})",
        zorder=4,
    )
    ax_b.fill_between(xgrid, ylo_f, yhi_f, color=COL_TEAL, alpha=0.15, edgecolor="none", zorder=3)
    ax_b.plot(
        xgrid, ym_f, color=(0.08, 0.44, 0.48), linewidth=2.0, linestyle="--",
        label=f"RTc-Fridericia ({slp['RTc_Frid']['slope_per_dec']:+.1f} ms/dec, p = {slp['RTc_Frid']['p_value']:.1e})",
        zorder=4,
    )
    ax_b.set_xlim(8, 93)
    ax_b.set_ylim(220, 560)
    ax_b.set_xlabel("Age (years)")
    ax_b.set_ylabel("Rate-corrected RTc duration (ms)")
    ax_b.legend(loc="upper left", frameon=False)
    ax_b.text(-0.15, 1.07, "b", transform=ax_b.transAxes, fontsize=11, fontweight="bold", va="top")

    # --- Panel c: R-anchored RT/RR vs Q-anchored QT/RR & J-anchored JT/RR ---
    ludb_hc = fid[(fid["Dataset"] == "LUDB") & (fid["Group"] == "HealthyControl")].dropna(subset=["CDC_RT_RR", "QT_RR", "JT_RR"])
    exp_hc = fid[(fid["Dataset"].isin(["LUDB", "PTB"])) & (fid["Group"] == "HealthyControl")].dropna(subset=["CDC_RT_RR", "QT_RR"])
    exp_pe = fid[(fid["Dataset"].isin(["LUDB", "PTB"])) & (fid["Group"] == "PathECG")].dropna(subset=["CDC_RT_RR", "QT_RR"])

    data_c = [
        ludb_hc["JT_RR"].to_numpy(),
        exp_hc["CDC_RT_RR"].to_numpy(),
        exp_hc["QT_RR"].to_numpy(),
        exp_pe["CDC_RT_RR"].to_numpy(),
        exp_pe["QT_RR"].to_numpy(),
    ]
    labels_c = [
        f"HC JT/RR\n(n={len(ludb_hc)})",
        f"HC RT/RR\n(n={len(exp_hc)})",
        f"HC QT/RR\n(n={len(exp_hc)})",
        f"PE RT/RR\n(n={len(exp_pe)})",
        f"PE QT/RR\n(n={len(exp_pe)})",
    ]
    cols_c = [COL_TEAL, COL_HC, (0.35, 0.45, 0.78), COL_PE, (0.65, 0.22, 0.35)]
    pos_c = np.arange(1, len(data_c) + 1)

    bp = ax_c.boxplot(data_c, positions=pos_c, widths=0.46, patch_artist=True, showfliers=False,
                      medianprops=dict(color="black", linewidth=1.4),
                      boxprops=dict(linewidth=0.6), whiskerprops=dict(linewidth=0.6), capprops=dict(linewidth=0.6))
    for patch, c in zip(bp["boxes"], cols_c):
        patch.set_facecolor((*c, 0.55))
        patch.set_edgecolor("black")

    rng = np.random.default_rng(7)
    for idx_box, (arr, c) in enumerate(zip(data_c, cols_c), start=1):
        jit = rng.uniform(-0.13, 0.13, size=len(arr))
        ax_c.scatter(np.full(len(arr), idx_box) + jit, arr, s=4.5, color=c, alpha=0.35, edgecolors="none", zorder=3)

    ax_c.axhline(INV_E, color="black", linestyle="--", linewidth=1.1, zorder=2)
    ax_c.text(0.54, INV_E + 0.005, "1/e", fontsize=7.0, fontweight="bold", ha="left", va="bottom")
    qr_med = float(exp_hc["QR_ms"].median())
    xl = fid.loc[fid["Dataset"] == "PTB-XL", "QR_ms"].dropna()
    ax_c.text(
        0.03, 0.95,
        f"Median QR\nLUDB + PTB HC  {qr_med:.0f} ms\nPTB-XL  {xl.median():.0f} ms",
        transform=ax_c.transAxes, ha="left", va="top", fontsize=6.2,
        bbox=dict(boxstyle="square,pad=0.24", facecolor="white", edgecolor=(0.75, 0.75, 0.75), linewidth=0.5),
    )
    ax_c.set_xticks(pos_c)
    ax_c.set_xticklabels(labels_c, fontsize=6.4)
    ax_c.set_ylim(0.18, 0.72)
    ax_c.set_ylabel("Cycle fraction (interval / RR)")
    ax_c.text(-0.16, 1.07, "c", transform=ax_c.transAxes, fontsize=11, fontweight="bold", va="top")

    # --- Panel d: Forest plot of normalized age slopes (% of HC median per decade) ---
    forest_items = [
        ("RT duration (ms)", "RT_ms", COL_TEAL),
        ("RR interval (ms)", "RR_ms", COL_TEAL),
        ("Electrical diastole (ms)", "Dias_ms", COL_TEAL),
        ("RTc-Bazett (ms)", "RTc_Bazett", COL_PE),
        ("RTc-Fridericia (ms)", "RTc_Frid", COL_PE),
        ("RTc-Framingham (ms)", "RTc_Fram", COL_PE),
        ("RTc-Hodges (ms)", "RTc_Hodges", COL_PE),
        ("RT / median HC RR", "CDC_fixed_median_RR", COL_MOD),
        ("Observed CDC (RT/RR)", "CDC", COL_HC),
    ]
    y_idx = np.arange(len(forest_items))[::-1]
    ax_d.axvline(0.0, color="black", linestyle="--", linewidth=0.9, zorder=1)
    for yi, (lbl, key, col) in zip(y_idx, forest_items):
        st = slp[key]
        est = st["pct_of_median_per_dec"]
        lo = st["pct_ci_lo_per_dec"]
        hi = st["pct_ci_hi_per_dec"]
        ax_d.errorbar([est], [yi], xerr=[[est - lo], [hi - est]], fmt="o", color=col,
                      markerfacecolor=col, markeredgecolor="black", markeredgewidth=0.5,
                      markersize=5.2, elinewidth=1.3, capsize=2.5, zorder=3)
        ax_d.text(hi + 0.07, yi, f"{est:+.2f}%", va="center", ha="left", fontsize=6.4, color="black")

    ax_d.set_yticks(y_idx)
    ax_d.set_yticklabels([it[0] for it in forest_items], fontsize=6.8)
    ax_d.set_xlim(-0.85, 2.55)
    ax_d.set_xlabel("Age slope (% of healthy median / decade)")
    ax_d.text(-0.42, 1.07, "d", transform=ax_d.transAxes, fontsize=11, fontweight="bold", va="top")

    save_pub_pdf(fig, "Fig3_qtc_dissociation.pdf", "Fig3.pdf", "Fig3_qtc_dissociation.png")
    plt.close(fig)
    print("  Saved Fig3.pdf")


# ============================================================================
# SI FIGURE 2: EMPIRICAL CDC-HR CROSSING (4 DBs) & WITHIN-HR NPE MORTALITY
# ============================================================================

def _load_cdc_vs_hr_summary(hc: pd.DataFrame):
    mat_path = RESULTS_DIR / "cdc_vs_hr_results.mat"
    if mat_path.is_file():
        with h5py.File(mat_path, "r") as f:
            return (
                float(f["healthy/hr_opt"][()][0, 0]),
                f["healthy/hr_opt_ci"][:].ravel(),
                float(f["healthy/slope"][()][0, 0]),
                float(f["healthy/intercept"][()][0, 0]),
                float(f["healthy/r2_cdc_on_hr"][()][0, 0]),
                np.array(f["code15_npe/hr_strata/mort_rate"]).T,
                np.array(f["code15_npe/hr_strata/mort_n"]).T,
                np.array(f["code15_npe/hr_strata/mort_dead"]).T,
                int(f["code15_npe/n"][()][0, 0]),
            )
    hr_v = hc["HR"].to_numpy(dtype=float)
    cdc_v = hc["CDC"].to_numpy(dtype=float)
    b_slope, b_int = np.polyfit(hr_v, cdc_v, 1)
    r2_val = float(np.corrcoef(hr_v, cdc_v)[0, 1] ** 2)
    hr_opt = float((INV_E - b_int) / b_slope)
    rng = np.random.default_rng(42)
    n_h = len(hc)
    boots = np.empty(5000, dtype=float)
    for bi in range(5000):
        idx = rng.integers(0, n_h, size=n_h)
        s_b, i_b = np.polyfit(hr_v[idx], cdc_v[idx], 1)
        boots[bi] = (INV_E - i_b) / s_b if s_b != 0 else np.nan
    boots = boots[np.isfinite(boots)]
    hr_ci = np.quantile(boots, [0.025, 0.975], method="hazen")

    data = _load_code15_mortality_subjects()
    npe = data[data["is_npe"]]
    n_npe = int(len(npe))
    dev_arr = npe["CDC_dev"].to_numpy()
    hr_arr = npe["HR"].to_numpy()
    dec_arr = npe["Deceased"].to_numpy(dtype=float)
    q_npe = np.quantile(dev_arr, [1.0 / 3.0, 2.0 / 3.0], method="hazen")
    hr_edges = [50, 55, 60, 65, 70, 75, 80, 85, 90, 95, 100]
    mort_rate = np.full((10, 3), np.nan, dtype=float)
    mort_n = np.zeros((10, 3), dtype=float)
    mort_dead = np.zeros((10, 3), dtype=float)
    t_masks = [dev_arr <= q_npe[0], (dev_arr > q_npe[0]) & (dev_arr <= q_npe[1]), dev_arr > q_npe[1]]
    for hi in range(10):
        m_hr = (hr_arr >= hr_edges[hi]) & (hr_arr < hr_edges[hi + 1])
        for ti, m_t in enumerate(t_masks):
            m = m_hr & m_t
            nc = int(np.sum(m))
            mort_n[hi, ti] = float(nc)
            if nc >= 10:
                mort_dead[hi, ti] = float(np.sum(dec_arr[m]))
                mort_rate[hi, ti] = float(np.mean(dec_arr[m]))
    return hr_opt, hr_ci, float(b_slope), float(b_int), r2_val, mort_rate, mort_n, mort_dead, n_npe


def build_si_fig2() -> None:
    hc = pd.read_csv(RESULTS_DIR / "r1_hc_comparators.csv")
    hr_opt, hr_ci, b_slope, b_int, r2_val, mort_rate, mort_n, mort_dead, n_npe = _load_cdc_vs_hr_summary(hc)

    fig_w, fig_h = cm_to_in(18.3), cm_to_in(8.4)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(fig_w, fig_h))

    # Panel a: CDC vs HR in Healthy Controls (n = 1,177, 4 databases)
    ax1.scatter(hc["HR"], hc["CDC"], s=6, color=(0.55, 0.55, 0.55), alpha=0.36, edgecolors="none", rasterized=True, zorder=1)
    hr_edges = np.arange(45, 105, 5)
    centers, means, ses, ns_b = [], [], [], []
    for lo, hi in zip(hr_edges[:-1], hr_edges[1:]):
        sub = hc[(hc["HR"] >= lo) & (hc["HR"] < hi)]["CDC"].to_numpy()
        if len(sub) >= 10:
            centers.append(0.5 * (lo + hi))
            means.append(float(np.mean(sub)))
            ses.append(float(np.std(sub, ddof=1) / math.sqrt(len(sub))))
            ns_b.append(len(sub))
    centers_arr = np.array(centers)
    means_arr = np.array(means)
    ci_arr = 1.96 * np.array(ses)

    ax1.errorbar(centers_arr, means_arr, yerr=ci_arr, fmt="o-", color=(0.14, 0.32, 0.56),
                 markerfacecolor=COL_HC, markeredgecolor=(0.10, 0.25, 0.45), markersize=5.0,
                 linewidth=1.5, capsize=3, zorder=3, label="5-bpm bin mean (95% CI)")
    xfit = np.linspace(hc["HR"].min(), hc["HR"].max(), 200)
    ax1.plot(xfit, b_int + b_slope * xfit, color=COL_HC, alpha=0.55, linewidth=1.3, zorder=2)
    ax1.axhline(INV_E, color="black", linestyle="--", linewidth=1.1, zorder=2)
    ax1.text(170.0, INV_E + 0.003, "1/e", ha="right", va="bottom", fontsize=7.0, fontweight="bold")
    ax1.plot([hr_opt], [INV_E], marker="*", markersize=10, color=(0.85, 0.22, 0.15), markeredgecolor="black", markeredgewidth=0.6, zorder=5)
    ax1.plot([hr_opt, hr_opt], [0.22, INV_E], linestyle=":", color=(0.55, 0.15, 0.15), linewidth=1.1, zorder=2)
    ax1.text(hr_opt + 5, 0.282, f"{hr_opt:.1f} bpm\n[{hr_ci[0]:.1f}, {hr_ci[1]:.1f}]",
             fontsize=7.0, fontweight="bold", color=(0.50, 0.10, 0.10), va="top")
    ax1.text(0.97, 0.05, f"R² = {r2_val:.3f}", transform=ax1.transAxes, ha="right", va="bottom", fontsize=7.0, fontweight="bold",
             bbox=dict(boxstyle="square,pad=0.22", facecolor="white", edgecolor=(0.6, 0.6, 0.6), linewidth=0.5))
    ax1.set_title(f"Healthy controls from 4 databases (n = {len(hc):,})", fontsize=8.0)
    ax1.legend(loc="upper left", frameon=False, fontsize=6.3)
    ax1.set_xlim(34, 178)
    ax1.set_ylim(0.22, 0.70)
    ax1.set_xlabel("Heart rate (bpm)")
    ax1.set_ylabel("Cardiac duty cycle, CDC = RT/RR")
    ax1.text(-0.15, 1.08, "a", transform=ax1.transAxes, fontsize=11, fontweight="bold", va="top")

    # Panel b: Within-HR-stratum mortality in CODE-15% patients with non-pathological ECG (n = 91,672)
    hr_bin_labels = [f"{e0}–{e1}" for e0, e1 in zip(range(50, 100, 5), range(55, 105, 5))]
    valid_idx = np.where(np.all(mort_dead >= 20, axis=1))[0]
    x_b = np.arange(len(valid_idx))
    width = 0.25
    t_cols = [COL_NEAR, COL_MOD, COL_FAR]
    t_names = ["Nearest third to 1/e", "Middle third", "Farthest third"]

    for ti in range(3):
        rp = mort_rate[valid_idx, ti] * 100.0
        nn = mort_n[valid_idx, ti]
        sep = np.sqrt(mort_rate[valid_idx, ti] * (1.0 - mort_rate[valid_idx, ti]) / np.maximum(nn, 1.0)) * 100.0
        offs = x_b + (ti - 1) * width
        ax2.bar(offs, rp, width=width * 0.92, color=t_cols[ti], edgecolor="black", linewidth=0.45, label=t_names[ti], zorder=3)
        ax2.errorbar(offs, rp, yerr=1.96 * sep, fmt="none", ecolor="black", elinewidth=0.6, capsize=2.0, zorder=4)

    for bi, hi in enumerate(valid_idx):
        fold = mort_rate[hi, 2] / mort_rate[hi, 0]
        p_m = np.max(mort_rate[hi, :])
        ti_m = int(np.argmax(mort_rate[hi, :]))
        se_m = math.sqrt(p_m * (1.0 - p_m) / mort_n[hi, ti_m])
        y_t = (p_m + 1.96 * se_m) * 100.0
        ax2.text(x_b[bi], y_t + 0.08, f"{fold:.1f}×", ha="center", va="bottom", fontsize=6.8, fontweight="bold", color=(0.45, 0.1, 0.1))
        ntot = int(np.sum(mort_n[hi, :]))
        nd = int(np.sum(mort_dead[hi, :]))
        ax2.text(x_b[bi], -0.22, f"n={ntot:,}\n({nd} d)", ha="center", va="top", fontsize=5.5, color=(0.35, 0.35, 0.35))

    ax2.set_xticks(x_b)
    ax2.set_xticklabels([hr_bin_labels[i] for i in valid_idx])
    ax2.set_ylim(-0.70, 5.85)
    ax2.set_xlabel("Heart rate stratum (bpm)")
    ax2.set_ylabel("All-cause mortality (%)")
    ax2.set_title(f"CODE-15% patients with non-pathological ECG (n = {n_npe:,})", fontsize=8.0)
    ax2.legend(loc="upper left", ncol=3, frameon=False, fontsize=5.8, handlelength=1.0, columnspacing=0.7)
    ax2.text(0.97, 0.85, "CMH p < 0.001", transform=ax2.transAxes, ha="right", va="top", fontsize=6.8, fontweight="bold",
             bbox=dict(boxstyle="square,pad=0.22", facecolor="white", edgecolor=(0.6, 0.6, 0.6), linewidth=0.5))
    ax2.text(-0.15, 1.08, "b", transform=ax2.transAxes, fontsize=11, fontweight="bold", va="top")

    fig.subplots_adjust(left=0.075, right=0.985, bottom=0.19, top=0.88, wspace=0.26)
    save_pub_pdf(fig, "SI_Fig2_cdc_vs_hr.pdf", "SI_Fig2.pdf", "SI_Fig2_cdc_vs_hr.png")
    plt.close(fig)
    print("  Saved SI_Fig2.pdf")


# ============================================================================
# SI FIGURE 3: ELECTRICAL SYSTOLE RT (ms) & RR INTERVAL (ms) vs AGE
# ============================================================================

def build_si_fig3(df: pd.DataFrame) -> None:
    fig_w, fig_h = cm_to_in(18.3), cm_to_in(8.5)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(fig_w, fig_h))

    groups = [
        ("HealthyControl", "Healthy Control", COL_HC, 0.20),
        ("NonPathECG", "Patients (non-pathological ECG)", COL_NPE, 0.07),
        ("PathECG", "Patients (pathological ECG)", COL_PE, 0.07),
    ]

    for g_code, _, col, a_dot in reversed(groups):
        sub = df[df["Group"] == g_code]
        ax1.scatter(sub["Age"], sub["RT_ms"], s=4, color=col, alpha=a_dot, edgecolors="none", rasterized=True, zorder=2)
        ax2.scatter(sub["Age"], sub["RR_ms"], s=4, color=col, alpha=a_dot, edgecolors="none", rasterized=True, zorder=2)

    for g_code, g_disp, col, _ in groups:
        sub = df[df["Group"] == g_code]
        xgrid = np.linspace(sub["Age"].min(), sub["Age"].max(), 300)
        lbl = f"{g_disp} (n = {len(sub):,})"
        dark_col = tuple(c * 0.78 for c in col)

        ym1, ylo1, yhi1, _ = ols_band(sub["Age"].to_numpy(), sub["RT_ms"].to_numpy(), xgrid)
        ax1.fill_between(xgrid, ylo1, yhi1, color=col, alpha=0.14, edgecolor="none", zorder=3)
        ax1.plot(xgrid, ym1, color=dark_col, linewidth=1.9, label=lbl, zorder=4)

        ym2, ylo2, yhi2, _ = ols_band(sub["Age"].to_numpy(), sub["RR_ms"].to_numpy(), xgrid)
        ax2.fill_between(xgrid, ylo2, yhi2, color=col, alpha=0.14, edgecolor="none", zorder=3)
        ax2.plot(xgrid, ym2, color=dark_col, linewidth=1.9, zorder=4)

    ax1.set_xlim(0, 95)
    ax1.set_xlabel("Age (years)")
    ax1.set_ylabel("RT interval (ms)")
    fig.legend(*ax1.get_legend_handles_labels(), loc="upper center", ncol=3, frameon=False,
               bbox_to_anchor=(0.51, 1.0), fontsize=6.8, columnspacing=1.2, handlelength=1.3)
    ax1.text(-0.14, 1.07, "a", transform=ax1.transAxes, fontsize=11, fontweight="bold", va="top")

    ax2.set_xlim(0, 95)
    ax2.set_xlabel("Age (years)")
    ax2.set_ylabel("RR interval (ms)")
    ax2.text(-0.14, 1.07, "b", transform=ax2.transAxes, fontsize=11, fontweight="bold", va="top")

    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.17, top=0.85, wspace=0.28)
    save_pub_pdf(fig, "SI_Fig3_systole_rr.pdf", "SI_Fig3.pdf", "SI_Fig3_systole_rr.png")
    plt.close(fig)
    print("  Saved SI_Fig3.pdf")


# ============================================================================
# SI FIGURE 9: PROFILE SCAN, LODO/RHYTHM ROBUSTNESS, DISPERSION, HYSTERESIS
# ============================================================================

def build_si_fig9(receipts: dict) -> None:
    prof = pd.read_csv(RESULTS_DIR / "r1_profile_likelihood_scan.csv")
    hc = pd.read_csv(RESULTS_DIR / "r1_hc_comparators.csv")

    fig_w, fig_h = cm_to_in(18.3), cm_to_in(13.4)
    fig = plt.figure(figsize=(fig_w, fig_h))
    # Explicit collision-free bounding boxes [left, bottom, width, height]
    ax_a = fig.add_axes([0.080, 0.565, 0.365, 0.375])
    ax_b = fig.add_axes([0.610, 0.565, 0.365, 0.375])
    ax_c = fig.add_axes([0.080, 0.095, 0.365, 0.375])
    ax_d = fig.add_axes([0.610, 0.095, 0.365, 0.375])

    # --- Panel a: Profile log-likelihood scan ---
    # The extra term is max(0, CDC - 0.51) with its own fitted coefficient.
    # Keep the original column name for compatibility with the stored scans.
    for key, col, style, label in [
        ("ll_sym_m3", COL_MOD, "--", "Symmetric"),
        ("ll_asym2_m3", (0.03, 0.46, 0.35), "-.", "Two slopes"),
        ("ll_asym3_sat_m3", COL_HC, "-", "Extra slope change at 0.51"),
    ]:
        delta = prof[key] - prof[key].max()
        best = prof.loc[delta.idxmax(), "x"]
        ax_a.plot(prof["x"], delta, color=col, linestyle=style, linewidth=1.6,
                  label=f"{label} ({best:.3f})")
        ax_a.plot(best, 0, "o", color=col, markersize=4, zorder=4)
    ax_a.axhline(-1.9207, color="gray", linestyle=":", linewidth=0.9, label="Nominal 95% threshold (−1.92)")
    ax_a.axvline(INV_E, color="black", linestyle="--", linewidth=1.0)
    ax_a.axvline(ONE_THIRD, color=COL_PURPLE, linestyle="-.", linewidth=1.0)
    ax_a.text(INV_E + 0.004, -27.0, "1/e", fontsize=7.2, fontweight="bold", va="top")
    ax_a.text(ONE_THIRD - 0.004, -27.0, "1/3", fontsize=7.2, color=COL_PURPLE, ha="right", va="top")
    ax_a.set_xlim(0.218, 0.502)
    ax_a.set_ylim(-65, 3.5)
    ax_a.set_xlabel("Candidate reference constant, x")
    ax_a.set_ylabel("Profile Δ log-likelihood from peak")
    ax_a.legend(loc="lower center", frameon=True, framealpha=1, facecolor="white", edgecolor=(0.75, 0.75, 0.75), fontsize=6.2)
    ax_a.text(-0.16, 1.07, "a", transform=ax_a.transAxes, fontsize=11, fontweight="bold", va="top")

    # --- Panel b: LODO & Rhythm/Conduction Exclusion Age Slopes (per decade) ---
    lodo = receipts["ws0_and_ws3_aging_lmm"]["r2_4_leave_one_database_out"]
    rhy = receipts["ws4_qc_rhythm_and_hysteresis"]["rhythm_conduction_exclusions_5db"]
    base_tr = receipts["ws0_and_ws3_aging_lmm"]["ols_group_trajectories"]

    specs = [
        ("Primary 5-DB cohort", base_tr["HealthyControl"]["CDC"], base_tr["PathECG"]["CDC"]),
        ("Drop LUDB", lodo["drop_LUDB"]["ols_age_slopes"]["HealthyControl"], lodo["drop_LUDB"]["ols_age_slopes"]["PathECG"]),
        ("Drop PTB", lodo["drop_PTB"]["ols_age_slopes"]["HealthyControl"], lodo["drop_PTB"]["ols_age_slopes"]["PathECG"]),
        ("Drop Fantasia", lodo["drop_Fantasia"]["ols_age_slopes"]["HealthyControl"], lodo["drop_Fantasia"]["ols_age_slopes"]["PathECG"]),
        ("Drop Autonomic Aging", lodo["drop_AutonomicAging"]["ols_age_slopes"]["HealthyControl"], lodo["drop_AutonomicAging"]["ols_age_slopes"]["PathECG"]),
        ("Drop PTB-XL", lodo["drop_PTB-XL"]["ols_age_slopes"]["HealthyControl"], lodo["drop_PTB-XL"]["ols_age_slopes"]["PathECG"]),
        ("Exclude BBB / blocks", rhy["exclude_BBB_conduction_block"]["ols_age_slopes"]["HealthyControl"], rhy["exclude_BBB_conduction_block"]["ols_age_slopes"]["PathECG"]),
        ("Exclude AF / flutter", rhy["exclude_AF_flutter"]["ols_age_slopes"]["HealthyControl"], rhy["exclude_AF_flutter"]["ols_age_slopes"]["PathECG"]),
        ("Exclude all rhythm/cond.", rhy["exclude_all_BBB_AF_paced_ectopy"]["ols_age_slopes"]["HealthyControl"], rhy["exclude_all_BBB_AF_paced_ectopy"]["ols_age_slopes"]["PathECG"]),
    ]
    yb = np.arange(len(specs))[::-1]
    ax_b.axvline(0.0, color="black", linestyle="--", linewidth=0.8)
    for yi, (lbl, hc_s, pe_s) in zip(yb, specs):
        ax_b.errorbar([hc_s["slope_per_dec"]], [yi + 0.14],
                      xerr=[[hc_s["slope_per_dec"] - hc_s["ci_lo_per_dec"]], [hc_s["ci_hi_per_dec"] - hc_s["slope_per_dec"]]],
                      fmt="o", color=COL_HC, markersize=4.2, elinewidth=1.1, capsize=2, label="HC" if yi == yb[0] else None)
        ax_b.errorbar([pe_s["slope_per_dec"]], [yi - 0.14],
                      xerr=[[pe_s["slope_per_dec"] - pe_s["ci_lo_per_dec"]], [pe_s["ci_hi_per_dec"] - pe_s["slope_per_dec"]]],
                      fmt="s", color=COL_PE, markersize=4.2, elinewidth=1.1, capsize=2, label="PE" if yi == yb[0] else None)
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([s[0] for s in specs], fontsize=6.6)
    ax_b.set_xlim(-0.008, 0.014)
    ax_b.set_xlabel("CDC age slope (per decade, 95% CI)")
    ax_b.legend(loc="lower right", frameon=False)
    ax_b.text(-0.40, 1.07, "b", transform=ax_b.transAxes, fontsize=11, fontweight="bold", va="top")

    # --- Panel c: Cross-sectional HC dispersion & quantile regressions across age (R2.3) ---
    dcdc = hc["CDC"].to_numpy() - INV_E
    ax_c.scatter(hc["Age"], dcdc, s=7, color=COL_HC, alpha=0.20, edgecolors="none", rasterized=True)
    qr_dict = receipts["ws0_and_ws3_aging_lmm"]["r2_3_hc_dispersion"]["quantile_regressions_dcdc_vs_age"]
    xg = np.linspace(hc["Age"].min(), hc["Age"].max(), 100)
    for qk, ls, lw, lbl_q in [
        ("q10", ":", 1.1, "10th / 90th pct"),
        ("q25", "--", 1.3, "25th / 75th pct (IQR)"),
        ("q50", "-", 1.9, "50th pct (median)"),
        ("q75", "--", 1.3, None),
        ("q90", ":", 1.1, None),
    ]:
        yv = qr_dict[qk]["intercept"] + qr_dict[qk]["slope_per_yr"] * xg
        ax_c.plot(xg, yv, color=(0.10, 0.35, 0.62), linestyle=ls, linewidth=lw, label=lbl_q)
    ax_c.axhline(0.0, color="black", linestyle="--", linewidth=0.9)
    disp_info = receipts["ws0_and_ws3_aging_lmm"]["r2_3_hc_dispersion"]
    ax_c.text(
        0.03, 0.95,
        f"Breusch–Pagan: p = {disp_info['breusch_pagan_p']:.2f} (Levene p = {disp_info['brown_forsythe_levene_p']:.2f})\n"
        f"|ΔCDC| age slope: {disp_info['abs_dcdc_age_slope']['slope_per_dec']:+.4f}/dec (p = {disp_info['abs_dcdc_age_slope']['p_value']:.2f})",
        transform=ax_c.transAxes, ha="left", va="top", fontsize=6.2,
        bbox=dict(boxstyle="square,pad=0.24", facecolor="white", edgecolor=(0.75, 0.75, 0.75), linewidth=0.5),
    )
    ax_c.set_xlim(8, 93)
    ax_c.set_ylim(-0.21, 0.30)
    ax_c.set_xlabel("Age (years)")
    ax_c.set_ylabel("ΔCDC from 1/e (healthy controls)")
    ax_c.legend(loc="lower left", frameon=False, fontsize=6.3)
    ax_c.text(-0.16, 1.07, "c", transform=ax_c.transAxes, fontsize=11, fontweight="bold", va="top")

    # --- Panel d: Stationary 60-beat lowest-HRV window vs full-recording median CDC (R1.8) ---
    hyst = receipts["ws4_qc_rhythm_and_hysteresis"]["r1_8_hysteresis_stationary_check"]
    fan_b = pd.read_csv(REPO_ROOT / "data/preprocessed/fantasia_beats.csv")
    aa_b = pd.read_csv(REPO_ROOT / "data/preprocessed/autonomic_aging_beats.csv")
    pts_full, pts_stat = [], []
    W = 60
    for rdf in [fan_b, aa_b]:
        fs = rdf["fs"].to_numpy(dtype=float)
        rr = (rdf["next_r_sample"].to_numpy(dtype=float) - rdf["r_sample"].to_numpy(dtype=float)) / fs
        rt = (rdf["t_end_sample"].to_numpy(dtype=float) - rdf["r_sample"].to_numpy(dtype=float)) / fs
        cdc = rt / rr
        vm = (rr > 0.3) & (rr < 3.0) & (rt > 0.15) & (rt < 0.6) & (cdc > 0.2) & (cdc < 0.6) & (rt < rr)
        sub = rdf.loc[vm, ["unique_subject_id", "beat_idx", "age"]].copy()
        sub["rr_ms"] = rr[vm] * 1000.0
        sub["cdc"] = cdc[vm]
        sub = sub.sort_values(["unique_subject_id", "beat_idx"])
        for _, gdf in sub.groupby("unique_subject_id", sort=False):
            av = float(gdf["age"].iloc[0])
            if not np.isfinite(av) or av <= 0 or len(gdf) < W:
                continue
            rra = gdf["rr_ms"].to_numpy()
            cdca = gdf["cdc"].to_numpy()
            cs1 = np.concatenate([[0.0], np.cumsum(rra)])
            cs2 = np.concatenate([[0.0], np.cumsum(rra ** 2)])
            wm = (cs1[W:] - cs1[:-W]) / W
            wv = np.maximum((cs2[W:] - cs2[:-W]) / W - wm ** 2, 0.0)
            bi = int(np.argmin(wv))
            pts_full.append(float(np.median(cdca)))
            pts_stat.append(float(np.median(cdca[bi : bi + W])))

    ax_d.scatter(pts_full, pts_stat, s=8, color=COL_HC, alpha=0.25, edgecolors="none", rasterized=True)
    lim = (min(pts_full + pts_stat) - 0.015, max(pts_full + pts_stat) + 0.015)
    ax_d.plot(lim, lim, "k--", linewidth=1.0, label="Identity (y = x)")
    ax_d.axvline(INV_E, color="gray", linestyle=":", linewidth=0.8)
    ax_d.axhline(INV_E, color="gray", linestyle=":", linewidth=0.8)
    ax_d.text(
        0.03, 0.95,
        f"Supine resting HC (n = {hyst['n_subjects_with_60beat_window']:,})\n"
        f"r = {hyst['corr_stationary_vs_full_cdc']:.3f}, median |Δ| = {hyst['median_abs_diff_stationary_minus_full']:.4f}\n"
        f"Stationary mode: {hyst['stationary_60beat_mode']['mode']:.3f} "
        f"[{hyst['stationary_60beat_mode']['ci_lo']:.3f}, {hyst['stationary_60beat_mode']['ci_hi']:.3f}]",
        transform=ax_d.transAxes, ha="left", va="top", fontsize=6.2,
        bbox=dict(boxstyle="square,pad=0.24", facecolor="white", edgecolor=(0.75, 0.75, 0.75), linewidth=0.5),
    )
    ax_d.set_xlim(*lim)
    ax_d.set_ylim(*lim)
    ax_d.set_xlabel("Whole-recording median CDC")
    ax_d.set_ylabel("CDC in minimum-SD(RR) window", fontsize=7.8)
    ax_d.legend(loc="lower right", frameon=False)
    ax_d.text(-0.18, 1.07, "d", transform=ax_d.transAxes, fontsize=11, fontweight="bold", va="top")

    save_pub_pdf(fig, "SI_Fig9_robustness.pdf", "SI_Fig9.pdf", "SI_Fig9_robustness.png")
    plt.close(fig)
    print("  Saved SI_Fig9.pdf")


def build_si_fig10(receipts: dict) -> None:
    """
    4-panel supplementary figure for the full 345,779-exam raw CODE-15% longitudinal within-individual
    CDC analysis (R2.3) and N = 214,176 12-lead QT/RR, QTc, JT/RR, JTc mortality head-to-head (R1.1, R1.5, R2.2).
    """
    ext_rec = receipts["code15_raw_full_345779_extensions"]
    long_rec = ext_rec["longitudinal_within_individual_cdc"]
    qtm_rec = ext_rec["full_cohort_12lead_qt_jt_mortality"]

    fig_w, fig_h = cm_to_in(18.3), cm_to_in(14.2)
    fig = plt.figure(figsize=(fig_w, fig_h))
    ax_a = fig.add_axes([0.090, 0.565, 0.355, 0.375])
    ax_b = fig.add_axes([0.625, 0.565, 0.350, 0.375])
    ax_c = fig.add_axes([0.090, 0.095, 0.355, 0.375])
    ax_d = fig.add_axes([0.625, 0.095, 0.350, 0.375])
    for ax in (ax_a, ax_b, ax_c, ax_d):
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    # Endpoint status is distinct from a diagnosis at every visit.
    grp_keys = [
        ("Consistently_Normal", "Normal\nall visits", COL_NPE),
        ("Incident_Converter_Norm_to_Abn", "N $\\rightarrow$ A", COL_PE),
        ("Reverter_Abn_to_Norm", "A $\\rightarrow$ N", COL_HC),
        ("Persistently_Abnormal", "A $\\rightarrow$ A", COL_MOD),
        ("Intermittent_Normal", "Other\nN $\\rightarrow$ N", COL_PURPLE),
    ]
    by_g = dict(long_rec["by_trajectory_group_ge1yr"])
    # Early receipts omit the residual group. Recover it by the same paired
    # mean and sample SD from the trajectory export, without fitting a model.
    if "Intermittent_Normal" not in by_g:
        pairs = pd.read_csv(RESULTS_DIR / "r1_code15_longitudinal_trajectories.csv",
                            usecols=["traj_group", "d_CDC"])
        residual = pairs.loc[pairs["traj_group"] == "Intermittent_Normal", "d_CDC"]
        by_g["Intermittent_Normal"] = {
            "n_patients": len(residual),
            "paired_mean_d_CDC": residual.mean(),
            "paired_sd_d_CDC": residual.std(),
        }
    xs = np.arange(len(grp_keys))
    means, cis, ns, cols = [], [], [], []
    for gk, _, col in grp_keys:
        g_d = by_g[gk]
        n_g = g_d["n_patients"]
        m_v = g_d["paired_mean_d_CDC"]
        ci_v = 1.96 * g_d["paired_sd_d_CDC"] / max(math.sqrt(n_g), 1.0)
        means.append(m_v)
        cis.append(ci_v)
        ns.append(n_g)
        cols.append(col)

    if sum(ns) != long_rec["n_clean_longitudinal_patients_ge1yr"]:
        raise ValueError("Longitudinal groups do not cover all patients")
    ax_a.axhline(0.0, color="black", linestyle="--", linewidth=0.9)
    bars_a = ax_a.bar(xs, means, yerr=cis, width=0.56, color=cols, alpha=0.86, edgecolor="none", capsize=3, error_kw=dict(lw=1.0))
    for i, (b, m_v, ci_v, n_g) in enumerate(zip(bars_a, means, cis, ns)):
        y_txt = m_v + ci_v + 0.00045 if m_v >= 0 else m_v - ci_v - 0.00055
        va_t = "bottom" if m_v >= 0 else "top"
        ax_a.text(i, y_txt, f"{m_v:+.4f}\n(n={n_g:,})", ha="center", va=va_t, fontsize=6.0)
    did = long_rec["did_incident_converter_vs_consistently_normal"]
    ax_a.text(
        0.03, 0.96,
        f"Age-ordered endpoints (N = {sum(ns):,})\n"
        f"N to A vs normal throughout, adjusted Δ {did['beta_converter_dCDC']:+.4f}",
        transform=ax_a.transAxes, ha="left", va="top", fontsize=6.0,
        bbox=dict(boxstyle="square,pad=0.22", facecolor="white", edgecolor=(0.75, 0.75, 0.75), linewidth=0.5),
    )
    ax_a.set_xticks(xs)
    ax_a.set_xticklabels([lbl for _, lbl, _ in grp_keys], fontsize=6.8)
    ax_a.set_ylim(-0.0045, 0.011)
    ax_a.set_xlabel("N = normal, A = abnormal", fontsize=7.5)
    ax_a.set_ylabel("Within-person paired ΔCDC (last − first)")
    ax_a.text(-0.21, 1.07, "a", transform=ax_a.transAxes, fontsize=11, fontweight="bold", va="top")

    # --- Panel b: Within-subject Fixed-Effects panel shifts (absorbing alpha_i) ---
    fe_cn = long_rec["within_subject_fixed_effects_consistently_normal_only"]
    fe_all = long_rec["within_subject_fixed_effects_all_longitudinal"]["unadjusted_for_hr"]["params"]
    fe_flg = long_rec["within_subject_fixed_effects_all_longitudinal"]["specific_incident_ecg_flags"]["params"]
    fe_items = [
        ("Normal: Age (+10 yr, FE)", fe_cn["CDC_unadj_hr"]["params"]["age_dec"], COL_NPE),
        ("Normal: Age (+10 yr, HR-adj)", fe_cn["CDC_adj_hr"]["params"]["age_dec"], COL_TEAL),
        ("All panel: Age (+10 yr, FE)", fe_all["age_dec"], COL_HC),
        ("Abnormal ECG", fe_all["abn_float"], COL_MOD),
        ("1st-degree AV block", fe_flg["avb_float"], COL_PURPLE),
        ("Bundle branch block", fe_flg["bbb_float"], COL_PE),
        ("Atrial fibrillation", fe_flg["af_float"], COL_FAR),
    ]
    y_pos = np.arange(len(fe_items))[::-1]
    ax_b.axvline(0.0, color="black", linestyle="--", linewidth=0.9)
    ax_b.axvspan(-0.003, 0.003, color=COL_NPE, alpha=0.12, label="±0.003 reference band")
    for yp, (lbl, prm, col) in zip(y_pos, fe_items):
        b_v = prm["beta"]
        lo_v, hi_v = prm["ci_lo"], prm["ci_hi"]
        ax_b.errorbar(b_v, yp, xerr=[[b_v - lo_v], [hi_v - b_v]], fmt="o", color=col, markersize=4.5, lw=1.1, capsize=2.5)
    ax_b.set_yticks(y_pos)
    ax_b.set_yticklabels([lbl for lbl, _, _ in fe_items], fontsize=6.5)
    ax_b.set_ylim(-0.65, len(fe_items) - 0.35)
    ax_b.set_xlim(-0.017, 0.039)
    ax_b.set_xlabel("Within-person fixed-effect ΔCDC (95% CI)")
    ax_b.legend(loc="upper right", frameon=False, fontsize=5.9)
    ax_b.text(-0.42, 1.07, "b", transform=ax_b.transAxes, fontsize=11, fontweight="bold", va="top")

    # --- Panel c: Age-band within-person longitudinal % slope/decade: CDC vs QTc-Fridericia ---
    ab_df = pd.read_csv(RESULTS_DIR / "r1_code15_longitudinal_agebands.csv")
    cn_ab = ab_df[ab_df["cohort"] == "Consistently_Normal"].reset_index(drop=True)
    cn_med_cdc = by_g["Consistently_Normal"]["cdc_first_median"]
    qtc_med_ref = qtm_rec["code15_npe_vs_pe_medians"]["QTc_Frid"]["NPE_median"]
    xb = np.arange(len(cn_ab))
    cdc_pct = 100.0 * cn_ab["wls_CDC_slope_per_dec"].to_numpy() / cn_med_cdc
    cdc_pct_ci = 1.96 * 100.0 * cn_ab["wls_CDC_se_per_dec"].to_numpy() / cn_med_cdc
    qtc_pct = 100.0 * cn_ab["wls_QTc_Frid_ms_per_dec"].to_numpy() / qtc_med_ref
    qtc_pct_ci = 1.96 * 100.0 * cn_ab["wls_QTc_Frid_se_per_dec"].to_numpy() / qtc_med_ref

    ax_c.axhline(0.0, color="black", linestyle="--", linewidth=0.9)
    ax_c.errorbar(xb - 0.12, cdc_pct, yerr=cdc_pct_ci, fmt="o-", color=COL_NPE, lw=1.2, markersize=4.5, capsize=2.5, label="Within-person CDC = RT/RR")
    ax_c.errorbar(xb + 0.12, qtc_pct, yerr=qtc_pct_ci, fmt="s--", color=COL_PURPLE, lw=1.2, markersize=4.3, capsize=2.5, label="Within-person QTc-Fridericia")
    ax_c.set_xticks(xb)
    ax_c.set_xticklabels([f"{r.age_band.replace('>=', '≥')}\n(n={int(r.n_patients):,})" for r in cn_ab.itertuples()], fontsize=6.3)
    ax_c.set_xlabel("Baseline age in the all-normal group (years)")
    ax_c.set_ylabel("Within-person change (% median / decade)")
    ax_c.set_ylim(top=max((cdc_pct + cdc_pct_ci).max(), (qtc_pct + qtc_pct_ci).max()) + 2.6)
    ax_c.legend(loc="upper left", frameon=False, fontsize=6.3)
    ax_c.text(-0.21, 1.07, "c", transform=ax_c.transAxes, fontsize=11, fontweight="bold", va="top")

    # --- Panel d: Full-cohort N = 214,176 12-lead QT/RR, QTc, JT/RR, and CDC mortality LR chi2 ---
    sm_m = qtm_rec["single_marker_over_M0"]
    mort_bars = [
        ("|JT/RR − 0.302|", sm_m["abs_JTRR_0302"]["lr_chi2_vs_M0"], COL_NPE),
        ("|CDC − 1/e|", sm_m["abs_CDC_1e"]["lr_chi2_vs_M0"], COL_PE),
        ("|QT/RR − 0.404|", sm_m["abs_QTRR_0404"]["lr_chi2_vs_M0"], COL_FAR),
        ("CDC = RT/RR (linear)", sm_m["CDC"]["lr_chi2_vs_M0"], COL_HC),
        ("RTc-Bazett", sm_m["RTc_Bazett"]["lr_chi2_vs_M0"], COL_MOD),
        ("JT/RR (12-lead)", sm_m["JT_RR"]["lr_chi2_vs_M0"], COL_NPE),
        ("QTc-Framingham (12-lead)", sm_m["QTc_Fram"]["lr_chi2_vs_M0"], COL_PURPLE),
        ("QTc-Bazett (12-lead)", sm_m["QTc_Bazett"]["lr_chi2_vs_M0"], COL_PURPLE),
        ("QTc-Fridericia (12-lead)", sm_m["QTc_Frid"]["lr_chi2_vs_M0"], COL_PURPLE),
        ("QT/RR (12-lead, linear)", sm_m["QT_RR"]["lr_chi2_vs_M0"], COL_TEAL),
        ("JTc-Fridericia (12-lead)", sm_m["JTc_Frid"]["lr_chi2_vs_M0"], COL_PURPLE),
        ("QRS duration (12-lead)", sm_m["QRS_ms"]["lr_chi2_vs_M0"], (0.45, 0.45, 0.45)),
    ]
    ym = np.arange(len(mort_bars))[::-1]
    vals_m = [v for _, v, _ in mort_bars]
    cols_m = [c for _, _, c in mort_bars]
    ax_d.barh(ym, vals_m, height=0.64, color=cols_m, alpha=0.86, edgecolor="none")
    for yp, v in zip(ym, vals_m):
        ax_d.text(v + max(vals_m) * 0.015, yp, f"{v:.1f}", va="center", ha="left", fontsize=6.0)
    bv_qtb = qtm_rec["bivariate_nested_abs_CDC_vs_QT_JT"]["QTc_Bazett"]
    bv_qtf = qtm_rec["bivariate_nested_abs_CDC_vs_QT_JT"]["QTc_Frid"]
    ax_d.text(
        0.98, 0.03,
        f"CODE-15% (N = {qtm_rec['n_cohort']:,}; {qtm_rec['n_deaths']:,} deaths)\n"
        f"+|CDC−1/e| over linear QTc-Baz: LR={bv_qtb['add_abs_CDC_1e_to_comp']['lr_chi2_df1']:.1f} (p={bv_qtb['add_abs_CDC_1e_to_comp']['p']:.1e})\n"
        f"+|CDC−1/e| over linear QTc-Frid: LR={bv_qtf['add_abs_CDC_1e_to_comp']['lr_chi2_df1']:.1f} (p={bv_qtf['add_abs_CDC_1e_to_comp']['p']:.1e})",
        transform=ax_d.transAxes, ha="right", va="bottom", fontsize=5.6,
        bbox=dict(boxstyle="square,pad=0.22", facecolor="white", edgecolor=(0.75, 0.75, 0.75), linewidth=0.5),
    )
    ax_d.set_yticks(ym)
    ax_d.set_yticklabels([lbl for lbl, _, _ in mort_bars], fontsize=6.4)
    ax_d.set_ylim(-2.4, len(mort_bars) - 0.35)
    ax_d.set_xlim(0, 88.0)
    ax_d.set_xlabel(r"Likelihood-ratio $\chi^2$ gain over M0 (1 df)")
    ax_d.text(-0.42, 1.07, "d", transform=ax_d.transAxes, fontsize=11, fontweight="bold", va="top")

    save_pub_pdf(fig, "SI_Fig10_longitudinal_qtc.pdf", "SI_Fig10.pdf", "SI_Fig10_longitudinal_qtc.png")
    plt.close(fig)
    print("  Saved SI_Fig10.pdf")


def main() -> None:
    receipts = json.loads((RESULTS_DIR / "r1_revision_receipts.json").read_text())
    print("Building Round-1 publication figures...")
    aging = load_aging_cohort(receipts)
    build_fig1(receipts, aging)
    build_fig2(receipts)
    build_fig3(receipts)
    build_si_fig2()
    build_si_fig3(aging)
    build_si_fig9(receipts)
    if "code15_raw_full_345779_extensions" in receipts:
        build_si_fig10(receipts)
    print("All R1 publication figures built successfully.")


if __name__ == "__main__":
    main()
