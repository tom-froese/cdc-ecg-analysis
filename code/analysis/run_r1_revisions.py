#!/usr/bin/env python3
"""
Revision Analysis & Receipt Suite for the Cardiac Duty Cycle study
("The cardiac duty cycle remains near an optimal ratio (1/e) in healthy aging")

Executes Workstreams WS0 (baseline verification) and WS1-WS5 on the Zenodo
preprocessed CSVs (data/preprocessed/), emitting machine-verifiable JSON
receipts and plotting CSVs into results/.

Invoke with:
  python code/analysis/run_r1_revisions.py
"""

from __future__ import annotations

import ast
import io
import json
import math
import os
import re
import struct
import time
import warnings
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats
from scipy.stats import gaussian_kde
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.regression.quantile_regression import QuantReg
from statsmodels.stats.diagnostic import het_breuschpagan

warnings.filterwarnings("ignore")

REPO_ROOT = Path(__file__).resolve().parents[2]
PREPROC_DIR = REPO_ROOT / "data" / "preprocessed"
RESULTS_DIR = REPO_ROOT / "results"
_ENV_WFDB_ZIP = os.environ.get("CDC_RAW_WFDB_ZIP", "").strip()
ZIP_PATH = Path(_ENV_WFDB_ZIP) if _ENV_WFDB_ZIP else (REPO_ROOT / "data" / "raw" / "CDC_Analysis_WFDB.zip")

INV_E = 1.0 / math.e                  # 0.36787944117144233
ONE_THIRD = 1.0 / 3.0                 # 0.3333333333333333
PHI_COMP = 1.0 - 2.0 / (1.0 + math.sqrt(5.0))  # 1 - 1/phi = 0.3819660112501051


# ============================================================================
# STATISTICAL HELPERS
# ============================================================================

def kde_mode_bootstrap(x: np.ndarray, n_boot: int = 2000, seed: int = 42) -> Dict[str, Any]:
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) < 5:
        return {"n": int(len(x)), "mode": float("nan"), "ci_lo": float("nan"), "ci_hi": float("nan")}
    grid = np.linspace(float(np.min(x)), float(np.max(x)), 300)
    kde = gaussian_kde(x)
    mode_est = float(grid[int(np.argmax(kde(grid)))])
    rng = np.random.default_rng(seed)
    boot_modes = np.empty(n_boot, dtype=float)
    n = len(x)
    grid_b = np.linspace(float(np.min(x)), float(np.max(x)), 200)
    for b in range(n_boot):
        samp = x[rng.integers(0, n, size=n)]
        if np.std(samp) < 1e-12:
            boot_modes[b] = float(samp[0])
        else:
            kb = gaussian_kde(samp)
            boot_modes[b] = float(grid_b[int(np.argmax(kb(grid_b)))])
    ci_lo, ci_hi = np.percentile(boot_modes, [2.5, 97.5])
    return {
        "n": int(n),
        "mean": float(np.mean(x)),
        "sd": float(np.std(x, ddof=1)),
        "median": float(np.median(x)),
        "iqr": float(np.percentile(x, 75) - np.percentile(x, 25)),
        "q25": float(np.percentile(x, 25)),
        "q75": float(np.percentile(x, 75)),
        "q025": float(np.percentile(x, 2.5)),
        "q975": float(np.percentile(x, 97.5)),
        "mode": mode_est,
        "ci_lo": float(ci_lo),
        "ci_hi": float(ci_hi),
        "inv_e_in_ci": bool(ci_lo <= INV_E <= ci_hi),
        "one_third_in_ci": bool(ci_lo <= ONE_THIRD <= ci_hi),
        "phi_comp_in_ci": bool(ci_lo <= PHI_COMP <= ci_hi),
    }


def ols_slope_summary(age: np.ndarray, y: np.ndarray) -> Dict[str, float]:
    mask = np.isfinite(age) & np.isfinite(y)
    a = np.asarray(age[mask], dtype=float)
    v = np.asarray(y[mask], dtype=float)
    X = sm.add_constant(a)
    res = sm.OLS(v, X).fit()
    slope = float(res.params[1])
    se = float(res.bse[1])
    p = float(res.pvalues[1])
    ci = res.conf_int()
    med = float(np.median(v))
    return {
        "n": int(len(v)),
        "mean": float(np.mean(v)),
        "sd": float(np.std(v, ddof=1)),
        "median": med,
        "iqr": float(np.percentile(v, 75) - np.percentile(v, 25)),
        "intercept": float(res.params[0]),
        "slope_per_yr": slope,
        "se_per_yr": se,
        "ci_lo_per_yr": float(ci[1, 0]),
        "ci_hi_per_yr": float(ci[1, 1]),
        "slope_per_dec": slope * 10.0,
        "se_per_dec": se * 10.0,
        "ci_lo_per_dec": float(ci[1, 0] * 10.0),
        "ci_hi_per_dec": float(ci[1, 1] * 10.0),
        "pct_of_median_per_dec": float(100.0 * (slope * 10.0) / med) if med != 0 else float("nan"),
        "pct_ci_lo_per_dec": float(100.0 * (ci[1, 0] * 10.0) / med) if med != 0 else float("nan"),
        "pct_ci_hi_per_dec": float(100.0 * (ci[1, 1] * 10.0) / med) if med != 0 else float("nan"),
        "t_stat": float(res.tvalues[1]),
        "p_value": p,
        "r2": float(res.rsquared),
        "df_resid": int(res.df_resid),
    }


def tost_slope_per_dec(slope_dec: float, se_dec: float, df: int, bound_dec: float) -> Dict[str, float]:
    t1 = (slope_dec - (-bound_dec)) / se_dec
    t2 = (bound_dec - slope_dec) / se_dec
    p1 = float(1.0 - stats.t.cdf(t1, df))
    p2 = float(1.0 - stats.t.cdf(t2, df))
    p_tost = max(p1, p2)
    ci90_lo = float(slope_dec - stats.t.ppf(0.95, df) * se_dec)
    ci90_hi = float(slope_dec + stats.t.ppf(0.95, df) * se_dec)
    return {
        "bound_per_dec": float(bound_dec),
        "ci90_lo_per_dec": ci90_lo,
        "ci90_hi_per_dec": ci90_hi,
        "p_tost": float(p_tost),
        "equivalent_alpha05": bool(p_tost < 0.05),
    }


def cohens_d(a: np.ndarray, b: np.ndarray) -> float:
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    if len(a) < 2 or len(b) < 2:
        return float("nan")
    va = np.var(a, ddof=1)
    vb = np.var(b, ddof=1)
    sp = math.sqrt(((len(a) - 1) * va + (len(b) - 1) * vb) / (len(a) + len(b) - 2))
    return float((np.mean(b) - np.mean(a)) / sp) if sp > 0 else float("nan")


def fast_harrell_c(times: np.ndarray, events: np.ndarray, scores: np.ndarray) -> float:
    """Exact O(N log N) Harrell C-index with tie handling on times and risk scores."""
    order = np.argsort(-times, kind="mergesort")
    t_s = times[order]
    e_s = events[order]
    s_s = scores[order]
    uniq_s, rank_s = np.unique(s_s, return_inverse=True)
    m = len(uniq_s)
    bit = np.zeros(m + 2, dtype=np.int64)
    counts = np.zeros(m + 2, dtype=np.int64)

    def add(idx: int, val: int) -> None:
        counts[idx] += val
        i = idx + 1
        n_b = len(bit)
        while i < n_b:
            bit[i] += val
            i += i & (-i)

    def prefix(idx: int) -> int:
        s = 0
        i = idx + 1
        while i > 0:
            s += int(bit[i])
            i -= i & (-i)
        return s

    conc = 0.0
    total = 0.0
    total_in_risk = 0
    i = 0
    n_obs = len(t_s)
    while i < n_obs:
        j = i
        ti = t_s[i]
        while j < n_obs and t_s[j] == ti:
            j += 1
        ev_idx = [k for k in range(i, j) if e_s[k] == 1]
        cens_idx = [k for k in range(i, j) if e_s[k] == 0]
        for k in ev_idx:
            rk = int(rank_s[k])
            less = prefix(rk - 1) if rk > 0 else 0
            eq = int(counts[rk])
            conc += less + 0.5 * eq
            total += total_in_risk
        if ev_idx and cens_idx:
            for ck in cens_idx:
                rc = int(rank_s[ck])
                for ek in ev_idx:
                    re_k = int(rank_s[ek])
                    total += 1.0
                    if re_k > rc:
                        conc += 1.0
                    elif re_k == rc:
                        conc += 0.5
        for k in range(i, j):
            add(int(rank_s[k]), 1)
            total_in_risk += 1
        i = j
    return float(conc / total) if total > 0 else float("nan")


def rcs_basis(x: np.ndarray, knots: np.ndarray) -> np.ndarray:
    """Harrell natural restricted cubic spline basis (k knots -> k-1 columns: linear + k-2 nonlinear)."""
    x = np.asarray(x, dtype=float)
    k = len(knots)
    t_k = knots[-1]
    t_km1 = knots[-2]
    denom_scale = (t_k - knots[0]) ** 2
    cols = [x]
    for j in range(k - 2):
        tj = knots[j]
        d_j = np.maximum(x - tj, 0.0) ** 3
        d_km1 = np.maximum(x - t_km1, 0.0) ** 3
        d_k = np.maximum(x - t_k, 0.0) ** 3
        col = (
            d_j
            - d_km1 * (t_k - tj) / (t_k - t_km1)
            + d_k * (t_km1 - tj) / (t_k - t_km1)
        ) / denom_scale
        cols.append(col)
    return np.column_stack(cols)


def fit_cox(
    times: np.ndarray,
    events: np.ndarray,
    X: np.ndarray,
    col_names: List[str],
    compute_c: bool = False,
    compute_schoenfeld: bool = False,
) -> Tuple[Any, Dict[str, Any]]:
    res = PHReg(times, X, status=events, ties="breslow").fit(disp=False)
    llf = float(res.llf)
    k = X.shape[1]
    n_events = int(np.sum(events))
    aic = float(-2.0 * llf + 2.0 * k)
    bic = float(-2.0 * llf + math.log(max(n_events, 1)) * k)
    params = {}
    sds = np.std(X, axis=0, ddof=1)
    for idx, nm in enumerate(col_names):
        b = float(res.params[idx])
        se = float(res.bse[idx])
        z = b / se if se > 0 else float("nan")
        p = float(res.pvalues[idx])
        sd_x = float(sds[idx])
        params[nm] = {
            "beta": b,
            "se": se,
            "z": float(z),
            "p": p,
            "hr_unit": float(math.exp(b)),
            "hr_unit_ci_lo": float(math.exp(b - 1.96 * se)),
            "hr_unit_ci_hi": float(math.exp(b + 1.96 * se)),
            "sd": sd_x,
            "hr_per_sd": float(math.exp(b * sd_x)),
            "hr_per_sd_ci_lo": float(math.exp((b - 1.96 * se) * sd_x)),
            "hr_per_sd_ci_hi": float(math.exp((b + 1.96 * se) * sd_x)),
        }
    out: Dict[str, Any] = {
        "n": int(len(times)),
        "n_events": n_events,
        "k_params": int(k),
        "loglik": llf,
        "aic": aic,
        "bic": bic,
        "params": params,
    }
    if compute_c:
        scores = X @ res.params
        out["harrell_c"] = fast_harrell_c(times, events, scores)
    if compute_schoenfeld:
        sr = res.schoenfeld_residuals
        ev_mask = ~np.isnan(sr[:, 0])
        sr_ev = sr[ev_mask]
        t_ev = times[ev_mask]
        d = sr_ev.shape[0]
        V = res.cov_params()
        schoen: Dict[str, Any] = {}
        for g_name, g_vec in [("log_t", np.log(t_ev)), ("rank_t", stats.rankdata(t_ev) / d)]:
            g_c = g_vec - np.mean(g_vec)
            g_ss = float(np.sum(g_c ** 2))
            u = g_c @ sr_ev
            chi2_glob = float((d / g_ss) * (u @ V @ u))
            p_glob = float(1.0 - stats.chi2.cdf(chi2_glob, k))
            per_var = {}
            scaled_sr = d * (sr_ev @ V)
            for j, nm in enumerate(col_names):
                c2 = float((d / g_ss) * ((u @ V[:, j]) ** 2) / V[j, j])
                pv = float(1.0 - stats.chi2.cdf(c2, 1))
                rho, prho = stats.pearsonr(g_vec, scaled_sr[:, j])
                per_var[nm] = {"chi2": c2, "p": pv, "r_scaled": float(rho), "p_corr": float(prho)}
            schoen[g_name] = {"global_chi2": chi2_glob, "global_df": int(k), "global_p": p_glob, "per_var": per_var}
        out["schoenfeld"] = schoen
    return res, out


# ============================================================================
# QUALITY FILTERS & SUBJECT AGGREGATION (EXACT MATCH TO MATLAB PIPELINE)
# ============================================================================

def apply_quality_filters_py(
    df: pd.DataFrame,
    rr_min: float = 0.3,
    rr_max: float = 3.0,
    rt_min: float = 0.15,
    rt_max: float = 0.6,
    cdc_min: float = 0.2,
    cdc_max: float = 0.6,
    min_beats: int = 2,
) -> Tuple[np.ndarray, Dict[str, Any]]:
    fs = df["fs"].to_numpy(dtype=float)
    rr_s = (df["next_r_sample"].to_numpy(dtype=float) - df["r_sample"].to_numpy(dtype=float)) / fs
    rt_s = (df["t_end_sample"].to_numpy(dtype=float) - df["r_sample"].to_numpy(dtype=float)) / fs
    with np.errstate(divide="ignore", invalid="ignore"):
        cdc = rt_s / rr_s

    f_rr_pos = rr_s > 0
    f_rt_pos = rt_s > 0
    f_rt_lt_rr = rt_s < rr_s
    f_rr_min = rr_s > rr_min
    f_rr_max = rr_s < rr_max
    f_rt_min = rt_s > rt_min
    f_rt_max = rt_s < rt_max
    f_cdc_min = cdc > cdc_min
    f_cdc_max = cdc < cdc_max

    valid_mask = (
        f_rr_pos & f_rt_pos & f_rt_lt_rr
        & f_rr_min & f_rr_max & f_rt_min & f_rt_max
        & f_cdc_min & f_cdc_max
    )

    n_total = len(df)
    n_valid = int(np.sum(valid_mask))

    subj_counts = pd.Series(valid_mask.astype(int)).groupby(df["unique_subject_id"]).sum()
    excl_subjs = set(subj_counts[subj_counts < min_beats].index.tolist()) if min_beats > 0 else set()

    report = {
        "n_beats_total": int(n_total),
        "n_beats_valid": n_valid,
        "n_beats_rejected": int(n_total - n_valid),
        "pct_beats_valid": float(100.0 * n_valid / max(n_total, 1)),
        "rejected_rr_nonpositive": int(np.sum(~f_rr_pos)),
        "rejected_rt_nonpositive": int(np.sum(~f_rt_pos)),
        "rejected_rt_exceeds_rr": int(np.sum(f_rr_pos & f_rt_pos & ~f_rt_lt_rr)),
        "rejected_rr_too_short": int(np.sum(f_rr_pos & ~f_rr_min)),
        "rejected_rr_too_long": int(np.sum(f_rr_pos & f_rr_min & ~f_rr_max)),
        "rejected_rt_too_short": int(np.sum(f_rt_pos & ~f_rt_min)),
        "rejected_rt_too_long": int(np.sum(f_rt_pos & f_rt_min & ~f_rt_max)),
        "rejected_cdc_too_low": int(np.sum(f_rr_pos & f_rt_pos & f_rt_lt_rr & ~f_cdc_min)),
        "rejected_cdc_too_high": int(np.sum(f_rr_pos & f_rt_pos & f_rt_lt_rr & f_cdc_min & ~f_cdc_max)),
        "n_subjects_exported": int(len(subj_counts)),
        "n_subjects_below_min_beats": int(len(excl_subjs)),
        "excluded_subjects": excl_subjs,
    }
    return valid_mask, report


def aggregate_beats_to_subjects(
    df: pd.DataFrame,
    dataset_label: str,
    apply_filters: bool = True,
    group_mode: str = "volunteer",
    clamp_age: Optional[Tuple[float, float]] = None,
    cdc_min: float = 0.2,
    cdc_max: float = 0.6,
    min_beats: int = 2,
    require_age: bool = True,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    work = df.copy()
    if clamp_age is not None:
        work.loc[work["age"] == clamp_age[0], "age"] = clamp_age[1]

    if apply_filters:
        mask, rep = apply_quality_filters_py(work, cdc_min=cdc_min, cdc_max=cdc_max, min_beats=min_beats)
        excl = rep["excluded_subjects"]
        work = work.loc[mask].copy()
    else:
        _, rep_audit = apply_quality_filters_py(work, cdc_min=0.0, cdc_max=1.0, min_beats=0)
        rep = rep_audit
        excl = set()

    fs = work["fs"].to_numpy(dtype=float)
    rt_ms = (work["t_end_sample"].to_numpy(dtype=float) - work["r_sample"].to_numpy(dtype=float)) / fs * 1000.0
    rr_ms = (work["next_r_sample"].to_numpy(dtype=float) - work["r_sample"].to_numpy(dtype=float)) / fs * 1000.0
    val = (rr_ms > 0) & (rt_ms > 0) & (rt_ms < rr_ms)
    work = work.loc[val].copy()
    rt_ms = rt_ms[val]
    rr_ms = rr_ms[val]
    rr_s = rr_ms / 1000.0

    work["rt_ms"] = rt_ms
    work["rr_ms"] = rr_ms
    work["cdc_beat"] = rt_ms / rr_ms
    work["rtc_bazett_beat"] = rt_ms / np.sqrt(rr_s)
    work["rtc_frid_beat"] = rt_ms / np.cbrt(rr_s)
    work["rtc_fram_beat"] = rt_ms + 154.0 * (1.0 - rr_s)
    work["sd_ratio_beat"] = rt_ms / (rr_ms - rt_ms)

    g = work.groupby("unique_subject_id", sort=True)
    agg = pd.DataFrame({
        "unique_subject_id": g.size().index,
        "n_valid_beats": g.size().to_numpy(),
        "record_id": g["record_id"].first().astype(str).to_numpy(),
        "recording_id": g["recording_id"].first().astype(str).to_numpy(),
        "source_subset": g["source_subset"].first().astype(str).to_numpy(),
        "raw_group": g["group"].first().astype(str).to_numpy(),
        "Age": pd.to_numeric(g["age"].first(), errors="coerce").to_numpy(),
        "Sex": g["sex"].first().fillna("").astype(str).to_numpy(),
        "AnnotTier": g["annotation_method"].first().astype(str).to_numpy(),
        "CDC": g["cdc_beat"].median().to_numpy(),
        "RT_ms": g["rt_ms"].median().to_numpy(),
        "RR_ms": g["rr_ms"].median().to_numpy(),
        "RTc_Bazett_beatmed": g["rtc_bazett_beat"].median().to_numpy(),
        "RTc_Frid_beatmed": g["rtc_frid_beat"].median().to_numpy(),
        "RTc_Fram_beatmed": g["rtc_fram_beat"].median().to_numpy(),
        "SD_ratio_beatmed": g["sd_ratio_beat"].median().to_numpy(),
    })
    agg["HR"] = 60000.0 / agg["RR_ms"]
    agg["RR_s"] = agg["RR_ms"] / 1000.0
    agg["Dias_ms"] = agg["RR_ms"] * (1.0 - agg["CDC"])
    # Subject-level derived RTc and S:D (and we also keep beat-median RTc to verify consistency!)
    agg["RTc_Bazett"] = agg["RT_ms"] / np.sqrt(agg["RR_s"])
    agg["RTc_Frid"] = agg["RT_ms"] / np.cbrt(agg["RR_s"])
    agg["RTc_Fram"] = agg["RT_ms"] + 154.0 * (1.0 - agg["RR_s"])
    agg["RTc_Hodges"] = agg["RT_ms"] + 1.75 * (agg["HR"] - 60.0)
    agg["SD_ratio"] = agg["CDC"] / (1.0 - agg["CDC"])
    agg["Dataset"] = dataset_label

    if group_mode == "volunteer":
        agg["Group"] = np.where(agg["raw_group"].str.lower() == "healthy", "HealthyControl", "PathECG")
    elif group_mode == "clinical":
        agg["Group"] = np.where(agg["raw_group"].str.lower() == "healthy", "NonPathECG", "PathECG")
    elif group_mode == "healthy_only":
        agg["Group"] = "HealthyControl"
    elif group_mode == "qtdb":
        rg = agg["raw_group"].str.lower()
        agg["Group"] = np.where(rg == "healthy", "NonPathECG", np.where(rg == "sudden_death", "SuddenDeath", "PathECG"))
    else:
        agg["Group"] = agg["raw_group"]

    n_before_subj_excl = len(agg)
    keep_min_beats = ~agg["unique_subject_id"].isin(excl) if apply_filters and len(excl) > 0 else np.ones(len(agg), dtype=bool)
    keep_cdc_hr = np.isfinite(agg["CDC"]) & np.isfinite(agg["HR"])
    if require_age:
        keep_age = np.isfinite(agg["Age"]) & (agg["Age"] > 0)
    else:
        keep_age = np.ones(len(agg), dtype=bool)

    rep["n_subjects_with_valid_beats"] = int(n_before_subj_excl)
    rep["n_subjects_excluded_min_beats"] = int(np.sum(~keep_min_beats))
    rep["n_subjects_excluded_missing_age"] = int(np.sum(keep_min_beats & keep_cdc_hr & ~keep_age))
    final_df = agg.loc[keep_min_beats & keep_cdc_hr & keep_age].reset_index(drop=True)
    rep["n_subjects_final"] = int(len(final_df))
    rep["group_counts_final"] = {str(k): int(v) for k, v in final_df["Group"].value_counts().to_dict().items()}
    return final_df, rep


# ============================================================================
# WFDB FIDUCIAL PARSERS FROM CDC Analysis.zip (QT, QR, QRS, JT)
# ============================================================================

def parse_wfdb_ludb(raw: bytes) -> List[Tuple[int, int]]:
    out: List[Tuple[int, int]] = []
    cur = 0
    i = 0
    n = len(raw)
    while i + 1 < n:
        b1, b2 = raw[i], raw[i + 1]
        i += 2
        so = b1 + (b2 & 3) * 256
        at = b2 >> 2
        if at == 59:
            if i + 4 <= n:
                cur += struct.unpack("<i", raw[i : i + 4])[0]
                i += 4
            continue
        elif at == 63:
            if so > 0:
                i += so + (so % 2)
            continue
        elif at in (0, 60, 61, 62):
            continue
        cur += so
        out.append((cur, at))
    return out


def parse_wfdb_qtdb(raw: bytes) -> List[Tuple[int, int]]:
    out: List[Tuple[int, int]] = []
    cur = 0
    i = 0
    n = len(raw)
    while i + 1 < n:
        b1, b2 = raw[i], raw[i + 1]
        i += 2
        so = b1 + (b2 & 3) * 256
        at = b2 >> 2
        if at == 59:
            if i + 4 <= n:
                hw = raw[i] + raw[i + 1] * 256
                lw = raw[i + 2] + raw[i + 3] * 256
                cur += hw * 65536 + lw
                i += 4
            continue
        elif at == 62:
            continue
        elif at == 63:
            if so > 0:
                i += so + (so % 2)
            continue
        elif at in (0, 60, 61):
            if at == 0 and so == 0 and i + 2 <= n and raw[i] == 0 and raw[i + 1] == 0:
                break
            continue
        cur += so
        out.append((cur, at))
    return out


def extract_manual_q_r_j_t_beats(anns: List[Tuple[int, int]], fs: float) -> List[Dict[str, float]]:
    """
    Matches each normal R-peak (type 1) to:
      - preceding '(' (type 39) without intervening p/t/N -> Q-onset
      - following ')' (type 40) before 't' -> QRS-offset (J-point)
      - following 't' (27) + ')' (40) before next R-peak -> T-end
      - next R-peak (type 1) -> next_R
    """
    r_indices = [idx for idx, (_, at) in enumerate(anns) if at == 1]
    beats: List[Dict[str, float]] = []
    for k in range(len(r_indices) - 1):
        ri = r_indices[k]
        ri_next = r_indices[k + 1]
        r_samp = anns[ri][0]
        next_r_samp = anns[ri_next][0]
        if next_r_samp <= r_samp:
            continue

        # Q-onset: look backward 1-2 tokens for '(' (39) not preceded immediately by 'p' (24) or 't' (27)
        q_samp = float("nan")
        if ri >= 1 and anns[ri - 1][1] == 39:
            q_samp = float(anns[ri - 1][0])

        # QRS-offset (J-point) and T-end between ri and ri_next
        j_samp = float("nan")
        t_end_samp = float("nan")
        if ri + 1 < ri_next and anns[ri + 1][1] == 40:
            j_samp = float(anns[ri + 1][0])
        for m in range(ri + 1, ri_next - 1):
            if anns[m][1] == 27 and anns[m + 1][1] == 40:
                t_end_samp = float(anns[m + 1][0])
                break

        if not np.isfinite(t_end_samp) or t_end_samp <= r_samp or t_end_samp >= next_r_samp:
            continue

        rr_ms = (next_r_samp - r_samp) / fs * 1000.0
        rt_ms = (t_end_samp - r_samp) / fs * 1000.0
        qt_ms = (t_end_samp - q_samp) / fs * 1000.0 if np.isfinite(q_samp) and q_samp < r_samp else float("nan")
        qr_ms = (r_samp - q_samp) / fs * 1000.0 if np.isfinite(q_samp) and q_samp < r_samp else float("nan")
        qrs_ms = (j_samp - q_samp) / fs * 1000.0 if np.isfinite(q_samp) and np.isfinite(j_samp) and j_samp > q_samp else float("nan")
        jt_ms = (t_end_samp - j_samp) / fs * 1000.0 if np.isfinite(j_samp) and t_end_samp > j_samp else float("nan")
        beats.append({
            "rr_ms": rr_ms,
            "rt_ms": rt_ms,
            "qt_ms": qt_ms,
            "qr_ms": qr_ms,
            "qrs_ms": qrs_ms,
            "jt_ms": jt_ms,
        })
    return beats


def parse_ecgdeli_atr(raw: bytes) -> List[Tuple[int, str]]:
    out: List[Tuple[int, str]] = []
    cur = 0
    pend: Optional[int] = None
    i = 0
    n = len(raw)
    while i + 1 < n:
        b1, b2 = raw[i], raw[i + 1]
        i += 2
        so = b1 + (b2 & 3) * 256
        at = b2 >> 2
        if at == 59:
            if i + 4 <= n:
                cur += struct.unpack("<i", raw[i : i + 4])[0]
                i += 4
        elif at == 63:
            if so > 0 and i + so <= n:
                txt = raw[i : i + so].decode("latin1", errors="ignore")
                txt = "".join(ch for ch in txt if ord(ch) >= 32).strip()
                i += so + (so % 2)
                if pend is not None and txt and not txt.startswith("#"):
                    out.append((pend, txt.lower()))
                    pend = None
            else:
                if so > 0:
                    i += so + (so % 2)
        elif at == 22:
            cur += so
            pend = cur
        elif at in (0, 60, 61, 62):
            continue
        else:
            if at > 0:
                cur += so
    return out


def extract_ecgdeli_q_r_j_t_beats(anns: List[Tuple[int, str]], fs: float = 500.0) -> List[Dict[str, float]]:
    q_on = np.array([s for s, lbl in anns if "qrs onset" in lbl], dtype=float)
    r_pk = np.array([s for s, lbl in anns if "r peak" in lbl], dtype=float)
    j_pt = np.array([s for s, lbl in anns if "qrs offset" in lbl], dtype=float)
    t_off = np.array([s for s, lbl in anns if "t-wave offset" in lbl or "t wave offset" in lbl], dtype=float)

    beats: List[Dict[str, float]] = []
    if len(r_pk) < 2 or len(t_off) == 0:
        return beats

    for k in range(len(r_pk) - 1):
        r = r_pk[k]
        r_next = r_pk[k + 1]
        r_prev = r_pk[k - 1] if k > 0 else -1e9
        t_cands = t_off[(t_off > r) & (t_off < r_next)]
        if len(t_cands) == 0:
            continue
        te = t_cands[0]
        # Nearest QRS onset before R (within 120 ms)
        q_cands = q_on[(q_on < r) & (q_on > max(r_prev, r - 0.14 * fs))]
        q = q_cands[-1] if len(q_cands) > 0 else float("nan")
        # Nearest QRS offset after R and before T-end (within 140 ms of R)
        j_cands = j_pt[(j_pt > r) & (j_pt < min(te, r + 0.16 * fs))]
        j = j_cands[0] if len(j_cands) > 0 else float("nan")

        rr_ms = (r_next - r) / fs * 1000.0
        rt_ms = (te - r) / fs * 1000.0
        # Apply identical beat-level quality filter as apply_quality_filters.m for PTB-XL!
        rr_s = rr_ms / 1000.0
        rt_s = rt_ms / 1000.0
        cdc = rt_s / rr_s if rr_s > 0 else float("nan")
        if not (0.3 < rr_s < 3.0 and 0.15 < rt_s < 0.60 and 0.2 < cdc < 0.6 and rt_s < rr_s):
            continue

        qt_ms = (te - q) / fs * 1000.0 if np.isfinite(q) and (0.004 * fs <= (r - q) <= 0.14 * fs) else float("nan")
        qr_ms = (r - q) / fs * 1000.0 if np.isfinite(qt_ms) else float("nan")
        qrs_ms = (j - q) / fs * 1000.0 if np.isfinite(qt_ms) and np.isfinite(j) and (0.04 * fs <= (j - q) <= 0.24 * fs) else float("nan")
        jt_ms = (te - j) / fs * 1000.0 if np.isfinite(j) and te > j else float("nan")
        beats.append({
            "rr_ms": rr_ms,
            "rt_ms": rt_ms,
            "qt_ms": qt_ms,
            "qr_ms": qr_ms,
            "qrs_ms": qrs_ms,
            "jt_ms": jt_ms,
        })
    return beats


def parse_ptb_doc_annotations(raw_doc: bytes) -> Dict[Tuple[str, str], Tuple[float, float]]:
    chars = "".join(chr(b) if (32 <= b < 127 or b in (9, 10, 13)) else " " for b in raw_doc)
    tokens = chars.split()
    cur_p: Optional[int] = None
    mapping: Dict[Tuple[str, str], Tuple[float, float]] = {}
    i = 0
    n = len(tokens)
    while i < n:
        tok = tokens[i]
        m = re.match(r"^patient(\d+)$", tok)
        if m:
            cur_p = int(m.group(1))
            i += 1
            continue
        tc = tok.replace("_", "")
        mr = re.match(r"^(s\d{4})([lab]?)re$", tc)
        if mr and cur_p is not None:
            rbase, rsuf = mr.group(1), mr.group(2)
            rfull = f"{rbase}{rsuf}_re" if rsuf else f"{rbase}_re"
            rb = f"{rbase}_re"
            vals: List[int] = []
            j = i + 1
            while j < n and len(vals) < 12:
                nt = tokens[j]
                if re.match(r"^patient\d+$", nt) or re.match(r"^s\d{4}[lab]?re$", nt.replace("_", "")):
                    break
                try:
                    v = float(nt)
                    if v.is_integer():
                        vals.append(int(v))
                except ValueError:
                    pass
                j += 1
            if len(vals) == 12 and vals[5] > 0 and vals[11] > 0:
                pfolder = f"patient{cur_p:03d}"
                for vname in [rfull.replace("_", ""), rfull, rb.replace("_", ""), rb]:
                    mapping.setdefault((pfolder, vname), (float(vals[5]), float(vals[11])))
            i = j
            continue
        i += 1
    return mapping


# ============================================================================
# MAIN REVISION SUITE
# ============================================================================

def main() -> None:
    t0_all = time.time()
    receipts: Dict[str, Any] = {
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "constants": {
            "inv_e": INV_E,
            "one_third": ONE_THIRD,
            "one_minus_inv_phi": PHI_COMP,
        },
    }

    print("=" * 72)
    print("CDC-ECG EXTENDED COMPARATOR, CALIBRATION & SENSITIVITY SUITE")
    print("=" * 72)

    # ------------------------------------------------------------------------
    # STEP 0: LOAD ALL 7 BEAT DATASETS & BUILD SAMPLE / BEAT-QC FLOW (WS4)
    # ------------------------------------------------------------------------
    print("\n[1/6] Loading all 7 beat-level CSVs and computing exact QC flow...")
    ludb_raw = pd.read_csv(PREPROC_DIR / "ludb_beats.csv")
    ptb_raw = pd.read_csv(PREPROC_DIR / "ptb_beats.csv")
    ptbxl_raw = pd.read_csv(PREPROC_DIR / "ptbxl_beats.csv")
    fantasia_raw = pd.read_csv(PREPROC_DIR / "fantasia_beats.csv")
    aa_raw = pd.read_csv(PREPROC_DIR / "autonomic_aging_beats.csv")
    qtdb_raw = pd.read_csv(PREPROC_DIR / "qtdb_beats.csv")
    code15_raw = pd.read_csv(PREPROC_DIR / "code15_beats.csv", dtype={"record_id": str, "recording_id": str, "sex": str})
    code15_exams = pd.read_csv(PREPROC_DIR / "code15_exams.csv", dtype={"patient_id": str, "exam_id": str})

    ludb_subj, ludb_qc = aggregate_beats_to_subjects(ludb_raw, "LUDB", apply_filters=False, group_mode="volunteer")
    ptb_subj, ptb_qc = aggregate_beats_to_subjects(ptb_raw, "PTB", apply_filters=True, group_mode="volunteer")
    ptb_min1_subj, ptb_min1_qc = aggregate_beats_to_subjects(ptb_raw, "PTB", apply_filters=True, group_mode="volunteer", min_beats=1)
    ptbxl_subj, ptbxl_qc = aggregate_beats_to_subjects(ptbxl_raw, "PTB-XL", apply_filters=True, group_mode="clinical", clamp_age=(300, 90))
    fantasia_subj, fantasia_qc = aggregate_beats_to_subjects(fantasia_raw, "Fantasia", apply_filters=True, group_mode="healthy_only")
    aa_subj, aa_qc = aggregate_beats_to_subjects(aa_raw, "AutonomicAging", apply_filters=True, group_mode="healthy_only", require_age=True)
    aa_noage_subj, aa_noage_qc = aggregate_beats_to_subjects(aa_raw, "AutonomicAging", apply_filters=True, group_mode="healthy_only", require_age=False)
    qtdb_subj, qtdb_qc = aggregate_beats_to_subjects(qtdb_raw, "QTDB", apply_filters=False, group_mode="qtdb", require_age=False)

    # CODE-15% distribution cohort (with 0.2 < CDC < 0.6, min_beats=0 to match analyze_code15.m!)
    c15_dist_subj, c15_dist_qc = aggregate_beats_to_subjects(
        code15_raw, "CODE-15%", apply_filters=True, group_mode="clinical", cdc_min=0.2, cdc_max=0.6, min_beats=0
    )
    # CODE-15% mortality cohort (CDCMin=0, CDCMax=1, min_beats=0 to match analyze_age_stratified_mortality.m!)
    c15_unfilt_subj, c15_mort_qc = aggregate_beats_to_subjects(
        code15_raw, "CODE-15%", apply_filters=True, group_mode="clinical", cdc_min=0.0, cdc_max=1.0, min_beats=0
    )

    # Pooled 5-DB hierarchical dataset (N = 20,129)
    all5 = pd.concat([ludb_subj, ptb_subj, ptbxl_subj, fantasia_subj, aa_subj], ignore_index=True)
    all5["Age_c"] = all5["Age"] - all5["Age"].mean()
    all5["delta_CDC"] = all5["CDC"] - INV_E
    all5["abs_dev_1e"] = np.abs(all5["delta_CDC"])

    # Verify exact match to saved hierarchical_subject_data.csv when MATLAB pipeline has been run
    hier_csv = RESULTS_DIR / "hierarchical_subject_data.csv"
    if hier_csv.exists():
        saved_hier = pd.read_csv(hier_csv)
        assert len(all5) == len(saved_hier) == 20129, f"Expected 20129, got {len(all5)}"
    else:
        assert len(all5) == 20129, f"Expected 20129, got {len(all5)}"
    assert int((all5["Group"] == "HealthyControl").sum()) == 1177
    assert int((all5["Group"] == "NonPathECG").sum()) == 8697
    assert int((all5["Group"] == "PathECG").sum()) == 10255
    print(f"  5-DB Hierarchical Cohort verified: N={len(all5)} (HC=1,177; NPE=8,697; PE=10,255)")

    # Merge CODE-15% mortality cohort with first-exam metadata & 6 clinical ECG flags!
    c15_exams_sorted = code15_exams.assign(
        pid_num=pd.to_numeric(code15_exams["patient_id"], errors="coerce"),
        eid_num=pd.to_numeric(code15_exams["exam_id"], errors="coerce"),
    ).sort_values(["pid_num", "eid_num"])
    c15_first = c15_exams_sorted.drop_duplicates(subset=["patient_id"], keep="first").copy()

    flag_cols = ["1dAVb", "RBBB", "LBBB", "SB", "ST", "AF"]
    for fc in flag_cols + ["death", "normal_ecg", "is_male"]:
        c15_first[fc] = c15_first[fc].astype(str).str.lower().isin(["true", "1"]).astype(int)
    c15_first["FollowUp_yrs"] = pd.to_numeric(c15_first["timey"], errors="coerce")

    c15_mort = c15_unfilt_subj.merge(
        c15_first[["patient_id", "FollowUp_yrs", "death", "normal_ecg", "is_male"] + flag_cols],
        left_on="record_id",
        right_on="patient_id",
        how="inner",
    )
    c15_mort = c15_mort.loc[
        np.isfinite(c15_mort["FollowUp_yrs"])
        & (c15_mort["FollowUp_yrs"] > 0)
        & np.isfinite(c15_mort["CDC"])
        & np.isfinite(c15_mort["Age"])
        & (c15_mort["Age"] > 0)
    ].reset_index(drop=True)
    c15_mort["Deceased"] = c15_mort["death"].astype(int)
    c15_mort["PathECG"] = (c15_mort["Group"] == "PathECG").astype(int)
    c15_mort["Male"] = c15_mort["Sex"].str.upper().isin(["M", "MALE"]).astype(int)
    c15_mort["CDC_dev"] = np.abs(c15_mort["CDC"] - INV_E)

    assert len(c15_mort) == 214176, f"Expected 214176 mortality patients, got {len(c15_mort)}"
    assert int(c15_mort["Deceased"].sum()) == 7158, f"Expected 7158 deaths, got {int(c15_mort['Deceased'].sum())}"
    assert int((c15_mort["Group"] == "NonPathECG").sum()) == 91672
    print(f"  CODE-15% Mortality Cohort verified: N={len(c15_mort)} (Deaths=7,158; NPE=91,672; PE=122,504)")

    # Save QC reports without non-serializable sets
    def clean_qc(d: Dict[str, Any]) -> Dict[str, Any]:
        return {k: v for k, v in d.items() if k != "excluded_subjects"}

    receipts["sample_flow_and_qc"] = {
        "LUDB": {"enrolled_subjects": 200, "raw_records": 200, **clean_qc(ludb_qc)},
        "Fantasia": {"enrolled_subjects": 40, "raw_records": 40, **clean_qc(fantasia_qc)},
        "AutonomicAging_with_age": {"enrolled_subjects": 1121, "deposited_subjects": 1119, **clean_qc(aa_qc)},
        "AutonomicAging_all_valid": {"enrolled_subjects": 1121, "deposited_subjects": 1119, **clean_qc(aa_noage_qc)},
        "PTB_min2": {"enrolled_subjects": 290, "annotated_patients": 255, **clean_qc(ptb_qc)},
        "PTB_min1_sensitivity": {"enrolled_subjects": 290, "annotated_patients": 255, **clean_qc(ptb_min1_qc)},
        "PTB_XL": {"enrolled_patients": 18869, "raw_ecgs": 21799, **clean_qc(ptbxl_qc)},
        "CODE15_distribution": {
            "raw_exams": int(len(code15_exams)),
            "unique_patients_metadata": int(len(c15_first)),
            **clean_qc(c15_dist_qc),
        },
        "CODE15_mortality": {
            "raw_exams": int(len(code15_exams)),
            "unique_patients_metadata": int(len(c15_first)),
            **clean_qc(c15_mort_qc),
            "n_after_followup_merge": int(len(c15_mort)),
            "n_deaths": int(c15_mort["Deceased"].sum()),
            "median_followup_yrs": float(c15_mort["FollowUp_yrs"].median()),
            "iqr_followup_yrs": float(np.percentile(c15_mort["FollowUp_yrs"], 75) - np.percentile(c15_mort["FollowUp_yrs"], 25)),
            "ecg_flag_counts": {fc: int(c15_mort[fc].sum()) for fc in flag_cols},
        },
        "QTDB": {"enrolled_records": 105, **clean_qc(qtdb_qc)},
    }

    # ------------------------------------------------------------------------
    # STEP 1: WS0 BASELINE + WS3 (DISPERSION, WITHIN-DB, LODO, ANNOTTIER)
    # ------------------------------------------------------------------------
    print("\n[2/6] Running WS0 baseline verification & WS3 (dispersion, within-DB, LODO, AnnotTier)...")
    hc_df = all5.loc[all5["Group"] == "HealthyControl"].copy()
    npe_df = all5.loc[all5["Group"] == "NonPathECG"].copy()
    pe_df = all5.loc[all5["Group"] == "PathECG"].copy()

    # Primary LMM & AnnotTier LMM (statsmodels MixedLM)
    all5["Group_cat"] = pd.Categorical(all5["Group"], categories=["HealthyControl", "NonPathECG", "PathECG"])
    all5["Sex_cat"] = pd.Categorical(all5["Sex"], categories=["F", "M"])
    lmm_primary = smf.mixedlm("CDC ~ Age_c * C(Group_cat) * C(Sex_cat)", all5, groups=all5["Dataset"]).fit(reml=True)
    lmm_primary_ml = smf.mixedlm("CDC ~ Age_c * C(Group_cat) * C(Sex_cat)", all5, groups=all5["Dataset"]).fit(reml=False)
    lmm_annot_ml = smf.mixedlm("CDC ~ Age_c * C(Group_cat) * C(Sex_cat) + C(AnnotTier)", all5, groups=all5["Dataset"]).fit(reml=False)
    lmm_annot_reml = smf.mixedlm("CDC ~ Age_c * C(Group_cat) * C(Sex_cat) + C(AnnotTier)", all5, groups=all5["Dataset"]).fit(reml=True)

    def extract_mixedlm(res_obj: Any) -> Dict[str, Any]:
        fe = {}
        for nm in res_obj.fe_params.index:
            fe[str(nm)] = {
                "beta": float(res_obj.fe_params[nm]),
                "se": float(res_obj.bse_fe[nm]),
                "z": float(res_obj.tvalues[nm]),
                "p": float(res_obj.pvalues[nm]),
            }
        return {
            "loglik": float(res_obj.llf),
            "aic": float(-2.0 * res_obj.llf + 2.0 * (len(res_obj.fe_params) + 2)),
            "group_var": float(res_obj.cov_re.iloc[0, 0]),
            "resid_sd": float(math.sqrt(res_obj.scale)),
            "fixed_effects": fe,
        }

    # Unfiltered healthy volunteer check (N = 1,242 from Oct 26 working analysis)
    ludb_hc_unfilt, _ = aggregate_beats_to_subjects(ludb_raw[ludb_raw["group"].str.lower() == "healthy"], "LUDB", apply_filters=False, group_mode="healthy_only", require_age=False)
    ptb_hc_unfilt, _ = aggregate_beats_to_subjects(ptb_raw[ptb_raw["group"].str.lower() == "healthy"], "PTB", apply_filters=True, group_mode="healthy_only", cdc_min=0.0, cdc_max=1.0, min_beats=1, require_age=False)
    fan_hc_unfilt, _ = aggregate_beats_to_subjects(fantasia_raw, "Fantasia", apply_filters=True, group_mode="healthy_only", cdc_min=0.0, cdc_max=1.0, min_beats=1, require_age=False)
    aa_hc_unfilt, _ = aggregate_beats_to_subjects(aa_raw, "AutonomicAging", apply_filters=True, group_mode="healthy_only", cdc_min=0.0, cdc_max=1.0, min_beats=1, require_age=False)
    hc_unfilt_1242 = pd.concat([ludb_hc_unfilt, ptb_hc_unfilt, fan_hc_unfilt, aa_hc_unfilt], ignore_index=True)

    # Operating-point distributions & R3.2 tests against 1/e, 1/3, and 1 - 1/phi
    hc_mode_stats = kde_mode_bootstrap(hc_df["CDC"].to_numpy(), n_boot=5000, seed=42)
    npe_mode_stats = kde_mode_bootstrap(npe_df["CDC"].to_numpy(), n_boot=2000, seed=42)
    pe_mode_stats = kde_mode_bootstrap(pe_df["CDC"].to_numpy(), n_boot=2000, seed=42)
    hc_unfilt_stats = kde_mode_bootstrap(hc_unfilt_1242["CDC"].to_numpy(), n_boot=2000, seed=42)

    t_1e = stats.ttest_1samp(hc_df["CDC"].to_numpy(), INV_E)
    t_13 = stats.ttest_1samp(hc_df["CDC"].to_numpy(), ONE_THIRD)
    t_phi = stats.ttest_1samp(hc_df["CDC"].to_numpy(), PHI_COMP)
    w_1e = stats.wilcoxon(hc_df["CDC"].to_numpy() - INV_E)
    w_13 = stats.wilcoxon(hc_df["CDC"].to_numpy() - ONE_THIRD)
    w_phi = stats.wilcoxon(hc_df["CDC"].to_numpy() - PHI_COMP)

    # Within-database contrasts & age slopes (R2.4)
    within_db: Dict[str, Any] = {}
    for db_name, sub_df in [
        ("LUDB", ludb_subj),
        ("PTB_min2", ptb_subj),
        ("PTB_min1", ptb_min1_subj),
        ("PTB-XL", ptbxl_subj),
        ("Fantasia", fantasia_subj),
        ("AutonomicAging", aa_subj),
        ("CODE-15%_dist", c15_dist_subj),
    ]:
        db_entry: Dict[str, Any] = {"n_total": int(len(sub_df)), "groups": {}}
        for grp in ["HealthyControl", "NonPathECG", "PathECG"]:
            gdf = sub_df.loc[sub_df["Group"] == grp]
            if len(gdf) >= 5:
                db_entry["groups"][grp] = {
                    "distribution": kde_mode_bootstrap(gdf["CDC"].to_numpy(), n_boot=1000, seed=42),
                    "age_slope_cdc": ols_slope_summary(gdf["Age"].to_numpy(), gdf["CDC"].to_numpy()),
                    "hr_median": float(gdf["HR"].median()),
                    "hr_iqr": float(np.percentile(gdf["HR"], 75) - np.percentile(gdf["HR"], 25)),
                }
        # Two-group test if multiple groups present
        grps_present = [g for g in ["HealthyControl", "NonPathECG", "PathECG"] if (sub_df["Group"] == g).sum() >= 5]
        if len(grps_present) == 2:
            g0, g1 = grps_present
            v0 = sub_df.loc[sub_df["Group"] == g0, "CDC"].to_numpy()
            v1 = sub_df.loc[sub_df["Group"] == g1, "CDC"].to_numpy()
            u_stat, p_mw = stats.mannwhitneyu(v0, v1, alternative="two-sided")
            # Age- and sex-adjusted OLS group contrast within database
            sub2 = sub_df.loc[sub_df["Group"].isin([g0, g1])].copy()
            sub2["Age_c"] = sub2["Age"] - sub2["Age"].mean()
            sub2["is_g1"] = (sub2["Group"] == g1).astype(int)
            sub2["is_male"] = sub2["Sex"].str.upper().isin(["M", "MALE"]).astype(int)
            ols_adj = smf.ols("CDC ~ Age_c * is_g1 + is_male", data=sub2).fit()
            db_entry["contrast"] = {
                "groups": f"{g1}_vs_{g0}",
                "cohens_d": cohens_d(v0, v1),
                "mannwhitney_p": float(p_mw),
                "adj_group_beta": float(ols_adj.params["is_g1"]),
                "adj_group_se": float(ols_adj.bse["is_g1"]),
                "adj_group_p": float(ols_adj.pvalues["is_g1"]),
                "adj_age_x_group_beta": float(ols_adj.params["Age_c:is_g1"]),
                "adj_age_x_group_p": float(ols_adj.pvalues["Age_c:is_g1"]),
            }
        within_db[db_name] = db_entry

    # Leave-one-database-out (LODO) sensitivity (R2.4)
    lodo_results: Dict[str, Any] = {}
    for drop_db in ["LUDB", "PTB", "PTB-XL", "Fantasia", "AutonomicAging"]:
        sub = all5.loc[all5["Dataset"] != drop_db].copy()
        sub["Age_c"] = sub["Age"] - sub["Age"].mean()
        present_groups = [g for g in ["HealthyControl", "NonPathECG", "PathECG"] if (sub["Group"] == g).sum() > 0]
        entry: Dict[str, Any] = {
            "n_remaining": int(len(sub)),
            "group_counts": {g: int((sub["Group"] == g).sum()) for g in present_groups},
            "ols_age_slopes": {
                g: ols_slope_summary(sub.loc[sub["Group"] == g, "Age"].to_numpy(), sub.loc[sub["Group"] == g, "CDC"].to_numpy())
                for g in present_groups
            },
        }
        sub["Group_cat"] = pd.Categorical(sub["Group"], categories=present_groups)
        sub["Sex_cat"] = pd.Categorical(sub["Sex"], categories=["F", "M"])
        try:
            lmm_sub = smf.mixedlm("CDC ~ Age_c * C(Group_cat) * C(Sex_cat)", sub, groups=sub["Dataset"]).fit(reml=True)
            entry["lmm"] = extract_mixedlm(lmm_sub)
        except Exception as exc:
            ols_sub = smf.ols("CDC ~ Age_c * C(Group_cat) * C(Sex_cat) + C(Dataset)", data=sub).fit()
            entry["ols_fixed_db_fallback"] = str(exc)
            entry["ols_params"] = {k: float(v) for k, v in ols_sub.params.to_dict().items()}
        lodo_results[f"drop_{drop_db}"] = entry

    # Annotation-tier-stratified summaries (R2.4)
    annot_strat: Dict[str, Any] = {}
    for tier_lbl in sorted(all5["AnnotTier"].unique()):
        tdf = all5.loc[all5["AnnotTier"] == tier_lbl]
        annot_strat[str(tier_lbl)] = {
            "n_total": int(len(tdf)),
            "datasets": sorted(tdf["Dataset"].unique().tolist()),
            "groups": {
                g: {
                    "n": int((tdf["Group"] == g).sum()),
                    "median_cdc": float(tdf.loc[tdf["Group"] == g, "CDC"].median()),
                    "iqr_cdc": float(np.percentile(tdf.loc[tdf["Group"] == g, "CDC"], 75) - np.percentile(tdf.loc[tdf["Group"] == g, "CDC"], 25)),
                    "age_slope": ols_slope_summary(
                        tdf.loc[tdf["Group"] == g, "Age"].to_numpy(),
                        tdf.loc[tdf["Group"] == g, "CDC"].to_numpy(),
                    ),
                }
                for g in ["HealthyControl", "NonPathECG", "PathECG"]
                if (tdf["Group"] == g).sum() >= 5
            },
        }

    # Cross-sectional Healthy Control dispersion & quantile regressions (R2.3)
    age_bins = [0, 30, 40, 50, 60, 70, 200]
    age_bin_labels = ["<30", "30-39", "40-49", "50-59", "60-69", "70+"]
    hc_df["AgeDecade"] = pd.cut(hc_df["Age"], bins=age_bins, labels=age_bin_labels, right=False)
    hc_disp_bins = []
    bin_arrays = []
    for bl in age_bin_labels:
        bdf = hc_df.loc[hc_df["AgeDecade"] == bl, "delta_CDC"].to_numpy()
        bin_arrays.append(bdf)
        hc_disp_bins.append({
            "age_band": bl,
            "n": int(len(bdf)),
            "mean_dcdc": float(np.mean(bdf)),
            "median_dcdc": float(np.median(bdf)),
            "sd_dcdc": float(np.std(bdf, ddof=1)),
            "var_dcdc": float(np.var(bdf, ddof=1)),
            "iqr_dcdc": float(np.percentile(bdf, 75) - np.percentile(bdf, 25)),
            "p90_minus_p10": float(np.percentile(bdf, 90) - np.percentile(bdf, 10)),
        })
    lev_stat, lev_p = stats.levene(*bin_arrays, center="median")
    ols_hc = sm.OLS(hc_df["delta_CDC"].to_numpy(), sm.add_constant(hc_df["Age"].to_numpy())).fit()
    bp_lm, bp_lm_p, bp_f, bp_f_p = het_breuschpagan(ols_hc.resid, ols_hc.model.exog)
    abs_dcdc_slope = ols_slope_summary(hc_df["Age"].to_numpy(), np.abs(hc_df["delta_CDC"].to_numpy()))

    qreg_slopes = {}
    X_qr = sm.add_constant(hc_df["Age"].to_numpy())
    y_qr = hc_df["delta_CDC"].to_numpy()
    for q in [0.10, 0.25, 0.50, 0.75, 0.90]:
        qr_res = QuantReg(y_qr, X_qr).fit(q=q)
        qreg_slopes[f"q{int(q*100)}"] = {
            "intercept": float(qr_res.params[0]),
            "slope_per_yr": float(qr_res.params[1]),
            "se_per_yr": float(qr_res.bse[1]),
            "slope_per_dec": float(qr_res.params[1] * 10.0),
            "p_value": float(qr_res.pvalues[1]),
        }

    receipts["ws0_and_ws3_aging_lmm"] = {
        "lmm_primary_reml": extract_mixedlm(lmm_primary),
        "lmm_primary_ml": extract_mixedlm(lmm_primary_ml),
        "lmm_annottier_reml": extract_mixedlm(lmm_annot_reml),
        "lmm_annottier_ml": extract_mixedlm(lmm_annot_ml),
        "delta_aic_ml_annot_minus_primary": float(
            (-2.0 * lmm_annot_ml.llf + 2.0 * (len(lmm_annot_ml.fe_params) + 2))
            - (-2.0 * lmm_primary_ml.llf + 2.0 * (len(lmm_primary_ml.fe_params) + 2))
        ),
        "group_distributions": {
            "HealthyControl_1177": hc_mode_stats,
            "HealthyControl_unfiltered_1242": hc_unfilt_stats,
            "NonPathECG_8697": npe_mode_stats,
            "PathECG_10255": pe_mode_stats,
        },
        "r3_2_candidate_constants_vs_hc1177": {
            "vs_inv_e_0.3679": {"diff_mean": float(hc_df["CDC"].mean() - INV_E), "t": float(t_1e.statistic), "p_ttest": float(t_1e.pvalue), "p_wilcoxon": float(w_1e.pvalue), "in_mode_95ci": hc_mode_stats["inv_e_in_ci"]},
            "vs_one_third_0.3333": {"diff_mean": float(hc_df["CDC"].mean() - ONE_THIRD), "t": float(t_13.statistic), "p_ttest": float(t_13.pvalue), "p_wilcoxon": float(w_13.pvalue), "in_mode_95ci": hc_mode_stats["one_third_in_ci"]},
            "vs_1_minus_inv_phi_0.3820": {"diff_mean": float(hc_df["CDC"].mean() - PHI_COMP), "t": float(t_phi.statistic), "p_ttest": float(t_phi.pvalue), "p_wilcoxon": float(w_phi.pvalue), "in_mode_95ci": hc_mode_stats["phi_comp_in_ci"]},
        },
        "ols_group_trajectories": {
            g: {
                "CDC": ols_slope_summary(gdf["Age"].to_numpy(), gdf["CDC"].to_numpy()),
                "RT_ms": ols_slope_summary(gdf["Age"].to_numpy(), gdf["RT_ms"].to_numpy()),
                "RR_ms": ols_slope_summary(gdf["Age"].to_numpy(), gdf["RR_ms"].to_numpy()),
                "Dias_ms": ols_slope_summary(gdf["Age"].to_numpy(), gdf["Dias_ms"].to_numpy()),
                "HR": ols_slope_summary(gdf["Age"].to_numpy(), gdf["HR"].to_numpy()),
            }
            for g, gdf in [("HealthyControl", hc_df), ("NonPathECG", npe_df), ("PathECG", pe_df)]
        },
        "r2_3_hc_dispersion": {
            "age_decade_bins": hc_disp_bins,
            "brown_forsythe_levene_F": float(lev_stat),
            "brown_forsythe_levene_p": float(lev_p),
            "breusch_pagan_lm": float(bp_lm),
            "breusch_pagan_p": float(bp_lm_p),
            "abs_dcdc_age_slope": abs_dcdc_slope,
            "quantile_regressions_dcdc_vs_age": qreg_slopes,
        },
        "r2_4_within_database": within_db,
        "r2_4_leave_one_database_out": lodo_results,
        "r2_4_annotation_tier_stratified": annot_strat,
    }

    # ------------------------------------------------------------------------
    # STEP 2: WS2 PART A — HC QTc/RTc AGING DISSOCIATION & ZIP FIDUCIALS
    # ------------------------------------------------------------------------
    print("\n[3/6] Running WS2 Part A (HC RTc/QTc dissociation + streaming WFDB Q-onset/J-point from zip)...")

    # Fixed-HR projected CDC: using empirical CDC ~ HR or RT ~ RR slope in HC, plus QTc-implied fixed RR=1000ms!
    # At fixed RR_ref = median(HC RR_ms), uncompensated RT(age)/RR_ref rises at slope(RT_ms)/RR_ref!
    hc_med_rr_ms = float(hc_df["RR_ms"].median())
    hc_df["CDC_fixed_median_RR"] = hc_df["RT_ms"] / hc_med_rr_ms
    hc_df["CDC_fixed_60bpm_RR1000"] = hc_df["RT_ms"] / 1000.0

    hc_comparator_slopes = {}
    for col_nm in [
        "CDC", "RT_ms", "RR_ms", "Dias_ms", "HR",
        "RTc_Bazett", "RTc_Frid", "RTc_Fram", "RTc_Hodges",
        "SD_ratio", "CDC_fixed_median_RR", "CDC_fixed_60bpm_RR1000",
    ]:
        hc_comparator_slopes[col_nm] = ols_slope_summary(hc_df["Age"].to_numpy(), hc_df[col_nm].to_numpy())

    cdc_hc_slp = hc_comparator_slopes["CDC"]
    hc_tost = {
        "bound_0.002_per_dec": tost_slope_per_dec(cdc_hc_slp["slope_per_dec"], cdc_hc_slp["se_per_dec"], cdc_hc_slp["df_resid"], 0.002),
        "bound_0.003_per_dec": tost_slope_per_dec(cdc_hc_slp["slope_per_dec"], cdc_hc_slp["se_per_dec"], cdc_hc_slp["df_resid"], 0.003),
        "bound_0.005_per_dec": tost_slope_per_dec(cdc_hc_slp["slope_per_dec"], cdc_hc_slp["se_per_dec"], cdc_hc_slp["df_resid"], 0.005),
    }

    # Export HC comparator subject table for Main Figure 3
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    hc_df.to_csv(RESULTS_DIR / "r1_hc_comparators.csv", index=False)

    # Load pre-extracted WFDB fiducials + PTB-XL SCP rhythm flags from the Zenodo dataset (data/preprocessed/)
    # when raw WFDB archive is not mounted; otherwise stream directly from ZIP_PATH.
    pre_fid_csv = PREPROC_DIR / "wfdb_fiducial_qt_jt_subjects.csv"
    if not pre_fid_csv.exists():
        pre_fid_csv = RESULTS_DIR / "r1_fiducial_qt_jt_subjects.csv"
    pre_scp_csv = PREPROC_DIR / "ptbxl_scp_rhythm_flags.csv"

    if not ZIP_PATH.exists():
        if not pre_fid_csv.exists():
            raise FileNotFoundError(
                f"Neither raw WFDB archive ({ZIP_PATH}) nor pre-extracted fiducial CSV ({pre_fid_csv}) found. "
                "Place wfdb_fiducial_qt_jt_subjects.csv from Zenodo (10.5281/zenodo.19246122) into data/preprocessed/."
            )
        fid_all = pd.read_csv(pre_fid_csv)
        fid_all.to_csv(RESULTS_DIR / "r1_fiducial_qt_jt_subjects.csv", index=False)
        subj_scp_flags: Dict[str, Dict[str, bool]] = {}
        if pre_scp_csv.exists():
            scp_df = pd.read_csv(pre_scp_csv)
            for r_s in scp_df.itertuples(index=False):
                subj_scp_flags[str(r_s.unique_subject_id)] = {
                    "bbb": bool(r_s.scp_bbb),
                    "af": bool(r_s.scp_af),
                    "paced": bool(r_s.scp_paced),
                    "ectopy": bool(r_s.scp_ectopy),
                    "stt": False,
                    "sbrad": bool(r_s.scp_sbrad),
                }
        elif "scp_bbb" in fid_all.columns:
            for r_s in fid_all.loc[fid_all["Dataset"] == "PTB-XL"].itertuples(index=False):
                subj_scp_flags[str(r_s.unique_subject_id)] = {
                    "bbb": bool(r_s.scp_bbb),
                    "af": bool(r_s.scp_af),
                    "paced": bool(r_s.scp_paced),
                    "ectopy": bool(r_s.scp_ectopy),
                    "stt": False,
                    "sbrad": bool(r_s.scp_sbrad),
                }
        print(f"  Loaded pre-extracted WFDB fiducial table ({len(fid_all):,} subjects) & PTB-XL SCP flags ({len(subj_scp_flags):,}).")
    else:
        # Stream LUDB, QTDB, PTB, and PTB-XL true Q-onset & J-point annotations from raw WFDB zip
        t_zip0 = time.time()
        zf = zipfile.ZipFile(ZIP_PATH, "r")

        # 1) LUDB (200 subjects, manual Q-onset, R-peak, J-point, T-end)
        ludb_meta = ludb_subj.set_index("record_id")
        ludb_fid_rows = []
        for subj_num in range(1, 201):
            rid = str(subj_num)
            if rid not in ludb_meta.index:
                continue
            zpath = f"CDC Analysis/lobachevsky-university-electrocardiography-database-1.0.1/data/{subj_num}.ii"
            anns = parse_wfdb_ludb(zf.read(zpath))
            bts = extract_manual_q_r_j_t_beats(anns, fs=500.0)
            if not bts:
                continue
            bdf = pd.DataFrame(bts)
            mrow = ludb_meta.loc[rid]
            rr_s = bdf["rr_ms"].median() / 1000.0
            qt_m = float(bdf["qt_ms"].median())
            rt_m = float(bdf["rt_ms"].median())
            qr_m = float(bdf["qr_ms"].median())
            qrs_m = float(bdf["qrs_ms"].median())
            jt_m = float(bdf["jt_ms"].median())
            rr_m = float(bdf["rr_ms"].median())
            ludb_fid_rows.append({
                "unique_subject_id": f"LUDB_{rid}",
                "Dataset": "LUDB",
                "AnnotTier": "manual",
                "Group": mrow["Group"],
                "Age": float(mrow["Age"]),
                "Sex": mrow["Sex"],
                "source_subset": mrow["source_subset"],
                "RR_ms": rr_m,
                "RT_ms": rt_m,
                "QT_ms": qt_m,
                "QR_ms": qr_m,
                "QRS_ms": qrs_m,
                "JT_ms": jt_m,
                "CDC_RT_RR": float((bdf["rt_ms"] / bdf["rr_ms"]).median()),
                "QT_RR": float((bdf["qt_ms"] / bdf["rr_ms"]).median()),
                "JT_RR": float((bdf["jt_ms"] / bdf["rr_ms"]).median()),
                "QTc_Bazett": qt_m / math.sqrt(rr_s) if rr_s > 0 and np.isfinite(qt_m) else float("nan"),
                "QTc_Frid": qt_m / (rr_s ** (1.0 / 3.0)) if rr_s > 0 and np.isfinite(qt_m) else float("nan"),
                "QTc_Fram": qt_m + 154.0 * (1.0 - rr_s) if rr_s > 0 and np.isfinite(qt_m) else float("nan"),
                "JTc_Bazett": jt_m / math.sqrt(rr_s) if rr_s > 0 and np.isfinite(jt_m) else float("nan"),
                "JTc_Frid": jt_m / (rr_s ** (1.0 / 3.0)) if rr_s > 0 and np.isfinite(jt_m) else float("nan"),
            })

        # 2) PTB (5-referee median Q-onset & T-end from 12938_2006_174_MOESM1_ESM.doc matched to ptb_beats.csv)
        ptb_doc_map = parse_ptb_doc_annotations(
            zf.read("CDC Analysis/ptb-diagnostic-ecg-database-1.0.0/12938_2006_174_MOESM1_ESM.doc")
        )
        ptb_b_work = ptb_raw.copy()
        q_samps = []
        for _, r in ptb_b_work.iterrows():
            key = (str(r["record_id"]), str(r["recording_id"]))
            if key in ptb_doc_map:
                q_ms, _ = ptb_doc_map[key]
                q_samps.append(round(q_ms * float(r["fs"]) / 1000.0))
            else:
                q_samps.append(np.nan)
        ptb_b_work["q_onset_sample"] = q_samps
        ptb_mask_min1, _ = apply_quality_filters_py(ptb_b_work, min_beats=1)
        ptb_b_filt = ptb_b_work.loc[ptb_mask_min1].copy()
        fs_ptb = ptb_b_filt["fs"].to_numpy(dtype=float)
        ptb_b_filt["rr_ms"] = (ptb_b_filt["next_r_sample"] - ptb_b_filt["r_sample"]) / fs_ptb * 1000.0
        ptb_b_filt["rt_ms"] = (ptb_b_filt["t_end_sample"] - ptb_b_filt["r_sample"]) / fs_ptb * 1000.0
        ptb_b_filt["qt_ms"] = np.where(
            (ptb_b_filt["q_onset_sample"] < ptb_b_filt["r_sample"]) & ((ptb_b_filt["r_sample"] - ptb_b_filt["q_onset_sample"]) / fs_ptb <= 0.14),
            (ptb_b_filt["t_end_sample"] - ptb_b_filt["q_onset_sample"]) / fs_ptb * 1000.0,
            np.nan,
        )
        ptb_b_filt["qr_ms"] = ptb_b_filt["qt_ms"] - ptb_b_filt["rt_ms"]

        ptb_fid_rows = []
        for uid, grp_df in ptb_b_filt.groupby("unique_subject_id"):
            age_v = float(grp_df["age"].iloc[0])
            if not np.isfinite(age_v) or age_v <= 0:
                continue
            rr_m = float(grp_df["rr_ms"].median())
            rr_s = rr_m / 1000.0
            rt_m = float(grp_df["rt_ms"].median())
            qt_m = float(grp_df["qt_ms"].median())
            qr_m = float(grp_df["qr_ms"].median())
            raw_g = str(grp_df["group"].iloc[0]).lower()
            ptb_fid_rows.append({
                "unique_subject_id": str(uid),
                "Dataset": "PTB",
                "AnnotTier": "manual_t_auto_r",
                "Group": "HealthyControl" if raw_g == "healthy" else "PathECG",
                "n_beats": int(len(grp_df)),
                "in_min2_cohort": bool(len(grp_df) >= 2),
                "Age": age_v,
                "Sex": str(grp_df["sex"].iloc[0]),
                "source_subset": str(grp_df["source_subset"].iloc[0]),
                "RR_ms": rr_m,
                "RT_ms": rt_m,
                "QT_ms": qt_m,
                "QR_ms": qr_m,
                "QRS_ms": float("nan"),
                "JT_ms": float("nan"),
                "CDC_RT_RR": float((grp_df["rt_ms"] / grp_df["rr_ms"]).median()),
                "QT_RR": float((grp_df["qt_ms"] / grp_df["rr_ms"]).median()),
                "JT_RR": float("nan"),
                "QTc_Bazett": qt_m / math.sqrt(rr_s) if rr_s > 0 and np.isfinite(qt_m) else float("nan"),
                "QTc_Frid": qt_m / (rr_s ** (1.0 / 3.0)) if rr_s > 0 and np.isfinite(qt_m) else float("nan"),
                "QTc_Fram": qt_m + 154.0 * (1.0 - rr_s) if rr_s > 0 and np.isfinite(qt_m) else float("nan"),
                "JTc_Bazett": float("nan"),
                "JTc_Frid": float("nan"),
            })

        # 3) QTDB (105 Holter excerpts, manual Q-onset, R-peak, J-point, T-end)
        qtdb_names = set(zf.namelist())
        qtdb_meta = qtdb_subj.set_index("record_id")
        qtdb_fid_rows = []
        for rid, mrow in qtdb_meta.iterrows():
            ann_zpath = None
            for ext in ["q1c", "pu0", "qt1", "man"]:
                cand = f"CDC Analysis/qt-database-1.0.0/{rid}.{ext}"
                if cand in qtdb_names:
                    ann_zpath = cand
                    break
            if ann_zpath is None:
                continue
            anns = parse_wfdb_qtdb(zf.read(ann_zpath))
            bts = extract_manual_q_r_j_t_beats(anns, fs=250.0)
            if not bts:
                continue
            bdf = pd.DataFrame(bts)
            rr_m = float(bdf["rr_ms"].median())
            rr_s = rr_m / 1000.0
            qt_m = float(bdf["qt_ms"].median())
            jt_m = float(bdf["jt_ms"].median())
            qtdb_fid_rows.append({
                "unique_subject_id": f"QTDB_{rid}",
                "Dataset": "QTDB",
                "AnnotTier": "manual",
                "Group": mrow["Group"],
                "Age": float("nan"),
                "Sex": "",
                "source_subset": mrow["source_subset"],
                "RR_ms": rr_m,
                "RT_ms": float(bdf["rt_ms"].median()),
                "QT_ms": qt_m,
                "QR_ms": float(bdf["qr_ms"].median()),
                "QRS_ms": float(bdf["qrs_ms"].median()),
                "JT_ms": jt_m,
                "CDC_RT_RR": float((bdf["rt_ms"] / bdf["rr_ms"]).median()),
                "QT_RR": float((bdf["qt_ms"] / bdf["rr_ms"]).median()),
                "JT_RR": float((bdf["jt_ms"] / bdf["rr_ms"]).median()),
                "QTc_Bazett": qt_m / math.sqrt(rr_s) if rr_s > 0 and np.isfinite(qt_m) else float("nan"),
                "QTc_Frid": qt_m / (rr_s ** (1.0 / 3.0)) if rr_s > 0 and np.isfinite(qt_m) else float("nan"),
                "QTc_Fram": qt_m + 154.0 * (1.0 - rr_s) if rr_s > 0 and np.isfinite(qt_m) else float("nan"),
                "JTc_Bazett": jt_m / math.sqrt(rr_s) if rr_s > 0 and np.isfinite(jt_m) else float("nan"),
                "JTc_Frid": jt_m / (rr_s ** (1.0 / 3.0)) if rr_s > 0 and np.isfinite(jt_m) else float("nan"),
            })

        # 4) PTB-XL (18,693 subjects + ptbxl_database.csv full scp_codes for rhythm/conduction exclusion!)
        ptbxl_db_bytes = zf.read("CDC Analysis/ptb-xl-a-large-publicly-available-electrocardiography-dataset-1.0.3/ptbxl_database.csv")
        ptbxl_db = pd.read_csv(io.BytesIO(ptbxl_db_bytes))
        ptbxl_db["unique_subject_id"] = ptbxl_db["patient_id"].apply(lambda p: f"PTBXL_patient{int(float(p)):05d}")

        # Parse multi-label scp_codes per unique_subject_id for rhythm & conduction sensitivity (WS4 / R2.5)!
        bbb_set = {"LBBB", "RBBB", "CLBBB", "CRBBB", "IRBBB", "LAFB", "LPFB", "IVCD", "WPW", "AVB", "1AVB", "2AVB", "3AVB"}
        af_set = {"AFIB", "AFLT"}
        pace_set = {"PACE"}
        ectopy_set = {"PVC", "PAC", "BIGU", "TRIGU"}
        stt_set = {"ISC_", "ISCA", "ISCI", "ISCAL", "ISCAS", "ISCIN", "ISCIL", "ISCLA", "STTC", "STD_", "STE_", "NST_", "NDT", "LNGQT", "INVT"}
        brady_set = {"SBRAD"}

        subj_scp_flags: Dict[str, Dict[str, bool]] = {}
        for _, row in ptbxl_db[["unique_subject_id", "scp_codes"]].iterrows():
            uid = row["unique_subject_id"]
            s_raw = str(row["scp_codes"])
            codes = set(re.findall(r"'([A-Za-z0-9_]+)'", s_raw))
            cur_f = subj_scp_flags.setdefault(uid, {"bbb": False, "af": False, "paced": False, "ectopy": False, "stt": False, "sbrad": False})
            if codes & bbb_set:
                cur_f["bbb"] = True
            if codes & af_set:
                cur_f["af"] = True
            if codes & pace_set:
                cur_f["paced"] = True
            if codes & ectopy_set:
                cur_f["ectopy"] = True
            if codes & stt_set:
                cur_f["stt"] = True
            if codes & brady_set:
                cur_f["sbrad"] = True

        # Stream ECGDeli .atr files for the 18,693 PTB-XL subjects in ptbxl_subj
        ptbxl_rec_map = (
            ptbxl_raw[["unique_subject_id", "recording_id"]]
            .drop_duplicates()
            .groupby("unique_subject_id")["recording_id"]
            .apply(list)
            .to_dict()
        )
        ptbxl_meta = ptbxl_subj.set_index("unique_subject_id")
        ptbxl_fid_rows = []
        pxl_prefix = "CDC Analysis/ptb-xl-a-comprehensive-electrocardiographic-feature-dataset-1.0.1/fiducial_points/ecgdeli"

        for uid, mrow in ptbxl_meta.iterrows():
            rec_ids = ptbxl_rec_map.get(uid, [])
            subj_beats: List[Dict[str, float]] = []
            for rec_str in rec_ids:
                ecg_id = int(str(rec_str))
                subf = f"{(ecg_id // 1000) * 1000:05d}"
                zpath = f"{pxl_prefix}/{subf}/{ecg_id:05d}_points_lead_II.atr"
                try:
                    raw_atr = zf.read(zpath)
                except KeyError:
                    continue
                anns = parse_ecgdeli_atr(raw_atr)
                subj_beats.extend(extract_ecgdeli_q_r_j_t_beats(anns, fs=500.0))
            if len(subj_beats) < 2:
                continue
            bdf = pd.DataFrame(subj_beats)
            rr_m = float(bdf["rr_ms"].median())
            rr_s = rr_m / 1000.0
            qt_m = float(bdf["qt_ms"].median())
            jt_m = float(bdf["jt_ms"].median())
            ptbxl_fid_rows.append({
                "unique_subject_id": str(uid),
                "Dataset": "PTB-XL",
                "AnnotTier": "ecgdeli_automatic",
                "Group": mrow["Group"],
                "Age": float(mrow["Age"]),
                "Sex": mrow["Sex"],
                "source_subset": mrow["source_subset"],
                "RR_ms": rr_m,
                "RT_ms": float(bdf["rt_ms"].median()),
                "QT_ms": qt_m,
                "QR_ms": float(bdf["qr_ms"].median()),
                "QRS_ms": float(bdf["qrs_ms"].median()),
                "JT_ms": jt_m,
                "CDC_RT_RR": float((bdf["rt_ms"] / bdf["rr_ms"]).median()),
                "QT_RR": float((bdf["qt_ms"] / bdf["rr_ms"]).median()),
                "JT_RR": float((bdf["jt_ms"] / bdf["rr_ms"]).median()),
                "QTc_Bazett": qt_m / math.sqrt(rr_s) if rr_s > 0 and np.isfinite(qt_m) else float("nan"),
                "QTc_Frid": qt_m / (rr_s ** (1.0 / 3.0)) if rr_s > 0 and np.isfinite(qt_m) else float("nan"),
                "QTc_Fram": qt_m + 154.0 * (1.0 - rr_s) if rr_s > 0 and np.isfinite(qt_m) else float("nan"),
                "JTc_Bazett": jt_m / math.sqrt(rr_s) if rr_s > 0 and np.isfinite(jt_m) else float("nan"),
                "JTc_Frid": jt_m / (rr_s ** (1.0 / 3.0)) if rr_s > 0 and np.isfinite(jt_m) else float("nan"),
            })

        zf.close()
        print(f"  Streamed WFDB fiducial points in {time.time() - t_zip0:.1f}s: "
              f"LUDB={len(ludb_fid_rows)}, PTB={len(ptb_fid_rows)}, QTDB={len(qtdb_fid_rows)}, PTB-XL={len(ptbxl_fid_rows)}")

        fid_all = pd.concat(
            [pd.DataFrame(ludb_fid_rows), pd.DataFrame(ptb_fid_rows), pd.DataFrame(qtdb_fid_rows), pd.DataFrame(ptbxl_fid_rows)],
            ignore_index=True,
        )
        fid_all.to_csv(RESULTS_DIR / "r1_fiducial_qt_jt_subjects.csv", index=False)

    # Summarize RT/RR vs QT/RR vs JT/RR (R1.1, R1.3, R2.2)
    fid_5db = fid_all.loc[
        (fid_all["Dataset"].isin(["LUDB", "PTB-XL"]))
        | ((fid_all["Dataset"] == "PTB") & (fid_all["in_min2_cohort"] == True))
    ].copy()
    fid_hc_expert_all = fid_all.loc[
        (fid_all["Group"] == "HealthyControl") & (fid_all["Dataset"].isin(["LUDB", "PTB"]))
    ].copy()
    fid_hc_min2 = fid_5db.loc[fid_5db["Group"] == "HealthyControl"].copy()

    valid_qt = fid_5db.dropna(subset=["CDC_RT_RR", "QT_RR", "QR_ms"])
    valid_jt = fid_5db.dropna(subset=["CDC_RT_RR", "JT_RR", "QRS_ms"])
    r_rt_qt, p_rt_qt = stats.pearsonr(valid_qt["CDC_RT_RR"], valid_qt["QT_RR"])
    r_rt_jt, p_rt_jt = stats.pearsonr(valid_jt["CDC_RT_RR"], valid_jt["JT_RR"])

    fiducial_summary = {
        "n_subjects_with_true_qt": int(len(valid_qt)),
        "n_subjects_with_true_jt": int(len(valid_jt)),
        "corr_RT_RR_vs_QT_RR": {"r": float(r_rt_qt), "p": float(p_rt_qt)},
        "corr_RT_RR_vs_JT_RR": {"r": float(r_rt_jt), "p": float(p_rt_jt)},
        "expert_hc_ludb_plus_ptb_min1_n82": {
            "n": int(len(fid_hc_expert_all.dropna(subset=["QT_RR"]))),
            "RT_RR": kde_mode_bootstrap(fid_hc_expert_all["CDC_RT_RR"].to_numpy(), n_boot=2000),
            "QT_RR": kde_mode_bootstrap(fid_hc_expert_all["QT_RR"].to_numpy(), n_boot=2000),
            "QR_ms_median": float(fid_hc_expert_all["QR_ms"].median()),
            "QR_ms_iqr": float(np.percentile(fid_hc_expert_all["QR_ms"].dropna(), 75) - np.percentile(fid_hc_expert_all["QR_ms"].dropna(), 25)),
            "QT_minus_RT_ratio_median": float((fid_hc_expert_all["QT_RR"] - fid_hc_expert_all["CDC_RT_RR"]).median()),
            "age_slope_RT_RR": ols_slope_summary(fid_hc_expert_all["Age"].to_numpy(), fid_hc_expert_all["CDC_RT_RR"].to_numpy()),
            "age_slope_QT_RR": ols_slope_summary(fid_hc_expert_all["Age"].to_numpy(), fid_hc_expert_all["QT_RR"].to_numpy()),
            "age_slope_QTc_Bazett": ols_slope_summary(fid_hc_expert_all["Age"].to_numpy(), fid_hc_expert_all["QTc_Bazett"].to_numpy()),
            "age_slope_QTc_Frid": ols_slope_summary(fid_hc_expert_all["Age"].to_numpy(), fid_hc_expert_all["QTc_Frid"].to_numpy()),
        },
        "ludb_manual_only": {
            g: {
                "n": int((fid_all["Dataset"].eq("LUDB") & fid_all["Group"].eq(g)).sum()),
                "RT_RR_median": float(fid_all.loc[fid_all["Dataset"].eq("LUDB") & fid_all["Group"].eq(g), "CDC_RT_RR"].median()),
                "QT_RR_median": float(fid_all.loc[fid_all["Dataset"].eq("LUDB") & fid_all["Group"].eq(g), "QT_RR"].median()),
                "JT_RR_median": float(fid_all.loc[fid_all["Dataset"].eq("LUDB") & fid_all["Group"].eq(g), "JT_RR"].median()),
                "QR_ms_median": float(fid_all.loc[fid_all["Dataset"].eq("LUDB") & fid_all["Group"].eq(g), "QR_ms"].median()),
                "QRS_ms_median": float(fid_all.loc[fid_all["Dataset"].eq("LUDB") & fid_all["Group"].eq(g), "QRS_ms"].median()),
            }
            for g in ["HealthyControl", "PathECG"]
        },
        "ptbxl_npe_vs_pe_comparators": {},
    }
    pxl_fid = fid_5db.loc[fid_5db["Dataset"] == "PTB-XL"].copy()
    for mcol in ["CDC_RT_RR", "QT_RR", "JT_RR", "QTc_Bazett", "QTc_Frid", "QTc_Fram", "JTc_Bazett", "JTc_Frid", "QRS_ms", "QR_ms"]:
        v_npe = pxl_fid.loc[pxl_fid["Group"] == "NonPathECG", mcol].dropna().to_numpy()
        v_pe = pxl_fid.loc[pxl_fid["Group"] == "PathECG", mcol].dropna().to_numpy()
        _, p_mw = stats.mannwhitneyu(v_npe, v_pe, alternative="two-sided")
        fiducial_summary["ptbxl_npe_vs_pe_comparators"][mcol] = {
            "npe_median": float(np.median(v_npe)),
            "pe_median": float(np.median(v_pe)),
            "cohens_d": cohens_d(v_npe, v_pe),
            "mannwhitney_p": float(p_mw),
            "npe_age_slope": ols_slope_summary(
                pxl_fid.loc[pxl_fid["Group"] == "NonPathECG", "Age"].to_numpy(),
                pxl_fid.loc[pxl_fid["Group"] == "NonPathECG", mcol].to_numpy(),
            ),
            "pe_age_slope": ols_slope_summary(
                pxl_fid.loc[pxl_fid["Group"] == "PathECG", "Age"].to_numpy(),
                pxl_fid.loc[pxl_fid["Group"] == "PathECG", mcol].to_numpy(),
            ),
        }

    receipts["ws2_hc_and_fiducial_comparators"] = {
        "hc_1177_age_slopes": hc_comparator_slopes,
        "hc_1177_cdc_tost_equivalence": hc_tost,
        "fiducial_qt_jt_analysis": fiducial_summary,
    }

    # ------------------------------------------------------------------------
    # STEP 3: WS4 PART B — RHYTHM/CONDUCTION EXCLUSIONS & HYSTERESIS CHECK
    # ------------------------------------------------------------------------
    print("\n[4/6] Running WS4 (rhythm/conduction exclusions, beat-threshold sensitivity, & hysteresis stability)...")

    # Tag rhythm/conduction abnormalities across all5 (N = 20,129)
    bbb_flags = np.zeros(len(all5), dtype=bool)
    af_flags = np.zeros(len(all5), dtype=bool)
    paced_flags = np.zeros(len(all5), dtype=bool)
    ectopy_flags = np.zeros(len(all5), dtype=bool)
    brady_flags = np.zeros(len(all5), dtype=bool)

    for idx, r in all5.iterrows():
        ds = r["Dataset"]
        ss = str(r["source_subset"]).lower()
        uid = str(r["unique_subject_id"])
        if ds == "PTB-XL" and uid in subj_scp_flags:
            fl = subj_scp_flags[uid]
            bbb_flags[idx] = fl["bbb"]
            af_flags[idx] = fl["af"]
            paced_flags[idx] = fl["paced"]
            ectopy_flags[idx] = fl["ectopy"]
            brady_flags[idx] = fl["sbrad"]
        else:
            if "block" in ss or "bundle branch" in ss:
                bbb_flags[idx] = True
            if "af/" in ss or "fibrillation" in ss or "flutter" in ss:
                af_flags[idx] = True
            if "paced" in ss or "pacemaker" in ss:
                paced_flags[idx] = True
            if "ectop" in ss or "extrasystol" in ss:
                ectopy_flags[idx] = True
            if "bradycardia" in ss:
                brady_flags[idx] = True

    all5["flag_bbb"] = bbb_flags
    all5["flag_af"] = af_flags
    all5["flag_paced"] = paced_flags
    all5["flag_ectopy"] = ectopy_flags
    all5["flag_brady"] = brady_flags
    all5["flag_any_rhythm_cond"] = bbb_flags | af_flags | paced_flags | ectopy_flags

    rhythm_excl_5db: Dict[str, Any] = {}
    for excl_name, mask_keep in [
        ("exclude_BBB_conduction_block", ~all5["flag_bbb"]),
        ("exclude_AF_flutter", ~all5["flag_af"]),
        ("exclude_paced", ~all5["flag_paced"]),
        ("exclude_ectopy", ~all5["flag_ectopy"]),
        ("exclude_all_BBB_AF_paced_ectopy", ~all5["flag_any_rhythm_cond"]),
    ]:
        sub = all5.loc[mask_keep].copy()
        sub["Age_c"] = sub["Age"] - sub["Age"].mean()
        sub["Group_cat"] = pd.Categorical(sub["Group"], categories=["HealthyControl", "NonPathECG", "PathECG"])
        sub["Sex_cat"] = pd.Categorical(sub["Sex"], categories=["F", "M"])
        lmm_r = smf.mixedlm("CDC ~ Age_c * C(Group_cat) * C(Sex_cat)", sub, groups=sub["Dataset"]).fit(reml=True)
        rhythm_excl_5db[excl_name] = {
            "n_excluded": int(len(all5) - len(sub)),
            "n_remaining": int(len(sub)),
            "group_counts": {g: int((sub["Group"] == g).sum()) for g in ["HealthyControl", "NonPathECG", "PathECG"]},
            "ols_age_slopes": {
                g: ols_slope_summary(sub.loc[sub["Group"] == g, "Age"].to_numpy(), sub.loc[sub["Group"] == g, "CDC"].to_numpy())
                for g in ["HealthyControl", "NonPathECG", "PathECG"]
            },
            "lmm": extract_mixedlm(lmm_r),
        }

    # Diagnostic two-sided pathology spectrum (including Bradycardia left arm! R2.1 / D2)
    diag_spectrum = {
        "Bradycardia_LUDB_PTBXL": kde_mode_bootstrap(all5.loc[all5["flag_brady"], "CDC"].to_numpy(), n_boot=1000),
        "HealthyControl": hc_mode_stats,
        "NonPathECG": npe_mode_stats,
        "ConductionBlock_BBB": kde_mode_bootstrap(all5.loc[all5["flag_bbb"], "CDC"].to_numpy(), n_boot=1000),
        "Hypertrophy": kde_mode_bootstrap(all5.loc[all5["source_subset"].str.contains("Hypertrophy", case=False, na=False), "CDC"].to_numpy(), n_boot=1000),
        "Ischemia_MI": kde_mode_bootstrap(all5.loc[all5["source_subset"].str.contains("Infarction|Ischem", case=False, na=False), "CDC"].to_numpy(), n_boot=1000),
        "AF_Flutter": kde_mode_bootstrap(all5.loc[all5["flag_af"], "CDC"].to_numpy(), n_boot=1000),
        "QTDB_SuddenDeath": kde_mode_bootstrap(qtdb_subj.loc[qtdb_subj["Group"] == "SuddenDeath", "CDC"].to_numpy(), n_boot=2000),
    }
    # Two-sided discrimination test: HealthyControl vs Bradycardia + PathECG
    brady_plus_pe = all5.loc[all5["Group"] == "PathECG", "CDC"].to_numpy()
    brady_only = all5.loc[all5["flag_brady"], "CDC"].to_numpy()
    hc_vals = hc_df["CDC"].to_numpy()
    diag_spectrum["discrimination_hc_vs_bradycardia"] = {
        "cohens_d_signed_CDC": cohens_d(hc_vals, brady_only),
        "cohens_d_abs_dev_1e": cohens_d(np.abs(hc_vals - INV_E), np.abs(brady_only - INV_E)),
    }

    # MinBeats >= 5 and >= 10 sensitivity + No-CDC-window (0 < CDC < 1) sensitivity (R1.6, R1.7)
    min10_parts = []
    nocdc_parts = []
    for raw_df, lbl, af, gm, clp in [
        (ludb_raw, "LUDB", False, "volunteer", None),
        (ptb_raw, "PTB", True, "volunteer", None),
        (ptbxl_raw, "PTB-XL", True, "clinical", (300, 90)),
        (fantasia_raw, "Fantasia", True, "healthy_only", None),
        (aa_raw, "AutonomicAging", True, "healthy_only", None),
    ]:
        s10, _ = aggregate_beats_to_subjects(raw_df, lbl, apply_filters=True, group_mode=gm, clamp_age=clp, min_beats=10)
        snoc, _ = aggregate_beats_to_subjects(raw_df, lbl, apply_filters=af, group_mode=gm, clamp_age=clp, cdc_min=0.0, cdc_max=1.0, min_beats=2 if af else 0)
        min10_parts.append(s10)
        nocdc_parts.append(snoc)
    df_min10 = pd.concat(min10_parts, ignore_index=True)
    df_nocdc = pd.concat(nocdc_parts, ignore_index=True)

    qc_sensitivity = {
        "min_beats_10": {
            "n_total": int(len(df_min10)),
            "group_counts": {g: int((df_min10["Group"] == g).sum()) for g in ["HealthyControl", "NonPathECG", "PathECG"]},
            "hc_mode": kde_mode_bootstrap(df_min10.loc[df_min10["Group"] == "HealthyControl", "CDC"].to_numpy(), n_boot=2000),
            "ols_age_slopes": {
                g: ols_slope_summary(df_min10.loc[df_min10["Group"] == g, "Age"].to_numpy(), df_min10.loc[df_min10["Group"] == g, "CDC"].to_numpy())
                for g in ["HealthyControl", "NonPathECG", "PathECG"]
            },
        },
        "no_cdc_ratio_filter_0_to_1": {
            "n_total": int(len(df_nocdc)),
            "group_counts": {g: int((df_nocdc["Group"] == g).sum()) for g in ["HealthyControl", "NonPathECG", "PathECG"]},
            "hc_mode": kde_mode_bootstrap(df_nocdc.loc[df_nocdc["Group"] == "HealthyControl", "CDC"].to_numpy(), n_boot=2000),
            "ols_age_slopes": {
                g: ols_slope_summary(df_nocdc.loc[df_nocdc["Group"] == g, "Age"].to_numpy(), df_nocdc.loc[df_nocdc["Group"] == g, "CDC"].to_numpy())
                for g in ["HealthyControl", "NonPathECG", "PathECG"]
            },
        },
    }

    # QT/RR Hysteresis / HR-Stability Stationary-Window Check on Fantasia (2 hr) & Autonomic Aging (~19 min) (R1.8)
    hyst_rows = []
    for ds_lbl, raw_df in [("Fantasia", fantasia_raw), ("AutonomicAging", aa_raw)]:
        vmask, _ = apply_quality_filters_py(raw_df)
        vdf = raw_df.loc[vmask].copy()
        fs_v = vdf["fs"].to_numpy(dtype=float)
        vdf["rr_ms"] = (vdf["next_r_sample"] - vdf["r_sample"]) / fs_v * 1000.0
        vdf["rt_ms"] = (vdf["t_end_sample"] - vdf["r_sample"]) / fs_v * 1000.0
        vdf["cdc_b"] = vdf["rt_ms"] / vdf["rr_ms"]
        vdf = vdf.sort_values(["unique_subject_id", "beat_idx"])

        W = 60  # 60 retained beats, gaps possible
        for uid, gdf in vdf.groupby("unique_subject_id", sort=False):
            age_v = float(gdf["age"].iloc[0])
            if not np.isfinite(age_v) or age_v <= 0 or len(gdf) < W:
                continue
            rr_arr = gdf["rr_ms"].to_numpy(dtype=float)
            cdc_arr = gdf["cdc_b"].to_numpy(dtype=float)
            # Rolling window RR SD via cumulative sums (O(N)!)
            cs1 = np.concatenate([[0.0], np.cumsum(rr_arr)])
            cs2 = np.concatenate([[0.0], np.cumsum(rr_arr ** 2)])
            w_mean = (cs1[W:] - cs1[:-W]) / W
            w_var = np.maximum((cs2[W:] - cs2[:-W]) / W - w_mean ** 2, 0.0) * (W / (W - 1))
            w_sd = np.sqrt(w_var)
            best_idx = int(np.argmin(w_sd))
            best_sd = float(w_sd[best_idx])
            win_rr = rr_arr[best_idx : best_idx + W]
            win_cdc = cdc_arr[best_idx : best_idx + W]
            med_drr = float(np.median(np.abs(np.diff(win_rr))))
            hyst_rows.append({
                "Dataset": ds_lbl,
                "unique_subject_id": str(uid),
                "Age": age_v,
                "n_beats_total": int(len(gdf)),
                "cdc_full_median": float(np.median(cdc_arr)),
                "cdc_stationary60_median": float(np.median(win_cdc)),
                "min_window_rr_sd_ms": best_sd,
                "min_window_med_abs_drr_ms": med_drr,
                "strict_stable_sd40_drr30": bool(best_sd < 40.0 and med_drr < 30.0),
            })
    hyst_df = pd.DataFrame(hyst_rows)
    hyst_strict = hyst_df.loc[hyst_df["strict_stable_sd40_drr30"]].copy()
    diff_hyst = hyst_df["cdc_stationary60_median"] - hyst_df["cdc_full_median"]

    receipts["ws4_qc_rhythm_and_hysteresis"] = {
        "rhythm_conduction_exclusions_5db": rhythm_excl_5db,
        "two_sided_pathology_spectrum": diag_spectrum,
        "filter_and_min_beats_sensitivity": qc_sensitivity,
        "r1_8_hysteresis_stationary_check": {
            "n_subjects_with_60beat_window": int(len(hyst_df)),
            "n_fantasia": int((hyst_df["Dataset"] == "Fantasia").sum()),
            "n_autonomic_aging": int((hyst_df["Dataset"] == "AutonomicAging").sum()),
            "median_min_window_rr_sd_ms": float(hyst_df["min_window_rr_sd_ms"].median()),
            "median_abs_diff_stationary_minus_full": float(np.median(np.abs(diff_hyst))),
            "mean_signed_diff_stationary_minus_full": float(np.mean(diff_hyst)),
            "corr_stationary_vs_full_cdc": float(stats.pearsonr(hyst_df["cdc_full_median"], hyst_df["cdc_stationary60_median"])[0]),
            "full_recording_mode": kde_mode_bootstrap(hyst_df["cdc_full_median"].to_numpy(), n_boot=2000),
            "stationary_60beat_mode": kde_mode_bootstrap(hyst_df["cdc_stationary60_median"].to_numpy(), n_boot=2000),
            "stationary_60beat_age_slope": ols_slope_summary(hyst_df["Age"].to_numpy(), hyst_df["cdc_stationary60_median"].to_numpy()),
            "strict_low_hrv_subset_sd40_drr30": {
                "n": int(len(hyst_strict)),
                "mode": kde_mode_bootstrap(hyst_strict["cdc_stationary60_median"].to_numpy(), n_boot=2000),
                "age_slope": ols_slope_summary(hyst_strict["Age"].to_numpy(), hyst_strict["cdc_stationary60_median"].to_numpy()),
            },
        },
    }

    # ------------------------------------------------------------------------
    # STEP 4: WS1 + WS5 — CODE-15% MORTALITY: PROFILE SCANS, SPLINES, PH, FLAGS
    # ------------------------------------------------------------------------
    print("\n[5/6] Running WS1 & WS5 on CODE-15% (N=214,176): profile scans, splines, flags, & Schoenfeld PH...")
    times = c15_mort["FollowUp_yrs"].to_numpy(dtype=float)
    events = c15_mort["Deceased"].to_numpy(dtype=int)
    cdc_m = c15_mort["CDC"].to_numpy(dtype=float)
    age_m = c15_mort["Age"].to_numpy(dtype=float)
    male_m = c15_mort["Male"].to_numpy(dtype=float)
    pe_m = c15_mort["PathECG"].to_numpy(dtype=float)
    hr_m = c15_mort["HR"].to_numpy(dtype=float)
    flags_mat = c15_mort[flag_cols].to_numpy(dtype=float)

    # Sequential Cox models M1 -> M5 (WS5 / R2.6 / I.1)
    # Test both |CDC - 1/e| and asymmetric hinge [(1/e - CDC)_+, (CDC - 1/e)_+]
    dev_1e = np.abs(cdc_m - INV_E)
    left_1e = np.maximum(INV_E - cdc_m, 0.0)
    right_1e = np.maximum(cdc_m - INV_E, 0.0)

    _, m1_dev = fit_cox(times, events, np.column_stack([dev_1e, age_m, male_m, pe_m]),
                        ["abs_CDC_minus_1e", "Age", "Male", "PathECG"], compute_c=True)
    _, m2_dev = fit_cox(times, events, np.column_stack([dev_1e, age_m, male_m, hr_m, pe_m]),
                        ["abs_CDC_minus_1e", "Age", "Male", "HR", "PathECG"], compute_c=True)
    res_m3_dev, m3_dev = fit_cox(
        times, events, np.column_stack([dev_1e, age_m, male_m, hr_m, pe_m, flags_mat]),
        ["abs_CDC_minus_1e", "Age", "Male", "HR", "PathECG"] + flag_cols,
        compute_c=True, compute_schoenfeld=True,
    )
    res_m3_hinge, m3_hinge = fit_cox(
        times, events, np.column_stack([left_1e, right_1e, age_m, male_m, hr_m, pe_m, flags_mat]),
        ["CDC_below_1e", "CDC_above_1e", "Age", "Male", "HR", "PathECG"] + flag_cols,
        compute_c=True, compute_schoenfeld=True,
    )

    # M4: Restricted cubic splines for Age (4 knots) and HR (4 knots) + Sex + PathECG + 6 ECG flags
    age_knots = np.percentile(age_m, [5, 35, 65, 95])
    hr_knots = np.percentile(hr_m, [5, 35, 65, 95])
    age_rcs = rcs_basis(age_m, age_knots)
    hr_rcs = rcs_basis(hr_m, hr_knots)
    _, m4_dev_rcs = fit_cox(
        times, events,
        np.column_stack([dev_1e, age_rcs, male_m, hr_rcs, pe_m, flags_mat]),
        ["abs_CDC_minus_1e", "Age_s1", "Age_s2", "Age_s3", "Male", "HR_s1", "HR_s2", "HR_s3", "PathECG"] + flag_cols,
        compute_c=True,
    )
    _, m4_hinge_rcs = fit_cox(
        times, events,
        np.column_stack([left_1e, right_1e, age_rcs, male_m, hr_rcs, pe_m, flags_mat]),
        ["CDC_below_1e", "CDC_above_1e", "Age_s1", "Age_s2", "Age_s3", "Male", "HR_s1", "HR_s2", "HR_s3", "PathECG"] + flag_cols,
        compute_c=True,
    )

    # M5: Strict sinus normal-ECG subgroup (normal_ecg == 1 & Group == NonPathECG & all 6 flags == 0)
    strict_norm_mask = (c15_mort["Group"] == "NonPathECG").to_numpy() & (np.sum(flags_mat, axis=1) == 0)
    _, m5_strict_norm = fit_cox(
        times[strict_norm_mask], events[strict_norm_mask],
        np.column_stack([dev_1e[strict_norm_mask], age_m[strict_norm_mask], male_m[strict_norm_mask], hr_m[strict_norm_mask]]),
        ["abs_CDC_minus_1e", "Age", "Male", "HR"], compute_c=True,
    )
    # Also exclude all 6 conduction/arrhythmia flags across full cohort (R2.5 mortality check!)
    no_6flag_mask = np.sum(flags_mat, axis=1) == 0
    _, m_no6flags = fit_cox(
        times[no_6flag_mask], events[no_6flag_mask],
        np.column_stack([dev_1e[no_6flag_mask], age_m[no_6flag_mask], male_m[no_6flag_mask], hr_m[no_6flag_mask], pe_m[no_6flag_mask]]),
        ["abs_CDC_minus_1e", "Age", "Male", "HR", "PathECG"], compute_c=True,
    )

    # Time-split proportional hazards check (<1.5 yr, 1.5-3.5 yr, >=3.5 yr) (R2.6)
    # Landmark / interval censoring:
    # Interval [t_lo, t_hi): include subjects with times > t_lo; event = events & (times <= t_hi); time = min(times, t_hi) - t_lo
    time_splits = {}
    base_covs_m3 = np.column_stack([age_m, male_m, hr_m, pe_m, flags_mat])
    for lbl, t_lo, t_hi in [("0_to_1.5yr", 0.0, 1.5), ("1.5_to_3.5yr", 1.5, 3.5), ("gt_3.5yr", 3.5, 100.0)]:
        imask = times > t_lo
        t_int = np.minimum(times[imask], t_hi) - t_lo
        e_int = np.where(times[imask] <= t_hi, events[imask], 0)
        _, ts_res = fit_cox(
            t_int, e_int,
            np.column_stack([dev_1e[imask], base_covs_m3[imask]]),
            ["abs_CDC_minus_1e", "Age", "Male", "HR", "PathECG"] + flag_cols,
        )
        time_splits[lbl] = {
            "n_at_risk": int(np.sum(imask)),
            "n_events": int(np.sum(e_int)),
            "hr_per_sd": ts_res["params"]["abs_CDC_minus_1e"]["hr_per_sd"],
            "ci_lo": ts_res["params"]["abs_CDC_minus_1e"]["hr_per_sd_ci_lo"],
            "ci_hi": ts_res["params"]["abs_CDC_minus_1e"]["hr_per_sd_ci_hi"],
            "p": ts_res["params"]["abs_CDC_minus_1e"]["p"],
        }

    # Continuous Restricted Cubic Spline hazard curve across CDC (5 knots: 5, 27.5, 50, 72.5, 95th pct)
    cdc_knots = np.percentile(cdc_m, [5.0, 27.5, 50.0, 72.5, 95.0])
    cdc_rcs_mat = rcs_basis(cdc_m, cdc_knots)
    n_rcs_cols = cdc_rcs_mat.shape[1]
    rcs_names = [f"CDC_rcs_{j+1}" for j in range(n_rcs_cols)]
    res_spline, m_spline = fit_cox(
        times, events,
        np.column_stack([cdc_rcs_mat, base_covs_m3]),
        rcs_names + ["Age", "Male", "HR", "PathECG"] + flag_cols,
        compute_c=True,
    )
    # Predict HR(CDC) relative to CDC = 1/e (0.3679) across [0.24, 0.62]
    grid_cdc = np.linspace(0.24, 0.62, 381)
    B_grid = rcs_basis(grid_cdc, cdc_knots)
    B_ref = rcs_basis(np.array([INV_E]), cdc_knots)[0]
    B_diff = B_grid - B_ref
    beta_sp = res_spline.params[:n_rcs_cols]
    V_sp = res_spline.cov_params()[:n_rcs_cols, :n_rcs_cols]
    log_hr = B_diff @ beta_sp
    se_log_hr = np.sqrt(np.einsum("ij,jk,ik->i", B_diff, V_sp, B_diff))
    spline_nadir_idx = int(np.argmin(log_hr))
    spline_nadir_cdc = float(grid_cdc[spline_nadir_idx])

    spline_curve_df = pd.DataFrame({
        "CDC": grid_cdc,
        "log_HR_vs_1e": log_hr,
        "se_log_HR": se_log_hr,
        "HR_vs_1e": np.exp(log_hr),
        "CI_lo": np.exp(log_hr - 1.96 * se_log_hr),
        "CI_hi": np.exp(log_hr + 1.96 * se_log_hr),
    })
    spline_curve_df.to_csv(RESULTS_DIR / "r1_mortality_spline_curve.csv", index=False)

    # WS1: Profile-likelihood scan over x in [0.22, 0.50] for:
    #   (A) Symmetric |CDC - x| in fully adjusted Cox (Age + Sex + HR + PathECG + 6 flags) AND baseline Cox (Age + Sex + PathECG)
    #   (B) Asymmetric two-slope hinge [(x - CDC)_+, (CDC - x)_+] + extra free hinge at 0.51 in fully adjusted Cox
    print("  Scanning profile likelihoods over reference constant x in [0.22, 0.50]...")
    x_grid = np.round(np.arange(0.22, 0.505, 0.005), 4)
    # Include four-decimal approximations of 1/3, 1/e, 1-1/phi, and fine 0.002 steps around [0.28, 0.41] are included!
    x_fine = np.round(np.arange(0.28, 0.412, 0.002), 4)
    x_all = np.unique(np.concatenate([x_grid, x_fine, np.round([ONE_THIRD, INV_E, PHI_COMP], 4)]))

    base_covs_m1 = np.column_stack([age_m, male_m, pe_m])
    sat_hi = np.maximum(cdc_m - 0.51, 0.0)  # exploratory change of slope suggested by the same cohort, no plateau constraint

    prof_rows = []
    for xv in x_all:
        dev_x = np.abs(cdc_m - xv)
        r_sym_m1 = PHReg(times, np.column_stack([dev_x, base_covs_m1]), status=events, ties="breslow").fit(disp=False)
        r_sym_m3 = PHReg(times, np.column_stack([dev_x, base_covs_m3]), status=events, ties="breslow").fit(disp=False)
        lx = np.maximum(xv - cdc_m, 0.0)
        rx = np.maximum(cdc_m - xv, 0.0)
        r_asym2_m3 = PHReg(times, np.column_stack([lx, rx, base_covs_m3]), status=events, ties="breslow").fit(disp=False)
        r_asym3_m3 = PHReg(times, np.column_stack([lx, rx, sat_hi, base_covs_m3]), status=events, ties="breslow").fit(disp=False)
        prof_rows.append({
            "x": float(xv),
            "ll_sym_m1": float(r_sym_m1.llf),
            "ll_sym_m3": float(r_sym_m3.llf),
            "ll_asym2_m3": float(r_asym2_m3.llf),
            "ll_asym3_sat_m3": float(r_asym3_m3.llf),
            "beta_left_asym3": float(r_asym3_m3.params[0]),
            "beta_right_asym3": float(r_asym3_m3.params[1]),
        })
    prof_df = pd.DataFrame(prof_rows).sort_values("x").reset_index(drop=True)
    prof_df.to_csv(RESULTS_DIR / "r1_profile_likelihood_scan.csv", index=False)

    best_sym_m1 = prof_df.loc[prof_df["ll_sym_m1"].idxmax()]
    best_sym_m3 = prof_df.loc[prof_df["ll_sym_m3"].idxmax()]
    best_asym2_m3 = prof_df.loc[prof_df["ll_asym2_m3"].idxmax()]
    best_asym3_m3 = prof_df.loc[prof_df["ll_asym3_sat_m3"].idxmax()]

    # Profile-likelihood 95% CIs (Wilks: ll >= ll_max - 1.9207)
    def wilks_ci(df_p: pd.DataFrame, col_ll: str) -> List[float]:
        ll_max = float(df_p[col_ll].max())
        sub_p = df_p.loc[df_p[col_ll] >= ll_max - 1.9207, "x"]
        return [float(sub_p.min()), float(sub_p.max())]

    # Historical delta_aic keys store twice the profile log-likelihood loss.
    # Grid points have equal dimensions. No penalty for estimating x is included.
    def eval_at_const(xv: float) -> Dict[str, float]:
        idx = int((prof_df["x"] - xv).abs().idxmin())
        r = prof_df.loc[idx]
        return {
            "x_eval": float(r["x"]),
            "ll_sym_m1": float(r["ll_sym_m1"]),
            "ll_sym_m3": float(r["ll_sym_m3"]),
            "delta_aic_sym_m3_vs_best": float(2.0 * (best_sym_m3["ll_sym_m3"] - r["ll_sym_m3"])),
            "ll_asym3_sat_m3": float(r["ll_asym3_sat_m3"]),
            "delta_ll_asym3_vs_best": float(r["ll_asym3_sat_m3"] - best_asym3_m3["ll_asym3_sat_m3"]),
            "delta_aic_asym3_vs_best": float(2.0 * (best_asym3_m3["ll_asym3_sat_m3"] - r["ll_asym3_sat_m3"])),
        }

    corridor_ext: Dict[str, Any] = {}

    # ------------------------------------------------------------------------
    # STEP 5: WS2 PART B — CODE-15% NESTED HEAD-TO-HEAD (CDC vs RTc/S:D/RT)
    # ------------------------------------------------------------------------
    print("\n[6/6] Running WS2 Part B: CODE-15% nested Cox head-to-head (CDC vs RTc-Bazett/Frid/Fram/S:D)...")
    _, m_base_only = fit_cox(
        times, events, base_covs_m3,
        ["Age", "Male", "HR", "PathECG"] + flag_cols,
        compute_c=True,
    )
    base_ll = m_base_only["loglik"]
    base_aic = m_base_only["aic"]
    base_bic = m_base_only["bic"]
    base_c = m_base_only["harrell_c"]

    biomarkers = {
        "CDC_linear": cdc_m,
        "abs_CDC_minus_1e": dev_1e,
        "RT_ms": c15_mort["RT_ms"].to_numpy(dtype=float),
        "RTc_Bazett": c15_mort["RTc_Bazett"].to_numpy(dtype=float),
        "RTc_Fridericia": c15_mort["RTc_Frid"].to_numpy(dtype=float),
        "RTc_Framingham": c15_mort["RTc_Fram"].to_numpy(dtype=float),
        "RTc_Hodges": c15_mort["RTc_Hodges"].to_numpy(dtype=float),
        "Dias_ms": c15_mort["Dias_ms"].to_numpy(dtype=float),
        "SD_ratio": np.clip(c15_mort["SD_ratio"].to_numpy(dtype=float), 0.0, 5.0),
    }

    head_to_head_single: Dict[str, Any] = {}
    for bname, bvec in biomarkers.items():
        _, b_res = fit_cox(
            times, events, np.column_stack([bvec, base_covs_m3]),
            [bname, "Age", "Male", "HR", "PathECG"] + flag_cols,
            compute_c=True,
        )
        lr_chi2 = float(2.0 * (b_res["loglik"] - base_ll))
        head_to_head_single[bname] = {
            "hr_per_sd": b_res["params"][bname]["hr_per_sd"],
            "ci_lo": b_res["params"][bname]["hr_per_sd_ci_lo"],
            "ci_hi": b_res["params"][bname]["hr_per_sd_ci_hi"],
            "z": b_res["params"][bname]["z"],
            "p": b_res["params"][bname]["p"],
            "loglik": b_res["loglik"],
            "lr_chi2_vs_base": lr_chi2,
            "delta_aic_vs_base": float(b_res["aic"] - base_aic),
            "delta_bic_vs_base": float(b_res["bic"] - base_bic),
            "harrell_c": b_res["harrell_c"],
            "delta_c_vs_base": float(b_res["harrell_c"] - base_c),
        }

    # Add asymmetric hinge at 1/e and restricted cubic spline to head-to-head table!
    for m_lbl, m_obj, df_extra in [
        ("CDC_asymmetric_hinge_1e", m3_hinge, 2),
        ("CDC_restricted_cubic_spline", m_spline, n_rcs_cols),
    ]:
        lr_c = float(2.0 * (m_obj["loglik"] - base_ll))
        head_to_head_single[m_lbl] = {
            "df_added": int(df_extra),
            "loglik": m_obj["loglik"],
            "lr_chi2_vs_base": lr_c,
            "lr_p_vs_base": float(1.0 - stats.chi2.cdf(lr_c, df_extra)),
            "delta_aic_vs_base": float(m_obj["aic"] - base_aic),
            "delta_bic_vs_base": float(m_obj["bic"] - base_bic),
            "harrell_c": m_obj["harrell_c"],
            "delta_c_vs_base": float(m_obj["harrell_c"] - base_c),
        }

    # Bivariate nested tests: does |CDC - 1/e| (and asymmetric CDC hinge) add prognostic information BEYOND RTc-Bazett / Fridericia / Framingham?
    bivariate_nested: Dict[str, Any] = {}
    for rtc_nm in ["RTc_Bazett", "RTc_Fridericia", "RTc_Framingham"]:
        rtc_vec = biomarkers[rtc_nm]
        ll_rtc = head_to_head_single[rtc_nm]["loglik"]
        c_rtc = head_to_head_single[rtc_nm]["harrell_c"]

        # Base + RTc + |CDC - 1/e|
        _, both_dev = fit_cox(
            times, events, np.column_stack([dev_1e, rtc_vec, base_covs_m3]),
            ["abs_CDC_minus_1e", rtc_nm, "Age", "Male", "HR", "PathECG"] + flag_cols,
            compute_c=True,
        )
        lr_dev_over_rtc = float(2.0 * (both_dev["loglik"] - ll_rtc))
        lr_rtc_over_dev = float(2.0 * (both_dev["loglik"] - head_to_head_single["abs_CDC_minus_1e"]["loglik"]))

        # Base + RTc + CDC_hinge_1e
        _, both_hinge = fit_cox(
            times, events, np.column_stack([left_1e, right_1e, rtc_vec, base_covs_m3]),
            ["CDC_below_1e", "CDC_above_1e", rtc_nm, "Age", "Male", "HR", "PathECG"] + flag_cols,
            compute_c=True,
        )
        lr_hinge_over_rtc = float(2.0 * (both_hinge["loglik"] - ll_rtc))
        lr_rtc_over_hinge = float(2.0 * (both_hinge["loglik"] - m3_hinge["loglik"]))

        bivariate_nested[rtc_nm] = {
            "add_abs_CDC_1e_to_RTc": {
                "lr_chi2_df1": lr_dev_over_rtc,
                "p": float(1.0 - stats.chi2.cdf(max(lr_dev_over_rtc, 0.0), 1)),
                "delta_c": float(both_dev["harrell_c"] - c_rtc),
                "hr_per_sd_abs_CDC_1e_adj_RTc": both_dev["params"]["abs_CDC_minus_1e"]["hr_per_sd"],
                "hr_per_sd_RTc_adj_abs_CDC_1e": both_dev["params"][rtc_nm]["hr_per_sd"],
            },
            "add_RTc_to_abs_CDC_1e": {
                "lr_chi2_df1": lr_rtc_over_dev,
                "p": float(1.0 - stats.chi2.cdf(max(lr_rtc_over_dev, 0.0), 1)),
                "delta_c": float(both_dev["harrell_c"] - head_to_head_single["abs_CDC_minus_1e"]["harrell_c"]),
            },
            "add_CDC_hinge1e_to_RTc": {
                "lr_chi2_df2": lr_hinge_over_rtc,
                "p": float(1.0 - stats.chi2.cdf(max(lr_hinge_over_rtc, 0.0), 2)),
                "delta_c": float(both_hinge["harrell_c"] - c_rtc),
            },
            "add_RTc_to_CDC_hinge1e": {
                "lr_chi2_df1": lr_rtc_over_hinge,
                "p": float(1.0 - stats.chi2.cdf(max(lr_rtc_over_hinge, 0.0), 1)),
                "delta_c": float(both_hinge["harrell_c"] - m3_hinge["harrell_c"]),
            },
        }

    # Asymmetry LR test at x = 1/e: M3 symmetric |CDC - 1/e| (1 df) vs M3 asymmetric hinge (2 df)
    lr_asym_at_1e = float(2.0 * (m3_hinge["loglik"] - m3_dev["loglik"]))

    receipts["ws1_and_ws5_mortality"] = {
        "base_clinical_model_M0": m_base_only,
        "sequential_cox_models": {
            "M1_Age_Sex_PathECG": m1_dev,
            "M2_plus_HR": m2_dev,
            "M3_plus_6_ECG_flags": m3_dev,
            "M3_asymmetric_hinge_at_1e": m3_hinge,
            "M4_RCS_Age_HR_plus_6_flags_sym": m4_dev_rcs,
            "M4_RCS_Age_HR_plus_6_flags_hinge": m4_hinge_rcs,
            "M5_strict_normal_sinus_no_flags": m5_strict_norm,
            "M_exclude_all_6_conduction_arrhythmia_flags": m_no6flags,
        },
        "schoenfeld_and_time_split_diagnostics": {
            "schoenfeld_M3_sym": m3_dev["schoenfeld"],
            "schoenfeld_M3_hinge": m3_hinge["schoenfeld"],
            "time_split_landmark_hrs": time_splits,
        },
        "ws1_reference_constant_calibration": {
            "symmetric_abs_CDC_minus_x_best_M1": {
                "x_hat": float(best_sym_m1["x"]),
                "wilks_95ci": wilks_ci(prof_df, "ll_sym_m1"),
                "loglik": float(best_sym_m1["ll_sym_m1"]),
            },
            "symmetric_abs_CDC_minus_x_best_M3": {
                "x_hat": float(best_sym_m3["x"]),
                "wilks_95ci": wilks_ci(prof_df, "ll_sym_m3"),
                "loglik": float(best_sym_m3["ll_sym_m3"]),
            },
            "asymmetric_2slope_hinge_best_M3": {
                "x_hat": float(best_asym2_m3["x"]),
                "wilks_95ci": wilks_ci(prof_df, "ll_asym2_m3"),
                "loglik": float(best_asym2_m3["ll_asym2_m3"]),
            },
            "asymmetric_hinge_with_saturation_best_M3": {
                "x_hat": float(best_asym3_m3["x"]),
                "wilks_95ci": wilks_ci(prof_df, "ll_asym3_sat_m3"),
                "loglik": float(best_asym3_m3["ll_asym3_sat_m3"]),
                "beta_below_x": float(best_asym3_m3["beta_left_asym3"]),
                "beta_above_x": float(best_asym3_m3["beta_right_asym3"]),
            },
            "restricted_cubic_spline_M3": {
                "n_knots": 5,
                "knots": [float(k) for k in cdc_knots],
                "nadir_cdc": spline_nadir_cdc,
                "loglik": m_spline["loglik"],
                "aic": m_spline["aic"],
                "harrell_c": m_spline["harrell_c"],
            },
            "asymmetry_lr_test_at_1e": {
                "lr_chi2_df1": lr_asym_at_1e,
                "p_value": float(1.0 - stats.chi2.cdf(max(lr_asym_at_1e, 0.0), 1)),
                "hr_per_0.05_below_1e": float(math.exp(m3_hinge["params"]["CDC_below_1e"]["beta"] * 0.05)),
                "hr_per_0.05_below_1e_ci": [
                    float(math.exp((m3_hinge["params"]["CDC_below_1e"]["beta"] - 1.96 * m3_hinge["params"]["CDC_below_1e"]["se"]) * 0.05)),
                    float(math.exp((m3_hinge["params"]["CDC_below_1e"]["beta"] + 1.96 * m3_hinge["params"]["CDC_below_1e"]["se"]) * 0.05)),
                ],
                "hr_per_0.05_above_1e": float(math.exp(m3_hinge["params"]["CDC_above_1e"]["beta"] * 0.05)),
                "hr_per_0.05_above_1e_ci": [
                    float(math.exp((m3_hinge["params"]["CDC_above_1e"]["beta"] - 1.96 * m3_hinge["params"]["CDC_above_1e"]["se"]) * 0.05)),
                    float(math.exp((m3_hinge["params"]["CDC_above_1e"]["beta"] + 1.96 * m3_hinge["params"]["CDC_above_1e"]["se"]) * 0.05)),
                ],
            },
            "candidate_constants_profile_eval": {
                "inv_e_0.3679": eval_at_const(INV_E),
                "one_third_0.3333": eval_at_const(ONE_THIRD),
                "one_minus_inv_phi_0.3820": eval_at_const(PHI_COMP),
            },
            "gompertz_2knot_bootstrap_2000_crossref": corridor_ext.get("point", {}),
        },
        "ws2_mortality_head_to_head": {
            "single_biomarker_over_M0_base": head_to_head_single,
            "bivariate_nested_CDC_vs_RTc": bivariate_nested,
        },
    }

    out_json = RESULTS_DIR / "r1_revision_receipts.json"
    full_c15_json = RESULTS_DIR / "r1_code15_full_receipts.json"
    if full_c15_json.exists():
        receipts["code15_raw_full_345779_extensions"] = json.loads(full_c15_json.read_text())
    elif out_json.exists():
        prev_r = json.loads(out_json.read_text())
        if "code15_raw_full_345779_extensions" in prev_r:
            receipts["code15_raw_full_345779_extensions"] = prev_r["code15_raw_full_345779_extensions"]
    out_json.write_text(json.dumps(receipts, indent=2))
    print("\n" + "=" * 72)
    print(f"COMPLETED ALL WS0-WS5 ANALYSES IN {time.time() - t0_all:.1f}s")
    print(f"Receipts written to: {out_json}")
    print("=" * 72)


if __name__ == "__main__":
    main()
