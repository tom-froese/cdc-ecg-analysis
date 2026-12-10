#!/usr/bin/env python3
"""
run_code15_longitudinal_and_qtc.py — Full-dataset CODE-15% (345,779 exams) Round-1 analyses:

1. Exact pre-export T-end detection failure & reason breakdown across all 345,779 exams and
   233,770 baseline patients (Reviewer 2 Point 5).
2. Full-cohort (exact N = 214,176; 7,158 deaths matching Table 2) 12-lead Q-onset (QT, QT/RR,
   |QT/RR - c_QT|, QTc-Bazett/Fridericia/Framingham/Hodges, 5-knot splines) and J-point (JT, JT/RR,
   JTc-Bazett/Fridericia, QRS) head-to-head survival comparisons against CDC and |CDC - 1/e| over
   clinical base model M0, plus pure-Python extraction replication and exact chronological baseline
   (timey-row) alignment sensitivity check (Reviewer 1 Points 1-5, Reviewer 2 Point 2 & Point 6).
3. Longitudinal within-individual CDC trajectory analysis across multi-visit patients
   (clean multi-year patients, 1-8 years; sensitivity >=2 years), including:
     - Within-subject annualized slopes (dCDC / dAge) and paired changes across trajectory groups:
       (a) Consistently ECG-normal & 0 flags across all visits,
       (b) Incident Normal -> Abnormal converters,
       (c) Abnormal -> Normal reverters,
       (d) Persistently Abnormal patients;
     - Cross-sectional between-person vs longitudinal within-person fixed-effects comparison on
       the exact same consistently normal-ECG cohort (CDC vs QT/RR vs RTc-Fridericia vs QTc-Fridericia);
     - Subject-fixed-effects panel regressions (absorbing 100% of time-invariant inter-individual
       and survivorship differences, with patient-clustered robust SEs), including HR-adjusted
       and specific incident conduction/arrhythmia transitions (incident BBB, AF, 1dAVb, ST, SB);
     - Landmark post-final-visit survival Cox model testing whether longitudinal worsening of
       |CDC - 1/e| predicts subsequent mortality (remaining follow-up = timey - dAge > 0.1 yr)
       controlling for baseline |CDC - 1/e|, final-visit HR, age, sex, and abnormal ECG (Reviewer 2 Point 3).

Emits:
  - results/r1_code15_full_receipts.json (and merges into results/r1_revision_receipts.json)
  - results/r1_code15_longitudinal_trajectories.csv (subject-level longitudinal summary)
  - results/r1_code15_longitudinal_agebands.csv (age-band within-person slope summary for SI_Fig10)
"""

from __future__ import annotations

import json
import math
import sys
import warnings
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from statsmodels.duration.hazard_regression import PHReg

warnings.filterwarnings("ignore")

REPO_ROOT = Path(__file__).resolve().parents[2]
RAW_DIR = REPO_ROOT / "data" / "raw" / "code-15-1.0.0"
PREPROC_DIR = REPO_ROOT / "data" / "preprocessed"
RESULTS_DIR = REPO_ROOT / "results"

sys.path.insert(0, str(REPO_ROOT / "code" / "preprocessing"))
from extract_code15_full_r1 import (  # noqa: E402
    FS,
    LEAD_DII_IDX,
    SIGNAL_SCALE,
    detect_q_on_s_end,
    precompute_12lead_sv,
    strip_zero_padding_bounds,
)

INV_E = 1.0 / math.e
FLAG_COLS = ["1dAVb", "RBBB", "LBBB", "SB", "ST", "AF"]


def rcs_basis(x: np.ndarray, knots: np.ndarray) -> np.ndarray:
    """Harrell restricted cubic spline basis (k knots -> k - 1 columns including linear x)."""
    k = len(knots)
    cols = [x]
    k_last = knots[-1]
    k_prev = knots[-2]
    denom_norm = (k_last - knots[0]) ** 2
    denom_tail = k_last - k_prev
    for j in range(k - 2):
        kj = knots[j]
        t1 = np.maximum(x - kj, 0.0) ** 3
        t2 = (np.maximum(x - k_prev, 0.0) ** 3) * (k_last - kj) / denom_tail
        t3 = (np.maximum(x - k_last, 0.0) ** 3) * (k_prev - kj) / denom_tail
        cols.append((t1 - t2 + t3) / denom_norm)
    return np.column_stack(cols)


def fast_harrell_c(times: np.ndarray, events: np.ndarray, scores: np.ndarray) -> float:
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


def add_derived_ecg_metrics(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    df["RR_s"] = df["RR_ms"] / 1000.0
    df["HR"] = 60000.0 / df["RR_ms"]
    df["Dias_ms"] = df["RR_ms"] * (1.0 - df["CDC"])
    df["SD_ratio"] = df["CDC"] / (1.0 - df["CDC"])
    df["abs_CDC_1e"] = np.abs(df["CDC"] - INV_E)
    # QT/RR deviation from theoretical 1/e + healthy QR/RR structural offset (0.3679 + 0.045 = 0.413) and expert HC mode (0.404)
    df["abs_QTRR_0413"] = np.abs(df["QT_RR"] - (INV_E + 0.045))
    df["abs_QTRR_0404"] = np.abs(df["QT_RR"] - 0.404)
    df["abs_JTRR_0302"] = np.abs(df["JT_RR"] - 0.302)

    # RTc formulas
    df["RTc_Bazett"] = df["RT_ms"] / np.sqrt(df["RR_s"])
    df["RTc_Frid"] = df["RT_ms"] / np.cbrt(df["RR_s"])
    df["RTc_Fram"] = df["RT_ms"] + 154.0 * (1.0 - df["RR_s"])
    df["RTc_Hodges"] = df["RT_ms"] + 1.75 * (df["HR"] - 60.0)

    # True 12-lead Q-onset QTc and J-point JTc formulas
    df["QTc_Bazett"] = df["QT_ms"] / np.sqrt(df["RR_s"])
    df["QTc_Frid"] = df["QT_ms"] / np.cbrt(df["RR_s"])
    df["QTc_Fram"] = df["QT_ms"] + 154.0 * (1.0 - df["RR_s"])
    df["QTc_Hodges"] = df["QT_ms"] + 1.75 * (df["HR"] - 60.0)
    df["JTc_Bazett"] = df["JT_ms"] / np.sqrt(df["RR_s"])
    df["JTc_Frid"] = df["JT_ms"] / np.cbrt(df["RR_s"])
    return df


def analyze_preexport_tend_qc(ext: pd.DataFrame, meta: pd.DataFrame) -> dict[str, Any]:
    """Exact pre-export candidate-beat & failed detect_t_end breakdown (R2.5)."""
    merged = pd.merge(meta[["exam_id", "patient_id", "normal_ecg"]], ext, on="exam_id", how="left")
    first_meta = (
        meta.assign(
            pid_num=pd.to_numeric(meta["patient_id"], errors="coerce"),
            eid_num=pd.to_numeric(meta["exam_id"], errors="coerce"),
        )
        .sort_values(["pid_num", "eid_num"])
        .drop_duplicates(subset=["patient_id"], keep="first")
    )
    first_m = pd.merge(first_meta[["exam_id", "patient_id", "normal_ecg"]], ext, on="exam_id", how="left")

    def summarize_block(sub: pd.DataFrame) -> dict[str, Any]:
        cand = int(sub["n_candidate_beats"].fillna(0).sum())
        exp_b = int(sub["n_exported_beats"].fillna(0).sum())
        fail_b = int(sub["n_failed_tend"].fillna(0).sum())
        st_vc = sub["status"].fillna("missing_in_hdf5").value_counts().to_dict()
        return {
            "n_exams_metadata": int(len(sub)),
            "exam_status_counts": {str(k): int(v) for k, v in st_vc.items()},
            "n_exams_exported_ge1_beat": int((sub["n_exported_beats"].fillna(0) >= 1).sum()),
            "n_candidate_beats": cand,
            "n_exported_beats": exp_b,
            "n_failed_tend_beats": fail_b,
            "pct_tend_success": float(100.0 * exp_b / max(cand, 1)),
            "pct_tend_failed": float(100.0 * fail_b / max(cand, 1)),
            "failure_reasons": {
                "window_too_short": int(sub["fail_window_short"].fillna(0).sum()),
                "tpeak_at_window_end": int(sub["fail_tpeak_end"].fillna(0).sum()),
                "slope_too_flat_lt_0.01mVs": int(sub["fail_slope_flat"].fillna(0).sum()),
                "tend_before_tpeak": int(sub["fail_tend_before_tpeak"].fillna(0).sum()),
                "rt_outside_200_600ms": int(sub["fail_rt_bounds"].fillna(0).sum()),
                "tend_past_next_r": int(sub["fail_tend_past_r"].fillna(0).sum()),
            },
        }

    norm_bool = first_m["normal_ecg"].astype(str).str.lower().isin(["true", "1"])
    return {
        "all_345779_exams": summarize_block(merged),
        "baseline_233770_patients_all": summarize_block(first_m),
        "baseline_normal_ecg": summarize_block(first_m[norm_bool]),
        "baseline_abnormal_ecg": summarize_block(first_m[~norm_bool]),
    }


def fill_missing_qr_qrs_from_hdf5(
    missing_eids: set[int],
    dep_beats_sub: pd.DataFrame,
    meta_trace_file: pd.DataFrame,
) -> dict[int, tuple[float, float]]:
    """
    For the ~0.07% of deposited baseline exams where Python's standalone R-peak/T-end count was 0
    while MATLAB's deposited code15_beats.csv had >=1 valid beat, delineate 12-lead Q-onset and S-end
    directly at the exact deposited r_sample indices from raw HDF5 tracings.
    Note: deposited r_sample in code15_beats.csv is 1-based on the zero-padding-stripped tracing!
    """
    if not missing_eids:
        return {}
    eid_to_tf = dict(zip(meta_trace_file["exam_id"].astype(int), meta_trace_file["trace_file"].astype(str)))
    by_tf: dict[str, list[int]] = {}
    for eid in missing_eids:
        tf = eid_to_tf.get(eid)
        if tf:
            by_tf.setdefault(tf, []).append(eid)

    beats_by_eid: dict[int, list[tuple[int, int]]] = {}
    for row in dep_beats_sub.itertuples(index=False):
        eid = int(row.exam_id)
        if eid in missing_eids:
            # Convert 1-based MATLAB sample to 0-based index on stripped signal
            beats_by_eid.setdefault(eid, []).append((int(row.r_sample) - 1, int(row.t_end_sample) - 1))

    filled: dict[int, tuple[float, float]] = {}
    for tf, eids_list in by_tf.items():
        hp = RAW_DIR / tf
        if not hp.exists():
            continue
        target_set = set(eids_list)
        with h5py.File(hp, "r") as f:
            all_eids = f["exam_id"][:]
            idxs = [idx for idx, val in enumerate(all_eids) if int(val) in target_set]
            for idx in idxs:
                eid = int(all_eids[idx])
                tr = f["tracings"][idx]
                dii_mv_full = tr[:, LEAD_DII_IDX].astype(np.float64) * SIGNAL_SCALE
                i0, i1 = strip_zero_padding_bounds(dii_mv_full)
                ecg12_mv = tr[i0:i1, :].astype(np.float64) * SIGNAL_SCALE
                if len(ecg12_mv) < 20:
                    continue
                sv12 = precompute_12lead_sv(ecg12_mv)
                qrs_pairs = beats_by_eid.get(eid, [])
                qr_vals, qrs_vals = [], []
                for r_0, t_0 in qrs_pairs:
                    if 0 <= r_0 < len(sv12):
                        q_on, s_end = detect_q_on_s_end(sv12, r_0)
                        q_on = min(q_on, r_0)
                        s_end = max(r_0, min(s_end, max(r_0, t_0 - 1)))
                        qr_vals.append((r_0 - q_on) * 1000.0 / FS)
                        qrs_vals.append((s_end - q_on) * 1000.0 / FS)
                if qr_vals:
                    filled[eid] = (float(np.median(qr_vals)), float(np.median(qrs_vals)))
    return filled


def build_exact_214176_mortality_cohort(ext: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    """
    Constructs the EXACT N = 214,176 (7,158 deaths; NPE = 91,672; PE = 122,504) CODE-15% mortality
    cohort matching run_r1_revisions.py and Main Table 2, enriched with 12-lead QR_ms, QRS_ms,
    QT_ms, JT_ms, QT/RR, JT/RR, QTc, and JTc across all 214,176 patients.
    """
    dep_beats = pd.read_csv(
        PREPROC_DIR / "code15_beats.csv",
        usecols=["unique_subject_id", "recording_id", "r_sample", "t_end_sample", "next_r_sample", "fs", "age", "sex", "group"],
    )
    fs = dep_beats["fs"].to_numpy(dtype=float)
    rr_s = (dep_beats["next_r_sample"].to_numpy(dtype=float) - dep_beats["r_sample"].to_numpy(dtype=float)) / fs
    rt_s = (dep_beats["t_end_sample"].to_numpy(dtype=float) - dep_beats["r_sample"].to_numpy(dtype=float)) / fs
    with np.errstate(divide="ignore", invalid="ignore"):
        cdc = rt_s / rr_s
    vmask = (
        (rr_s > 0.3) & (rr_s < 3.0)
        & (rt_s > 0.15) & (rt_s < 0.6)
        & (rt_s < rr_s) & (cdc > 0.0) & (cdc < 1.0)
    )
    vb = dep_beats.loc[vmask].copy()
    vb["RR_ms_dep"] = rr_s[vmask] * 1000.0
    vb["RT_ms_dep"] = rt_s[vmask] * 1000.0
    vb["CDC_dep"] = cdc[vmask]
    vb["exam_id"] = pd.to_numeric(vb["recording_id"], errors="coerce").astype(int)

    subj = vb.groupby("unique_subject_id", as_index=False).agg(
        exam_id=("exam_id", "first"),
        Age=("age", "first"),
        Sex=("sex", "first"),
        Group=("group", "first"),
        RR_ms=("RR_ms_dep", "median"),
        RT_ms=("RT_ms_dep", "median"),
        CDC=("CDC_dep", "median"),
    )
    subj["patient_id"] = pd.to_numeric(subj["unique_subject_id"].astype(str).str.replace("CODE15_", "", regex=False), errors="coerce").astype(int)

    c15_sorted = meta.assign(
        pid_num=pd.to_numeric(meta["patient_id"], errors="coerce"),
        eid_num=pd.to_numeric(meta["exam_id"], errors="coerce"),
    ).sort_values(["pid_num", "eid_num"])
    c15_first = c15_sorted.drop_duplicates(subset=["patient_id"], keep="first").copy()
    for fc in FLAG_COLS + ["death", "normal_ecg", "is_male"]:
        c15_first[fc] = c15_first[fc].astype(str).str.lower().isin(["true", "1"]).astype(int)
    c15_first["FollowUp_yrs"] = pd.to_numeric(c15_first["timey"], errors="coerce")

    m = subj.merge(
        c15_first[["patient_id", "FollowUp_yrs", "death", "normal_ecg", "is_male"] + FLAG_COLS],
        on="patient_id",
        how="inner",
    )
    m = m.loc[
        np.isfinite(m["FollowUp_yrs"])
        & (m["FollowUp_yrs"] > 0)
        & np.isfinite(m["CDC"])
        & np.isfinite(m["Age"])
        & (m["Age"] > 0)
    ].reset_index(drop=True)
    m["Deceased"] = m["death"].astype(int)
    m["PathECG"] = (1 - m["normal_ecg"]).astype(int)
    m["Male"] = m["Sex"].astype(str).str.upper().isin(["M", "MALE"]).astype(int)

    assert len(m) == 214176, f"Expected exact 214,176 mortality cohort, got {len(m)}"
    assert int(m["Deceased"].sum()) == 7158, f"Expected exact 7,158 deaths, got {int(m['Deceased'].sum())}"
    assert int((m["PathECG"] == 0).sum()) == 91672, f"Expected 91,672 NPE, got {int((m['PathECG'] == 0).sum())}"

    # Merge 12-lead QR_ms and QRS_ms from full extraction
    m = m.merge(
        ext[["exam_id", "QR_ms", "QRS_ms", "CDC", "QT_RR", "JT_RR"]].rename(
            columns={"CDC": "CDC_py", "QT_RR": "QT_RR_py", "JT_RR": "JT_RR_py"}
        ),
        on="exam_id",
        how="left",
    )

    missing_mask = m["QR_ms"].isna() | m["QRS_ms"].isna()
    n_miss = int(missing_mask.sum())
    if n_miss > 0:
        miss_eids = set(m.loc[missing_mask, "exam_id"].astype(int).tolist())
        print(f"  Delineating 12-lead QR/QRS directly from raw HDF5 at deposited r_sample for {n_miss} edge exams...", flush=True)
        filled = fill_missing_qr_qrs_from_hdf5(
            miss_eids,
            vb.loc[vb["exam_id"].isin(miss_eids), ["exam_id", "r_sample", "t_end_sample"]],
            meta[["exam_id", "trace_file"]],
        )
        for idx in m.index[missing_mask]:
            eid = int(m.at[idx, "exam_id"])
            if eid in filled:
                m.at[idx, "QR_ms"] = filled[eid][0]
                m.at[idx, "QRS_ms"] = filled[eid][1]

    # If any residual trace_file missing (expected 0), fallback to cohort group median QR/QRS and record exact count
    n_still_miss = int((m["QR_ms"].isna() | m["QRS_ms"].isna()).sum())
    if n_still_miss > 0:
        m["QR_ms"] = m["QR_ms"].fillna(m["QR_ms"].median())
        m["QRS_ms"] = m["QRS_ms"].fillna(m["QRS_ms"].median())
    m.attrs["n_hdf5_filled"] = n_miss - n_still_miss
    m.attrs["n_fallback_imputed"] = n_still_miss

    # Compute algebraically consistent 12-lead QT and JT intervals on the exact N = 214,176 cohort:
    # QT = QR + RT, JT = RT - (QRS - QR), enforcing JT >= 20 ms
    sr_ms = np.maximum(0.0, m["QRS_ms"].to_numpy(dtype=float) - m["QR_ms"].to_numpy(dtype=float))
    m["QT_ms"] = m["RT_ms"] + m["QR_ms"]
    m["JT_ms"] = np.maximum(20.0, m["RT_ms"] - sr_ms)
    m["QT_RR"] = m["QT_ms"] / m["RR_ms"]
    m["JT_RR"] = m["JT_ms"] / m["RR_ms"]
    return add_derived_ecg_metrics(m)


def analyze_full_cohort_qt_jt_mortality(ext: pd.DataFrame, meta: pd.DataFrame) -> dict[str, Any]:
    """
    Head-to-head mortality analysis across the exact N = 214,176 (7,158 deaths) CODE-15% cohort
    comparing CDC and |CDC - 1/e| directly against true 12-lead QT/RR, JT/RR, QTc-Bazett/Fridericia/
    Framingham/Hodges, JTc, and QRS, plus 5-knot restricted cubic splines and exact timey-row check.
    """
    m_primary = build_exact_214176_mortality_cohort(ext, meta)

    times = m_primary["FollowUp_yrs"].to_numpy(dtype=float)
    events = m_primary["Deceased"].to_numpy(dtype=int)
    X_base = np.column_stack([
        m_primary["Age"].to_numpy(dtype=float),
        m_primary["Male"].to_numpy(dtype=float),
        m_primary["HR"].to_numpy(dtype=float),
        m_primary["PathECG"].to_numpy(dtype=float),
        m_primary["1dAVb"].to_numpy(dtype=float),
        m_primary["RBBB"].to_numpy(dtype=float),
        m_primary["LBBB"].to_numpy(dtype=float),
        m_primary["SB"].to_numpy(dtype=float),
        m_primary["ST"].to_numpy(dtype=float),
        m_primary["AF"].to_numpy(dtype=float),
    ])

    res_m0 = PHReg(times, X_base, status=events, ties="breslow").fit(disp=False)
    ll0 = float(res_m0.llf)
    c0 = fast_harrell_c(times, events, X_base @ res_m0.params)

    markers = [
        "abs_CDC_1e", "CDC",
        "QT_RR", "abs_QTRR_0413", "abs_QTRR_0404",
        "JT_RR", "abs_JTRR_0302",
        "QT_ms", "QTc_Bazett", "QTc_Frid", "QTc_Fram", "QTc_Hodges",
        "JT_ms", "JTc_Bazett", "JTc_Frid", "QRS_ms", "QR_ms",
        "RTc_Bazett", "RTc_Frid", "RTc_Fram", "RTc_Hodges", "SD_ratio",
    ]
    single_results: dict[str, Any] = {}
    for mk in markers:
        vec = m_primary[mk].to_numpy(dtype=float)
        sd_v = float(np.std(vec, ddof=1))
        X1 = np.column_stack([X_base, vec])
        r1 = PHReg(times, X1, status=events, ties="breslow").fit(disp=False)
        ll1 = float(r1.llf)
        b = float(r1.params[-1])
        se = float(r1.bse[-1])
        z = b / se
        p = float(r1.pvalues[-1])
        lr = 2.0 * (ll1 - ll0)
        c1 = fast_harrell_c(times, events, X1 @ r1.params)
        single_results[mk] = {
            "median": float(np.median(vec)),
            "iqr": float(np.percentile(vec, 75) - np.percentile(vec, 25)),
            "sd": sd_v,
            "hr_per_sd": float(math.exp(b * sd_v)),
            "ci_lo": float(math.exp((b - 1.96 * se) * sd_v)),
            "ci_hi": float(math.exp((b + 1.96 * se) * sd_v)),
            "z": float(z),
            "p": p,
            "lr_chi2_vs_M0": float(lr),
            "delta_aic_vs_M0": float(-lr + 2.0),
            "harrell_c": float(c1),
            "delta_c_vs_M0": float(c1 - c0),
        }

    # 5-knot restricted cubic spline (4 df) comparisons over M0
    spline_results: dict[str, Any] = {}
    for sp_mk in ["CDC", "QT_RR", "JT_RR", "QTc_Bazett", "QTc_Frid", "JTc_Frid"]:
        vec = m_primary[sp_mk].to_numpy(dtype=float)
        knots = np.percentile(vec, [5.0, 27.5, 50.0, 72.5, 95.0])
        sp_basis = rcs_basis(vec, knots)  # 4 columns
        X_sp = np.column_stack([X_base, sp_basis])
        r_sp = PHReg(times, X_sp, status=events, ties="breslow").fit(disp=False)
        ll_sp = float(r_sp.llf)
        lr_sp = max(0.0, 2.0 * (ll_sp - ll0))
        c_sp = fast_harrell_c(times, events, X_sp @ r_sp.params)
        # Locate empirical spline nadir across 1st..99th percentile grid
        grid = np.linspace(float(np.percentile(vec, 1)), float(np.percentile(vec, 99)), 401)
        g_basis = rcs_basis(grid, knots)
        lp_grid = g_basis @ r_sp.params[-4:]
        nadir_val = float(grid[int(np.argmin(lp_grid))])
        spline_results[sp_mk] = {
            "df": 4,
            "lr_chi2_vs_M0": float(lr_sp),
            "p_vs_M0": float(1.0 - stats.chi2.cdf(lr_sp, 4)),
            "delta_aic_vs_M0": float(-lr_sp + 8.0),
            "harrell_c": float(c_sp),
            "delta_c_vs_M0": float(c_sp - c0),
            "empirical_nadir": nadir_val,
        }

    # Bivariate nested tests: |CDC - 1/e| vs true QTc-Bazett/Frid/Fram/Hodges, JTc-Bazett/Frid, QRS_ms, QT/RR, JT/RR
    bivar_results: dict[str, Any] = {}
    abs_vec = m_primary["abs_CDC_1e"].to_numpy(dtype=float)
    X_cdc = np.column_stack([X_base, abs_vec])
    r_cdc = PHReg(times, X_cdc, status=events, ties="breslow").fit(disp=False)
    ll_cdc = float(r_cdc.llf)
    c_cdc = single_results["abs_CDC_1e"]["harrell_c"]

    for comp in ["QTc_Bazett", "QTc_Frid", "QTc_Fram", "QTc_Hodges", "JTc_Bazett", "JTc_Frid", "QRS_ms", "QT_RR", "JT_RR"]:
        c_vec = m_primary[comp].to_numpy(dtype=float)
        X_comp = np.column_stack([X_base, c_vec])
        r_comp = PHReg(times, X_comp, status=events, ties="breslow").fit(disp=False)
        ll_comp = float(r_comp.llf)
        c_comp = single_results[comp]["harrell_c"]

        X_both = np.column_stack([X_base, c_vec, abs_vec])
        r_both = PHReg(times, X_both, status=events, ties="breslow").fit(disp=False)
        ll_both = float(r_both.llf)
        c_both = fast_harrell_c(times, events, X_both @ r_both.params)

        lr_add_cdc = max(0.0, 2.0 * (ll_both - ll_comp))
        lr_add_comp = max(0.0, 2.0 * (ll_both - ll_cdc))
        sd_abs = float(np.std(abs_vec, ddof=1))
        sd_cmp = float(np.std(c_vec, ddof=1))
        bivar_results[comp] = {
            "add_abs_CDC_1e_to_comp": {
                "lr_chi2_df1": float(lr_add_cdc),
                "p": float(1.0 - stats.chi2.cdf(lr_add_cdc, 1)),
                "delta_c": float(c_both - c_comp),
                "hr_per_sd_abs_CDC_1e_adj": float(math.exp(r_both.params[-1] * sd_abs)),
            },
            "add_comp_to_abs_CDC_1e": {
                "lr_chi2_df1": float(lr_add_comp),
                "p": float(1.0 - stats.chi2.cdf(lr_add_comp, 1)),
                "delta_c": float(c_both - c_cdc),
                "hr_per_sd_comp_adj": float(math.exp(r_both.params[-2] * sd_cmp)),
            },
        }

    # Exact chronological baseline (timey-carrying row across ALL CODE-15% patients!) sensitivity check (R2.6)
    ext_d = add_derived_ecg_metrics(ext)
    t_rows = (
        meta[meta["timey"].notna() & (pd.to_numeric(meta["timey"], errors="coerce") > 0)]
        .assign(
            pid_num=pd.to_numeric(meta["patient_id"], errors="coerce"),
            eid_num=pd.to_numeric(meta["exam_id"], errors="coerce"),
        )
        .sort_values(["pid_num", "eid_num"])
        .drop_duplicates(subset=["patient_id"], keep="first")
    )
    m_exact = pd.merge(t_rows, ext_d, on="exam_id", how="inner")
    m_exact = m_exact[(m_exact["n_valid_mort"] >= 1) & m_exact["CDC"].notna() & m_exact["age"].notna() & (m_exact["age"] > 0)].reset_index(drop=True)
    X_ex = np.column_stack([
        m_exact["age"].to_numpy(dtype=float),
        m_exact["is_male"].astype(str).str.lower().isin(["true", "1"]).astype(float).to_numpy(),
        m_exact["HR"].to_numpy(dtype=float),
        (~m_exact["normal_ecg"].astype(str).str.lower().isin(["true", "1"])).astype(float).to_numpy(),
        m_exact["1dAVb"].astype(str).str.lower().isin(["true", "1"]).astype(float).to_numpy(),
        m_exact["RBBB"].astype(str).str.lower().isin(["true", "1"]).astype(float).to_numpy(),
        m_exact["LBBB"].astype(str).str.lower().isin(["true", "1"]).astype(float).to_numpy(),
        m_exact["SB"].astype(str).str.lower().isin(["true", "1"]).astype(float).to_numpy(),
        m_exact["ST"].astype(str).str.lower().isin(["true", "1"]).astype(float).to_numpy(),
        m_exact["AF"].astype(str).str.lower().isin(["true", "1"]).astype(float).to_numpy(),
        m_exact["abs_CDC_1e"].to_numpy(dtype=float),
    ])
    ev_ex = m_exact["death"].astype(str).str.lower().isin(["true", "1"]).astype(int).to_numpy()
    r_ex = PHReg(pd.to_numeric(m_exact["timey"], errors="coerce").to_numpy(dtype=float), X_ex, status=ev_ex, ties="breslow").fit(disp=False)
    sd_ex = float(np.std(X_ex[:, -1], ddof=1))

    return {
        "n_cohort": int(len(m_primary)),
        "n_deaths": int(np.sum(events)),
        "n_hdf5_edge_delineated": int(m_primary.attrs.get("n_hdf5_filled", 0)),
        "n_fallback_imputed": int(m_primary.attrs.get("n_fallback_imputed", 0)),
        "base_M0_loglik": ll0,
        "base_M0_harrell_c": float(c0),
        "corr_CDC_vs_QT_RR_code15": float(np.corrcoef(m_primary["CDC"], m_primary["QT_RR"])[0, 1]),
        "corr_CDC_vs_JT_RR_code15": float(np.corrcoef(m_primary["CDC"], m_primary["JT_RR"])[0, 1]),
        "median_QR_ms_code15": float(np.median(m_primary["QR_ms"])),
        "iqr_QR_ms_code15": float(np.percentile(m_primary["QR_ms"], 75) - np.percentile(m_primary["QR_ms"], 25)),
        "median_QRS_ms_code15": float(np.median(m_primary["QRS_ms"])),
        "iqr_QRS_ms_code15": float(np.percentile(m_primary["QRS_ms"], 75) - np.percentile(m_primary["QRS_ms"], 25)),
        "code15_npe_vs_pe_medians": {
            mk: {
                "NPE_median": float(m_primary.loc[m_primary["PathECG"] == 0, mk].median()),
                "PE_median": float(m_primary.loc[m_primary["PathECG"] == 1, mk].median()),
            }
            for mk in ["CDC", "QT_RR", "JT_RR", "QTc_Bazett", "QTc_Frid", "JTc_Frid", "QRS_ms"]
        },
        "single_marker_over_M0": single_results,
        "five_knot_spline_4df_over_M0": spline_results,
        "bivariate_nested_abs_CDC_vs_QT_JT": bivar_results,
        "exact_timey_row_baseline_sensitivity": {
            "n": int(len(m_exact)),
            "n_deaths": int(np.sum(ev_ex)),
            "hr_per_sd": float(math.exp(r_ex.params[-1] * sd_ex)),
            "ci_lo": float(math.exp((r_ex.params[-1] - 1.96 * r_ex.bse[-1]) * sd_ex)),
            "ci_hi": float(math.exp((r_ex.params[-1] + 1.96 * r_ex.bse[-1]) * sd_ex)),
            "z": float(r_ex.params[-1] / r_ex.bse[-1]),
            "p": float(r_ex.pvalues[-1]),
        },
    }


def fit_fe_clustered(df_panel: pd.DataFrame, y_col: str, x_cols: list[str]) -> dict[str, Any]:
    """
    Exact within-individual Fixed-Effects estimator (subject demeaning absorbing alpha_i)
    with patient-clustered Huber-White sandwich standard errors and exact N - G - K df correction.
    """
    sub = df_panel[["patient_id", y_col] + x_cols].dropna().copy()
    g_means = sub.groupby("patient_id")[[y_col] + x_cols].transform("mean")
    y_dm = (sub[y_col] - g_means[y_col]).to_numpy(dtype=float)
    X_dm = np.column_stack([(sub[c] - g_means[c]).to_numpy(dtype=float) for c in x_cols])
    groups = sub["patient_id"].to_numpy()

    n_obs = len(sub)
    n_pat = int(sub["patient_id"].nunique())
    k = len(x_cols)
    # Cluster-robust sandwich covariance on demeaned OLS; finite-sample df adjustment for absorbed alpha_i:
    # sm.OLS cov_type='cluster' scales by (G/(G-1))*((N-1)/(N-k)); true FE requires ((N-1)/(N-G-k)),
    # so multiply SE by sqrt((N - k) / (N - G - k)).
    res = sm.OLS(y_dm, X_dm).fit(cov_type="cluster", cov_kwds={"groups": groups})
    fe_se_scale = math.sqrt(max(n_obs - k, 1) / max(n_obs - n_pat - k, 1))
    df_clust = max(n_pat - 1, 1)

    params_out: dict[str, Any] = {}
    for j, col in enumerate(x_cols):
        b = float(res.params[j])
        se = float(res.bse[j] * fe_se_scale)
        t_v = b / se if se > 0 else float("nan")
        p_v = float(2.0 * (1.0 - stats.t.cdf(abs(t_v), df_clust)))
        params_out[col] = {
            "beta": b,
            "se_clustered": se,
            "ci_lo": b - 1.96 * se,
            "ci_hi": b + 1.96 * se,
            "t": t_v,
            "p": p_v,
        }
    return {"n_patients": n_pat, "n_exams": n_obs, "params": params_out}


def analyze_longitudinal_within_person_cdc(ext: pd.DataFrame, meta: pd.DataFrame) -> dict[str, Any]:
    """
    Longitudinal within-individual CDC analysis across multi-visit CODE-15% patients (Reviewer 2 Point 3).
    """
    ext_d = add_derived_ecg_metrics(ext)
    m = pd.merge(meta, ext_d, on="exam_id", how="inner")
    for fc in FLAG_COLS + ["normal_ecg", "is_male", "death"]:
        m[fc + "_b"] = m[fc].astype(str).str.lower().isin(["true", "1"])

    m_clean = m[(m["n_valid_dist"] >= 2) & m["CDC_dist"].notna() & m["age"].notna() & (m["age"] > 0)].copy()
    m_clean["has_any_flag"] = m_clean[[fc + "_b" for fc in FLAG_COLS]].any(axis=1)
    m_clean["strict_norm"] = m_clean["normal_ecg_b"] & (~m_clean["has_any_flag"])
    m_clean["has_bbb"] = m_clean["RBBB_b"] | m_clean["LBBB_b"]

    vc = m_clean["patient_id"].value_counts()
    multi_pids = vc[vc >= 2].index
    mm = m_clean[m_clean["patient_id"].isin(multi_pids)].copy()

    # Anchor chronological order: timey-carrying row is Visit 1 (not_timey_row = 0 -> first in sort!), then age, then exam_id
    mm["not_timey_row"] = mm["timey"].isna().astype(int)
    mm = mm.sort_values(["patient_id", "age", "not_timey_row", "exam_id"]).reset_index(drop=True)

    g = mm.groupby("patient_id")
    first_df = g.first().reset_index()
    last_df = g.last().reset_index()
    n_visits = g.size().rename("n_visits").reset_index()

    keep_cols_first = [
        "patient_id", "exam_id", "age", "is_male_b", "normal_ecg_b", "strict_norm",
        "CDC_dist", "QT_RR_dist", "JT_RR_dist", "RTc_Bazett", "RTc_Frid", "QTc_Bazett", "QTc_Frid",
        "HR", "Dias_ms", "QRS_ms", "timey", "death_b",
    ]
    keep_cols_last = [
        "patient_id", "exam_id", "age", "normal_ecg_b", "strict_norm",
        "CDC_dist", "QT_RR_dist", "JT_RR_dist", "RTc_Bazett", "RTc_Frid", "QTc_Bazett", "QTc_Frid",
        "HR", "Dias_ms", "QRS_ms",
    ]
    pair = pd.merge(first_df[keep_cols_first], last_df[keep_cols_last], on="patient_id", suffixes=("_first", "_last"))
    pair = pd.merge(pair, n_visits, on="patient_id")
    pair["d_age"] = pair["age_last"] - pair["age_first"]

    # Enforce monotone non-decreasing age across ALL intermediate visits and plausible 1..8 yr follow-up span (TNMG 2010-2016)
    mm["age_diff_prev"] = mm.groupby("patient_id")["age"].diff().fillna(0)
    non_dec_pids = set(mm.groupby("patient_id")["age_diff_prev"].min().loc[lambda s: s >= 0].index)
    pair = pair[pair["patient_id"].isin(non_dec_pids) & pair["d_age"].between(1, 8)].copy()

    # Classify clinical trajectory groups
    clean_pids = set(pair["patient_id"])
    panel = mm[mm["patient_id"].isin(clean_pids)].copy()
    all_strict_norm_pids = set(panel.groupby("patient_id")["strict_norm"].all().loc[lambda s: s].index)

    conds = [
        pair["patient_id"].isin(all_strict_norm_pids),
        pair["normal_ecg_b_first"] & (~pair["normal_ecg_b_last"]),
        (~pair["normal_ecg_b_first"]) & pair["normal_ecg_b_last"],
        (~pair["normal_ecg_b_first"]) & (~pair["normal_ecg_b_last"]),
    ]
    choices = ["Consistently_Normal", "Incident_Converter_Norm_to_Abn", "Reverter_Abn_to_Norm", "Persistently_Abnormal"]
    pair["traj_group"] = np.select(conds, choices, default="Intermittent_Normal")

    pair["d_CDC"] = pair["CDC_dist_last"] - pair["CDC_dist_first"]
    pair["d_CDC_per_yr"] = pair["d_CDC"] / pair["d_age"]
    pair["d_CDC_per_dec"] = pair["d_CDC_per_yr"] * 10.0
    pair["d_QTRR"] = pair["QT_RR_dist_last"] - pair["QT_RR_dist_first"]
    pair["d_QTRR_per_dec"] = (pair["d_QTRR"] / pair["d_age"]) * 10.0
    pair["d_abs_dev"] = np.abs(pair["CDC_dist_last"] - INV_E) - np.abs(pair["CDC_dist_first"] - INV_E)
    pair["d_RTc_Frid_per_dec"] = ((pair["RTc_Frid_last"] - pair["RTc_Frid_first"]) / pair["d_age"]) * 10.0
    pair["d_QTc_Frid_per_dec"] = ((pair["QTc_Frid_last"] - pair["QTc_Frid_first"]) / pair["d_age"]) * 10.0
    pair["d_HR_per_dec"] = ((pair["HR_last"] - pair["HR_first"]) / pair["d_age"]) * 10.0

    def summarize_traj(sub: pd.DataFrame) -> dict[str, Any]:
        if len(sub) < 5:
            return {"n_patients": int(len(sub))}
        d_cdc = sub["d_CDC"].to_numpy(dtype=float)
        slp_dec = sub["d_CDC_per_dec"].to_numpy(dtype=float)
        da = sub["d_age"].to_numpy(dtype=float)
        # Inverse-variance duration-weighted WLS slope (d_CDC regressed on d_age through origin)
        wls_res = sm.OLS(d_cdc, da).fit()
        wls_dec = float(wls_res.params[0] * 10.0)
        wls_se_dec = float(wls_res.bse[0] * 10.0)
        wls_p = float(wls_res.pvalues[0])
        df_w = int(wls_res.df_resid)

        tost = {}
        for bnd_lbl, bnd in [("0.002", 0.002), ("0.003", 0.003), ("0.005", 0.005)]:
            t1 = (wls_dec - (-bnd)) / wls_se_dec
            t2 = (bnd - wls_dec) / wls_se_dec
            tost[f"p_tost_{bnd_lbl}_per_dec"] = float(max(1.0 - stats.t.cdf(t1, df_w), 1.0 - stats.t.cdf(t2, df_w)))

        d_qtrr = sub["d_QTRR"].to_numpy(dtype=float)
        qtrr_res = sm.OLS(d_qtrr, da).fit()
        d_rtcf = (sub["RTc_Frid_last"] - sub["RTc_Frid_first"]).to_numpy(dtype=float)
        rtcf_res = sm.OLS(d_rtcf, da).fit()
        d_qtcf = (sub["QTc_Frid_last"] - sub["QTc_Frid_first"]).to_numpy(dtype=float)
        qtcf_res = sm.OLS(d_qtcf, da).fit()

        t_paired, p_paired = stats.ttest_1samp(d_cdc, 0.0)
        _, p_wilcox = stats.wilcoxon(d_cdc)
        return {
            "n_patients": int(len(sub)),
            "n_exams_total": int(sub["n_visits"].sum()),
            "mean_d_age_yr": float(np.mean(da)),
            "median_d_age_yr": float(np.median(da)),
            "cdc_first_mean": float(sub["CDC_dist_first"].mean()),
            "cdc_first_median": float(sub["CDC_dist_first"].median()),
            "cdc_last_mean": float(sub["CDC_dist_last"].mean()),
            "cdc_last_median": float(sub["CDC_dist_last"].median()),
            "paired_mean_d_CDC": float(np.mean(d_cdc)),
            "paired_sd_d_CDC": float(np.std(d_cdc, ddof=1)),
            "paired_median_d_CDC": float(np.median(d_cdc)),
            "paired_t": float(t_paired),
            "paired_p": float(p_paired),
            "paired_wilcoxon_p": float(p_wilcox),
            "mean_rate_per_dec": float(np.mean(slp_dec)),
            "median_rate_per_dec": float(np.median(slp_dec)),
            "wls_slope_per_dec": wls_dec,
            "wls_se_per_dec": wls_se_dec,
            "wls_ci_lo_per_dec": float((wls_res.params[0] - 1.96 * wls_res.bse[0]) * 10.0),
            "wls_ci_hi_per_dec": float((wls_res.params[0] + 1.96 * wls_res.bse[0]) * 10.0),
            "wls_p": wls_p,
            **tost,
            "wls_QTRR_slope_per_dec": float(qtrr_res.params[0] * 10.0),
            "wls_QTRR_p": float(qtrr_res.pvalues[0]),
            "wls_RTc_Frid_ms_per_dec": float(rtcf_res.params[0] * 10.0),
            "wls_RTc_Frid_se_per_dec": float(rtcf_res.bse[0] * 10.0),
            "wls_RTc_Frid_p": float(rtcf_res.pvalues[0]),
            "wls_QTc_Frid_ms_per_dec": float(qtcf_res.params[0] * 10.0),
            "wls_QTc_Frid_se_per_dec": float(qtcf_res.bse[0] * 10.0),
            "wls_QTc_Frid_p": float(qtcf_res.pvalues[0]),
            "paired_mean_d_abs_dev_1e": float(sub["d_abs_dev"].mean()),
        }

    by_group_ge1 = {g_nm: summarize_traj(pair[pair["traj_group"] == g_nm]) for g_nm in choices}
    pair_ge2 = pair[pair["d_age"] >= 2]
    by_group_ge2 = {g_nm: summarize_traj(pair_ge2[pair_ge2["traj_group"] == g_nm]) for g_nm in choices}

    # Cross-sectional between-person baseline slope vs within-person longitudinal fixed-effects slope
    # on the EXACT SAME Consistently_Normal patients!
    cn_pair = pair[pair["traj_group"] == "Consistently_Normal"].copy()
    x_cs = sm.add_constant(cn_pair["age_first"].to_numpy(dtype=float) / 10.0)
    cs_vs_fe_cn: dict[str, Any] = {}
    for lbl, col_first, col_panel in [
        ("CDC", "CDC_dist_first", "CDC_dist"),
        ("QT_RR", "QT_RR_dist_first", "QT_RR_dist"),
        ("RTc_Frid_ms", "RTc_Frid_first", "RTc_Frid"),
        ("QTc_Frid_ms", "QTc_Frid_first", "QTc_Frid"),
    ]:
        cs_fit = sm.OLS(cn_pair[col_first].to_numpy(dtype=float), x_cs).fit()
        cs_vs_fe_cn[lbl] = {
            "between_person_baseline_slope_per_dec": float(cs_fit.params[1]),
            "between_person_se": float(cs_fit.bse[1]),
            "between_person_ci_lo": float(cs_fit.params[1] - 1.96 * cs_fit.bse[1]),
            "between_person_ci_hi": float(cs_fit.params[1] + 1.96 * cs_fit.bse[1]),
            "between_person_p": float(cs_fit.pvalues[1]),
        }

    # Difference-in-differences: Incident Converters vs Consistently Normal
    did_sub = pair[pair["traj_group"].isin(["Consistently_Normal", "Incident_Converter_Norm_to_Abn"])].copy()
    did_sub["is_converter"] = (did_sub["traj_group"] == "Incident_Converter_Norm_to_Abn").astype(float)
    X_did = sm.add_constant(np.column_stack([
        did_sub["is_converter"].to_numpy(dtype=float),
        did_sub["d_age"].to_numpy(dtype=float),
        did_sub["age_first"].to_numpy(dtype=float),
        did_sub["is_male_b"].astype(float).to_numpy(),
        did_sub["CDC_dist_first"].to_numpy(dtype=float),
    ]))
    res_did = sm.OLS(did_sub["d_CDC"].to_numpy(dtype=float), X_did).fit()

    # Within-subject Fixed-Effects Panel Regressions (patient-clustered SEs, alpha_i absorbed!)
    panel["age_dec"] = panel["age"].astype(float) / 10.0
    panel["abn_float"] = (~panel["normal_ecg_b"]).astype(float)
    panel["hr_10bpm"] = panel["HR"].astype(float) / 10.0
    panel["bbb_float"] = panel["has_bbb"].astype(float)
    panel["af_float"] = panel["AF_b"].astype(float)
    panel["avb_float"] = panel["1dAVb_b"].astype(float)
    panel["st_float"] = panel["ST_b"].astype(float)
    panel["sb_float"] = panel["SB_b"].astype(float)

    fe_all_unadj_hr = fit_fe_clustered(panel, "CDC_dist", ["age_dec", "abn_float"])
    fe_all_adj_hr = fit_fe_clustered(panel, "CDC_dist", ["age_dec", "abn_float", "hr_10bpm"])
    fe_specific_flags = fit_fe_clustered(panel, "CDC_dist", ["age_dec", "abn_float", "bbb_float", "af_float", "avb_float", "st_float", "sb_float"])

    p_norm = panel[panel["patient_id"].isin(all_strict_norm_pids)].copy()
    fe_cn_cdc = fit_fe_clustered(p_norm, "CDC_dist", ["age_dec"])
    fe_cn_cdc_hr = fit_fe_clustered(p_norm, "CDC_dist", ["age_dec", "hr_10bpm"])
    fe_cn_qtrr = fit_fe_clustered(p_norm, "QT_RR_dist", ["age_dec"])
    fe_cn_rtcf = fit_fe_clustered(p_norm, "RTc_Frid", ["age_dec"])
    fe_cn_qtcf = fit_fe_clustered(p_norm, "QTc_Frid", ["age_dec"])

    for lbl, fe_obj in [("CDC", fe_cn_cdc), ("QT_RR", fe_cn_qtrr), ("RTc_Frid_ms", fe_cn_rtcf), ("QTc_Frid_ms", fe_cn_qtcf)]:
        cs_vs_fe_cn[lbl]["within_person_fe_slope_per_dec"] = fe_obj["params"]["age_dec"]["beta"]
        cs_vs_fe_cn[lbl]["within_person_fe_se"] = fe_obj["params"]["age_dec"]["se_clustered"]
        cs_vs_fe_cn[lbl]["within_person_fe_ci_lo"] = fe_obj["params"]["age_dec"]["ci_lo"]
        cs_vs_fe_cn[lbl]["within_person_fe_ci_hi"] = fe_obj["params"]["age_dec"]["ci_hi"]
        cs_vs_fe_cn[lbl]["within_person_fe_p"] = fe_obj["params"]["age_dec"]["p"]

    # Age-band-stratified within-person longitudinal summary among Consistently_Normal & All patients (for SI_Fig10!)
    age_band_rows = []
    for b_lbl, a_lo, a_hi in [("<35", 0, 34), ("35-49", 35, 49), ("50-64", 50, 64), ("65-74", 65, 74), (">=75", 75, 120)]:
        for grp_lbl, sub_df in [("Consistently_Normal", cn_pair), ("All_Longitudinal", pair)]:
            sb = sub_df[sub_df["age_first"].between(a_lo, a_hi)]
            if len(sb) >= 10:
                da_b = sb["d_age"].to_numpy(dtype=float)
                w_c = sm.OLS(sb["d_CDC"].to_numpy(dtype=float), da_b).fit()
                w_r = sm.OLS((sb["RTc_Frid_last"] - sb["RTc_Frid_first"]).to_numpy(dtype=float), da_b).fit()
                w_q = sm.OLS((sb["QTc_Frid_last"] - sb["QTc_Frid_first"]).to_numpy(dtype=float), da_b).fit()
                age_band_rows.append({
                    "cohort": grp_lbl,
                    "age_band": b_lbl,
                    "n_patients": int(len(sb)),
                    "mean_age_first": float(sb["age_first"].mean()),
                    "cdc_first_median": float(sb["CDC_dist_first"].median()),
                    "cdc_last_median": float(sb["CDC_dist_last"].median()),
                    "wls_CDC_slope_per_dec": float(w_c.params[0] * 10.0),
                    "wls_CDC_se_per_dec": float(w_c.bse[0] * 10.0),
                    "wls_CDC_p": float(w_c.pvalues[0]),
                    "wls_RTc_Frid_ms_per_dec": float(w_r.params[0] * 10.0),
                    "wls_RTc_Frid_se_per_dec": float(w_r.bse[0] * 10.0),
                    "wls_QTc_Frid_ms_per_dec": float(w_q.params[0] * 10.0),
                    "wls_QTc_Frid_se_per_dec": float(w_q.bse[0] * 10.0),
                })
    pd.DataFrame(age_band_rows).to_csv(RESULTS_DIR / "r1_code15_longitudinal_agebands.csv", index=False)

    # Landmark post-final-visit survival Cox model:
    # Among patients alive & under active follow-up past their final ECG visit (timey - d_age > 0.1 yr),
    # does within-person longitudinal worsening d_abs_dev = |CDC_last - 1/e| - |CDC_first - 1/e|
    # predict subsequent all-cause mortality beyond baseline |CDC_first - 1/e|, age_last, sex, HR_last, and abnormal_ecg_last?
    pair["timey_num"] = pd.to_numeric(pair["timey"], errors="coerce")
    lm = pair[pair["timey_num"].notna() & ((pair["timey_num"] - pair["d_age"]) > 0.1)].copy()
    lm["rem_timey"] = lm["timey_num"] - lm["d_age"]
    lm["ev"] = lm["death_b"].astype(int)
    lm["abs_first"] = np.abs(lm["CDC_dist_first"] - INV_E)
    X_lm = np.column_stack([
        lm["age_last"].to_numpy(dtype=float),
        lm["is_male_b"].astype(float).to_numpy(),
        lm["HR_last"].to_numpy(dtype=float),
        (~lm["normal_ecg_b_last"]).astype(float).to_numpy(),
        lm["abs_first"].to_numpy(dtype=float),
        lm["d_abs_dev"].to_numpy(dtype=float),
    ])
    r_lm = PHReg(lm["rem_timey"].to_numpy(dtype=float), X_lm, status=lm["ev"].to_numpy(), ties="breslow").fit(disp=False)
    sd_d_abs = float(np.std(lm["d_abs_dev"], ddof=1))
    sd_abs_first = float(np.std(lm["abs_first"], ddof=1))

    # Save subject-level plotting CSV
    pair[
        [
            "patient_id", "traj_group", "n_visits", "age_first", "age_last", "d_age", "is_male_b",
            "CDC_dist_first", "CDC_dist_last", "d_CDC", "d_CDC_per_dec",
            "QT_RR_dist_first", "QT_RR_dist_last", "d_QTRR_per_dec",
            "RTc_Frid_first", "RTc_Frid_last", "d_RTc_Frid_per_dec",
            "QTc_Frid_first", "QTc_Frid_last", "d_QTc_Frid_per_dec",
            "HR_first", "HR_last", "d_abs_dev", "timey_num", "death_b",
        ]
    ].to_csv(RESULTS_DIR / "r1_code15_longitudinal_trajectories.csv", index=False)

    return {
        "n_clean_longitudinal_patients_ge1yr": int(len(pair)),
        "n_clean_longitudinal_exams_ge1yr": int(len(panel)),
        "n_clean_longitudinal_patients_ge2yr": int(len(pair_ge2)),
        "by_trajectory_group_ge1yr": by_group_ge1,
        "by_trajectory_group_ge2yr": by_group_ge2,
        "between_vs_within_person_consistently_normal": cs_vs_fe_cn,
        "did_incident_converter_vs_consistently_normal": {
            "n": int(len(did_sub)),
            "beta_converter_dCDC": float(res_did.params[1]),
            "se": float(res_did.bse[1]),
            "ci_lo": float(res_did.params[1] - 1.96 * res_did.bse[1]),
            "ci_hi": float(res_did.params[1] + 1.96 * res_did.bse[1]),
            "t": float(res_did.tvalues[1]),
            "p": float(res_did.pvalues[1]),
        },
        "within_subject_fixed_effects_all_longitudinal": {
            "unadjusted_for_hr": fe_all_unadj_hr,
            "adjusted_for_hr": fe_all_adj_hr,
            "specific_incident_ecg_flags": fe_specific_flags,
        },
        "within_subject_fixed_effects_consistently_normal_only": {
            "CDC_unadj_hr": fe_cn_cdc,
            "CDC_adj_hr": fe_cn_cdc_hr,
            "QT_RR": fe_cn_qtrr,
            "RTc_Frid_ms": fe_cn_rtcf,
            "QTc_Frid_ms": fe_cn_qtcf,
        },
        "age_band_longitudinal_slopes": age_band_rows,
        "landmark_post_final_visit_mortality_cox": {
            "n_patients": int(len(lm)),
            "n_subsequent_deaths": int(lm["ev"].sum()),
            "sd_d_abs_dev": sd_d_abs,
            "hr_per_sd_longitudinal_worsening": float(math.exp(r_lm.params[-1] * sd_d_abs)),
            "ci_lo": float(math.exp((r_lm.params[-1] - 1.96 * r_lm.bse[-1]) * sd_d_abs)),
            "ci_hi": float(math.exp((r_lm.params[-1] + 1.96 * r_lm.bse[-1]) * sd_d_abs)),
            "z": float(r_lm.params[-1] / r_lm.bse[-1]),
            "p": float(r_lm.pvalues[-1]),
            "hr_per_sd_baseline_abs_dev_adj": float(math.exp(r_lm.params[-2] * sd_abs_first)),
            "p_baseline_abs_dev_adj": float(r_lm.pvalues[-2]),
        },
    }


def main() -> int:
    ext_csv = PREPROC_DIR / "code15_all_345779_exams_12lead.csv"
    if not ext_csv.exists():
        ext_csv = RESULTS_DIR / "r1_code15_all_345779_exams.csv"
    if not ext_csv.exists():
        raise FileNotFoundError(
            "Missing 345,779-exam CODE-15% table. Place code15_all_345779_exams_12lead.csv from Zenodo "
            "(https://doi.org/10.5281/zenodo.19246122) into data/preprocessed/ or run extract_code15_full_r1.py."
        )

    print("Loading 345,779 extracted CODE-15% exams and metadata...", flush=True)
    ext = pd.read_csv(ext_csv)
    meta = pd.read_csv(PREPROC_DIR / "code15_exams.csv")

    print("[1/3] Computing exact pre-export candidate-beat and failed-T-end QC...", flush=True)
    qc_res = analyze_preexport_tend_qc(ext, meta)

    print("[2/3] Running full-cohort (exact N = 214,176) 12-lead QT/RR, QTc, JT/RR, JTc mortality head-to-head...", flush=True)
    qt_mort_res = analyze_full_cohort_qt_jt_mortality(ext, meta)

    print("[3/3] Running within-individual longitudinal CDC trajectory & fixed-effects models...", flush=True)
    long_res = analyze_longitudinal_within_person_cdc(ext, meta)

    out_payload = {
        "preexport_tend_qc": qc_res,
        "full_cohort_12lead_qt_jt_mortality": qt_mort_res,
        "longitudinal_within_individual_cdc": long_res,
    }
    out_json = RESULTS_DIR / "r1_code15_full_receipts.json"
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(out_payload, f, indent=2)
    print(f"Saved {out_json}", flush=True)

    master_json = RESULTS_DIR / "r1_revision_receipts.json"
    if master_json.exists():
        with open(master_json, "r", encoding="utf-8") as f:
            master = json.load(f)
        master["code15_raw_full_345779_extensions"] = out_payload
        with open(master_json, "w", encoding="utf-8") as f:
            json.dump(master, f, indent=2)
        print(f"Merged code15_raw_full_345779_extensions into {master_json}", flush=True)

    return 0


if __name__ == "__main__":
    sys.exit(main())
