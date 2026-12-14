"""Reproduce the comparator, upper-tail and quality-control sensitivities.

Run after run_r1_revisions.py and run_code15_longitudinal_and_qtc.py. All
comparisons use the same patients and the same base adjustment within a fit.
Output contains aggregate statistics only.
"""
import json

import numpy as np
import pandas as pd
from scipy.stats import chi2
from statsmodels.formula.api import ols
from statsmodels.duration.hazard_regression import PHReg

from run_r1_revisions import apply_quality_filters_py, aggregate_beats_to_subjects, cohens_d
from run_code15_longitudinal_and_qtc import (
    PREPROC_DIR, RESULTS_DIR, FLAG_COLS, build_exact_214176_mortality_cohort, rcs_basis,
)


def calibration_and_comparators(m):
    times = m.FollowUp_yrs.to_numpy(float)
    events = m.Deceased.to_numpy(int)
    base = m[["Age", "Male", "HR", "PathECG", *FLAG_COLS]].to_numpy(float)
    cdc = m.CDC.to_numpy(float)
    dev = abs(cdc - 1 / np.e)

    def fit(*columns):
        model = PHReg(times, np.column_stack([base, *columns]), status=events, ties="breslow")
        result = model.fit(disp=False)
        if not np.isfinite(result.llf) or not np.isfinite(result.bse).all():
            raise ValueError("Invalid partial likelihood or covariance")
        return result

    def spline(values):
        return rcs_basis(values, np.percentile(values, [5, 27.5, 50, 72.5, 95]))

    def lr(full, reduced, df):
        gain = float(2 * (full - reduced))
        if gain < -1e-5:
            raise ValueError("Nested likelihood decreased")
        return dict(lr=gain, p=float(chi2.sf(max(0, gain), df)), df=df)

    ll0 = fit().llf
    abs_model = fit(dev)
    scdc = spline(cdc)
    ll_cdc = fit(scdc).llf
    out = dict(n=len(m), deaths=int(events.sum()), adults=int((m.Age >= 18).sum()),
               adult_deaths=int(events[m.Age >= 18].sum()),
               abs_cdc=lr(abs_model.llf, ll0, 1), cdc_spline=lr(ll_cdc, ll0, 4),
               comparators={}, profiles={})
    for name in ["QTc_Frid", "QTc_Bazett", "JTc_Frid", "RTc_Frid", "QTc_Fram", "QTc_Hodges"]:
        values = m[name].to_numpy(float)
        s = spline(values)
        ll_lin = fit(values).llf
        ll_lin_abs = fit(values, dev).llf
        ll_s = fit(s).llf
        ll_s_abs = fit(s, dev).llf
        ll_s_cdc = fit(s, scdc).llf
        out["comparators"][name] = dict(
            abs_over_linear=lr(ll_lin_abs, ll_lin, 1),
            linear_over_abs=lr(ll_lin_abs, abs_model.llf, 1),
            abs_over_spline=lr(ll_s_abs, ll_s, 1),
            spline_over_abs=lr(ll_s_abs, abs_model.llf, 4),
            cdc_spline_over_spline=lr(ll_s_cdc, ll_s, 4),
            spline_over_cdc_spline=lr(ll_s_cdc, ll_cdc, 4),
        )
        print(name, out["comparators"][name]["abs_over_spline"], flush=True)

    def summarize(grid, ll):
        loss = 2 * (np.max(ll) - ll)
        inside = grid[loss <= chi2.ppf(.95, 1)]
        return dict(best=float(grid[np.argmax(ll)]), limits=[float(inside.min()), float(inside.max())],
                    loss_inv_e=float(loss[np.argmin(abs(grid-1/np.e))]),
                    loss_third=float(loss[np.argmin(abs(grid-1/3))]))

    prof = pd.read_csv(RESULTS_DIR / "r1_profile_likelihood_scan.csv")
    for name in ["ll_sym_m3", "ll_asym2_m3", "ll_asym3_sat_m3"]:
        row = summarize(prof.x.to_numpy(), prof[name].to_numpy())
        x = row["best"]
        terms = [abs(cdc - x)] if name == "ll_sym_m3" else [np.maximum(0, x-cdc), np.maximum(0, cdc-x)]
        if name == "ll_asym3_sat_m3":
            terms.append(np.maximum(0, cdc-.51))
        fitted = fit(*terms)
        if abs(fitted.llf - prof[name].max()) > 1e-4:
            raise ValueError("Profile and comparator cohorts disagree")
        row["coefficients"] = fitted.params[-len(terms):].tolist()
        out["profiles"][name] = row
    # A fixed plateau sets the slope above 0.51 to zero, unlike the third free hinge.
    grid = np.unique(np.r_[np.arange(220, 501, 2)/1000, 1/np.e, 1/3, 1-2/(1+np.sqrt(5))])
    ll = np.array([fit(np.maximum(0, x-cdc), np.maximum(0, np.minimum(cdc, .51)-x)).llf for x in grid])
    pd.DataFrame({"x": grid, "loglik": ll}).to_csv(RESULTS_DIR / "r1_capped_profile.csv", index=False)
    out["profiles"]["capped"] = summarize(grid, ll)
    print(out["profiles"])
    return out


def expert_age_checks():
    """Separate the descriptive expert-sample trend from a common within-source slope."""
    fid = pd.read_csv(RESULTS_DIR / "r1_fiducial_qt_jt_subjects.csv")
    hc = fid.loc[fid.Dataset.isin(["LUDB", "PTB"]) & fid.Group.eq("HealthyControl")].copy()
    if len(hc) != 77 or hc[["Age", "CDC_RT_RR", "QT_RR"]].isna().any().any():
        raise ValueError("Unexpected expert comparison sample")
    hc["decade"] = hc.Age / 10
    out = {"n": len(hc), "mean_age": hc.groupby("Dataset").Age.mean().to_dict()}
    for marker in ["CDC_RT_RR", "QT_RR"]:
        out[marker] = {}
        for specification, rhs in [("pooled", "decade"), ("by_source", "decade + C(Dataset)")]:
            model = ols(f"{marker} ~ {rhs}", data=hc).fit()
            lo, hi = model.conf_int().loc["decade"]
            out[marker][specification] = dict(slope=float(model.params.decade),
                p=float(model.pvalues.decade), lo=float(lo), hi=float(hi))
    return out


def table_checks():
    hc = pd.read_csv(RESULTS_DIR / "r1_hc_comparators.csv")
    cuts = {}
    for name in ["ludb", "fantasia", "autonomic_aging", "ptb", "ptbxl", "code15", "qtdb"]:
        raw = pd.read_csv(PREPROC_DIR / (name + "_beats.csv"), low_memory=False)
        if name == "ptbxl":
            xl, _ = aggregate_beats_to_subjects(raw, "PTB-XL", group_mode="clinical", clamp_age=(300, 90))
            xl["abs_dev_1e"] = abs(xl.CDC - 1 / np.e)
            mixed_ids = raw.groupby("unique_subject_id").group.nunique()
            mixed = mixed_ids.index[mixed_ids > 1]
            same, _ = aggregate_beats_to_subjects(
                raw[~raw.unique_subject_id.isin(mixed)].reset_index(drop=True),
                "PTB-XL", group_mode="clinical", clamp_age=(300, 90))
            a = same.CDC[same.Group == "NonPathECG"]
            b = same.CDC[same.Group == "PathECG"]
            valid_xl, _ = apply_quality_filters_py(raw)
            counts = raw.loc[valid_xl].groupby("unique_subject_id").group.agg(["first", "size"])
            ptbxl = dict(mixed=len(mixed), stable_npe=len(a), stable_pe=len(b),
                         stable_d=abs(cohens_d(a, b)), no_beats=len(mixed_ids)-len(counts),
                         one_beat=counts.loc[counts["size"] == 1, "first"].value_counts().to_dict())
        for label, group in raw.groupby("group"):
            group = group.reset_index(drop=True)
            for mode in (["distribution", "mortality"] if name == "code15" else ["distribution"]):
                key = f"{name}_{label}_{mode}"
                if name in ("ludb", "qtdb"):
                    valid = np.ones(len(group), dtype=bool)  # manual annotations retained
                else:
                    bounds = (0, 1) if mode == "mortality" else (.2, .6)
                    valid, _ = apply_quality_filters_py(group, cdc_min=bounds[0], cdc_max=bounds[1])
                per_person = pd.Series(valid).groupby(group.unique_subject_id).sum()
                minimum = 1 if name in ("ludb", "qtdb", "code15") else 2
                cuts[key] = dict(beats=len(group), kept=int(valid.sum()), exported=len(per_person),
                                 below_min=int((per_person < minimum).sum()))
        del raw
    if len(xl) != 18693 or len(hc) != 1177:
        raise ValueError("Unexpected comparator cohorts")
    table = {}
    for k in ["CDC", "abs_dev_1e", "RT_ms", "Dias_ms", "SD_ratio",
              "RTc_Bazett", "RTc_Frid", "RTc_Fram", "RTc_Hodges"]:
        d = cohens_d(xl[k][xl.Group == "NonPathECG"], xl[k][xl.Group == "PathECG"])
        table[k] = dict(median=float(hc[k].median()), iqr=float(hc[k].quantile(.75)-hc[k].quantile(.25)),
                        absolute_d=abs(d))
    return dict(retention=cuts, table2=table, ptbxl=ptbxl, expert_age=expert_age_checks())


if __name__ == "__main__":
    results = table_checks()
    print(results, flush=True)
    meta = pd.read_csv(PREPROC_DIR / "code15_exams.csv")
    ext = pd.read_csv(PREPROC_DIR / "code15_all_345779_exams_12lead.csv")
    cohort = build_exact_214176_mortality_cohort(ext, meta)
    if not cohort.exam_id.isin(meta.loc[meta.timey.notna(), "exam_id"]).all():
        raise ValueError("Survival anchor mismatch")
    results["mortality"] = calibration_and_comparators(cohort)
    (RESULTS_DIR / "r1_sensitivities.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
