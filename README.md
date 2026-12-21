# Cardiac duty cycle across aging and survival

This repository contains the MATLAB baseline and the Python extensions for *The cardiac duty cycle remains near an optimal ratio (1/e) in healthy aging*, by Tom Froese, Vaibhav Bhaskar and Rubén Fossion. CDC is the interval from the R peak to the T-wave end divided by the interval between successive R peaks. It describes electrical timing on the surface ECG.

## Data and analysis populations

The seven source databases serve different purposes. The groups below overlap. Counts cannot be added to infer a unique number of participants across repositories.

| Analysis | Data and denominators |
|---|---|
| Cross-sectional aging | 20,129 participants from LUDB, Fantasia, PTB Diagnostic, PTB-XL and Autonomic Aging. The 1,177 healthy controls include two people under 18. |
| Clinical comparison | PTB-XL contributes 8,697 people with a non-pathological ECG label and 9,996 with a pathological label. The analysis pools retained beats across recordings per person and takes the first retained label. A sensitivity analysis excludes all 384 people with mixed labels in the exported beats. |
| Fiducials | The waveform annotation table has 19,249 rows including QTDB. The QT/RR correlation uses 18,995 participants with complete QT/RR and QR measurements in LUDB, PTB and PTB-XL. The JT/RR correlation uses 18,892 with complete JT/RR and QRS measurements in LUDB and PTB-XL. The expert healthy QT comparison uses 31 LUDB and 46 PTB participants under its own inclusion criteria. Manual healthy JT uses only the 31 LUDB participants. |
| CODE-15% | 345,779 exams from 233,770 people. Baseline survival analysis uses 214,176 patients with 7,158 deaths. The adult age strata in Figure 2a cover 210,719 patients with 7,142 deaths. |
| Repeat visits | 128,732 eligible exams from 46,176 people with 2–36 retained visits. Whole-year ages order the observations. Dates of repeat exams are unavailable. |

## Reproduction

### 1. Prepare the data

Use the matching code revision and check the files in the [Zenodo dataset](https://doi.org/10.5281/zenodo.19246122). This concept DOI identifies the dataset across versions. An eight-CSV release supports the baseline. The extended workflow requires **all eleven CSVs** in `data/preprocessed/`. If the three extension files are absent from a release, it cannot reproduce the full workflow on its own.

| Inputs | Filenames |
|---|---|
| Beat exports | `ludb_beats.csv`, `qtdb_beats.csv`, `ptb_beats.csv`, `ptbxl_beats.csv`, `fantasia_beats.csv`, `autonomic_aging_beats.csv`, `code15_beats.csv` |
| Exam metadata | `code15_exams.csv` |
| Extensions | `code15_all_345779_exams_12lead.csv`, `wfdb_fiducial_qt_jt_subjects.csv`, `ptbxl_scp_rhythm_flags.csv` |

Check the version's data dictionary and checksums. Use a fresh results directory to avoid mixing earlier outputs with a new run. The preprocessed workflow uses the WFDB table when the raw annotation archive is absent. An archive at `data/raw/CDC_Analysis_WFDB.zip` or the path in `CDC_RAW_WFDB_ZIP` takes precedence.

### 2. Run MATLAB first

From the project root in MATLAB (R2024a or newer, Statistics and Machine Learning Toolbox, and Signal Processing Toolbox for raw signal processing), run

```matlab
setup
reproduce_paper
```

The baseline generates the MATLAB analyses and figures. The Python figure builder reads `results/age_stratified_mortality_results.mat` and `results/cdc_vs_hr_results.mat` when present, and otherwise computes those Figure 2a and Figure S2 summaries directly from the preprocessed CSVs. Running the baseline again after Python can overwrite revised figures.

For detector validation in **Figure S5**, additionally put the raw LUDB and QTDB records and annotations in the directories specified by [config.m](config.m). Run these MATLAB commands after setup.

```matlab
analyze_gold_standard_validation()
plot_SI_Fig5()
```

### 3. Run Python in this order

Run from the project root with Python 3.12 or newer. The environment instructions below use a POSIX shell.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python code/analysis/run_r1_revisions.py
python code/analysis/run_code15_longitudinal_and_qtc.py
python code/analysis/run_r1_sensitivities.py
python code/visualization/build_r1_figures.py
```

| Step | Outputs under `results/` |
|---|---|
| Revision models | `r1_revision_receipts.json`, healthy-control and fiducial tables, the mortality spline and `r1_profile_likelihood_scan.csv` |
| CODE-15% | `r1_code15_full_receipts.json`, visit summaries and age-band estimates. This step also merges the CODE-15% results into the revision JSON. |
| Sensitivity checks | `r1_sensitivities.json` and `r1_capped_profile.csv`. Uses the beat tables, healthy comparator, fiducial and profile outputs, exam metadata and the full staged exam table in `data/preprocessed/`. |
| Figures | PDFs and PNGs for Figures 1–3, S2, S3, S9 and S10 in `results/figures/`. MATLAB supplies S1 and S4–S8, with S5 run separately as above. |

### Optional waveform reconstruction

For CODE-15%, the [original data](https://doi.org/10.5281/zenodo.4916206) contain 18 compressed shards (about 46 GB before extraction). In a separate working directory containing the code and baseline inputs, place `exams_part0.hdf5` through `exams_part17.hdf5` in `data/raw/code-15-1.0.0/` and run `python code/preprocessing/extract_code15_full_r1.py`. Alternatively, `download_code15.py` in the same directory as the extractor downloads the shards and invokes both extraction and the CODE-15% models. It requires `curl`.

The extractor writes `results/r1_code15_all_345779_exams.csv`. The CODE-15% models prefer the preprocessed file when present. With only the raw extraction output, the cohort builder uses the HDF5 files to locate QRS boundaries for 33 baseline exams at the original R peaks in `code15_beats.csv`. The extended input table includes those QR and QRS values. The original HDF5 files are unnecessary for this step with that table. Check `n_hdf5_edge_delineated` and `n_fallback_imputed` in the full-cohort results. Median imputation would change the analysis. The expected imputation count is zero.

## Interpreting the results

- The primary five-database analysis uses each person's median beat-level CDC. The RT and RR summaries use measured interval medians. Annotation methods vary with database.
- The symmetric reference model, the two-slope hinge and the model with a further free change in slope at 0.51 estimate different references. The latter uses a knot suggested by these data. The separate capped sensitivity forces a plateau above 0.51. Profile limits are conditional on the chosen model.
- The comparator tests assess in-sample fit. Gains over linear and spline-adjusted comparators answer different questions. Neither establishes prediction in a new cohort.
- Repeated measurements describe selected returnees. Endpoint classifications allow intervening changes. The exploratory mortality sensitivity requires an aligned index exam and an untied highest age, then estimates remaining follow-up from the age difference. It cannot establish the exact interval since the last ECG.

## Citation and license

Cite the specific dataset version used and record the code commit. The [independent Python implementation](https://github.com/VAIBHAV-BHASKAR/cardiac-duty-cycle) by Vaibhav Bhaskar covers the baseline analysis of the preprocessed data. The extension scripts described here live in this repository.

[MIT code license](LICENSE) · [Dataset and version-specific terms](https://doi.org/10.5281/zenodo.19246122)

Tom Froese, Embodied Cognitive Science Unit, Okinawa Institute of Science and Technology, `tom.froese@oist.jp`
