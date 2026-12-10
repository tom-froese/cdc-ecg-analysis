# CDC-ECG Analysis

**MATLAB and Python reproducibility package for Cardiac Duty Cycle ($\mathrm{CDC} = \mathrm{RT}/\mathrm{RR}$) ECG analysis across aging and survival.**
Full reproducibility package for the accompanying manuscript (under review).

Authors: Tom Froese, Vaibhav Bhaskar, Rubén Fossion. An independent Python reimplementation of the baseline subject-level pipeline by Vaibhav Bhaskar is available at [VAIBHAV-BHASKAR/cardiac-duty-cycle](https://github.com/VAIBHAV-BHASKAR/cardiac-duty-cycle).

[![MATLAB](https://img.shields.io/badge/MATLAB-R2024a+-blue)](https://mathworks.com)
[![Python](https://img.shields.io/badge/Python-3.10+-blue)](https://www.python.org)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Zenodo Data](https://img.shields.io/badge/Data-Zenodo-blue)](https://doi.org/10.5281/zenodo.19246122)

---

## Overview

This repository provides end-to-end statistical and visualization code to reproduce all baseline and extended analyses across seven public ECG databases ($N = 345{,}779$ total recordings; $N = 234{,}410$ unique baseline individuals):

1. **MATLAB baseline pipeline (`reproduce_paper.m`):** Hierarchical mixed-effects aging models across five healthy/clinical databases ($N = 20{,}129$), gold-standard detector validation against manual annotations (LUDB, QTDB), age-stratified survival and Kaplan–Meier/RMST analyses in CODE-15% ($N = 214{,}176$), and baseline figures.
2. **Python extended comparator, longitudinal, and figure suite (`code/analysis/*.py`, `code/visualization/build_r1_figures.py`):**
   - Head-to-head rate-corrected vs coupled operating-rate interval comparisons ($\mathrm{RT}/\mathrm{RR}$, $\mathrm{QT}/\mathrm{RR}$, $\mathrm{JT}/\mathrm{RR}$, $\mathrm{QTc}_{\mathrm{Bazett}}$, $\mathrm{QTc}_{\mathrm{Fridericia}}$, $\mathrm{QTc}_{\mathrm{Framingham}}$, $\mathrm{JTc}$, $\mathrm{RTc}$, $\mathrm{QRS}$) across expert/WFDB fiducial cohorts ($N = 19{,}249$) and all 12-lead CODE-15% recordings.
   - Profile partial-likelihood reference-constant calibration ($\hat{x}$ with 95% Wilks confidence intervals), restricted cubic spline mortality surfaces, Schoenfeld proportional-hazards diagnostics, and sequential clinical-flag Cox models ($M_0 \to M_5$).
   - Rhythm/conduction sensitivity analyses (BBB/IVCD, AF/flutter, pacing, ectopy, bradycardia), beat-count/filter-free sensitivity checks, and stationary 60-beat QT/RR hysteresis validation on long continuous recordings (Fantasia, Autonomic Aging).
   - Longitudinal within-individual repeated-visit analysis across all $345{,}779$ CODE-15% 12-lead exams ($N = 46{,}176$ patients with $2$–$35$ visits, $157{,}658$ exams), testing state transitions ($\mathrm{NPE} \leftrightarrow \mathrm{PE}$) and patient-fixed-effects aging slopes.
   - Publication vector PDFs for Main Figures 1–4 and Supplementary Figures S1–S10 (`build_r1_figures.py`).

---

## How to reproduce the analyses

### 1. Clone the repository and obtain preprocessed data

```bash
git clone https://github.com/tom-froese/cdc-ecg-analysis.git
cd cdc-ecg-analysis
```

Download the preprocessed data archive from [Zenodo (`10.5281/zenodo.19246122`)](https://doi.org/10.5281/zenodo.19246122) and place the CSV files into `data/preprocessed/` (small files under 1 MB — `ludb_beats.csv`, `ptb_beats.csv`, `qtdb_beats.csv`, and `ptbxl_scp_rhythm_flags.csv` — are already included in `data/preprocessed/`).

### 2. Run the Python extended analysis & publication figure suite

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# 1) Comparator, calibration, rhythm/hysteresis sensitivity & Cox M0-M5 suite
python code/analysis/run_r1_revisions.py

# 2) Full 345,779-exam longitudinal within-individual & 12-lead QTc/JTc mortality suite
python code/analysis/run_code15_longitudinal_and_qtc.py

# 3) Render publication vector figures (Main Figs. 1-4 & Supplementary Figs. S1-S10)
python code/visualization/build_r1_figures.py
```

All structured JSON receipts (`r1_revision_receipts.json`, `r1_code15_full_receipts.json`), summary CSV tables, and publication PDFs/PNGs are written to `results/` and `results/figures/`.

> **Optional raw waveform re-extraction (`46.3 GB`):** If you wish to re-extract the 12-lead fiducials (`R`, `Q-onset`, `J-point`, `T-end`) directly from the 18 raw CODE-15% HDF5 shards (`Zenodo 4916206`) instead of using the pre-extracted `code15_all_345779_exams_12lead.csv` table:
> ```bash
> python code/preprocessing/download_code15.py
> python code/preprocessing/extract_code15_full_r1.py
> ```

### 3. Run the MATLAB baseline suite

Open MATLAB (R2024a or newer, with Statistics and Machine Learning Toolbox) in the repository root and run:

```matlab
setup
reproduce_paper
```

> **Note on raw PhysioNet WFDB validation:** Supplementary Figure 3 (raw-signal detector validation against manual annotations) reads the raw [LUDB](https://doi.org/10.13026/eegm-h675) and [QTDB](https://doi.org/10.13026/C24K53) waveform files from `data/raw/`:
> ```matlab
> analyze_gold_standard_validation();   % code/analysis/
> plot_SI_Fig3();                       % code/visualization/
> ```

---

## Folder structure

```text
cdc-ecg-analysis/
├── code/
│   ├── analysis/
│   │   ├── analyze_*.m                          ← MATLAB statistical analyses
│   │   ├── run_r1_revisions.py                  ← Python comparator, calibration & Cox suite
│   │   └── run_code15_longitudinal_and_qtc.py   ← Python longitudinal & 12-lead QTc/JTc suite
│   ├── preprocessing/
│   │   ├── export_*.m                           ← MATLAB beat exporters & signal readers
│   │   ├── download_code15.py                   ← Resumable MD5-verified CODE-15% downloader
│   │   └── extract_code15_full_r1.py            ← Vectorized 12-lead CODE-15% HDF5 extractor
│   ├── visualization/
│   │   ├── plot_*.m                             ← MATLAB figure scripts
│   │   └── build_r1_figures.py                  ← Publication figure suite (Figs. 1-4, S1-S10)
│   └── utils/                                   ← Shared MATLAB utilities
├── data/
│   └── preprocessed/                            ← Preprocessed CSVs (Zenodo 10.5281/zenodo.19246122)
├── results/
│   └── figures/                                 ← Generated JSON/CSV receipts & figures
├── config.m                                     ← Central MATLAB path configuration
├── setup.m                                      ← Adds MATLAB project paths
├── reproduce_paper.m                            ← Master MATLAB reproduction script
├── requirements.txt                             ← Python package dependencies
├── LICENSE
└── README.md
```

---

## Citation

> Froese, T., Bhaskar, V., & Fossion, R. (2026). The cardiac duty cycle remains near an optimal ratio (1/*e*) in healthy aging. Manuscript under review.

> Froese, T. (2026). CDC Analysis — Preprocessed ECG Data [Data set]. Zenodo. https://doi.org/10.5281/zenodo.19246122

---

## License

- Code: [MIT](LICENSE)
- Data: [CC-BY 4.0](https://creativecommons.org/licenses/by/4.0/) (Zenodo deposit)

---

## Contact

Tom Froese — Embodied Cognitive Science Unit, Okinawa Institute of Science and Technology (OIST)  
`tom.froese@oist.jp`
