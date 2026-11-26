# Friction of PVA Hydrogel During Reciprocating Sliding

Exploratory data analysis of one reciprocating sliding test on a poly(vinyl alcohol) (PVA) hydrogel.

- **Author:** Md Sakhawat Hossain, Department of Mechanical Engineering, Auburn University
- **Course:** INSY 6500, Python for Exploratory Data Analysis (Final Project)

## Analysis questions

| # | Question |
|---|---|
| Q1 | How does cycle averaged friction change during repeated sliding, and does a steady level follow the first cycles? |
| Q2 | Do forward and reverse strokes give comparable friction readings, and what explains any difference? |
| Q3 | How closely was the normal force setting achieved, and does the load vary along the track? |
| Q4 | How does friction vary along a stroke, and what does the vertical position channel add? |

## Data

- **Source:** Multiscale Tribology Laboratory, through a collaboration among ExoBiomed, the University of Florida and Auburn University
- **Test:** reciprocating sliding, 16 June 2026, 4,009 s
- **Size:** 117,917 rows × 12 channels, sampled every 0.034 s
- **Settings (file header):** radius 18.25 mm, velocity setting 0.5232 rpm (1.00 mm/s), set force 1 N
- **Channels:** Fx, Fz (N), Tm (°C), Z, X (mm), Y (rev), V1, V3 (mm/s), V2 (rev/min, labelled rev/s), T (s), Ff (N), COF

The workbook is included as [`data/Data.xlsx`](data/Data.xlsx) for course use; see [`data/README.md`](data/README.md). Please do not redistribute it outside the course.

## Repository layout

```
PVA-Hydrogel-EDA/
├── README.md
├── requirements.txt
├── .gitignore
├── notebooks/
│   └── PVA_Sliding_Analysis.ipynb   full analysis, executed with outputs saved
├── app/
│   ├── dashboard.py                  Streamlit dashboard
│   └── pva_analysis.py               analysis functions used by the dashboard (same method as the notebook)
├── data/
│   ├── Data.xlsx                     sliding test workbook
│   └── README.md                     data description
├── figures/                          figures used in the report
│   └── dashboard/                    dashboard screenshots
└── report/
    ├── Project_Report.pdf            final report (5 pages)
    └── Project_Report.docx
```

## How to run

Requires Python 3.10 or newer (tested with 3.11). With conda, a clean environment is easiest:

```bash
conda create -n pva python=3.11 -y
conda activate pva
pip install -r requirements.txt

# Notebook
jupyter lab notebooks/PVA_Sliding_Analysis.ipynb      # then Run All

# Dashboard (from the repository root)
streamlit run app/dashboard.py
```

The dashboard reads `data/Data.xlsx` automatically; a workbook can also be uploaded from its sidebar.

## Dashboard

`app/dashboard.py` is an interactive Streamlit app built on the same method as the notebook (98 cycles, matched stroke COF 0.0296). Sidebar filters select the periods and cycle range; eight tabs cover:

| Tab | Content |
|---|---|
| Cycle COF (Q1) | COF per cycle by period, mean ± SD, linear trend |
| Period tests (Q1) | Levene, Shapiro, one way ANOVA (η²), Welch ANOVA, Kruskal Wallis, Tukey HSD for the selected cycles |
| Direction (Q2) | Instrument vs centered COF by direction; shared and reversing components over time |
| Normal force (Q3) | Fz profile along the stroke, load gap vs friction, Fz spectrum |
| Along the stroke (Q4) | Centered COF per position bin and direction; Z vs sliding distance |
| Cycle explorer | Force loop and 16 bin means for any single cycle |
| Instrument COF | Raw channel with 15, 30 or 60 s window means; distribution by direction |
| Data quality | Checks and decisions (temperature, constant channels, derived channels, V2 unit, load vs setting) |

Run it locally with `streamlit run app/dashboard.py`; it reads `data/Data.xlsx` automatically.

**Cycle COF tab**

![Cycle COF](figures/dashboard/dashboard_1_cycle_cof.png)

**Direction tab**

![Direction](figures/dashboard/dashboard_2_direction.png)

**Along the stroke tab**

![Along the stroke](figures/dashboard/dashboard_3_along_stroke.png)

**Period tests tab**

![Period tests](figures/dashboard/dashboard_4_period_tests.png)

## Methods in brief

1. **Quality checks:** types, ranges, missing values, duplicates, timestamps and IQR outliers. Tm (about −395 °C) is below absolute zero and was excluded; V3 is constant and V1 is near zero; X is constant and is used as the fixed radius; Ff and COF are derived from Fx and Fz.
2. **Units:** integrating V2/60 reproduces the logged angle Y (r = 0.998), so V2 is in rev/min (1.00 mm/s sliding, about 20 mm strokes).
3. **Cycles:** position reconstructed from V2; 98 valley to valley cycles retained; each stroke trimmed to 10% to 90% of its length to remove reversals; 16 position bins.
4. **Matched stroke COF** per bin: (Fx_reverse − Fx_forward) / (Fz_reverse + Fz_forward), averaged over bins.
5. **Force decomposition** per cycle: shared component c = (F + R)/2 and reversing component (R − F)/2.
6. **Statistics** on one value per cycle: Levene, Shapiro, one way ANOVA, Welch ANOVA, Kruskal Wallis and Tukey HSD; circular shift check for the 30 s window means of the instrument COF.

## Key findings

- The matched stroke COF averaged **0.0296** (SD 0.0058) over 98 cycles. Cycle 1 reached 0.075 and the COF fell to about 0.031 by cycle 5 (startup / running in).
- Period explained 47% of the cycle COF variance; Tukey HSD separated the startup mean (0.046) from every later period.
- The instrument COF was about **4.8 times higher** in reverse than forward strokes. A shared tangential component of about 15 mN, as large as the reversing component, explains this; after centering, the ratio is 1.03.
- The normal force averaged **0.53 N**, about half of the 1 N setting, and followed a repeatable profile along the track.
- Averaging forward and reverse readings at matched positions removed 76% of the variation along the stroke.
- Mean Z rose about 10 µm over 3.89 m of sliding; wear, deformation and drift could not be separated.

## Limitations

One specimen under one condition; exploratory period boundaries; cycle values remain serially correlated, so p values are descriptive; the displacement scale is approximate; temperature was implausible and the Z sign convention and force calibration are undocumented.

## AI use

AI tools were used in support of the work, as permitted by the course policy. All analytical decisions are documented in the notebook and can be explained by the author.
