# Reciprocating sliding friction of a PVA hydrogel

Md Sakhawat Hossain · Department of Mechanical Engineering, Auburn University · INSY 6500

I analyzed a single tribometer run from June 16, 2026 to see how friction changed during startup, between sliding directions, and along the track. To estimate one coefficient of friction (COF) per cycle, I matched the forward and reverse strokes at 16 positions within the middle 10–90% of the stroke.

## Results

| Report figure | What I found |
| --- | --- |
| 1. Instrument COF | The instrument recorded a higher mean COF during negative rotation in all 133 complete 30-second windows. |
| 2. Matched-stroke cycle COF | Cycle 1 had the highest COF (0.075). Across 98 cycles, the mean was 0.02963 and the standard deviation was 0.00584. |
| 3. Stroke direction | The reverse-to-forward ratio was 4.79 for the force-derived stroke means. After removing the shared tangential force and flipping the forward sign, the ratio was 1.03. Both centered ratios use the same reversing force, divided by the normal force for that direction. |
| 4. Position along the track | The measured normal force varied with position and averaged about 0.54 N across directions. The programmed setpoint was 1 N. |

The first five cycles averaged 0.04647 COF. I compared period means using one-way ANOVA, first across all four periods (F(3, 94) = 27.53), then across the three post-startup periods (F(2, 90) = 4.11). These comparisons are exploratory because the cycles came from one run, successive cycles were correlated, and I chose the 200-second startup boundary after inspecting the cycle plot.

## Run the dashboard

From the project folder, activate the project environment and start Streamlit.

```bash
conda activate pva
python -m streamlit run app/dashboard.py
```

For a first-time setup, run these commands from the project folder before starting Streamlit.

```bash
conda create -n pva python=3.11
conda activate pva
python -m pip install -r requirements.txt
```

Open the local URL printed in the terminal and select the June 16 Excel workbook. Choose **Instrument COF**, **Cycle friction**, **Stroke direction**, or **Load and position** to explore the corresponding results.

## Read the report or rerun the notebook

The final report is **INSY_Project_Report.pdf**. The notebook includes the saved figures and results, so you can read it without the workbook. The raw measurements are excluded from this repository.

To repeat the calculations, place an authorized copy named `Data(2).xlsx` beside the notebook on your computer. With the `pva` environment active, start JupyterLab from the project folder.

```bash
python -m jupyterlab
```

Open the project notebook, then choose **Kernel → Restart Kernel and Run All Cells**. Check that the cycle summary gives 98 cycles and a mean COF of 0.02963.
