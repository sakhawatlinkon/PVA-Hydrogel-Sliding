"""Streamlit dashboard: friction of PVA hydrogel during reciprocating sliding.

Run from the repository root:
    streamlit run app/dashboard.py

The app reads data/Data.xlsx; a workbook can also be uploaded from the sidebar.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
from plotly.subplots import make_subplots
from scipy import stats
from statsmodels.stats.oneway import anova_oneway

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pva_analysis as pa  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DATA = ROOT / "data" / "Data.xlsx"
FWD, REV, GREY = "#ff7f0e", "#1f77b4", "#7f7f7f"
PHASE_COLORS = {"Startup": "#d62728", "Early": "#1f77b4", "Middle": "#2ca02c", "Late": "#9467bd"}

st.set_page_config(page_title="PVA hydrogel sliding EDA", layout="wide")


# ------------------------------------------------------------------ data
@st.cache_data(show_spinner="Reading the workbook and running the cycle analysis ...")
def run(source_bytes: bytes | None, path: str | None):
    import io
    src = io.BytesIO(source_bytes) if source_bytes is not None else path
    data = pa.load_data(src)
    if source_bytes is not None:
        src.seek(0)
    settings = pa.read_settings(src)
    result = pa.analyse(data)
    return data, settings, result


st.sidebar.title("Data")
uploaded = st.sidebar.file_uploader("Tribometer workbook (.xlsx)", type="xlsx")
if uploaded is not None:
    data, settings, res = run(uploaded.getvalue(), None)
elif DEFAULT_DATA.exists():
    data, settings, res = run(None, str(DEFAULT_DATA))
    st.sidebar.caption(f"Using {DEFAULT_DATA.relative_to(ROOT)}")
else:
    st.title("PVA hydrogel sliding EDA")
    st.info("No workbook found at `data/Data.xlsx`. Upload the tribometer workbook in the sidebar, "
            "or place it at `data/Data.xlsx` and restart the app.")
    st.stop()

cyc = res["cyc"]
bins, centres = res["bins"], res["centres"]
set_force = float(settings.get("Set Force", 1))

st.sidebar.title("Filters")
phases = st.sidebar.multiselect("Periods", pa.PHASE_NAMES, default=pa.PHASE_NAMES)
c_lo, c_hi = st.sidebar.slider("Cycle range", 1, int(cyc.cycle.max()), (1, int(cyc.cycle.max())))
sel = cyc[cyc.phase.isin(phases) & cyc.cycle.between(c_lo, c_hi)]
if sel.empty:
    st.warning("No cycles match the filters.")
    st.stop()

# ------------------------------------------------------------------ header
st.title("Friction of PVA hydrogel during reciprocating sliding")
st.caption(f"One test started {settings.get('Started at', '')} · radius {settings.get('Radius')} mm · "
           f"velocity setting {settings.get('Velocity')} rpm (1.00 mm/s) · set force {set_force:g} N · "
           f"{len(data):,} samples")
k = st.columns(5)
k[0].metric("Cycles shown", f"{len(sel)} of {len(cyc)}")
k[1].metric(f"Matched stroke COF (SD {sel.cycle_cof.std():.4f})", f"{sel.cycle_cof.mean():.4f}")
k[2].metric("Shared component c", f"{1000 * sel.offset.mean():.1f} mN")
k[3].metric("Reversing component", f"{1000 * sel.friction.mean():.1f} mN")
k[4].metric(f"Mean normal force (setting {set_force:g} N)", f"{data.Fz.mean():.3f} N")

tabs = st.tabs(["Cycle COF (Q1)", "Period tests (Q1)", "Direction (Q2)", "Normal force (Q3)",
                "Along the stroke (Q4)", "Cycle explorer", "Instrument COF", "Data quality"])

# ------------------------------------------------------------------ Q1 cycle COF
with tabs[0]:
    st.subheader("Matched stroke COF per cycle")
    m, s = sel.cycle_cof.mean(), sel.cycle_cof.std()
    fig = px.scatter(sel, x="cycle", y="cycle_cof", color="phase", category_orders={"phase": pa.PHASE_NAMES}, color_discrete_map=PHASE_COLORS,
                     labels={"cycle": "Cycle", "cycle_cof": "Matched stroke COF", "phase": "Period"})
    fig.add_hline(y=m, line_color=FWD, annotation_text=f"mean {m:.4f}")
    for v in (m - s, m + s):
        fig.add_hline(y=v, line_dash="dash", line_color=GREY)
    st.plotly_chart(fig, width="stretch")
    lr = stats.linregress(sel.cycle, sel.cycle_cof)
    st.write(f"Linear trend over the selected cycles: slope {lr.slope:.2e} per cycle, R² = {lr.rvalue ** 2:.3f}, "
             f"Spearman ρ = {stats.spearmanr(sel.cycle, sel.cycle_cof).statistic:.3f}.")
    st.dataframe(sel.groupby("phase", observed=True).cycle_cof.agg(["size", "mean", "std"])
                 .style.format({"mean": "{:.5f}", "std": "{:.5f}"}))

# ------------------------------------------------------------------ Q1 tests
with tabs[1]:
    st.subheader("Do the periods differ? One value per cycle")
    st.caption("Raw samples are almost identical from one row to the next (lag one autocorrelation 0.994), "
               "so the tests use one COF per cycle. Cycle values are still serially correlated, so p values are descriptive.")
    groups = {p: g.cycle_cof.to_numpy() for p, g in sel.groupby("phase", observed=True) if len(g) > 1}
    if len(groups) < 2:
        st.warning("Select at least two periods with two or more cycles each.")
    else:
        g = list(groups.values())
        resid = np.concatenate([x - x.mean() for x in g])
        allv = np.concatenate(g)
        eta = 1 - resid @ resid / np.sum((allv - allv.mean()) ** 2)
        tests = pd.DataFrame({
            "statistic": [stats.levene(*g).statistic, stats.shapiro(resid).statistic, stats.f_oneway(*g).statistic,
                          anova_oneway(g, use_var="unequal").statistic, stats.kruskal(*g).statistic],
            "p value": [stats.levene(*g).pvalue, stats.shapiro(resid).pvalue, stats.f_oneway(*g).pvalue,
                        anova_oneway(g, use_var="unequal").pvalue, stats.kruskal(*g).pvalue],
        }, index=["Levene (equal variance)", "Shapiro (normal residuals)", "One way ANOVA", "Welch ANOVA", "Kruskal Wallis"])
        c1, c2 = st.columns([1, 1])
        c1.dataframe(tests.style.format({"statistic": "{:.3f}", "p value": "{:.3g}"}))
        c1.write(f"η² (one way ANOVA) = {eta:.3f}")
        tk = stats.tukey_hsd(*g)
        names = list(groups)
        pairs = [{"pair": f"{names[i]} vs {names[j]}", "difference": tk.statistic[i, j], "adjusted p": tk.pvalue[i, j]}
                 for i in range(len(names)) for j in range(i + 1, len(names))]
        c2.write("Tukey HSD")
        c2.dataframe(pd.DataFrame(pairs).style.format({"difference": "{:.5f}", "adjusted p": "{:.3g}"}), hide_index=True)
        st.plotly_chart(px.box(sel, x="phase", y="cycle_cof", points="all", color="phase", color_discrete_map=PHASE_COLORS, category_orders={"phase": pa.PHASE_NAMES},
                               labels={"phase": "Period", "cycle_cof": "Matched stroke COF"}), width="stretch")

# ------------------------------------------------------------------ Q2 direction
with tabs[2]:
    st.subheader("Shared and reversing components of the tangential force")
    st.markdown("For each cycle: **c = (F + R)/2** (same sign in both strokes) and **(R − F)/2** (reverses with direction). "
                "The instrument COF |Fx|/Fz absorbs c with opposite signs in the two directions; the centered COF removes it.")
    a, b = st.columns(2)
    long = pd.concat([
        pd.DataFrame({"direction": "Forward", "Instrument COF": sel.cof_raw_fwd, "Centered COF": sel.mu_fwd}),
        pd.DataFrame({"direction": "Reverse", "Instrument COF": sel.cof_raw_rev, "Centered COF": sel.mu_rev})])
    for col, name in ((a, "Instrument COF"), (b, "Centered COF")):
        f = px.box(long, x="direction", y=name, color="direction", color_discrete_map={"Forward": FWD, "Reverse": REV},
                   range_y=[0, 0.1], title=name + " per stroke")
        col.plotly_chart(f, width="stretch")
    st.write(f"Reverse / forward ratio: instrument COF {sel.cof_raw_rev.mean() / sel.cof_raw_fwd.mean():.2f}, "
             f"centered COF {sel.mu_rev.mean() / sel.mu_fwd.mean():.2f}.")
    f = go.Figure()
    f.add_scatter(x=sel.t_mid / 60, y=1000 * sel.offset, name="Shared component c", line_color=GREY)
    f.add_scatter(x=sel.t_mid / 60, y=1000 * sel.friction, name="Reversing component", line_color=REV)
    f.update_layout(xaxis_title="Elapsed time (min)", yaxis_title="Force (mN)", height=380)
    st.plotly_chart(f, width="stretch")

# ------------------------------------------------------------------ Q3 normal force
with tabs[3]:
    st.subheader("Normal force along the track")
    idx = (sel.cycle - 1).to_numpy()
    f = go.Figure()
    for key, name, color in (("fz_f", "Forward", FWD), ("fz_r", "Reverse", REV)):
        mean, sd = 1000 * np.nanmean(bins[key][idx], 0), 1000 * np.nanstd(bins[key][idx], 0)
        f.add_scatter(x=centres, y=mean, name=name, line_color=color, mode="lines+markers",
                      error_y=dict(type="data", array=sd, visible=True, thickness=1))
    f.update_layout(xaxis_title="Displacement (mm)", yaxis_title="Normal force (mN)", height=400,
                    title=f"Mean ± 1 SD over {len(sel)} cycles (setting {1000 * set_force:.0f} mN)")
    st.plotly_chart(f, width="stretch")
    a, b = st.columns(2)
    a.plotly_chart(px.scatter(sel, x="cycle_cof", y=sel.fz_gap * 1000, trendline="ols",
                              labels={"cycle_cof": "Matched stroke COF", "y": "Forward − reverse Fz (mN)"},
                              title="Load gap between directions vs friction"), width="stretch")
    fz = data["Fz"].to_numpy() - data["Fz"].mean()
    freq = np.fft.rfftfreq(len(fz), d=np.median(np.diff(res["time"])))
    amp = np.abs(np.fft.rfft(fz))
    keep = (freq > 0) & (freq < 0.3)
    period = np.diff(res["time"][res["cycle_starts"]]).mean()
    sp = go.Figure(go.Scatter(x=freq[keep], y=amp[keep], line_color=GREY, name="|FFT(Fz)|"))
    for kk in range(1, 13):
        sp.add_vline(x=kk / period, line_dash="dot", line_color=FWD, opacity=0.5)
    sp.update_layout(yaxis_type="log", xaxis_title="Frequency (Hz)", yaxis_title="|FFT(Fz)|",
                     title=f"Fz spectrum, lines at multiples of 1/{period:.1f} s")
    b.plotly_chart(sp, width="stretch")

# ------------------------------------------------------------------ Q4 along the stroke
with tabs[4]:
    st.subheader("Centered COF along the stroke")
    idx = (sel.cycle - 1).to_numpy()
    mf, mr = np.nanmean(bins["mu_f"][idx], 0), np.nanmean(bins["mu_r"][idx], 0)
    both = (mf + mr) / 2
    f = go.Figure()
    f.add_scatter(x=centres, y=mf, name="Forward", line_color=FWD, mode="lines+markers")
    f.add_scatter(x=centres, y=mr, name="Reverse", line_color=REV, mode="lines+markers")
    f.add_scatter(x=centres, y=both, name="Mean of both", line=dict(color="black", width=3))
    f.update_layout(xaxis_title="Displacement (mm)", yaxis_title="Centered COF", height=420, yaxis_range=[0, 0.06])
    st.plotly_chart(f, width="stretch")
    st.write(f"SD across position: forward {mf.std():.4f}, reverse {mr.std():.4f}, mean of both {both.std():.4f} "
             f"({1 - both.std() / np.mean([mf.std(), mr.std()]):.0%} reduction).")
    st.subheader("Vertical position Z")
    fit = stats.linregress(sel.sliding_m, sel.z_mean)
    zf = px.scatter(sel, x="sliding_m", y=sel.z_mean * 1000, trendline="ols",
                    labels={"sliding_m": "Sliding distance (m)", "y": "Mean Z per cycle (µm)"})
    st.plotly_chart(zf, width="stretch")
    st.write(f"Slope {1000 * fit.slope:.2f} µm per m slid, R² = {fit.rvalue ** 2:.2f}. "
             "The Z sign convention is undocumented and temperature was not usable, so deformation, wear and drift "
             "cannot be separated.")

# ------------------------------------------------------------------ cycle explorer
with tabs[5]:
    st.subheader("Inspect one cycle")
    n = st.slider("Cycle", 1, len(cyc), 1)
    i = n - 1
    full = res["samples"][res["cycle_starts"][i]:res["cycle_ends"][i] + 1]
    fwd, rev = res["strokes"][i]
    f = make_subplots(rows=1, cols=2, subplot_titles=("Tangential force loop", "16 bin means"))
    f.add_scatter(x=full[:, 2] - full[0, 2], y=1000 * full[:, 0], mode="markers", marker=dict(size=3, color="lightgrey"), name="Full cycle", row=1, col=1)
    f.add_scatter(x=fwd[:, 2], y=1000 * fwd[:, 0], mode="markers", marker=dict(size=3, color=FWD), name="Forward (retained)", row=1, col=1)
    f.add_scatter(x=rev[:, 2], y=1000 * rev[:, 0], mode="markers", marker=dict(size=3, color=REV), name="Reverse (retained)", row=1, col=1)
    f.add_scatter(x=centres, y=1000 * bins["fx_f"][i], mode="lines+markers", line_color=FWD, name="Forward bins", row=1, col=2)
    f.add_scatter(x=centres, y=1000 * bins["fx_r"][i], mode="lines+markers", line_color=REV, name="Reverse bins", row=1, col=2)
    f.update_xaxes(title_text="Displacement (mm)")
    f.update_yaxes(title_text="Tangential force (mN)")
    f.update_layout(height=420)
    st.plotly_chart(f, width="stretch")
    row = cyc.iloc[i]
    st.write(f"Cycle {n}: matched stroke COF {row.cycle_cof:.4f}, shared component {1000 * row.offset:.1f} mN, "
             f"reversing component {1000 * row.friction:.1f} mN, period {row.phase}.")

# ------------------------------------------------------------------ instrument COF
with tabs[6]:
    st.subheader("Instrument COF channel")
    win = st.select_slider("Window length (s)", options=[15, 30, 60], value=30)
    w = pa.window_means(data, win)
    step = st.select_slider("Plot every n-th raw sample", options=[1, 5, 10, 20], value=10)
    f = go.Figure()
    f.add_scatter(x=data["T"][::step] / 60, y=data["COF"][::step], mode="lines", line=dict(width=0.5, color="#9fb6b9"), name="Instrument COF")
    f.add_scatter(x=w.time / 60, y=w.cof, line_color="#982e32", name=f"{win} s mean")
    f.update_layout(xaxis_title="Elapsed time (min)", yaxis_title="COF", height=360)
    st.plotly_chart(f, width="stretch")
    d = data.assign(direction=np.sign(data.V2).map({-1.0: "Negative V2", 1.0: "Positive V2", 0.0: "Zero"}))
    d = d[d.direction != "Zero"]
    st.plotly_chart(px.histogram(d, x="COF", color="direction", barmode="overlay", nbins=60, histnorm="probability density",
                                 color_discrete_map={"Negative V2": "#a94d30", "Positive V2": "#16717a"}), width="stretch")

# ------------------------------------------------------------------ quality
with tabs[7]:
    st.subheader("Data quality checks")
    angle = np.cumsum(data["V2"].to_numpy() / 60 * np.diff(res["time"], prepend=res["time"][0]))
    q = pd.DataFrame({
        "check": ["Missing values", "Duplicate rows", "Tm range (°C)", "X unique values (fixed radius)", "V3 unique values",
                  "Ff equals |Fx| (max difference)", "Max |COF − Ff/Fz|", "corr(Y, ∫V2/60 dt)", "Mean Fz vs setting (N)",
                  "Samples after final retained endpoint"],
        "result": [int(data.isna().sum().sum()), int(data.duplicated().sum()),
                   f"{data.Tm.min():.1f} to {data.Tm.max():.1f}", data.X.nunique(), data.V3.nunique(),
                   f"{(data.Ff - data.Fx.abs()).abs().max():.3g}", f"{(data.COF - data.Ff / data.Fz).abs().max():.4f}",
                   f"{np.corrcoef(data.Y, angle)[0, 1]:.4f}", f"{data.Fz.mean():.3f} vs {set_force:g}",
                   len(data) - (res["valleys"][-2] + 1)],
        "decision": ["None needed", "None needed", "Excluded: below absolute zero", "Used as the radius", "Excluded",
                     "Treated as derived", "Treated as derived", "V2 taken as rev/min", "Reported", "Excluded from cycle analysis"],
    })
    st.dataframe(q.astype(str), hide_index=True, width="stretch")
    st.dataframe(data.describe().T, width="stretch")

with st.expander("Download the cycle table"):
    st.download_button("cycles.csv", cyc.to_csv(index=False).encode(), "cycles.csv", "text/csv")
