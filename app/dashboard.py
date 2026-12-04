"""INSY 6500 · Md Sakhawat Hossain. Run with streamlit run dashboard.py."""
import io
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.signal import find_peaks
import streamlit as st

lower_fraction, upper_fraction = 0.10, 0.90
number_of_bins = 16

def split_strokes(cycle):
    # Measure position from the start of this cycle.
    cycle = cycle.copy()
    cycle[:, 2] -= cycle[0, 2]
    turning_point = cycle[:, 2].argmax()
    forward = cycle[:turning_point + 1]
    reverse = cycle[turning_point:]

    # Round stroke length to the nearest millimeter, rounding half steps up.
    stroke_length = np.floor(forward[:, 2].max() + 0.5)
    low = lower_fraction * stroke_length
    high = upper_fraction * stroke_length

    # Keep the same position range in both directions.
    forward_start = np.flatnonzero(forward[:, 2] < low)[-1] + 1
    forward_stop = np.flatnonzero(forward[:, 2] > high)[0]
    reverse_start = np.flatnonzero(reverse[:, 2] > high)[-1] + 1
    reverse_stop = np.flatnonzero(reverse[:, 2] < low)[0]
    return forward[forward_start:forward_stop], reverse[reverse_start:reverse_stop], low, high

def average_forces(stroke, bin_edges):
    forces = np.full((len(bin_edges) - 1, 2), np.nan)
    for i, (left, right) in enumerate(zip(bin_edges[:-1], bin_edges[1:])):
        in_bin = (stroke[:, 2] > left) & (stroke[:, 2] < right)
        if in_bin.any():
            forces[i] = stroke[in_bin, :2].mean(axis=0)
    return forces


@st.cache_data(show_spinner="Reading the sliding test…")
def load_workbook(content):
    data = pd.read_excel(io.BytesIO(content), sheet_name="Data", header=10, skiprows=[11,12])
    required = ["T","V2","X","Fx","Fz","Z","COF"]
    if not set(required).issubset(data.columns) or len(data) != 117917:
        raise ValueError("Choose the June 16 sliding workbook (117,917 measurements).")
    if not np.isfinite(data[required]).all().all() or not data["T"].diff().dropna().gt(0).all():
        raise ValueError("Check the measurement rows and timestamps.")
    return data[required]

@st.cache_data(show_spinner="Calculating the cycle results…")
def analyze(data):
    radius = data["X"].iloc[0]
    time = data["T"].to_numpy()

    # Convert rotary speed to sliding speed at the recorded radius.
    # V2 is treated as rev/min here.
    velocity = data["V2"].to_numpy() * radius * 2 * np.pi / 60

    time_step = np.diff(time, prepend=time[0])
    velocity_change = np.diff(velocity, prepend=velocity[0])

    position = np.cumsum(
        time_step * velocity
        + velocity_change * time_step / 2
    )

    # Keep Fx, Fz and position together when splitting the strokes.
    samples = np.column_stack(
        (data["Fx"], data["Fz"], position)
    )

    # A peak in the inverted trace marks a position minimum.
    # For a flat minimum, take its first sample.
    _, peaks = find_peaks(-position, plateau_size=(1, None))
    valleys = peaks["left_edges"]
    if len(valleys) < 3:
        raise ValueError("At least three position valleys are needed to identify a cycle.")

    # Retain the valley intervals used in the original cycle calculation.
    cycle_starts = valleys[:-2]
    cycle_ends = valleys[1:-1]


    # Pad shorter cycles to a common length.
    cycle_length = max(np.diff(cycle_ends, prepend=cycle_starts[0] - 1))

    cycles = []
    for start, end in zip(cycle_starts, cycle_ends):
        cycle = samples[start:end + 1]
        padding = cycle_length - len(cycle)
        cycles.append(np.pad(cycle, ((0, padding), (0, 0))))


    cycle_cof = []
    profiles = []
    for cycle in cycles:
        forward, reverse, low, high = split_strokes(cycle)
        bin_edges = np.linspace(low, high, number_of_bins + 1)
        forward_fx, forward_fz = average_forces(forward, bin_edges).T
        reverse_fx, reverse_fz = average_forces(reverse, bin_edges).T

        # Use the paired force means from this bin.
        bin_cof = (reverse_fx - forward_fx) / (reverse_fz + forward_fz)
        cycle_cof.append(bin_cof.mean())
        profiles.append([forward_fx, reverse_fx, forward_fz, reverse_fz])


    rows = []
    for k, cycle in enumerate(cycles):
        fwd, rev, low, high = split_strokes(cycle)
        rows.append({
            "cycle": k + 1,
            "t_mid": (time[cycle_starts[k]] + time[cycle_ends[k]]) / 2,
            "fx_fwd": fwd[:, 0].mean(), "fx_rev": rev[:, 0].mean(),
            "fz_fwd": fwd[:, 1].mean(), "fz_rev": rev[:, 1].mean(),
            "cof_raw_fwd": (np.abs(fwd[:, 0]) / fwd[:, 1]).mean(),
            "cof_raw_rev": (np.abs(rev[:, 0]) / rev[:, 1]).mean(),
            "z_mean": data["Z"].iloc[cycle_starts[k]:cycle_ends[k] + 1].mean(),
        })
    cyc = pd.DataFrame(rows)
    cyc["offset"] = (cyc.fx_fwd + cyc.fx_rev) / 2
    cyc["friction"] = (cyc.fx_rev - cyc.fx_fwd) / 2
    cyc["mu_fwd"] = -(cyc.fx_fwd - cyc.offset) / cyc.fz_fwd
    cyc["mu_rev"] = (cyc.fx_rev - cyc.offset) / cyc.fz_rev
    cyc["cycle_cof"] = cycle_cof
    cyc["fz_gap"] = cyc.fz_fwd - cyc.fz_rev


    cyc['phase'] = pd.cut(cyc.t_mid, [0,200,1470,2740,np.inf], labels=['Startup','Early','Middle','Late'])
    return cyc, np.asarray(profiles), samples, cycle_starts, cycle_ends, (bin_edges[:-1]+bin_edges[1:])/2

def draw(fig):
    st.pyplot(fig)
    plt.close(fig)


def instrument(data):
    st.header("Figure 1 · Instrument COF")
    st.write("I used the COF recorded at each sample, including the reversals. The line shows the mean in each complete 30-second window.")
    block = (data["T"] // 30).astype(int)
    complete = block < int(data["T"].max() // 30)
    means = data[complete].groupby(block[complete]).agg(time=("T","mean"), cof=("COF","mean"))
    end = int(np.ceil(data["T"].max()/60))
    lo, hi = st.slider("Time shown (min)", 0, end, (0,end))
    keep = data["T"].between(60*lo,60*hi)
    selected = data.loc[keep]
    if selected.empty or lo == hi:
        st.info("Choose a wider interval to display the readings.")
        return
    fig, ax = plt.subplots(2,1,figsize=(8,5),layout="constrained")
    ax[0].plot(selected["T"]/60,selected.COF,color="#91adae",lw=.35)
    view = means[means.time.between(60*lo,60*hi)]
    ax[0].plot(view.time/60,view.cof,color="#953f37",label="30 s mean")
    ax[0].set(xlabel="Elapsed time (min)",ylabel="Recorded COF"); ax[0].legend()
    for sign,label,color in [(-1,"Negative V2","#ae5738"),(1,"Positive V2","#247883")]:
        values=selected.loc[np.sign(selected.V2)==sign,"COF"]
        if len(values):
            ax[1].hist(values,bins=np.linspace(0,.131,55),density=True,histtype="step",label=label,color=color)
    ax[1].set(xlabel="Recorded COF",ylabel="Density"); ax[1].legend()
    draw(fig)
    st.caption("The time selector changes the displayed interval. Window means use complete windows from the full recording.")


def cycle_results(cyc,samples,starts,ends):
    st.header("Figure 2 · Friction across cycles")
    n = st.slider("Cycle to inspect",1,len(cyc),1)
    phase_order = ["Startup","Early","Middle","Late"]
    selected = st.radio("Periods in the ANOVA",["All four periods","After startup"],horizontal=True)
    periods = phase_order if selected=="All four periods" else phase_order[1:]
    fig,ax=plt.subplots(1,2,figsize=(10,3.5),layout="constrained")
    ax[0].scatter(cyc.cycle,cyc.cycle_cof,s=12,color="#247883")
    mean,sd=cyc.cycle_cof.mean(),cyc.cycle_cof.std()
    for value,ls in [(mean,"-"),(mean-sd,"--"),(mean+sd,"--")]:
        ax[0].axhline(value,color="gray",ls=ls,lw=1)
    ax[0].scatter(n,cyc.cycle_cof.iloc[n-1],color="#aa4d2e",zorder=3)
    ax[0].set(xlabel="Cycle",ylabel="Matched-stroke COF",title="Mean and ±1 SD")
    raw=samples[starts[n-1]:ends[n-1]+1]
    # Apply the same padding convention as in the notebook.
    length=int(max(np.diff(ends,prepend=starts[0]-1)))
    forward,reverse,_,_=split_strokes(np.pad(raw,((0,length-len(raw)),(0,0))))
    ax[1].plot(raw[:,2]-raw[0,2],1000*raw[:,0],".",ms=2,color="0.75")
    for stroke,label in [(forward,"Forward"),(reverse,"Reverse")]:
        ax[1].plot(stroke[:,2],1000*stroke[:,0],".",ms=2,label=label)
    ax[1].set(xlabel="Displacement (mm)",ylabel="Tangential force (mN)",title=f"Cycle {n}");ax[1].legend()
    draw(fig)
    groups=[cyc.loc[cyc.phase==p,"cycle_cof"] for p in periods]
    result=stats.f_oneway(*groups)
    counts=[len(g) for g in groups]
    st.dataframe(pd.DataFrame({"Period":periods,"Cycles":counts,"Mean COF":[round(g.mean(),5) for g in groups]}),hide_index=True)
    st.write(f"One-way ANOVA: F({len(groups)-1}, {sum(counts)-len(groups)}) = {result.statistic:.2f}, p = {result.pvalue:.3g}.")
    st.caption("I chose the startup cutoff after inspecting the trace. Consecutive cycles were correlated, and all cycles came from one test.")


def direction_results(cyc):
    st.header("Figure 3 · Forward and reverse strokes")
    st.write("I compared the mean of |Fx|/Fz in each retained stroke, then subtracted the shared tangential force and flipped the forward sign.")
    fig,axes=plt.subplots(1,3,figsize=(11,3.5),layout="constrained")
    for ax,title,f,r in [(axes[0],"Uncentered stroke COF","cof_raw_fwd","cof_raw_rev"),(axes[1],"Centered stroke COF","mu_fwd","mu_rev")]:
        ax.boxplot([cyc[f],cyc[r]],tick_labels=["Forward","Reverse"])
        ax.set(title=title,ylabel="COF",ylim=(0,.10))
    axes[2].plot(cyc.t_mid/60,1000*cyc.offset,label="Shared")
    axes[2].plot(cyc.t_mid/60,1000*cyc.friction,label="Reversing")
    axes[2].set(xlabel="Elapsed time (min)",ylabel="Force (mN)");axes[2].legend()
    draw(fig)
    st.write(f"The reverse-to-forward ratio was {cyc.cof_raw_rev.mean()/cyc.cof_raw_fwd.mean():.2f} before centering and {cyc.mu_rev.mean()/cyc.mu_fwd.mean():.2f} after centering.")


def position_results(data,cyc,profiles,centres,ends):
    st.header("Figure 4 · Load and friction along the track")
    st.write("I used all 98 cycles for the load profiles and cycles 6–98 for the centered friction profiles.")
    fx_f,fx_r,fz_f,fz_r=profiles.transpose(1,0,2)
    offset=cyc.offset.to_numpy()[:,None]
    f=(-(fx_f-offset)/fz_f)[5:].mean(axis=0)
    r=((fx_r-offset)/fz_r)[5:].mean(axis=0)
    fig,ax=plt.subplots(1,2,figsize=(10,3.7),layout="constrained")
    for force,mu,label,color in [(fz_f,f,"Forward","#ae5738"),(fz_r,r,"Reverse","#247883")]:
        m=1000*force.mean(axis=0); s=1000*force.std(axis=0)
        ax[0].plot(centres,m,label=label,color=color);ax[0].fill_between(centres,m-s,m+s,alpha=.2,color=color)
        ax[1].plot(centres,mu,label=label,color=color)
    ax[0].axhline(1000,color="gray",ls="--",label="1 N setpoint")
    ax[0].set(xlabel="Displacement (mm)",ylabel="Normal load (mN)");ax[0].legend()
    ax[1].plot(centres,(f+r)/2,color="black",label="Mean")
    ax[1].set(xlabel="Displacement (mm)",ylabel="Centered COF");ax[1].legend()
    load_axis=ax[1].twinx()
    load_axis.plot(centres,1000*(fz_f+fz_r).mean(axis=0)/2,":",color="gray");load_axis.set_ylabel("Mean load (mN, dotted)")
    draw(fig)
    dist=np.cumsum(abs(data.V2.to_numpy())*2*np.pi*data.X.iloc[0]/60*np.diff(data["T"],prepend=data["T"].iloc[0]))[ends]/1000
    fit=stats.linregress(dist,cyc.z_mean)
    st.write(f"Mean retained load was {(cyc.fz_fwd.mean()+cyc.fz_rev.mean())/2:.3f} N. The fitted Z trend was {1000*fit.slope:.2f} µm/m, or about {1000*fit.slope*dist.max():.0f} µm over {dist.max():.2f} m.")


def main():
    st.set_page_config(page_title="PVA hydrogel sliding",layout="wide")
    st.title("Reciprocating sliding of PVA hydrogel")
    st.caption("Md Sakhawat Hossain · INSY 6500 · Auburn University")
    st.write("I compared forward and reverse strokes at matched positions to calculate friction during a single sliding test.")
    root = Path(__file__).resolve().parent
    for label, names, mime in [
        ("Project report", ["report/INSY_Project_Report.pdf", "INSY_Project_Report.pdf", "report/PVA_Sliding_Report.pdf"], "application/pdf"),
        ("Analysis notebook", ["notebooks/INSY_Project_Analysis_Final.ipynb", "INSY_Project_Analysis_Final.ipynb", "notebooks/PVA_Sliding_Analysis.ipynb"], "application/x-ipynb+json"),
    ]:
        path = next((root / name for name in names if (root / name).is_file()), None)
        if path:
            st.sidebar.download_button(label, path.read_bytes(), file_name=path.name, mime=mime)
    workbook=st.file_uploader("Select the June 16 sliding workbook",type=["xlsx"])
    if workbook is None:
        return
    try:
        data=load_workbook(workbook.getvalue())
        cyc,profiles,samples,starts,ends,centres=analyze(data)
    except (ValueError,KeyError,OSError) as error:
        st.error(str(error))
        return
    a,b,c=st.columns(3)
    a.metric("Retained cycles",len(cyc))
    b.metric("Mean cycle COF",f"{cyc.cycle_cof.mean():.5f}")
    c.metric("Cycle COF SD",f"{cyc.cycle_cof.std():.5f}")
    view=st.radio("View",["Instrument COF","Cycle friction","Stroke direction","Load and position"],horizontal=True)
    if view=="Instrument COF": instrument(data)
    elif view=="Cycle friction": cycle_results(cyc,samples,starts,ends)
    elif view=="Stroke direction": direction_results(cyc)
    else: position_results(data,cyc,profiles,centres,ends)


if __name__=="__main__":
    main()
