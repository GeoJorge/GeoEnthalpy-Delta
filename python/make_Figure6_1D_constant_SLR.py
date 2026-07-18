"""Generate Figure 6: constant-SLR transition and post-autobreak behavior.

All inputs are already beta-normalized.  The numerical model always runs.  The
Appendix-B translating solution is plotted only when its active-topset
conditions are satisfied.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import warnings

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

import geoenthalpy1d as ged

OUT = Path(__file__).resolve().parent / "output"
OUT.mkdir(exist_ok=True)

# =============================================================================
# USER INPUTS -- direct nondimensional, beta-normalized values
# =============================================================================
RAB = 0.6045454545
A_SLR = 0.2272727273
C_FORE = 4.0909090909
D_TOP = 1.0
D_FORE = 1.0
C_TOP_LOW = 0.0227272727
C_TOP_REFERENCE = 0.0772727273
C_TOP_HIGH = 0.1590909091

X_MIN, X_MAX, DX = -15.0, 5.0, 0.05
T_END, SAVE_DT, CFL, H_TOL = 40.0, 0.10, 0.40, 1.0e-7
PANEL_A_END = 12.0
ANALYTICAL_COMPARISON_START = 30.0
# =============================================================================


@dataclass(frozen=True)
class CaseSpec:
    key: str
    name: str
    Ctop: float
    marker: str


def build_cases() -> list[CaseSpec]:
    return [
        CaseSpec("low", "Lower topset threshold", C_TOP_LOW, "s"),
        CaseSpec("ref", "Reference", C_TOP_REFERENCE, "o"),
        CaseSpec("high", "Higher topset threshold", C_TOP_HIGH, "^"),
    ]


def make_params(case: CaseSpec) -> ged.Params1D:
    return ged.Params1D(
        Rab=RAB, Ctop=case.Ctop, Cfore=C_FORE,
        Dtop=D_TOP, Dfore=D_FORE,
        sea_level=ged.SeaLevel(kind="linear", a=A_SLR),
    )


def make_grid() -> ged.Grid1D:
    return ged.Grid1D(
        x_min=X_MIN, x_max=X_MAX, dx=DX, t_end=T_END,
        cfl=CFL, save_dt=SAVE_DT, h_tol=H_TOL,
    )


def detect_transition_times(result: dict, tolerance_cells: float = 0.5):
    times, shoreline, toe = result["times"], result["shoreline"], result["toe"]
    i_sr = int(np.nanargmax(shoreline))
    final_toe = float(np.nanmedian(toe[-max(5, len(toe)//10):]))
    tol = tolerance_cells * result["grid"].dx
    i_toe = len(times)-1
    for i in range(i_sr+1, len(times)):
        if np.nanmax(np.abs(toe[i:] - final_toe)) <= tol:
            i_toe = i
            break
    return float(times[i_sr]), float(times[i_toe]), i_sr, i_toe, final_toe


def time_index(times, target):
    return int(np.argmin(np.abs(times-target)))


def plot_reference_stratigraphy(ax, result, t_show=PANEL_A_END):
    x, E, times = result["x"], result["E"], result["times"]
    H, eta, Z, grid = result["H"], result["eta"], result["Z"], result["grid"]
    i_show = time_index(times, t_show)
    _, t_toe, *_ = detect_transition_times(result)
    active = H[i_show] > 5*grid.h_tol
    ax.fill_between(x, E, eta[i_show], where=active, color="#ead8ad", alpha=0.40, linewidth=0)
    stride = max(1, int(round(0.45/grid.save_dt)))
    for k in range(0, i_show+1, stride):
        mask = H[k] > max(1e-5, 50*grid.h_tol)
        if mask.sum() > 3:
            ax.plot(x[mask], eta[k,mask], color="0.60", lw=0.65, alpha=0.55)
    m = times <= t_show
    ax.plot(result["shoreline"][m], Z[m], color="tab:orange", lw=2.6)
    ax.plot(x, E, "k--", lw=1.1)
    k2 = time_index(times, 0.5*(t_toe+t_show))
    ax.annotate("SH trajectory", xy=(result["shoreline"][k2], Z[k2]),
                xytext=(result["shoreline"][k2]+0.55, Z[k2]+0.45),
                arrowprops=dict(arrowstyle="->", lw=0.9), fontsize=9)
    ax.set(xlim=(-6.1,2.4), ylim=(-2.05,4.0), xlabel="down-system distance, x",
           ylabel=r"elevation, $\eta$", title="(a) Reference prism evolution and shoreline trajectory")
    ax.grid(True, alpha=0.32)


def plot_reference_trajectories(ax, result):
    t, p = result["times"], result["params"]
    sample = max(1, int(round(0.75/result["grid"].save_dt)))
    for data, color in [(result["abt"],"tab:blue"),(result["shoreline"],"tab:orange"),(result["toe"],"tab:green")]:
        ax.plot(t[::sample], data[::sample], "o", ms=3.6, mfc="white", mec=color, mew=1.0)

    sol, message = ged.try_post_autobreak_solution(p.Rab, p.Ctop, p.sea_level.a, p.Dtop)
    _, _, _, _, toe_const = detect_transition_times(result)
    if sol is not None:
        ra, sa = ged.trajectories_post_autobreak(sol, t)
        mask = t >= ANALYTICAL_COMPARISON_START
        ax.plot(t[mask], ra[mask], color="tab:blue", lw=2)
        ax.plot(t[mask], sa[mask], color="tab:orange", lw=2)
        ax.plot(t[mask], np.full(mask.sum(), toe_const), color="tab:green", lw=2)
        ax.axvspan(ANALYTICAL_COMPARISON_START, t[-1], color="0.9", alpha=0.35)
        ax.text(ANALYTICAL_COMPARISON_START+0.4, 0.94, "late-time\ncomparison",
                transform=ax.get_xaxis_transform(), va="top", fontsize=8)
    else:
        warnings.warn(f"Figure 6 reference: {message} Numerical trajectories plotted without analytical lines.")
        ax.text(0.03,0.96,"analytical branch unavailable\nnumerical solution shown",
                transform=ax.transAxes, va="top", fontsize=8.5,
                bbox=dict(fc="white", ec="0.6", alpha=0.9, pad=3))
    ax.set(title="(b) Reference boundary trajectories", xlabel="time, t",
           ylabel="boundary position, x", xlim=(0,t[-1]))
    ax.grid(True, alpha=0.32)


def plot_threshold_sensitivity(ax, cases, results):
    cvals = np.linspace(0.8*min(c.Ctop for c in cases), 1.1*max(c.Ctop for c in cases), 200)
    rstar = np.full_like(cvals, np.nan); sstar = np.full_like(cvals, np.nan)
    for i, ct in enumerate(cvals):
        sol, _ = ged.try_post_autobreak_solution(RAB, float(ct), A_SLR, D_TOP)
        if sol is not None:
            rstar[i], sstar[i] = sol["r_star"], sol["s_star"]
    ax.plot(cvals, rstar, color="tab:blue", lw=2)
    ax.plot(cvals, sstar, color="tab:orange", lw=2)

    for case, result in zip(cases, results):
        late = result["times"] >= ANALYTICAL_COMPARISON_START
        xi_abt = float(np.nanmedian(result["abt"][late] + A_SLR*result["times"][late]))
        xi_sh = float(np.nanmedian(result["shoreline"][late] + A_SLR*result["times"][late]))
        ax.plot(case.Ctop, xi_abt, case.marker, color="tab:blue", ms=7, mfc="white", mew=1.3)
        ax.plot(case.Ctop, xi_sh, case.marker, color="tab:orange", ms=7, mfc="white", mew=1.3)
    ax.set(title="(c) Topset-threshold sensitivity in moving coordinates",
           xlabel=r"topset threshold, $C_{\mathrm{top}}^x$",
           ylabel=r"late-time moving coordinate, $\xi=x+at$")
    ax.grid(True, alpha=0.32)
    ax.legend(handles=[
        Line2D([0],[0],color="tab:blue",lw=2,label="ABT analytical where available"),
        Line2D([0],[0],color="tab:orange",lw=2,label="SH analytical where available"),
        Line2D([0],[0],marker="o",color="0.2",mfc="white",lw=0,label="numerical cases"),
    ], fontsize=8, loc="best")


def main():
    cases = build_cases(); grid = make_grid()
    results=[]
    for case in cases:
        result=ged.simulate_1d(make_params(case),grid)
        result["params"]=make_params(case); result["grid"]=grid
        results.append(result)
    ref=results[[c.key for c in cases].index("ref")]

    fig=plt.figure(figsize=(12.5,7.9))
    gs=fig.add_gridspec(2,2,height_ratios=[1.14,1.0],hspace=0.32,wspace=0.24)
    plot_reference_stratigraphy(fig.add_subplot(gs[0,:]),ref)
    plot_reference_trajectories(fig.add_subplot(gs[1,0]),ref)
    plot_threshold_sensitivity(fig.add_subplot(gs[1,1]),cases,results)
    fig.subplots_adjust(bottom=0.13,top=0.93)
    # Overall figure title omitted; the manuscript caption supplies it.
    fig.savefig(OUT/"Figure6_1D_constant_SLR.png",dpi=300)
    fig.savefig(OUT/"Figure6_1D_constant_SLR.pdf")
    plt.close(fig)
    print(f"Saved Figure 6 to {OUT}")

if __name__=="__main__":
    main()
