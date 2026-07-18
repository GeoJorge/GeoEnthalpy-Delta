"""Generate Figure 7 using the shared 2D GeoEnthalpy-Delta core.

All numerical evolution, feeder-associated connectivity, boundary extraction,
phase-transition detection, and QA diagnostics are implemented in
geoenthalpy2d.py. This script only defines the case and plots the returned
results.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

import geoenthalpy2d as _core_version_check
from geoenthalpy2d import Grid2D, Params2D, SeaLevel2D, simulate_2d

EXPECTED_CORE_VERSION = "1.0.0"
if _core_version_check.__version__ != EXPECTED_CORE_VERSION:
    raise RuntimeError(f"Expected geoenthalpy2d {EXPECTED_CORE_VERSION}, found {_core_version_check.__version__}")

OUT = Path(__file__).resolve().parent / "output"
OUT.mkdir(exist_ok=True)
# =============================================================================
# USER INPUTS -- direct nondimensional, beta-normalized values
# =============================================================================
QIN = 0.6363636364
FEEDER_WIDTH = 1.05
C_TOP_X = 0.0772727273
C_TOP_Y = 0.3863636364
C_FORE_X = 4.0909090909
C_FORE_Y = 4.0909090909
D_TOP_X = D_TOP_Y = D_FORE_X = D_FORE_Y = 1.0
A_SLR = 0.2272727273
QUICK_MODE = True
# =============================================================================


def make_params() -> Params2D:
    return Params2D(
        name="2D constant SLR", Qin=QIN, feeder_width=FEEDER_WIDTH,
        Ctop_x=C_TOP_X, Ctop_y=C_TOP_Y,
        Cfore_x=C_FORE_X, Cfore_y=C_FORE_Y,
        Dtop_x=D_TOP_X, Dtop_y=D_TOP_Y,
        Dfore_x=D_FORE_X, Dfore_y=D_FORE_Y,
        sea_level=SeaLevel2D(kind="linear", rate=A_SLR),
    )


def make_grid(quick: bool = True) -> Grid2D:
    dx = 0.075 if quick else 0.050
    return Grid2D(
        x_min=-8.0, x_max=5.0, y_min=-3.0, y_max=3.0,
        dx=dx, dy=dx, t_end=12.0, cfl=0.40, save_dt=0.10, h_tol=1.0e-7,
    )


def add_phase_bars(ax, stage_t, tmin, tmax, y=1.02):
    labels = ["progradation", "autoretreat", "post-autobreak"]
    spans = [(tmin, stage_t[0]), (stage_t[0], stage_t[2]), (stage_t[2], tmax)]
    for (x0, x1), label in zip(spans, labels):
        if x1 <= x0:
            continue
        ax.annotate(
            "", xy=(x1, y), xytext=(x0, y),
            xycoords=("data", "axes fraction"), textcoords=("data", "axes fraction"),
            arrowprops=dict(arrowstyle="<->", lw=0.8, color="0.05", shrinkA=0, shrinkB=0),
            annotation_clip=False,
        )
        ax.text(
            0.5 * (x0 + x1), y + 0.018, label,
            ha="center", va="bottom", fontsize=8,
            bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.0),
            transform=ax.get_xaxis_transform(), clip_on=False,
        )


def plot_figure(result):
    t = result.times
    a = result.p.sea_level.rate
    diag = result.diagnostics["constant_slr"]
    stages = np.asarray(diag["stage_indices"], dtype=int)
    names = diag["stage_names"]
    cols = ["tab:blue", "tab:orange", "#d4a900"]

    plt.rcParams.update({
        "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
        "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
    })
    fig, axes = plt.subplots(2, 2, figsize=(12.8, 9.2), constrained_layout=True)

    ax = axes[0, 0]
    ax.plot(t, result.center_abt, color="tab:blue", lw=1.8, label="ABT")
    ax.plot(t, result.center_shoreline, color="tab:orange", lw=1.8, label="shoreline")
    ax.plot(t, result.center_toe, color="tab:green", lw=1.8, label="toe")
    ip = stages[2]
    tg = t[ip:]
    ax.plot(tg, result.center_abt[ip] - a * (tg - t[ip]), "--", color="0.05", lw=1.3, label=r"slope $=-a$")
    for idx, col in zip(stages, cols):
        ax.axvline(t[idx], color=col, ls=":", lw=1.2)
    add_phase_bars(ax, t[stages], t[0], t[-1])
    ax.set_title("(a) Centerline physical trajectories", pad=26)
    ax.set(xlabel="time, t", ylabel="x position")
    ax.grid(True, color="0.75", alpha=0.6)
    ax.legend(loc="lower left", frameon=True)

    ax = axes[0, 1]
    for idx, name, col in zip(stages, names, cols):
        b = result.boundaries[idx]
        for curve, ls in ((b.abt, "-"), (b.shoreline, "--"), (b.toe, ":")):
            valid = np.isfinite(curve)
            ax.plot(curve[valid], result.y[valid], color=col, ls=ls, lw=1.8)
    phase_legend = ax.legend(
        handles=[Line2D([0], [0], color=col, lw=2, label=name) for col, name in zip(cols, names)],
        loc="upper right", frameon=True,
    )
    ax.add_artist(phase_legend)
    ax.legend(
        handles=[Line2D([0], [0], color="0.15", ls=ls, lw=1.6, label=label)
                 for ls, label in (("-", "ABT"), ("--", "shoreline"), (":", "toe"))],
        loc="lower left", frameon=True,
    )
    ax.set(title="(b) Physical plan-view boundary evolution", xlabel="x", ylabel="y")
    ax.set_aspect("equal", adjustable="box")
    ax.grid(True, color="0.75", alpha=0.6)

    ax = axes[1, 0]
    late = np.asarray(diag["late_indices"], dtype=int)
    cmap = plt.get_cmap("viridis")
    for n, idx in enumerate(late):
        col = cmap(n / max(len(late) - 1, 1))
        b = result.boundaries[idx]
        va = np.isfinite(b.abt)
        vs = np.isfinite(b.shoreline)
        ax.plot(b.abt[va] + a * t[idx], result.y[va], color=col, lw=1.6)
        ax.plot(b.shoreline[vs] + a * t[idx], result.y[vs], color=col, lw=1.6, ls="--")
    handles = [
        Line2D([0], [0], color="0.15", lw=1.6, ls="-", label="ABT"),
        Line2D([0], [0], color="0.15", lw=1.6, ls="--", label="shoreline"),
    ]
    handles += [
        Line2D([0], [0], color=cmap(n / max(len(late) - 1, 1)), lw=1.6, label=f"t={t[idx]:.1f}")
        for n, idx in enumerate(late)
    ]
    ax.legend(handles=handles, loc="upper right", frameon=True)
    ax.set(title="(c) Late-time planform collapse", xlabel=r"moving coordinate, $\xi=x+a t$", ylabel="y")
    ax.set_aspect("equal", adjustable="box")
    ax.grid(True, color="0.75", alpha=0.6)

    ax = axes[1, 1]
    ax.plot(t, result.center_abt + a * t, color="tab:blue", lw=1.8, label=r"ABT: $r+a t$")
    ax.plot(t, result.center_shoreline + a * t, color="tab:orange", lw=1.8, label=r"shoreline: $s+a t$")
    ax.plot(t, result.center_toe, color="tab:green", lw=1.8, label="toe: physical x")
    for idx, col in zip(stages, cols):
        ax.axvline(t[idx], color=col, ls=":", lw=1.2)
    add_phase_bars(ax, t[stages], t[0], t[-1])
    ax.set_title("(d) Post-autobreak translation test", pad=26)
    ax.set(xlabel="time, t", ylabel="position")
    ax.grid(True, color="0.75", alpha=0.6)
    ax.legend(loc="lower right", frameon=True)

    fig.savefig(OUT / "Figure7_2D_constant_SLR.png", dpi=300)
    fig.savefig(OUT / "Figure7_2D_constant_SLR.pdf")
    plt.close(fig)


def main():
    result = simulate_2d(make_params(), make_grid(QUICK_MODE), save_history=True)
    plot_figure(result)
    print(f"Saved Figure 7 to {OUT}")


if __name__ == "__main__":
    main()
