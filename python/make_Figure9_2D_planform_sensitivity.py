"""Generate Figure 9 using the shared 2D core and centralized diagnostics."""
from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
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
TARGET_VOLUME = 3.8181818182
QIN_BASE = 0.6363636364
FEEDER_WIDTH_BASE = 1.05
C_TOP_X_BASE = 0.0772727273
C_TOP_Y_BASE = 0.3863636364
C_FORE_X_BASE = 4.0909090909
C_FORE_Y_BASE = 4.0909090909
QUICK_MODE = True
# =============================================================================


def white_viridis():
    base = plt.colormaps["viridis"]
    colors = [(1, 1, 1), (0.92, 0.97, 0.97)]
    colors.extend(base(np.linspace(0.20, 1.0, 254)))
    cmap = LinearSegmentedColormap.from_list("white_viridis", colors, N=256)
    cmap.set_bad("white")
    return cmap


def base_params() -> Params2D:
    return Params2D(
        name="baseline", Qin=QIN_BASE, feeder_width=FEEDER_WIDTH_BASE,
        Ctop_x=C_TOP_X_BASE, Ctop_y=C_TOP_Y_BASE,
        Cfore_x=C_FORE_X_BASE, Cfore_y=C_FORE_Y_BASE,
        Dtop_x=1.0, Dtop_y=1.0, Dfore_x=1.0, Dfore_y=1.0,
        sea_level=SeaLevel2D(kind="fixed", value0=0.0),
    )


def build_cases():
    base = base_params()
    return [
        replace(base, name="low lateral thresholds", Ctop_y=0.1363636364, Cfore_y=2.0454545455),
        replace(base, name="high lateral thresholds", Ctop_y=0.7272727273, Cfore_y=5.4545454545),
        replace(base, name="low down-system foreset threshold", Cfore_x=2.0454545455),
        replace(base, name="high down-system foreset threshold", Cfore_x=5.4545454545),
        replace(base, name="low sediment supply", Qin=0.3636363636),
        replace(base, name="high sediment supply", Qin=0.8181818182),
        replace(base, name="narrow feeder", feeder_width=0.80),
        replace(base, name="wide feeder", feeder_width=1.60),
    ]


def make_grid(quick=True):
    if quick:
        return Grid2D(
            x_min=-5.0, x_max=5.0, y_min=-3.2, y_max=3.2,
            dx=0.080, dy=0.080, target_volume=TARGET_VOLUME,
            cfl=0.40, save_dt=0.10, h_tol=1.0e-7,
        )
    return Grid2D(
        x_min=-5.5, x_max=5.5, y_min=-3.5, y_max=3.5,
        dx=0.050, dy=0.050, target_volume=TARGET_VOLUME,
        cfl=0.40, save_dt=0.10, h_tol=1.0e-7,
    )


def plot_panel(ax, result, title, vmax):
    b = result.boundaries[-1]
    Hplot = np.where(result.H > max(result.g.h_tol, 0.01*vmax), result.H, np.nan)
    mesh = ax.pcolormesh(result.x, result.y, Hplot.T, shading="auto", cmap=white_viridis(), vmin=0.0, vmax=vmax)
    for curve, col in zip((b.abt, b.shoreline, b.toe), ("#0072B2", "#D55E00", "#009E73")):
        good = np.isfinite(curve)
        ax.plot(curve[good], result.y[good], color=col, lw=2.2)
    ax.plot(
        [result.x[0], result.x[0]],
        [-0.5*result.p.feeder_width, 0.5*result.p.feeder_width],
        color="k", lw=4.8, solid_capstyle="butt",
    )
    ax.axhline(0.0, color="0.80", lw=0.8, ls=":")
    ax.set(title=title, xlabel="down-system distance, x", ylabel="cross-system distance, y")
    ax.set_aspect("equal", adjustable="box")
    return mesh


def main():
    grid = make_grid(QUICK_MODE)
    cases = build_cases()
    results = []
    for i, params in enumerate(cases, 1):
        print(f"[{i}/{len(cases)}] Running {params.name} ...")
        results.append(simulate_2d(params, grid, save_history=False))

    vmax = max(float(np.nanmax(result.H)) for result in results)
    plt.rcParams.update({
        "font.size": 11, "axes.titlesize": 12.5, "axes.labelsize": 11.5,
        "xtick.labelsize": 10.5, "ytick.labelsize": 10.5, "legend.fontsize": 11.5,
    })
    fig, axes = plt.subplots(4, 2, figsize=(12.8, 16.2), constrained_layout=False)
    titles = [
        "(a) Low lateral thresholds", "(b) High lateral thresholds",
        "(c) Low down-system foreset threshold", "(d) High down-system foreset threshold",
        "(e) Low sediment supply", "(f) High sediment supply",
        "(g) Narrow feeder", "(h) Wide feeder",
    ]
    mesh = None
    for ax, result, title in zip(axes.flat, results, titles):
        mesh = plot_panel(ax, result, title, vmax)
    handles = [
        Line2D([0], [0], color="#0072B2", lw=2.2, label="ABT"),
        Line2D([0], [0], color="#D55E00", lw=2.2, label="shoreline"),
        Line2D([0], [0], color="#009E73", lw=2.2, label="toe"),
        Line2D([0], [0], color="k", lw=4.8, label="feeder"),
    ]
    fig.subplots_adjust(left=0.07, right=0.88, top=0.985, bottom=0.075, hspace=0.28, wspace=0.16)
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False,
               bbox_to_anchor=(0.46, 0.012))
    cax = fig.add_axes([0.905, 0.24, 0.018, 0.52])
    cbar = fig.colorbar(mesh, cax=cax)
    cbar.set_label("sediment thickness, H")
    fig.savefig(OUT / "Figure9_2D_planform_sensitivity.png", dpi=300)
    fig.savefig(OUT / "Figure9_2D_planform_sensitivity.pdf")
    plt.close(fig)
    print(f"Saved Figure 9 to {OUT}")


if __name__ == "__main__":
    main()
