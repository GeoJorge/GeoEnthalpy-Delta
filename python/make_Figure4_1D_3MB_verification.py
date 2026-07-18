"""Generate Figure 4: 1D verification against the active 3MB solution.

Edit only the USER INPUTS section for routine experiments.  The numerical
model always runs.  The analytical curves are added only when the requested
parameters lie on a physically admissible active similarity branch.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import warnings

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

import geoenthalpy1d as ged

EXPECTED_CORE_VERSION = "1.0.0"
if ged.__version__ != EXPECTED_CORE_VERSION:
    raise RuntimeError(f"Expected geoenthalpy1d {EXPECTED_CORE_VERSION}, found {ged.__version__}")

OUT = Path(__file__).resolve().parent / "output"
OUT.mkdir(exist_ok=True)

# =============================================================================
# USER INPUTS -- all values are nondimensional and beta-normalized
# =============================================================================
TRAJECTORY_RISE = dict(
    panel="(a) Square-root sea-level rise", Rab=0.50, Ctop=0.40,
    Cfore=3.00, lambda_z=+0.10, Rnu=1.0, t_end=2.0,
    guess=(0.90, 0.17, 0.30),
)
TRAJECTORY_FALL = dict(
    panel="(b) Square-root sea-level fall", Rab=0.50, Ctop=0.40,
    Cfore=3.00, lambda_z=-0.10, Rnu=1.0, t_end=2.0,
    guess=(0.70, 0.35, 0.50),
)
PROFILE_LOW_THRESHOLD = dict(
    panel="(c) Low-threshold prism geometry", Rab=0.50, Ctop=0.00,
    Cfore=1.25, lambda_z=0.00, Rnu=1.0, t_end=1.50,
    t_profile=1.50, guess=(0.60, 0.35, 1.00),
)
PROFILE_FINITE_THRESHOLD = dict(
    panel="(d) Finite-threshold prism geometry", Rab=0.50, Ctop=0.40,
    Cfore=3.00, lambda_z=0.00, Rnu=1.0, t_end=1.50,
    t_profile=1.50, guess=(0.80, 0.25, 0.38),
)

DX = 0.01
CFL = 0.25
SAVE_DT = 0.02
H_TOL = 1.0e-8
# =============================================================================


@dataclass(frozen=True)
class Case3MB:
    panel: str
    Rab: float
    Ctop: float
    Cfore: float
    lambda_z: float
    Rnu: float = 1.0
    t_end: float = 2.0
    t_profile: float | None = None
    guess: tuple[float, float, float] = (0.6, 0.3, 0.8)


def case_from_dict(values: dict) -> Case3MB:
    return Case3MB(**values)


def numerical_params(case: Case3MB) -> ged.Params1D:
    return ged.Params1D(
        Rab=case.Rab, Ctop=case.Ctop, Cfore=case.Cfore,
        Dtop=1.0, Dfore=case.Rnu,
        sea_level=ged.SeaLevel(kind="sqrt", lambda_z=case.lambda_z),
    )


def numerical_run(case: Case3MB, profile_only: bool = False) -> dict:
    t_end = case.t_profile if profile_only and case.t_profile is not None else case.t_end
    x_min, x_max = (-4.0, 4.0) if profile_only else (-7.0, 8.0)
    grid = ged.Grid1D(
        x_min=x_min, x_max=x_max, dx=DX, t_end=t_end,
        cfl=CFL, save_dt=(t_end if profile_only else SAVE_DT), h_tol=H_TOL,
    )
    save_times = [t_end] if profile_only else None
    return ged.simulate_1d(numerical_params(case), grid, save_times=save_times)


def analytical_solution(case: Case3MB):
    sol, message = ged.try_solve_3mb_similarity(
        case.Rab, case.Ctop, case.Cfore, case.lambda_z,
        case.Rnu, case.guess,
    )
    if sol is None:
        warnings.warn(f"{case.panel}: {message} Numerical solution plotted without analytical curves.")
    return sol, message


def unavailable_note(ax: plt.Axes) -> None:
    ax.text(
        0.03, 0.96, "analytical branch unavailable\nnumerical solution shown",
        transform=ax.transAxes, ha="left", va="top", fontsize=8.5,
        bbox=dict(facecolor="white", edgecolor="0.6", alpha=0.9, pad=3),
    )


def plot_trajectory(ax: plt.Axes, case: Case3MB):
    num = numerical_run(case)
    sol, _ = analytical_solution(case)
    colors = {"ABT": "#0072B2", "SH": "#D55E00", "TOE": "#009E73"}

    if sol is not None:
        r_a, s_a, u_a = ged.trajectories_3mb(sol, num["times"])
        ax.plot(num["times"], r_a, color=colors["ABT"], lw=2.0)
        ax.plot(num["times"], s_a, color=colors["SH"], lw=2.0)
        ax.plot(num["times"], u_a, color=colors["TOE"], lw=2.0)
    else:
        unavailable_note(ax)

    skip = max(1, len(num["times"]) // 34)
    ax.plot(num["times"][::skip], num["abt"][::skip], "o", color=colors["ABT"], ms=4.2)
    ax.plot(num["times"][::skip], num["shoreline"][::skip], "o", color=colors["SH"], ms=4.2)
    ax.plot(num["times"][::skip], num["toe"][::skip], "o", color=colors["TOE"], ms=4.2)
    ax.axhline(0.0, color="0.78", lw=0.8)
    ax.set(title=case.panel, xlabel="time, $t$", ylabel="boundary position")
    ax.grid(True, alpha=0.30)


def plot_profile(ax: plt.Axes, case: Case3MB):
    t = case.t_profile if case.t_profile is not None else case.t_end
    p = numerical_params(case)
    num = numerical_run(case, profile_only=True)
    sol, _ = analytical_solution(case)

    if sol is not None:
        x_a, h_a = ged.profile_3mb(sol, t)
        ax.plot(x_a, h_a, color="#0072B2", lw=2.2)
    else:
        unavailable_note(ax)

    plot_idx = np.where((num["x"] > -3.1) & (num["x"] < 3.1))[0][::5]
    ax.plot(num["x"][plot_idx], num["eta"][-1, plot_idx], "o", color="#D55E00", ms=3.2)
    ax.plot(num["x"], num["E"], "--", color="0.45", lw=1.1)
    ax.axhline(p.sea_level(t), color="0.20", ls=":", lw=1.1)
    ax.set(xlim=(-3, 3), ylim=(-3, 3), title=case.panel,
           xlabel="distance, $x$", ylabel=r"elevation, $\eta$")
    ax.grid(True, alpha=0.30)


def main() -> None:
    cases = [
        case_from_dict(TRAJECTORY_RISE),
        case_from_dict(TRAJECTORY_FALL),
        case_from_dict(PROFILE_LOW_THRESHOLD),
        case_from_dict(PROFILE_FINITE_THRESHOLD),
    ]
    plt.rcParams.update({
        "figure.facecolor": "white", "axes.facecolor": "white",
        "savefig.facecolor": "white", "font.size": 11,
        "axes.titlesize": 12.5, "axes.labelsize": 11.5,
        "xtick.labelsize": 10.5, "ytick.labelsize": 10.5,
        "legend.fontsize": 9.5,
    })

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 9.2), constrained_layout=False)
    plot_trajectory(axes[0, 0], cases[0])
    plot_trajectory(axes[0, 1], cases[1])
    plot_profile(axes[1, 0], cases[2])
    plot_profile(axes[1, 1], cases[3])

    legend_handles = [
        Line2D([0], [0], color="#0072B2", lw=2.0, label="ABT analytical"),
        Line2D([0], [0], color="#D55E00", lw=2.0, label="SH analytical"),
        Line2D([0], [0], color="#009E73", lw=2.0, label="TOE analytical"),
        Line2D([0], [0], marker="o", color="#0072B2", lw=0, label="ABT numerical"),
        Line2D([0], [0], marker="o", color="#D55E00", lw=0, label="SH numerical"),
        Line2D([0], [0], marker="o", color="#009E73", lw=0, label="TOE numerical"),
        Line2D([0], [0], color="0.45", ls="--", lw=1.1, label="basement"),
        Line2D([0], [0], color="0.20", ls=":", lw=1.1, label="sea level"),
    ]
    fig.subplots_adjust(left=0.08, right=0.98, top=0.91, bottom=0.18, hspace=0.34, wspace=0.26)
    fig.legend(handles=legend_handles, loc="lower center", ncol=4, frameon=False,
               bbox_to_anchor=(0.5, 0.025))
    # Overall figure title omitted; the manuscript caption supplies it.
    fig.savefig(OUT / "Figure4_1D_3MB_verification.png", dpi=300)
    fig.savefig(OUT / "Figure4_1D_3MB_verification.pdf")
    plt.close(fig)
    print(f"Saved Figure 4 to {OUT}")


if __name__ == "__main__":
    main()
