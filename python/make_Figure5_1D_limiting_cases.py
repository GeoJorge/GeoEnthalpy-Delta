"""Generate Figure 5: limiting cases of the 1D 3MB solution.

Edit the USER INPUTS section for routine experiments.  Each numerical case and
each analytical system are solved only once and reused by both panels.  If an
analytical branch is unavailable, the numerical result is still plotted and a
warning is printed.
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
RAB = 0.20
C_TOP = 0.00
C_FORE_LARGE = 200.0
R_NU = 1.0
LAMBDA_Z_RISE = 0.10
LAMBDA_Z_GRADED = -0.5 * np.sqrt(2.0 * RAB**3 / (1.0 - RAB))
PROFILE_TIMES = (0.35, 1.00, 2.00)
T_END = 2.00
MANUSCRIPT_RESOLUTION = True
DX = 0.006 if MANUSCRIPT_RESOLUTION else 0.010
CFL = 0.25
SAVE_DT = 0.02
H_TOL = 1.0e-8
# =============================================================================


@dataclass(frozen=True)
class LimitCase:
    name: str
    Rab: float
    Ctop: float
    Cfore: float
    lambda_z: float
    Rnu: float
    guess_3mb: tuple[float, float, float]
    guess_vertical: tuple[float, float]
    use_graded_closed_form: bool = False


@dataclass
class PreparedCase:
    spec: LimitCase
    num: dict
    sol3: dict | None
    msg3: str
    sol2: dict | None
    msg2: str


def cases() -> list[LimitCase]:
    return [
        LimitCase(
            "vertical-foreset limit", RAB, C_TOP, C_FORE_LARGE,
            LAMBDA_Z_RISE, R_NU, (0.30, 0.10, 0.105), (0.15, 0.20), False,
        ),
        LimitCase(
            "graded-river limit", RAB, C_TOP, C_FORE_LARGE,
            float(LAMBDA_Z_GRADED), R_NU, (0.02, 0.35, 0.351), (0.0, 0.35), True,
        ),
    ]


def prepare_case(case: LimitCase) -> PreparedCase:
    p = ged.Params1D(
        Rab=case.Rab, Ctop=case.Ctop, Cfore=case.Cfore,
        Dtop=1.0, Dfore=case.Rnu,
        sea_level=ged.SeaLevel(kind="sqrt", lambda_z=case.lambda_z),
    )
    g = ged.Grid1D(
        x_min=-7.0, x_max=8.0, dx=DX, t_end=T_END,
        cfl=CFL, save_dt=SAVE_DT, h_tol=H_TOL,
    )
    regular_times = np.arange(0.0, T_END + 0.5 * SAVE_DT, SAVE_DT)
    save_times = np.unique(np.r_[regular_times, PROFILE_TIMES])
    num = ged.simulate_1d(p, g, save_times=save_times)

    sol3, msg3 = ged.try_solve_3mb_similarity(
        case.Rab, case.Ctop, case.Cfore, case.lambda_z,
        case.Rnu, case.guess_3mb,
    )
    if sol3 is None:
        warnings.warn(f"{case.name}: {msg3}")

    try:
        if case.use_graded_closed_form:
            if not (0.0 < case.Rab < 1.0):
                raise ValueError("The graded-river closed form requires 0 < R_ab < 1.")
            sol2 = ged.graded_vertical_solution(case.Rab)
        else:
            sol2 = ged.solve_vertical_foreset(case.Rab, case.lambda_z, case.guess_vertical)
        msg2 = "Limiting analytical solution available."
    except Exception as exc:
        sol2 = None
        msg2 = f"Limiting analytical solution unavailable: {exc}"
        warnings.warn(f"{case.name}: {msg2}")

    return PreparedCase(case, num, sol3, msg3, sol2, msg2)


def note(ax: plt.Axes, text: str, y: float = 0.97) -> None:
    ax.text(0.03, y, text, transform=ax.transAxes, va="top", ha="left", fontsize=8.2,
            bbox=dict(fc="white", ec="0.65", alpha=0.9, pad=2.5))


def plot_trajectory(ax: plt.Axes, prepared: PreparedCase) -> None:
    case, num, sol3, sol2 = prepared.spec, prepared.num, prepared.sol3, prepared.sol2
    colors = {"ABT": "#0072B2", "SH": "#D55E00", "TOE": "#009E73"}

    if sol3 is not None:
        r3, s3, u3 = ged.trajectories_3mb(sol3, num["times"])
        ax.plot(num["times"], r3, color=colors["ABT"], lw=2.0)
        ax.plot(num["times"], s3, color=colors["SH"], lw=2.0)
        ax.plot(num["times"], u3, color=colors["TOE"], lw=2.0)
    else:
        note(ax, "3MB branch unavailable\nnumerical solution shown")

    skip = max(1, len(num["times"]) // 35)
    ax.plot(num["times"][::skip], num["abt"][::skip], "o", color=colors["ABT"], ms=4.2)
    ax.plot(num["times"][::skip], num["shoreline"][::skip], "o", color=colors["SH"], ms=4.2)
    ax.plot(num["times"][::skip], num["toe"][::skip], "o", color=colors["TOE"], ms=4.2)

    if sol2 is not None:
        r2, s2 = ged.trajectories_vertical(sol2, num["times"])
        ax.plot(num["times"], r2, "k--", lw=1.5)
        ax.plot(num["times"], s2, "k-.", lw=1.5)
    else:
        note(ax, "limiting branch unavailable", y=0.82)

    ax.axhline(0.0, color="0.78", lw=0.8)
    ax.set(xlabel="time, $t$", ylabel="boundary position")
    ax.grid(True, alpha=0.30)


def plot_profiles(ax: plt.Axes, prepared: PreparedCase) -> None:
    case, num, sol3, sol2 = prepared.spec, prepared.num, prepared.sol3, prepared.sol2
    colors = ["#0072B2", "#D55E00", "#009E73"]
    for color, target_time in zip(colors, PROFILE_TIMES):
        k = int(np.argmin(np.abs(num["times"] - target_time)))
        t = float(num["times"][k])
        idx = np.where((num["x"] >= -0.55) & (num["x"] <= 1.55))[0][::6]
        ax.plot(num["x"][idx], num["eta"][k, idx], "o", color=color, ms=3.0)
        if sol3 is not None:
            x3, h3 = ged.profile_3mb(sol3, t, 700)
            ax.plot(x3, h3, color=color, lw=1.8)
        if sol2 is not None:
            xv, hv, xvert, hvert = ged.profile_vertical(sol2, t, 700)
            ax.plot(xv, hv, "k--", lw=1.0)
            ax.plot(xvert, hvert, "k--", lw=1.0)

    xx = np.linspace(-0.55, 1.55, 300)
    ax.plot(xx, -xx, color="0.45", lw=1.1)
    ax.axhline(case.lambda_z * 2.0 * np.sqrt(PROFILE_TIMES[-1]), color="0.2", ls=":", lw=1.1)
    ax.set(xlim=(-0.55, 1.55), ylim=(-1.55, 0.55), xlabel="distance, $x$", ylabel=r"elevation, $\eta$")
    ax.grid(True, alpha=0.30)
    if sol3 is None:
        note(ax, "3MB profile unavailable\nnumerical and limiting profiles shown")


def main() -> None:
    prepared = [prepare_case(case) for case in cases()]
    plt.rcParams.update({
        "font.size": 11, "axes.titlesize": 12.5, "axes.labelsize": 11.5,
        "xtick.labelsize": 10.5, "ytick.labelsize": 10.5, "legend.fontsize": 9.2,
    })
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.0), constrained_layout=False)
    plot_trajectory(axes[0, 0], prepared[0])
    axes[0, 0].set_title("(a) Vertical-foreset limit, square-root sea-level rise")
    plot_profiles(axes[0, 1], prepared[0])
    axes[0, 1].set_title("(b) Profile evolution, vertical-foreset limit")
    plot_trajectory(axes[1, 0], prepared[1])
    axes[1, 0].set_title("(c) Graded-river limit, square-root sea-level fall")
    plot_profiles(axes[1, 1], prepared[1])
    axes[1, 1].set_title("(d) Profile evolution, graded-river limit")

    handles = [
        Line2D([0], [0], color="#0072B2", lw=2, label="ABT 3MB"),
        Line2D([0], [0], color="#D55E00", lw=2, label="SH 3MB"),
        Line2D([0], [0], color="#009E73", lw=2, label="TOE 3MB"),
        Line2D([0], [0], marker="o", color="0.25", lw=0, label="numerical"),
        Line2D([0], [0], color="k", ls="--", lw=1.5, label="ABT limiting solution"),
        Line2D([0], [0], color="k", ls="-.", lw=1.5, label="SH limiting solution"),
    ]
    fig.subplots_adjust(left=0.08, right=0.98, top=0.91, bottom=0.16, hspace=0.34, wspace=0.26)
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False,
               bbox_to_anchor=(0.5, 0.02))
    # Overall figure title omitted; the manuscript caption supplies it.
    fig.savefig(OUT / "Figure5_1D_3MB_limiting_cases.png", dpi=300)
    fig.savefig(OUT / "Figure5_1D_3MB_limiting_cases.pdf")
    plt.close(fig)
    print(f"Saved Figure 5 to {OUT}")


if __name__ == "__main__":
    main()
