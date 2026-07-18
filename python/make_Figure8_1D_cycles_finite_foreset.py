from __future__ import annotations

from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

import geoenthalpy1d as _core_version_check
from geoenthalpy1d import Params1D, Grid1D, SeaLevel, simulate_1d

EXPECTED_CORE_VERSION = "1.0.0"
if _core_version_check.__version__ != EXPECTED_CORE_VERSION:
    raise RuntimeError(f"Expected geoenthalpy1d {EXPECTED_CORE_VERSION}, found {_core_version_check.__version__}")

OUTDIR = Path(__file__).resolve().parent / "output"
OUTDIR.mkdir(exist_ok=True)

# =============================================================================
# USER INPUTS -- direct nondimensional, beta-normalized values
# =============================================================================
RAB = 0.26
C_TOP = 0.20
C_FORE = 2.60
R_NU = 1.00
CYCLE_AMPLITUDE = 1.10
CYCLE_PERIOD = 5.00
SPINUP_TIME = 3.00
N_CYCLES = 4
LAYERS_PER_CYCLE = 4
X_MIN, X_MAX, DX = -8.0, 8.0, 0.025
CFL, SAVE_DT, H_TOL = 0.25, 0.025, 1.0e-7
# =============================================================================


def integrate_trapezoid(y: np.ndarray, x: np.ndarray) -> float:
    """Compatible trapezoidal integration for NumPy 1.x and 2.x."""
    method = getattr(np, "trapezoid", None)
    if method is not None:
        return float(method(y, x))
    return float(np.trapz(y, x))


def moving_average(y: np.ndarray, window: int) -> np.ndarray:
    if window <= 1:
        return y.copy()
    kernel = np.ones(window) / window
    pad = window // 2
    yp = np.pad(y, (pad, pad), mode="edge")
    ys = np.convolve(yp, kernel, mode="same")
    return ys[pad:pad + y.size]


def diagnose_cycle_run(p: Params1D, g: Grid1D, num: dict) -> dict:
    t = num["times"]
    x = num["x"]
    H = num["H"]
    eta = num["eta"]
    Z = num["Z"]
    r = num["abt"]
    s = num["shoreline"]
    u = num["toe"]

    drdt = np.gradient(r, t)
    dsdt = np.gradient(s, t)
    dudt = np.gradient(u, t)
    period = p.sea_level.period
    window = max(3, int(round(0.10 * period / np.median(np.diff(t)))))
    drdt = moving_average(drdt, window)
    dsdt = moving_average(dsdt, window)
    dudt = moving_average(dudt, window)
    velocity_tol = 2.0e-3
    autoretreat_mask = (dsdt < -velocity_tol) & (dudt > velocity_tol)

    Vtop = np.zeros_like(t)
    Vfore = np.zeros_like(t)
    for k, sk in enumerate(s):
        if not np.isfinite(sk):
            continue
        top_mask = x <= sk
        fore_mask = x >= sk
        if top_mask.sum() > 1:
            Vtop[k] = integrate_trapezoid(H[k, top_mask], x[top_mask])
        if fore_mask.sum() > 1:
            Vfore[k] = integrate_trapezoid(H[k, fore_mask], x[fore_mask])
    Vtotal = Vtop + Vfore
    fore_fraction = np.divide(Vfore, np.maximum(Vtotal, np.finfo(float).eps))

    dt_out = np.diff(t)
    rate_t = 0.5 * (t[:-1] + t[1:])
    dHdt = np.diff(H, axis=0) / dt_out[:, None]

    t_spin = p.sea_level.start_time
    n_cycles = int(round((g.t_end - t_spin) / period))
    final_cycle_start = t_spin + (n_cycles - 1) * period
    final_cycle_end = final_cycle_start + period
    omega = 2 * np.pi / period
    final_mask = (rate_t >= final_cycle_start) & (rate_t <= final_cycle_end)
    rising = np.cos(omega * (rate_t - t_spin)) > 0

    topset_erosion_during_rise = 0.0
    foreset_reworking_final_cycle = 0.0
    dt_save = np.median(np.diff(t))
    for k in np.flatnonzero(final_mask):
        sk = s[k]
        uk = u[k]
        top_mask = (H[k, :] > 1.0e-6) & (eta[k, :] >= Z[k]) & (x <= sk)
        fore_mask = (H[k, :] > 1.0e-6) & (x >= sk) & (x <= uk + 0.1)
        if rising[k] and top_mask.sum() > 1:
            topset_erosion_during_rise += integrate_trapezoid(np.maximum(-dHdt[k, top_mask], 0.0), x[top_mask]) * dt_save
        if fore_mask.sum() > 1:
            foreset_reworking_final_cycle += integrate_trapezoid(np.maximum(-dHdt[k, fore_mask], 0.0), x[fore_mask]) * dt_save

    return {
        "drdt": drdt, "dsdt": dsdt, "dudt": dudt,
        "autoretreat_mask": autoretreat_mask,
        "separation": u - s,
        "Vtop": Vtop, "Vfore": Vfore, "Vtotal": Vtotal,
        "foreFraction": fore_fraction,
        "rateT": rate_t, "dHdt": dHdt,
        "finalCycleStart": final_cycle_start, "finalCycleEnd": final_cycle_end,
        "topsetErosionDuringRise": topset_erosion_during_rise,
        "foresetReworkingFinalCycle": foreset_reworking_final_cycle,
    }


def build_preserved_stratigraphy(g: Grid1D, num: dict, period: float, t_spin: float, layers_per_cycle: int) -> dict:
    layer_dt = period / layers_per_cycle
    layer_times = np.arange(t_spin, g.t_end + 0.5 * layer_dt, layer_dt)
    x = num["x"]
    bed = num["E"]
    surfaces = np.full((layer_times.size, x.size), np.nan)
    idx = np.zeros(layer_times.size, dtype=int)
    for j, tj in enumerate(layer_times):
        idx[j] = int(np.argmin(np.abs(num["times"] - tj)))
        surfaces[j, :] = num["eta"][idx[j], :]
        for k in range(idx[j] + 1, num["times"].size):
            surfaces[j, :] = np.minimum(surfaces[j, :], num["eta"][k, :])
        surfaces[j, :] = np.maximum(surfaces[j, :], bed)
    for j in range(1, layer_times.size):
        surfaces[j, :] = np.maximum(surfaces[j, :], surfaces[j - 1, :])
    return {"times": layer_times, "idx": idx, "surfaces": surfaces}


def blue_white_red() -> LinearSegmentedColormap:
    colors = [(0.05, 0.2, 1.0), (1, 1, 1), (1.0, 0.05, 0.02)]
    return LinearSegmentedColormap.from_list("bwr_custom", colors, N=256)


def shade_mask_intervals(ax, t, mask, color=(0.93, 0.88, 0.75), alpha=0.45):
    if not np.any(mask):
        return
    edges = np.diff(np.r_[False, mask, False].astype(int))
    starts = np.flatnonzero(edges == 1)
    ends = np.flatnonzero(edges == -1) - 1
    y0, y1 = ax.get_ylim()
    for i0, i1 in zip(starts, ends):
        ax.axvspan(t[i0], t[i1], color=color, alpha=alpha, ec='none', zorder=0)


def plot_boundary_trajectories(ax, p, num, diag):
    all_data = np.concatenate([num["abt"], num["shoreline"], num["toe"], num["Z"]])
    finite = np.isfinite(all_data)
    yl = (np.min(all_data[finite]) - 0.35, np.max(all_data[finite]) + 0.35)
    ax.set_ylim(*yl)
    shade_mask_intervals(ax, num["times"], diag["autoretreat_mask"])
    ax.plot(num["times"], num["abt"], lw=1.9, label="ABT")
    ax.plot(num["times"], num["shoreline"], lw=1.9, label="shoreline")
    ax.plot(num["times"], num["toe"], lw=1.9, label="toe")
    ax.plot(num["times"], num["Z"], 'k--', lw=1.25, label="sea level")
    ax.axvline(p.sea_level.start_time, color='0.5', linestyle=':', lw=1.0)
    ax.text(p.sea_level.start_time + 0.06, yl[1] - 0.12 * (yl[1]-yl[0]), 'cycle forcing begins',
            rotation=90, va='top', ha='left', fontsize=8, color='0.35',
            bbox=dict(fc='white', ec='none', alpha=0.7, pad=1.0))
    ax.text(num["times"][-1] - 0.30*(num["times"][-1]-num["times"][0]), yl[0] + 0.08*(yl[1]-yl[0]),
            'shaded: shoreline retreats\nwhile toe progrades', fontsize=8,
            bbox=dict(fc='white', ec='none', alpha=0.75, pad=1.5))
    ax.set_xlabel('time, t')
    ax.set_ylabel('position or elevation')
    ax.grid(True, alpha=0.3)
    ax.legend(loc='upper left', frameon=True)
    ax.set_title('(a) Sea-level forcing and moving-boundary trajectories', fontweight='bold')


def plot_erosion_deposition(ax, p, num, diag):
    tmask = (diag["rateT"] >= diag["finalCycleStart"]) & (diag["rateT"] <= diag["finalCycleEnd"])
    timemask = (num["times"] >= diag["finalCycleStart"]) & (num["times"] <= diag["finalCycleEnd"])
    xlower = np.nanmin(num["abt"][timemask]) - 0.55
    xupper = np.nanmax(num["toe"][timemask]) + 0.55
    xmask = (num["x"] >= xlower) & (num["x"] <= xupper)
    data = diag["dHdt"][tmask][:, xmask]
    finitevals = np.abs(data[np.isfinite(data)])
    clim = max(np.percentile(finitevals, 98), 1.0e-6) if finitevals.size else 1.0
    im = ax.imshow(data, extent=[num["x"][xmask][0], num["x"][xmask][-1], diag["rateT"][tmask][0], diag["rateT"][tmask][-1]],
                   origin='lower', aspect='auto', cmap=blue_white_red(), vmin=-clim, vmax=clim)
    plt.colorbar(im, ax=ax, label=r'$\partial H/\partial t$', shrink=0.92)
    ax.plot(num["abt"][timemask], num["times"][timemask], 'k-', lw=1.2, label='ABT')
    ax.plot(num["shoreline"][timemask], num["times"][timemask], 'k--', lw=1.2, label='shoreline')
    ax.plot(num["toe"][timemask], num["times"][timemask], 'k:', lw=1.5, label='toe')
    rise_intervals = np.array([[diag["finalCycleStart"], diag["finalCycleStart"] + 0.25 * p.sea_level.period],
                               [diag["finalCycleStart"] + 0.75 * p.sea_level.period, diag["finalCycleEnd"]]])
    y0, y1 = ax.get_ylim()
    for y1i, y2i in rise_intervals:
        ax.axhspan(y1i, y2i, color='0.90', alpha=0.20, zorder=0)
        ax.text(xupper - 0.04*(xupper-xlower), 0.5*(y1i+y2i), 'SL rising', rotation=90,
                ha='right', va='center', fontsize=8, bbox=dict(fc='white', ec='none', alpha=0.75, pad=1))
    ax.text(xlower + 0.03*(xupper-xlower), y1 - 0.05*(y1-y0), 'red: deposition\nblue: erosion',
            fontsize=8, va='top', bbox=dict(fc='white', ec='none', alpha=0.75, pad=1.2))
    ax.set_xlabel('distance, x')
    ax.set_ylabel('time, t')
    ax.legend(loc='lower left', frameon=True)
    ax.set_title('(b) Erosion and deposition during final cycle', fontweight='bold')


def plot_preserved_stratigraphy(ax, num, strat):
    x = num["x"]
    bed = num["E"]
    final_surface = num["eta"][-1, :]
    surfaces = strat["surfaces"]
    n_layers = surfaces.shape[0]
    cols = plt.cm.viridis(np.linspace(0.08, 0.92, n_layers + 1))
    lower = bed.copy()
    for j in range(n_layers):
        upper = surfaces[j, :]
        ax.fill_between(x, lower, upper, color=cols[j], linewidth=0)
        lower = upper
    ax.fill_between(x, lower, final_surface, color=cols[-1], linewidth=0)
    ax.plot(x, bed, 'k-', lw=1.0)
    ax.plot(x, final_surface, 'k-', lw=1.2)
    xlimits = (num["abt"][-1] - 1.0, num["toe"][-1] + 1.0)
    ax.set_xlim(*xlimits)
    xmask = (x >= xlimits[0]) & (x <= xlimits[1])
    ycollect = np.r_[bed[xmask], final_surface[xmask]]
    ymin, ymax = np.nanmin(ycollect), np.nanmax(ycollect)
    ax.set_ylim(ymin - 0.35, ymax + 0.35)
    ax.text(xlimits[0] + 0.03*(xlimits[1]-xlimits[0]), ymax - 0.05*(ymax-ymin),
            f'{n_layers} quarter-cycle surfaces', fontsize=8,
            bbox=dict(fc='white', ec='none', alpha=0.75, pad=1.2))
    ax.set_xlabel('distance, x')
    ax.set_ylabel('elevation, h')
    ax.set_title('(c) Preserved stratigraphic architecture', fontweight='bold')


def plot_sediment_partition(ax, num, diag):
    ax.plot(num["times"], diag["Vtop"], lw=1.8, label='topset storage')
    ax.plot(num["times"], diag["Vfore"], '--', lw=1.8, label='foreset storage')
    ax.set_ylabel('sediment volume')
    ax.set_xlabel('time, t')
    ax.grid(True, alpha=0.3)
    ax2 = ax.twinx()
    ax2.plot(num["times"], diag["foreFraction"], 'k--', lw=1.25, label='foreset fraction')
    ax2.set_ylabel('foreset fraction')
    ax2.set_ylim(0, 1)
    lines = ax.get_lines() + ax2.get_lines()
    labels = [ln.get_label() for ln in lines]
    ax.legend(lines, labels, loc='upper left', frameon=True)
    ax.set_title('(d) Topset and foreset sediment storage', fontweight='bold')


def main():
    t_end = SPINUP_TIME + N_CYCLES * CYCLE_PERIOD
    p = Params1D(
        Rab=RAB, Ctop=C_TOP, Cfore=C_FORE, Dtop=1.0, Dfore=R_NU,
        sea_level=SeaLevel(
            kind='sine_after', value0=0.0, amplitude=CYCLE_AMPLITUDE,
            period=CYCLE_PERIOD, start_time=SPINUP_TIME,
        ),
    )
    g = Grid1D(
        x_min=X_MIN, x_max=X_MAX, dx=DX, t_end=t_end,
        cfl=CFL, save_dt=SAVE_DT, h_tol=H_TOL,
    )
    layers_per_cycle = LAYERS_PER_CYCLE
    num = simulate_1d(p, g)
    diag = diagnose_cycle_run(p, g, num)
    strat = build_preserved_stratigraphy(g, num, p.sea_level.period, p.sea_level.start_time, layers_per_cycle)

    fig, axs = plt.subplots(2, 2, figsize=(15, 10), constrained_layout=True)
    plot_boundary_trajectories(axs[0,0], p, num, diag)
    plot_erosion_deposition(axs[0,1], p, num, diag)
    plot_preserved_stratigraphy(axs[1,0], num, strat)
    plot_sediment_partition(axs[1,1], num, diag)
    # No overall title; title goes in manuscript caption.

    png = OUTDIR / 'Figure8_1D_cycles_finite_foreset.png'
    pdf = OUTDIR / 'Figure8_1D_cycles_finite_foreset.pdf'
    fig.savefig(png, dpi=300)
    fig.savefig(pdf)
    plt.close(fig)
    print(f"Saved Figure 8 to {OUTDIR}")


if __name__ == '__main__':
    main()
