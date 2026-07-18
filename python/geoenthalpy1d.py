"""Core 1D GeoEnthalpy-Delta model and analytical 3MB solution.

This file is intended to be reused by the figure scripts in the manuscript.
All variables are nondimensional and beta-normalized as described in Sect. 4:

    x -> x/l,   H, eta, E, Z -> H/(beta l),   t -> nu_top^x t/l^2,
    q -> q/(beta nu_top^x).

With this scaling, a planar basement is E(x) = -x.  The imposed 1D
upstream flux is R_ab, and critical slopes C are threshold slopes normalized
by the dimensional basement slope.

The numerical model evolves sediment thickness H on a fixed grid and diagnoses
three moving boundaries from the raw, unsmoothed fields:

    ABT: first finite-thickness crossing, H = H_tol
    SH : shoreline crossing, eta = Z(t), inside the active deposit
    TOE: last finite-thickness crossing, H = H_tol

The 1D finite-volume update uses the upstream-to-downstream availability
limiter used in the original enthalpy implementation: the outgoing flux from a
cell is limited by sediment stored in that cell plus sediment entering from the
upstream face during the current time step.
"""
from __future__ import annotations

__version__ = "1.0.0"


class AnalyticalSolutionUnavailable(RuntimeError):
    """Raised when a requested closed-form branch is not admissible."""


from dataclasses import dataclass
from typing import Dict, Iterable, Optional, Tuple

import numpy as np

try:
    from numba import njit
    NUMBA_AVAILABLE = True
except Exception:  # pragma: no cover
    NUMBA_AVAILABLE = False
    def njit(*args, **kwargs):
        def wrapper(func):
            return func
        return wrapper


@dataclass(frozen=True)
class SeaLevel:
    """Sea-level forcing used by the 1D model."""
    kind: str = "fixed"       # "fixed", "sqrt", "linear", or "sine_after"
    value0: float = 0.0        # offset or fixed sea level
    lambda_z: float = 0.0      # Z(t) = 2 lambda_z sqrt(t)
    a: float = 0.0             # Z(t) = value0 + a t
    amplitude: float = 0.0     # sine amplitude, for later figure scripts
    period: float = 1.0        # sine period
    start_time: float = 0.0    # sine starts after this time

    def __call__(self, t: float | np.ndarray) -> float | np.ndarray:
        t_arr = np.asarray(t, dtype=float)
        if self.kind == "fixed":
            out = self.value0 + np.zeros_like(t_arr)
        elif self.kind == "sqrt":
            out = self.value0 + 2.0 * self.lambda_z * np.sqrt(np.maximum(t_arr, 0.0))
        elif self.kind == "linear":
            out = self.value0 + self.a * t_arr
        elif self.kind == "sine_after":
            tau = np.maximum(t_arr - self.start_time, 0.0)
            out = self.value0 + self.amplitude * np.sin(2.0 * np.pi * tau / self.period)
            out = np.where(t_arr < self.start_time, self.value0, out)
        else:
            raise ValueError(f"Unknown sea-level kind: {self.kind}")
        return float(out) if np.isscalar(t) else out


@dataclass(frozen=True)
class Params1D:
    """Beta-normalized 1D model parameters."""
    Rab: float = 0.5           # nondimensional upstream flux per unit width
    Ctop: float = 0.0          # topset critical slope normalized by beta
    Cfore: float = 2.0         # foreset critical slope normalized by beta
    Dtop: float = 1.0          # topset transport coefficient ratio
    Dfore: float = 1.0         # foreset transport coefficient ratio
    sea_level: SeaLevel = SeaLevel()


@dataclass(frozen=True)
class Grid1D:
    """Numerical-grid and diagnostic settings."""
    x_min: float = -7.0
    x_max: float = 8.0
    dx: float = 0.01
    t_end: float = 2.0
    cfl: float = 0.25
    save_dt: float = 0.02
    h_tol: float = 1.0e-8


def make_grid(g: Grid1D) -> np.ndarray:
    return np.arange(g.x_min, g.x_max + 0.5 * g.dx, g.dx)


def planar_basement(x: np.ndarray) -> np.ndarray:
    """Beta-normalized single-slope basement: E = -x."""
    return -x


def _interp_level(v0: float, v1: float, x0: float, x1: float, target: float) -> float:
    if abs(v1 - v0) < 1.0e-30:
        return float(0.5 * (x0 + x1))
    return float(x0 + (target - v0) * (x1 - x0) / (v1 - v0))


def diagnose_boundaries_1d(
    x: np.ndarray,
    H: np.ndarray,
    eta: np.ndarray,
    Z: float,
    h_tol: float,
) -> Tuple[float, float, float]:
    """Diagnose raw ABT, SH, and TOE positions from a 1D thickness field.

    The active interval is the source-connected finite-thickness interval.  For
    the Figure 4 verification cases the deposit is contiguous; if small isolated
    patches ever appear, the interval connected to the first active cell is used.
    """
    active = np.flatnonzero(H > h_tol)
    if active.size == 0:
        return np.nan, np.nan, np.nan

    # Use the contiguous active interval beginning at the most landward active cell.
    i0 = int(active[0])
    i1 = i0
    while i1 + 1 < H.size and H[i1 + 1] > h_tol:
        i1 += 1
    active_interval = np.arange(i0, i1 + 1)

    abt = x[0] if i0 == 0 else _interp_level(H[i0 - 1], H[i0], x[i0 - 1], x[i0], h_tol)
    toe = x[-1] if i1 == x.size - 1 else _interp_level(H[i1], H[i1 + 1], x[i1], x[i1 + 1], h_tol)

    phi = eta - Z
    wet = active_interval[phi[active_interval] >= 0.0]
    shoreline = np.nan
    if wet.size:
        ish = int(wet[-1])
        if ish == x.size - 1:
            shoreline = float(x[-1])
        else:
            shoreline = _interp_level(phi[ish], phi[ish + 1], x[ish], x[ish + 1], 0.0)
    return abt, shoreline, toe



@njit(cache=False)
def _simulate_1d_core_numba(x, E, nt, dt, save_steps, Rab, Ctop, Cfore, Dtop, Dfore,
                            sea_kind_code, sea_value0, sea_lambda_z, sea_a,
                            sea_amplitude, sea_period, sea_start_time, dx):
    """Numba-accelerated time loop.  See simulate_1d for public interface."""
    nx = x.size
    H = np.zeros(nx)
    Hnew = np.zeros(nx)
    eta = np.zeros(nx)
    q = np.zeros(nx + 1)
    saved = np.zeros((save_steps.size, nx))
    ptr = 0

    for step in range(nt + 1):
        t_now = step * dt
        if sea_kind_code == 0:      # fixed
            Z = sea_value0
        elif sea_kind_code == 1:    # sqrt
            Z = sea_value0 + 2.0 * sea_lambda_z * np.sqrt(max(t_now, 0.0))
        elif sea_kind_code == 2:    # linear
            Z = sea_value0 + sea_a * t_now
        else:                       # sine_after
            if t_now < sea_start_time:
                Z = sea_value0
            else:
                tau = t_now - sea_start_time
                Z = sea_value0 + sea_amplitude * np.sin(2.0 * np.pi * tau / sea_period)

        for i in range(nx):
            eta[i] = E[i] + H[i]

        while ptr < save_steps.size and step == save_steps[ptr]:
            for i in range(nx):
                saved[ptr, i] = H[i]
            ptr += 1

        if step == nt:
            break

        for i in range(nx + 1):
            q[i] = 0.0
        q[0] = Rab

        for i in range(nx - 1):
            slope = (eta[i] - eta[i + 1]) / dx
            if eta[i] >= Z:
                D = Dtop
                C = Ctop
            else:
                D = Dfore
                C = Cfore
            cand = D * (slope - C) if slope > C else 0.0
            avail = q[i] + H[i] * dx / dt
            if avail < 0.0:
                avail = 0.0
            q[i + 1] = cand if cand < avail else avail
        q[nx] = 0.0

        for i in range(nx):
            val = H[i] + dt * (q[i] - q[i + 1]) / dx
            Hnew[i] = val if val > 0.0 else 0.0
        H, Hnew = Hnew, H

    return saved


def _sea_kind_code(kind: str) -> int:
    if kind == "fixed":
        return 0
    if kind == "sqrt":
        return 1
    if kind == "linear":
        return 2
    if kind == "sine_after":
        return 3
    raise ValueError(f"Unknown sea-level kind: {kind}")


def simulate_1d(
    p: Params1D,
    g: Grid1D,
    save_times: Optional[Iterable[float]] = None,
) -> Dict[str, np.ndarray]:
    """Run the fixed-grid 1D enthalpy model."""
    x = make_grid(g)
    E = planar_basement(x)

    Dmax = max(p.Dtop, p.Dfore, 1.0e-12)
    dt_stable = g.cfl * g.dx**2 / (2.0 * Dmax)
    nt = int(np.ceil(g.t_end / dt_stable))
    dt = g.t_end / nt

    if save_times is None:
        save_times = np.arange(0.0, g.t_end + 0.5 * g.save_dt, g.save_dt)
    save_times = np.asarray(list(save_times), dtype=float)
    save_steps = np.unique(np.clip(np.rint(save_times / dt).astype(int), 0, nt))
    times = save_steps * dt

    if NUMBA_AVAILABLE:
        Hsave = _simulate_1d_core_numba(
            x, E, nt, dt, save_steps.astype(np.int64),
            p.Rab, p.Ctop, p.Cfore, p.Dtop, p.Dfore,
            _sea_kind_code(p.sea_level.kind), p.sea_level.value0, p.sea_level.lambda_z,
            p.sea_level.a, p.sea_level.amplitude, p.sea_level.period,
            p.sea_level.start_time, g.dx,
        )
    else:  # clear but slower pure-Python fallback
        nx = x.size
        H = np.zeros(nx, dtype=float)
        Hsave = np.zeros((times.size, nx), dtype=float)
        save_lookup = {int(s): k for k, s in enumerate(save_steps)}
        for step in range(nt + 1):
            t_now = step * dt
            Z = p.sea_level(t_now)
            eta = E + H
            if step in save_lookup:
                Hsave[save_lookup[step], :] = H
            if step == nt:
                break
            slope = (eta[:-1] - eta[1:]) / g.dx
            donor_is_top = eta[:-1] >= Z
            D = np.where(donor_is_top, p.Dtop, p.Dfore)
            C = np.where(donor_is_top, p.Ctop, p.Cfore)
            q_candidate = D * np.maximum(slope - C, 0.0)
            q = np.zeros(nx + 1, dtype=float)
            q[0] = p.Rab
            for i in range(nx - 1):
                available = q[i] + H[i] * g.dx / dt
                q[i + 1] = min(q_candidate[i], max(available, 0.0))
            H = H + dt * (q[:-1] - q[1:]) / g.dx
            H[H < 0.0] = 0.0

    eta_save = E[None, :] + Hsave
    Zsave = p.sea_level(times)
    abt = np.full(times.size, np.nan)
    shoreline = np.full(times.size, np.nan)
    toe = np.full(times.size, np.nan)
    for k, Zk in enumerate(Zsave):
        abt[k], shoreline[k], toe[k] = diagnose_boundaries_1d(x, Hsave[k], eta_save[k], float(Zk), g.h_tol)

    return {
        "x": x,
        "E": E,
        "times": times,
        "H": Hsave,
        "eta": eta_save,
        "Z": Zsave,
        "abt": abt,
        "shoreline": shoreline,
        "toe": toe,
        "dt": np.asarray(dt),
        "dx": np.asarray(g.dx),
        "params": p,
        "grid": g,
    }


# -----------------------------------------------------------------------------
# Analytical 3-moving-boundary similarity solution for the active branch.
# -----------------------------------------------------------------------------

def check_3mb_parameters(
    Rab: float,
    Ctop: float,
    Cfore: float,
    Rnu: float = 1.0,
) -> tuple[bool, str]:
    """Check necessary conditions for the active 3MB similarity branch.

    These checks are necessary but not sufficient.  A physically admissible
    branch must also solve the nonlinear algebraic system, have ordered
    boundaries, and maintain non-negative active-branch fluxes.
    """
    vals = np.asarray([Rab, Ctop, Cfore, Rnu], dtype=float)
    if not np.all(np.isfinite(vals)):
        return False, "All analytical parameters must be finite."
    if Rab <= 0.0:
        return False, "The active 3MB solution requires R_ab > 0."
    if Rnu <= 0.0:
        return False, "The active 3MB solution requires R_nu > 0."
    if Ctop < 0.0:
        return False, "The manuscript formulation assumes C_top >= 0."
    if Cfore <= 1.0:
        return False, "A finite beta-normalized foreset toe requires C_fore > 1."
    if Ctop >= 1.0:
        return False, "The active topset branch requires C_top < 1."
    if Rab + Ctop >= 1.0:
        return False, (
            "The active topset branch requires R_ab + C_top < 1 "
            f"(got {Rab + Ctop:.6g}). For C_top={Ctop:.6g}, "
            f"use R_ab < {1.0 - Ctop:.6g}."
        )
    return True, "Necessary active-branch conditions are satisfied."


def try_solve_3mb_similarity(
    Rab: float,
    Ctop: float,
    Cfore: float,
    lambda_z: float,
    Rnu: float = 1.0,
    guess: Tuple[float, float, float] = (0.6, 0.3, 0.8),
    flux_tolerance: float = 1.0e-8,
) -> tuple[Optional[Dict[str, float]], str]:
    """Attempt the active 3MB solution without stopping a numerical run.

    Returns ``(solution, message)``.  ``solution`` is ``None`` when the
    necessary conditions fail, no physical root is found, or the computed
    active-branch flux becomes negative beyond numerical tolerance.
    """
    ok, message = check_3mb_parameters(Rab, Ctop, Cfore, Rnu)
    if not ok:
        return None, message
    try:
        sol = solve_3mb_similarity(Rab, Ctop, Cfore, lambda_z, Rnu, guess)
    except Exception as exc:
        return None, f"No physical 3MB root was found: {exc}"
    q_top_min, q_fore_min = flux_admissibility(sol)
    if q_top_min < -flux_tolerance or q_fore_min < -flux_tolerance:
        return None, (
            "A mathematical 3MB root was found, but the active-branch flux "
            f"is inadmissible (min q_top={q_top_min:.3e}, "
            f"min q_fore={q_fore_min:.3e})."
        )
    return sol, "Active 3MB analytical solution available."


def solve_3mb_similarity(
    Rab: float,
    Ctop: float,
    Cfore: float,
    lambda_z: float,
    Rnu: float = 1.0,
    guess: Tuple[float, float, float] = (0.6, 0.3, 0.8),
) -> Dict[str, float]:
    """Solve the active-branch 3-moving-boundary algebraic system.

    The single-slope beta-normalized basement is E=-x, so the finite-foreset
    condition is Cfore > 1 for the cases considered here.
    """
    from scipy.optimize import root
    from scipy.special import erf

    def residual(y: np.ndarray) -> np.ndarray:
        lab, lsh, lu = y
        QT = Rab + Ctop
        mu_s = lsh / np.sqrt(Rnu)
        mu_u = lu / np.sqrt(Rnu)
        Eerf = erf(lab) + erf(lsh)
        DT = np.exp(-lsh**2) + np.sqrt(np.pi) * lsh * Eerf
        DF = np.exp(-mu_s**2) + np.sqrt(np.pi) * mu_s * (erf(mu_s) - erf(mu_u))
        AT = (lambda_z + QT * lsh) / DT
        AF = (lambda_z + Cfore * lsh) / (np.sqrt(Rnu) * DF)
        f1 = AT * np.exp(-lab**2) - lab * (1.0 - QT)
        f2 = Rab - AT * np.sqrt(np.pi) * Eerf - Rnu * AF * np.sqrt(np.pi) * (erf(mu_u) - erf(mu_s))
        f3 = (lambda_z + Cfore * lsh) * np.exp(-mu_u**2) / DF - (Cfore - 1.0) * lu
        return np.array([f1, f2, f3])

    # Try the supplied guess plus a small deterministic grid of guesses so the
    # figure scripts do not depend strongly on a single initial condition.
    guesses = [np.asarray(guess, dtype=float)]
    for lab in [0.0, 0.03, 0.08, 0.15, 0.3, 0.6, 0.9, 1.3, 2.0]:
        for lsh in [-0.6, -0.35, -0.15, -0.03, 0.03, 0.12, 0.25, 0.45, 0.75, 1.2]:
            for sep in [0.002, 0.01, 0.03, 0.06, 0.12, 0.25, 0.5, 1.0, 2.0]:
                guesses.append(np.array([lab, lsh, lsh + sep], dtype=float))

    best_y = None
    best_norm = np.inf
    for g0 in guesses:
        try:
            sol = root(residual, g0, method="hybr")
            rn = float(np.linalg.norm(residual(sol.x)))
            physical_branch = (sol.x[0] >= -1.0e-3) and (sol.x[2] > sol.x[1] + 1.0e-10)
            if physical_branch and np.all(np.isfinite(sol.x)) and rn < best_norm:
                best_y = sol.x
                best_norm = rn
        except Exception:
            pass

    if best_y is None or best_norm > 1.0e-7:
        raise RuntimeError(f"No acceptable 3MB solution found; residual={best_norm:g}")

    lab, lsh, lu = map(float, best_y)
    out = _coefficients_3mb(Rab, Ctop, Cfore, lambda_z, Rnu, lab, lsh, lu)
    out["residual_norm"] = best_norm
    return out


def _coefficients_3mb(
    Rab: float,
    Ctop: float,
    Cfore: float,
    lambda_z: float,
    Rnu: float,
    lab: float,
    lsh: float,
    lu: float,
) -> Dict[str, float]:
    from scipy.special import erf

    QT = Rab + Ctop
    mu_s = lsh / np.sqrt(Rnu)
    mu_u = lu / np.sqrt(Rnu)
    Eerf = erf(lab) + erf(lsh)
    DT = np.exp(-lsh**2) + np.sqrt(np.pi) * lsh * Eerf
    DF = np.exp(-mu_s**2) + np.sqrt(np.pi) * mu_s * (erf(mu_s) - erf(mu_u))
    AT = (lambda_z + QT * lsh) / DT
    AF = (lambda_z + Cfore * lsh) / (np.sqrt(Rnu) * DF)
    return {
        "Rab": Rab,
        "Ctop": Ctop,
        "Cfore": Cfore,
        "lambda_z": lambda_z,
        "Rnu": Rnu,
        "lab": lab,
        "lsh": lsh,
        "lu": lu,
        "mu_s": mu_s,
        "mu_u": mu_u,
        "AT": AT,
        "AF": AF,
        "DT": DT,
        "DF": DF,
        "Eerf": Eerf,
        "QT": QT,
    }


def trajectories_3mb(sol: Dict[str, float], t: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Analytical ABT, SH, and TOE trajectories."""
    sqt = np.sqrt(np.maximum(t, 0.0))
    return -2.0 * sol["lab"] * sqt, 2.0 * sol["lsh"] * sqt, 2.0 * sol["lu"] * sqt


def profile_3mb(sol: Dict[str, float], t: float, n: int = 600) -> Tuple[np.ndarray, np.ndarray]:
    """Analytical sediment-surface profile for the active 3MB solution."""
    from scipy.special import erf

    xi = np.linspace(-sol["lab"], sol["lsh"], n)
    mu = np.linspace(sol["mu_s"], sol["mu_u"], n)
    etaT = sol["AT"] * (
        np.exp(-xi**2) + np.sqrt(np.pi) * xi * (erf(xi) + erf(sol["lab"]))
    ) - sol["QT"] * xi
    etaF = sol["AF"] * (
        np.exp(-mu**2) + np.sqrt(np.pi) * mu * (erf(mu) - erf(sol["mu_u"]))
    ) - sol["Cfore"] * mu

    xT = 2.0 * np.sqrt(t) * xi
    xF = 2.0 * np.sqrt(sol["Rnu"] * t) * mu
    hT = 2.0 * np.sqrt(t) * etaT
    hF = 2.0 * np.sqrt(sol["Rnu"] * t) * etaF
    return np.concatenate([xT, xF]), np.concatenate([hT, hF])


def flux_admissibility(sol: Dict[str, float], n: int = 1000) -> Tuple[float, float]:
    """Return minimum active-branch topset and foreset fluxes."""
    from scipy.special import erf

    xi = np.linspace(-sol["lab"], sol["lsh"], n)
    mu = np.linspace(sol["mu_s"], sol["mu_u"], n)
    qT = sol["Rab"] - sol["AT"] * np.sqrt(np.pi) * (erf(xi) + erf(sol["lab"]))
    qF = sol["Rnu"] * sol["AF"] * np.sqrt(np.pi) * (erf(sol["mu_u"]) - erf(mu))
    return float(np.min(qT)), float(np.min(qF))


# -----------------------------------------------------------------------------
# Two-boundary vertical-foreset limiting solutions used for Figure 5.
# -----------------------------------------------------------------------------

def solve_vertical_foreset(
    Rab: float,
    lambda_z: float,
    guess: Tuple[float, float] = (0.2, 0.2),
) -> Dict[str, float]:
    """Solve the classical vertical-foreset two-boundary similarity system.

    This limiting solution assumes beta-normalized basement E=-x, zero topset
    threshold, and a collapsed vertical foreset. It is used only as an
    asymptotic comparison for large finite-foreset threshold Cfore.
    """
    from scipy.optimize import root
    from scipy.special import erf

    def residual(y: np.ndarray) -> np.ndarray:
        lab, lsh = y
        Eerf = erf(lab) + erf(lsh)
        D = np.exp(-lsh**2) + np.sqrt(np.pi) * lsh * Eerf
        f1 = ((lambda_z + Rab * lsh) * np.exp(-lab**2)) / D - lab * (1.0 - Rab)
        f2 = (Rab * np.exp(-lsh**2) - lambda_z * np.sqrt(np.pi) * Eerf) / D - 2.0 * lsh * (lsh + lambda_z)
        return np.array([f1, f2])

    guesses = [np.asarray(guess, dtype=float)]
    for lab in [0.0, 0.03, 0.08, 0.15, 0.3, 0.6, 1.0, 1.5]:
        for lsh in [-0.4, -0.15, -0.03, 0.03, 0.10, 0.25, 0.45, 0.75, 1.2]:
            guesses.append(np.array([lab, lsh], dtype=float))

    best_y = None
    best_norm = np.inf
    for g0 in guesses:
        try:
            rr = root(residual, g0, method="hybr")
            rn = float(np.linalg.norm(residual(rr.x)))
            # Geometric branch: lab >= 0.  lsh may be positive for rise/fall here.
            if rr.x[0] >= -1.0e-10 and np.all(np.isfinite(rr.x)) and rn < best_norm:
                best_y = rr.x
                best_norm = rn
        except Exception:
            pass

    if best_y is None or best_norm > 1.0e-8:
        raise RuntimeError(f"No acceptable vertical-foreset solution found; residual={best_norm:g}")

    lab, lsh = map(float, best_y)
    return {"Rab": Rab, "lambda_z": lambda_z, "lab": lab, "lsh": lsh, "residual_norm": best_norm}


def graded_vertical_solution(Rab: float) -> Dict[str, float]:
    """Closed-form graded-river vertical-foreset limit with fixed ABT.

    For Ctop=0 and beta-normalized basement E=-x, the fixed-ABT condition is
        lambda_Z = -0.5 * sqrt(2 R_ab^3 / (1 - R_ab)).
    """
    lambda_z = -0.5 * np.sqrt(2.0 * Rab**3 / (1.0 - Rab))
    lsh = -lambda_z / Rab
    return {"Rab": Rab, "lambda_z": float(lambda_z), "lab": 0.0, "lsh": float(lsh), "residual_norm": 0.0}


def trajectories_vertical(sol: Dict[str, float], t: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """ABT and shoreline trajectories for a two-boundary vertical-foreset solution."""
    sqt = np.sqrt(np.maximum(t, 0.0))
    return -2.0 * sol["lab"] * sqt, 2.0 * sol["lsh"] * sqt


def profile_vertical(sol: Dict[str, float], t: float, n: int = 600) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return the vertical-foreset limiting profile.

    Returns x_profile, eta_profile, x_vertical, eta_vertical. The second pair is
    the collapsed vertical foreset from the shoreline to the basement.
    """
    from scipy.special import erf

    Rab = sol["Rab"]
    lambda_z = sol["lambda_z"]
    lab = sol["lab"]
    lsh = sol["lsh"]
    xi = np.linspace(-lab, lsh, n)
    Eerf = erf(lab) + erf(lsh)
    D = np.exp(-lsh**2) + np.sqrt(np.pi) * lsh * Eerf
    AT = (lambda_z + Rab * lsh) / D
    eta = AT * (np.exp(-xi**2) + np.sqrt(np.pi) * xi * (erf(xi) + erf(lab))) - Rab * xi
    x = 2.0 * np.sqrt(t) * xi
    h = 2.0 * np.sqrt(t) * eta
    s = 2.0 * lsh * np.sqrt(t)
    Z = 2.0 * lambda_z * np.sqrt(t)
    x_vert = np.array([s, s], dtype=float)
    h_vert = np.array([Z, -s], dtype=float)
    return x, h, x_vert, h_vert

# -----------------------------------------------------------------------------
# Constant-SLR post-autobreak translating solution used for Figure 6.
# -----------------------------------------------------------------------------

def check_post_autobreak_parameters(
    Rab: float,
    Ctop: float,
    a: float,
    Dtop: float = 1.0,
) -> tuple[bool, str]:
    """Check the explicit active-topset conditions for Appendix B."""
    vals = np.asarray([Rab, Ctop, a, Dtop], dtype=float)
    if not np.all(np.isfinite(vals)):
        return False, "All post-autobreak parameters must be finite."
    if a <= 0.0:
        return False, "The translating post-autobreak solution requires a > 0."
    if Dtop <= 0.0:
        return False, "The translating post-autobreak solution requires D_top > 0."
    if Rab < 0.0:
        return False, "The imposed upstream flux R_ab cannot be negative."
    if Ctop < 0.0:
        return False, "The manuscript formulation assumes C_top >= 0."
    if Ctop >= 1.0:
        return False, "The active topset solution requires C_top < 1."
    if Ctop + Rab / Dtop >= 1.0:
        return False, (
            "The active topset solution requires C_top + R_ab/D_top < 1 "
            f"(got {Ctop + Rab / Dtop:.6g}). For the selected C_top and D_top, "
            f"use R_ab < {Dtop * (1.0 - Ctop):.6g}."
        )
    return True, "Post-autobreak analytical conditions are satisfied."


def try_post_autobreak_solution(
    Rab: float,
    Ctop: float,
    a: float,
    Dtop: float = 1.0,
) -> tuple[Optional[Dict[str, float]], str]:
    """Return the translating solution when admissible, otherwise ``None``."""
    ok, message = check_post_autobreak_parameters(Rab, Ctop, a, Dtop)
    if not ok:
        return None, message
    try:
        return post_autobreak_solution(Rab, Ctop, a, Dtop), \
            "Post-autobreak analytical solution available."
    except Exception as exc:
        return None, f"Post-autobreak analytical solution unavailable: {exc}"


def post_autobreak_solution(Rab: float, Ctop: float, a: float, Dtop: float = 1.0) -> Dict[str, float]:
    """Return the beta-normalized post-autobreak translating topset solution.

    The solution applies after sediment flux to the foreset has ceased.  The
    active topset translates landward with speed a for the beta-normalized
    linear sea-level forcing Z(t)=a t.  The toe position is not predicted by
    this late-time active-topset solution; it is inherited from the earlier
    progradation/autoretreat history.
    """
    if a <= 0.0:
        raise ValueError("The post-autobreak translating solution requires a > 0.")
    if Dtop <= 0.0:
        raise ValueError("Dtop must be positive.")
    if not (Ctop < 1.0):
        raise ValueError("Need Ctop < 1 for an active topset at the shoreline.")
    if not (Ctop + Rab / Dtop < 1.0):
        raise ValueError("Need Ctop + Rab/Dtop < 1 for an admissible active-topset solution.")
    s_star = Rab / a
    k = a / Dtop
    r_star = s_star + (1.0 / k) * np.log((1.0 - Ctop - Rab / Dtop) / (1.0 - Ctop))
    return {
        "Rab": float(Rab),
        "Ctop": float(Ctop),
        "a": float(a),
        "Dtop": float(Dtop),
        "r_star": float(r_star),
        "s_star": float(s_star),
        "xi_abt": float(r_star),
        "xi_sh": float(s_star),
        "Rslope": float(Ctop + Rab / Dtop),
        "speed": float(a),
    }


def trajectories_post_autobreak(sol: Dict[str, float], t: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """ABT and SH trajectories for the post-autobreak translating solution."""
    tt = np.asarray(t, dtype=float)
    return sol["r_star"] - sol["speed"] * tt, sol["s_star"] - sol["speed"] * tt


def profile_post_autobreak(sol: Dict[str, float], t: float, n: int = 400) -> Tuple[np.ndarray, np.ndarray]:
    """Active-topset surface profile for the post-autobreak translating solution."""
    xi = np.linspace(sol["r_star"], sol["s_star"], n)
    k = sol["a"] / sol["Dtop"]
    g = -xi + sol["s_star"] + (1.0 - sol["Ctop"]) * (np.exp(k * (xi - sol["s_star"])) - 1.0) / k
    x = xi - sol["speed"] * t
    eta = sol["a"] * t + g
    return x, eta

