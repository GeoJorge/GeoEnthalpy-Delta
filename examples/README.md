# Minimal fixed-grid delta example 

This folder contains a compact pedagogical example intended to reveal the core fixed-grid idea behind GeoEnthalpy-Delta without the analytical-solution, parameter-management, and manuscript-figure bookkeeping used in the full model.

## Files

- `minimal_fixed_grid_demo.m` is a commented, safeguarded adaptation that preserves the original parameter values, numerical update, stopping criterion, and two primary outputs.

The example is **not** used to generate any manuscript figure. The canonical research implementation is `../../matlab/geoenthalpy1d.m`.

## What the example demonstrates

The model evolves sediment thickness `H` on a stationary grid over a prescribed basement `E`. At every time step it reconstructs

```text
eta = E + H
```

and selects a local critical slope from the donor-cell elevation relative to fixed sea level. The face flux is

```text
q_out = K * max((eta_i - eta_{i+1})/dx - C_i, 0)
```

and each cell is updated conservatively from incoming minus outgoing flux.

For the unit-slope subaerial basement, the choice

```text
C_top = 1 - q0
```

makes the transport capacity of the initially bare land surface equal to the imposed input `q0`. Sediment can therefore bypass the bare subaerial reach before accumulating near and below sea level, where the much larger foreset threshold suppresses transport until a sufficiently steep deposit develops.

## Meaning of the two primary figures

1. **Final profile.** The first figure shows the final reconstructed surface, sea level, basement, and the original sea-level intersection at `x=150`.
2. **Thickness-front arrival.** The second figure records when successive offshore cells first exceed `H=0.5` and plots that arrival position against time.

The second quantity is retained to reproduce Vaughan's original output. It should be interpreted as an **`H=0.5` front-arrival proxy**, not as a general shoreline trajectory. At the first offshore target cell, where the basement elevation is `-0.5`, the criterion `H>0.5` coincides with `eta>0`. Farther offshore, the same fixed thickness threshold no longer represents `eta=Z`.

For general diagnostics, GeoEnthalpy-Delta defines:

- ABT: landward crossing of `H=Htol`;
- shoreline: crossing of `eta=Z` within the active deposit;
- toe: seaward crossing of `H=Htol`.

Set

```matlab
SHOW_GENERAL_BOUNDARIES = true;
```

## Running the example

From MATLAB, change into this folder and run:

```matlab
minimal_fixed_grid_demo
```

With the supplied settings, the run should terminate after approximately 10,577 steps at `t=1057.7`, with 34 recorded `H=0.5` arrival positions. Small floating-point differences between MATLAB releases are possible.

## Relation to the manuscript model

This example intentionally omits several features of the full v1.0 implementation, including the beta-normalized parameter system, the availability limiter, general sea-level forcing, analytical solutions, and manuscript-quality diagnostic workflows. Its role is explanatory: it shows how moving depositional boundaries can emerge from a conserved thickness field on a fixed grid.

## License

The commented adaptation was prepared for the GeoEnthalpy-Delta repository. Confirm contributor approval before distributing both files under the repository's MIT License.

