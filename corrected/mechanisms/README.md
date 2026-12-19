# When does directed vessel migration matter?

In this model, the effect of chemotaxis depends on whether vessels can spread by diffusion. With vessel growth and diffusion enabled, switching off chemotaxis reduces final tumour mass by 0.53%. With growth enabled and diffusion disabled, switching off chemotaxis reduces it by 85.52%. These two comparisons use the corresponding chemotaxis-on case as denominator.

![Final tumour mass across eight controls](controls.svg)

## What the controls isolate

The original model 16 key `chemotaxis_only` disables growth but retains vessel diffusion. Its original criterion therefore tests both forms of transport together. Here all eight combinations are run using the same initial fields. Only vessel diffusion (0 or 0.05), chemotaxis (0 or 5) and vessel growth (0 or 1) change. Tumour diffusion stays enabled. All cases retain a fixed parent vessel and the initial seed.

With vessel growth switched on, the density front moves at 0.485 grid units per model time unit with both movement mechanisms, 0.466 with diffusion alone and 0.422 with chemotaxis alone. With neither, it stays in the parent strip. The slope follows notebook 17 using positions from 10 to 40 through t = 150. Missing slopes indicate insufficient qualifying positions. A threshold front is different from an individual sprout tip.

These are exploratory deterministic contrasts at one parameter set and grid spacing. They do not identify a biological mechanism. The first-order upwind method can introduce numerical spreading even when explicit vessel diffusion is zero. The most useful follow-up is to repeat the growth-enabled cases on finer grids and compare front positions and mass at matched times.

## How far does the grid check go?

![Relative mass difference on the finer grid](grid.svg)

The archived active run covers t = 1 to 60. Relative to the original grid, the fine-grid mass is 3.51% higher at t = 56 and 2.94% higher at t = 60. The largest absolute positional differences are 1.5 grid units for both the edge and front, comparing times with defined positions on both grids. These data cannot test the t = 300 mass ratio.

## Reproduce

From the repository root with NumPy installed, run

```sh
python corrected/mechanisms/analyse.py
python corrected/mechanisms/grid.py
```

Add `--simulate` to the first command to recompute all eight trajectories, which can take considerable time. The scripts are separate from the notebook runner. Each three-digit filename encodes diffusion, chemotaxis and growth in that order. A one enables the default value. The analysis checks every recorded mass, mean nutrient and vessel total for the four historical cases against the rounded archive, checks the active front and verifies conservation of vessel amount without growth.

The archived notebook plots retain the original labels until rerun. The code and new figures distinguish the movement terms. The initial execution used the solver at cd04057 with the plotting import deferred. The packaged solver also clarifies documentation. Its numerical equations are unchanged.

