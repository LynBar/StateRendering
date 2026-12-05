# StateRendering

Figures of k·p states (`StateBundle` from MatrixFreeKPSolver) and of CICalc's results
(through `ext/StateRenderingCICalcExt`). The stack's shared conventions are in
`../CLAUDE.md`; this file is StateRendering's own.

## What belongs here

Drawing: slices, isosurfaces, level diagrams, cascade and Grotrian plots, and figures
of archived results. No physics is computed here beyond what a figure needs (a density
from a state, an isolevel). Quantities come from the bundle or from CICalc.

## Rules (see README)

- **The band basis is never inferred.** Labels, colours and groupings come from the
  bundle. Nothing reads `size(ψ, 4)` and decides what the bands are.
- **The backend is not assumed.** Everything except `explore` must render under
  CairoMakie (meshes, heatmaps, lines; marching cubes, not volume rendering).
- **Isosurfaces enclose probability.** Functions take `fraction`, the enclosed share
  of the charge, never a raw level.
- **Makie layout:** set `tellwidth = false` on titles.

Open work: `ROADMAP.md` (the explorer).

## Tests

`julia --startup-file=no --project -e 'using Pkg; Pkg.test()'`. They run under
CairoMakie with analytic synthetic states. The CICalc extension is tested in
`test_archive_figures.jl`, `test_cascade_plot.jl` and `test_level_plots.jl`, which are
contract tests with CICalc.
