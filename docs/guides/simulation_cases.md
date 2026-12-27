# Simulation cases

A case is a `ventles.Case` or a TOML file with the same fields. Wind blows along +x. Lengths are in metres, heat in watts.

* **Grid.** `dx_m` applies to x and y. `dz_m` holds up to `z_uniform_m`, above which cells grow by 7 percent each. Use three cells
  across a strip, two or more across a lane and two over the intake height.
* **Domain.** Leave 15 array heights upwind, and end the last receptor before 80 percent of the length, where the fringe begins.
  The width should be at least twice the array width.
* **Arrays.** Strips of `strip_m` alternate with lanes of `lane_m`. `base_m` raises the array; add a `Building` below it. With
  `intake="deck"` the casing is a platform and air is drawn from below.
* **Releases.** `SurfaceSource` spreads heat over the faces and roof of a building without momentum.
* **Receptors.** Short lines of cells across the wind.
* **Convective boundary layer.** Set `surface_heat_flux_w_m2` and `mixed_layer_m`. The domain must extend 30 percent above the
  mixed layer.

`run(case)` returns a `Result`. Check three numbers before using it: `heat_closure` within 0.02 of one, `inflow_rise_k` near zero,
and `intake_error_k` small against the rise.

One simulation uses one core. Several can run at once. A 63 m array on the production grid takes about two minutes, after five
minutes for the approach flow of a new grid.
