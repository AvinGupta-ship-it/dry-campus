# ventles

Large-eddy simulation of heat-rejection arrays in the atmospheric surface layer, on one processor core.

`ventles` solves the filtered Boussinesq equations around buildings and arrays of fan-driven units (air-cooled chillers, dry
coolers, air-cooled condensers, heat-pump evaporators with reversed sign). It returns the temperature rise at the unit
intakes and at any receptor downwind, with sampling errors and a heat balance.

## Install

```
pip install .
```

A C compiler and the single-precision FFTW library are needed (`apt install libfftw3-dev` or `conda install fftw`). Set
`VENTLES_PORTABLE=1` to build without processor-specific instructions.

## Use

```python
from ventles import Case, Compound, Grid, Receptor, run

grid = Grid(length_m=270, width_m=162, height_m=110, dx_m=1.5, dz_m=1.0, z_uniform_m=9)
array = Compound(x_m=76.5, y_m=81, length_m=63, width_m=63, heat_density_w_m2=15_000, intake_m=2.0, casing_m=1.0)
case = Case("example", grid, wind_m_s=5.0, arrays=(array,), receptors=(Receptor("d40", 148, 81, 63),))
result = run(case)
print(result.intake_mean_k, result.intake_error_k, result.receptor_k, result.heat_closure)
```

The first run on a grid develops the approach-flow turbulence and stores it in `~/.cache/ventles` (or `VENTLES_CACHE`).
Later runs reuse it at any wind speed.

From the command line, `ventles run case.toml --out results` runs a case file and `ventles verify` checks three canonical
flows.

## Numerics

| Element | Method |
|---|---|
| Grid | staggered, uniform in x and y, stretched in z |
| Momentum | second-order central fluxes in conservative form |
| Scalars | third-order upwind-biased fluxes with the Koren limiter |
| Time | three-stage Runge-Kutta; a pressure projection closes each step |
| Pressure | Fourier transforms in x and y, tridiagonal solution in z |
| Subgrid stress | anisotropic minimum dissipation; Smagorinsky as an alternative |
| Ground | logarithmic wall model |
| Approach flow | logarithmic mean wind with precomputed turbulence, restored in a fringe zone; optional convective boundary layer |
| Units | prescribed airflow through impermeable casings; heat added inside the casing |

## Limits

* Neutral and convective approach flow over flat ground.
* Strips and lanes need at least two cells; three are recommended.
* The boundaries at the sides are periodic and the lid is rigid. In very light wind the domain should be several times
  wider and higher than the array.
* Airflow through the units is fixed. Loss of fan performance in cross wind is not modeled.

License: BSD-3-Clause. Binaries linked with FFTW are subject to the terms of that library.
