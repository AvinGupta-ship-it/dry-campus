# Changes to the prespecified design

The decision rules of the hypotheses and the thresholds of the acceptance criteria are those fixed before the main series. The items
below changed how the evidence was produced. "Seen" states what had been observed when the change was made.

| Item | First design | Used | Reason | Seen when changed |
|---|---|---|---|---|
| Primary subgrid model | Smagorinsky, C_s = 0.13 | anisotropic minimum dissipation, constant 0.3 | Smagorinsky failed the surface-layer criterion (dimensionless shear 27 percent high in the first test and 16 percent in the archived one, limit 15) | 19 main-series runs with Smagorinsky; they are kept as the paired closure comparison and the series was repeated in full |
| Limit on eddy viscosity | none | clipped at the diffusive stability bound | explicit diffusion became unstable in light wind; at most 0.1 percent of cells are affected | effect on one mean rise: 0.01 K |
| Pressure projection | one per stage, repeated for solid faces | one incremental projection per step | cost | paired runs agree within sampling error (E07) |
| Approach turbulence | kept by the fringe zone | taken from a precomputed surface layer and carried along with the wind | the wake of the array returned through the periodic boundary | convergence runs only |
| Number of runs | 96 training, 24 held out, 160 one-factor runs, 40 campus runs, 20 convective runs, 4 pitch runs | 18, 12, 121, 22, 12, 3 | available computing time | part of the main series; cuts were made by campaign and not by outcome |
| Numerical error of the exponent in H1a | independent error for each run | shift of the exponent on a finer grid and with the second closure, measured at the worst wind for four heat densities and added in quadrature | discretization error is systematic, so treating it as noise misstates the interval | exponent on the production grid, before the finer runs |
| Production domain and window | larger domains and at least 12 batches | domains from the convergence study, windows of 60 to 130 s after spin-up, error from the integral time scale | computing time | convergence runs |
| Intake height of the base compound | 1.5 m | 2.0 m | two grid cells over the intake | none |
| Calibration set | C1 training runs | C1 and C2 training runs | fewer C1 runs | none |
| Sheltering length | multiple of intake height | proportional to lane width times intake height | wide lanes and high intakes gave longer supply decay; canopy drag gives this product | training runs, no held-out run |
| Edge factors in the return of discharged air | none | fetch and side widths, two constants | the first form overpredicted short and narrow arrays by up to a factor of two | 116 training runs, no comparison with held-out runs |
| Error carried into later results | calibrated scatter | error on the held-out runs | the reduced model missed its accuracy target; the register foresaw wider intervals for this case | held-out scores |
| Rated chiller efficiency | 2.75 to 4.1 | 2.75 to 4.4 | two of the six published selections lay above the first range | capacity results; losses changed by 0.2 to 0.3 percentage points |
| Wind angle in C1 | 0, 45, 90 degrees | 0 and 90 degrees; 45 degrees in the direction series | oblique lanes need the fine grid | none |
| Field-condition runs | five traverses | three traverses that span the range of wind and heating | computing time | none |
| Cross-code comparison | two cases, 15 percent | one array on two grids | cost of the second code | coarse-grid result |
| Steady RANS baseline B5 | OpenFOAM k-epsilon | not run | cost; the published compound study serves as an independent simulation | none |
| Deposit of the simulation archive | separate dataset | part of the single deposit with code and analysis | the repository already holds every simulation summary, so a second deposit would duplicate it | none, results unaffected |
