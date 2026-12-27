# Data dictionary

## `results/les/<case>.json`

| Key | Unit | Meaning |
|---|---|---|
| `case` | – | full case definition |
| `case_sha256` | – | hash of the definition |
| `campaign`, `split` | – | role of the run: training, held out, validation or convergence |
| `theta_mean_k`, `theta_worst_k` | K | mean rise of each array and rise of its most affected 12 m segment |
| `theta_mean_se_k` | K | sampling error of the mean |
| `receptor_k`, `receptor_se_k` | K | rise at receptors and sampling error |
| `heat_closure` | – | heat leaving, stored and removed at the lid over heat released |
| `inflow_theta_k` | K | rise of the approach flow, a check of the fringe zone |
| `wind_10m_m_s` | m/s | mean wind upwind of the array at 10 m |
| `diagnostics` | mixed | steps, time step, divergence, limited cells, run time |

The matching `.npz` file holds the time series of means (`series`, one column per array and receptor), segment means (`units_0`, ...),
vertical and horizontal sections of the mean temperature excess and velocity, and the intake mask.

## `data/digitized`

`hall_waters_fig4_1.csv`: normalized concentration `c_star` against buoyancy parameter `f_star`, with pixel positions of three passes and the
relative standard uncertainty `u_ln_c`. `status` is `coincident` where symbols overlap.

`condenser_fig23.csv`: re-entrained share of discharge in percent by wind direction and speed.

## `data/processed/climate_<station>.parquet`

Hourly records with a UTC index: `t_c`, `dew_c` (°C), `wind_m_s`, `direction_deg` (degrees from north), `ceiling_m`, `calm`,
`solar_elevation_deg`, `stability` (Turner class).

## `results/*.json`

One file per experiment, named as in `docs/specs/EXPERIMENT_REGISTER.yaml`. `results/manifests` holds a manifest for each file with the hashes of
its inputs.
