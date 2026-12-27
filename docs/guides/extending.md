# Extending the packages

**A new plant.** Any object with `power_w(load_w, t_intake_k)` and `capacity_w(t_intake_k)` satisfies the `CoolingPlant` protocol and works
with `usable_it_power` and `capacity_loss`. Power must rise and capacity must fall with intake temperature.

**New constants.** `IntakeClosure` and `WakeClosure` are frozen data classes. Pass an instance to any model function. The shipped
values are in `drywake/data/closure.json` with a posterior sample. `analysis/calibration.py` shows how they were estimated.

**A new climate.** `read_isd` accepts any station of the Global Hourly data set. Other sources need a data frame with a UTC index and the columns
`t_c`, `wind_m_s` and `direction_deg`.

**A new subgrid model.** Add a branch to `csrc/sgs.c` and an entry to `CLOSURES` in `run.py`. Run `ventles verify` and the tests.
