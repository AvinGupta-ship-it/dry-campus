# One climate

Download yearly files of the NOAA Global Hourly data set for one station with the columns `TMP`, `WND`, `DEW` and `CIG`. The script
`analysis/fetch_climate.py` does this for the nine stations of the study.

```python
from pathlib import Path
import numpy as np
from drywake.capacity import Site, capacity_loss
from drywake.climate import annual_maxima, fill_calms, read_isd, return_value
from drywake.limits import DryPlant, chiller_free_density, hourly_rise
from drywake.plant import AirCooledChiller
from drywake.types import Array

files = sorted(Path("data/raw/isd").glob("72259003927_*.csv"))
climate = read_isd(files, latitude=32.90, longitude=-97.02)
hours = fill_calms(climate.complete, np.random.default_rng(0))
print(return_value(annual_maxima(climate)))        # 20-year return value of temperature

yard = Array(63, 63, 60e6, intake_height_m=2.0)
rise = hourly_rise(yard, hours)
hot = (hours.t_c >= hours.t_c.quantile(0.996)).to_numpy()
air, chiller = hours.t_c[hot].to_numpy() + 273.15, AirCooledChiller(1e12)
margin = chiller.maximum_intake_k - air            # distance to the end of the chiller curves
print((rise[hot] > margin).mean())                 # share of hot hours beyond the envelope
print(capacity_loss(Site(400e6), chiller, air, np.minimum(rise[hot], margin)).mean())

layout = lambda q: Array(63, 63, q * 63 * 63, intake_height_m=2.0)
print(chiller_free_density(DryPlant(supply_c=40), hours, layout, hours_allowed=10))
```

The chiller curves end at an intake temperature of 51.7 °C and the functions refuse warmer air, so the example caps the rise there.

Times are UTC. Missing hours stay missing. Airport wind should be moved to the roughness and height of the site with
`transfer_wind`.
