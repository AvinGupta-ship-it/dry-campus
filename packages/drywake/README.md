# drywake

Predicts how much a plant that rejects heat to air warms the air it takes in, and what that costs.

`drywake` covers single arrays, campuses of several arrays, and twenty-year weather records. It converts intake rise into
cooling power, usable IT power at a fixed site limit, hours of mechanical cooling, and the largest heat density that a
chiller-free plant can use.

## Install

```
pip install .
```

## Use

```python
from drywake.intake import intake_rise, worst_wind
from drywake.types import Ambient, Array

yard = Array(length_m=63, width_m=63, heat_w=60e6, intake_height_m=2.0)
print(intake_rise(yard, Ambient(wind_m_s=5.0)))
print(worst_wind(yard))
```

```
drywake rise --length 63 --width 63 --heat-mw 60 --wind 5
drywake worst-wind --length 63 --width 63 --heat-mw 60
drywake capacity --site-mw 400 --air-c 40 --rise-k 5
```

## Contents

| Module | Content |
|---|---|
| `groups` | dimensionless groups and scales |
| `intake` | intake-layer model of one array |
| `wake` | warming downwind of an array |
| `campus` | several arrays with mutual influence |
| `climate` | NOAA hourly observations, quality control, height transfer, return values, resampling |
| `plant` | air-cooled chillers, dry coolers, hybrid plants |
| `capacity` | usable IT power at a site power limit |
| `limits` | chiller-free hours, density limit, consolidation of blocks |
| `calibrate`, `discrepancy` | Bayesian calibration and model error |

## Validity

The constants come from large-eddy simulations of arrays 18 to 200 m long and 18 to 126 m wide, with 3 to 30 kW/m² of heat,
wind speeds of 1 to 14 m/s, air-side rises of 6 to 16 K and mounting heights up to 20 m. Results outside these ranges carry
the flag `extrapolated`. The model describes means over several minutes. It does not describe gusts, terrain, neighboring tall
buildings or a stable night-time atmosphere.

The results support concept studies. They do not replace a site-specific study or engineering review.

License: BSD-3-Clause.
