# One array

```python
from drywake.groups import array_froude, buoyancy_velocity, ventilation_number
from drywake.intake import intake_rise, mean_rise, worst_wind
from drywake.types import Ambient, Array

yard = Array(length_m=90, width_m=45, heat_w=70e6, air_rise_k=11, intake_height_m=2.0, lane_width_m=4.5)
at_design = intake_rise(yard, Ambient(temperature_k=313, wind_m_s=6.0, direction_deg=30))
speed, rise = worst_wind(yard)
```

`length_m` is the side that is parallel to the wind when `direction_deg` is zero. Rows of units are assumed to lie across that
side. A wind at 90 degrees blows along the lanes.

`intake_rise` returns the mean rise, the rise of the most affected unit, a standard deviation that combines the posterior of the
constants with the residual error of the model, the regime, and whether the inputs leave the range of the simulations.

`wind_m_s` is the speed 10 m above the surface on which the units stand. For a roof, use the wind at roof height plus 10 m.

The dimensionless groups tell which process controls the rise:

| Condition | Reading |
|---|---|
| `ventilation_number` below 2 | much of the air arrives from the sides; shortening the array helps |
| `array_froude` near or above 1 | fan momentum carries the discharge away; higher discharge velocity helps |
| otherwise | buoyancy and wind control the exchange |
