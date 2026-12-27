# One campus

```python
from drywake.campus import campus_rise, influence
from drywake.limits import consolidation_change
from drywake.types import Ambient, Array, Block, Campus

roof = Array(length_m=27, width_m=63, heat_w=25e6, height_m=12, mounting="roof", intake_height_m=1.5)
campus = Campus(tuple(Block(roof, east_m=0, north_m=-120 * i, name=f"B{i + 1}") for i in range(4)))
wind_from_north = Ambient(wind_m_s=6.0, direction_deg=0)
print(campus_rise(campus, wind_from_north))        # K, one value per block
print(influence(campus, wind_from_north))          # K, row warmed by column
print(consolidation_change(roof, count=4, spacing_m=84, wind_m_s=6.0))
```

Wind directions in `Ambient` are meteorological for a campus: 0 is wind from the north. `bearing_deg` is the azimuth of the length
axis of a block.

Two rules for the sum of influences are available. `linear` adds the warming of each upwind block. `pooled` lets blocks whose
plumes overlap share one buoyancy flux, which lifts the merged plume more. The validation report gives the error of both.
