# Feasibility Computations

Exploratory computations made to choose the problem, set parameter ranges and measure solver cost. They support no claim in a manuscript. The confirmatory runs in the manual use other geometries, heat densities and seeds.

| File | Content |
|---|---|
| `les_pilot.c` | Boussinesq large-eddy solver used for the pilot |
| `les_pilot.csv` | 23 pilot runs and one finer-grid run |
| `closure_pilot.py`, `closure_pilot.txt` | worst-wind estimates, downwind elasticity, three closure variants |
| `theory_checks.py` | checks TH-1 to TH-8 |
| `climate_pilot.py`, `climate_pilot.csv` | hot-hour wind and threshold statistics for nine stations, 2021 to 2025 |
| `capacity_pilot.py`, `capacity_pilot.txt` | chiller sensitivity, wind-tunnel hand reading, field-size estimate |

## 1. Pilot simulations

**Setup.** One compound, 64 m long and 48 m wide unless stated, on flat ground (z0 = 0.1 m), with 4 m wide unit strips separated by 4 m lanes; air-side rise 12 K; grid 2 m horizontally and 1.5 m vertically near the ground; 384 m by 128 m periodic domain with a fringe zone; 90 s averaging after spin-up. Heat leaving the domain is between 0.99 and 1.08 of the heat added; values above 1.02 occur mostly in light wind, where the averaging window is short compared with the flow-through time.

**Mean intake rise (K).**

| Heat density | 1.5 m/s | 3 m/s | 5 m/s | 8 m/s | 12 m/s | Estimated worst wind | Estimated worst rise |
|---|---|---|---|---|---|---|---|
| 5 kW/m² | 2.6 | 4.0 | 4.6 | 4.2 | 3.1 | 5.2 m/s | 4.6 K |
| 10 kW/m² | 5.7 | 7.2 | 9.2 | 8.8 | 6.9 | 5.9 m/s | 9.3 K |
| 20 kW/m² | 8.5 | 9.5 | 12.7 | 14.3 | 14.1 | 9.3 m/s | 14.4 K |

**Air temperature rise 20 m downwind of the array, near the ground (K).**

| Heat density | 1.5 m/s | 3 m/s | 5 m/s | 8 m/s | 12 m/s |
|---|---|---|---|---|---|
| 5 kW/m² | 0.38 | 0.78 | 2.15 | 3.21 | 3.51 |
| 10 kW/m² | 0.49 | 0.58 | 2.11 | 3.63 | 4.65 |
| 20 kW/m² | 0.28 | 0.46 | 1.22 | 3.92 | 5.79 |

**Other runs at 20 kW/m².**

| Case | Wind | Mean rise |
|---|---|---|
| L = 32 m | 3, 8 m/s | 8.4, 8.1 K |
| L = 64 m | 3, 8 m/s | 9.5, 14.3 K |
| L = 96 m | 3, 8 m/s | 9.5, 16.3 K |
| air-side rise 8, 12, 18 K | 5 m/s | 10.0, 12.7, 13.1 K |
| roof-mounted at 12 m height | 5 m/s | 8.2 K |
| 10 kW/m² with 12 m lanes instead of 4 m | 5 m/s | 5.8 K instead of 9.2 K |

**Reading.**

1. Every heat density shows an interior worst wind, which moves to higher speed as heat density rises.
2. The worst-case rise grows as q^0.82 between 5 and 20 kW/m², and as q^0.62 over the upper half of that range. The worst wind speed grows as q^0.42. Theory gives powers above 2/3 and 1/3 that fall as density rises.
3. Rise is the same at 64 m and 96 m in light wind and grows less than linearly at 8 m/s: the linear trend from 32 to 64 m would give 20.4 K at 96 m, against 16.3 K simulated.
4. Raising heat fourfold changes near-ground warming 20 m downwind by a factor between 0.57 and 1.65. In winds up to 5 m/s, more heat gives less warming.
5. The published linear rule for chiller compounds gives 17.2 K for a 64 m compound at 10 m/s and 15 to 25 kW/m². The pilot gives about 14 K.
6. The first form of the closure, with venting depth equal to array length, failed the length test: it predicted a rise that falls with length. The theory now carries three exchange-depth closures. On 22 ground-level runs their in-sample residuals are 0.18, 0.16 and 0.14 in ln θ for depth L, min(L, W) and constant depth.

**Limits.** Lanes are resolved by two cells. Strips stand for rows of units and are wider than real rows. One case repeated at half the grid spacing (20 kW/m², 5 m/s, 1 m by 0.75 m) gave 14.7 K against 12.7 K, a difference of +16%. The grid is therefore not converged, and magnitudes may shift by tens of percent; the qualitative statements above are what the pilot is used for.

**Cost.** 0.69 million cells advance at 88 ns per cell per step on one core, with 82 MB of memory. The 3.7-million-cell run cost roughly 130 ns per cell per step while sharing the machine for part of its duration.

## 2. Published wind-tunnel evidence

Hand reading of the near-field series of Hall and Waters, as plotted by Hanna and Chang (1997, Fig. 4.1). Wind-scaled response ΛC* peaks at Λ = 0.23, between the neighboring points 0.15 and 0.32. The published fit gives 0.28 at x/H = 1.2 and 0.24 at x/H = 12. At fixed wind, the product F** C*, which is proportional to warming, stops rising above F** of about 0.03. Both predicted features are therefore present in independent measurements.

## 3. Climate

NOAA Global Hourly observations, 2021 to 2025, routine reports with quality flags 1 and 5.

| Station | T99.6 (°C) | Median wind, all hours (m/s) | Median wind, hottest 0.4% (m/s) | 90th percentile, hottest 0.4% (m/s) | Hours/yr above 39 °C | Factor for +2 K |
|---|---|---|---|---|---|---|
| Phoenix | 45.6 | 2.6 | 5.1 | 7.9 | 734 | 1.7 |
| Waco | 39.4 | 4.1 | 5.1 | 7.2 | 52 | 3.4 |
| Dallas Fort Worth | 39.4 | 4.1 | 4.6 | 7.7 | 46 | 3.6 |
| San Antonio | 38.9 | 3.6 | 4.6 | 6.7 | 28 | 5.5 |
| Omaha | 35.0 | 4.1 | 6.2 | 10.8 | 1 | – |
| Washington Dulles | 34.4 | 2.6 | 4.1 | 6.2 | 0 | – |
| Chicago O'Hare | 33.3 | 4.1 | 6.2 | 8.8 | 0 | – |
| Springfield, Illinois | 33.3 | 3.6 | 4.1 | 6.7 | 0 | – |
| Columbus | 32.8 | 3.1 | 4.1 | 6.2 | 0 | – |

The hottest hours are windier than the median hour at all nine stations, and their winds fall in the range where the pilot finds the worst interference. The mean resultant length of wind direction in those hours is 0.59 to 0.86, so array orientation relative to the hot-hour wind is a real design variable.

## 4. Capacity

With public air-cooled chiller curves and the assumptions listed in `capacity_pilot.py`, usable IT power at fixed site power falls by 0.6 to 0.8% for a 1 K intake rise, 3.4 to 4.3% for 5 K and 7.0 to 8.6% for 10 K, at ambient temperatures of 40 to 46 °C and chilled water at 12 to 18 °C. Chiller capacity falls by 6.6 to 8.3% for 5 K.
