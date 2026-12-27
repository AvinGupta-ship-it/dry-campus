# Validation report

Every comparison made in the program, with the criterion set before it was made. Values come from `results/`.

| Level | Comparison | Reference | Result | Criterion | Outcome |
|---|---|---|---|---|---|
| verification | heat balance | exact | largest departure 1.5% | 2% | met |
| verification | order of accuracy | exact solutions | momentum 1.87, scalar 1.91 | 1.8 | met |
| component | chiller selections | Watson and de Charentenay | rated COP 2.90 to 4.32 | inside the sampled range 2.75 to 4.4 | met |
| verification | surface layer | logarithmic law | shear 1.07 (range 1.02 to 1.23) | 1 within 15% at every height | not met |
| verification | grid | own refinement | index 1 to 67% (mean), 12 to 67% (worst unit) | 10% and 15% | not met |
| verification | second code, blended scheme, 2 m grid | OpenFOAM | ratio 1.73 | within 15% | not met |
| verification | second code, blended scheme, 1 m grid | OpenFOAM | ratio 1.52 | within 15% | not met |
| verification | second code, central scheme, 2 m grid | OpenFOAM | ratio 1.33 | within 15% | not met |
| verification | second code, central scheme, 1 m grid | OpenFOAM | ratio 1.37 | within 15% | not met |
| component | plume in still air | similarity | exponents -0.37 and -1.66 | -0.33 and -1.67 within 10% | not met |
| component | plume in crossflow | two-thirds law | exponent 0.77, coefficient 0.90 | 0.67 within 0.07; 1.6 within 20% | not met |
| measurement | buoyant release from a block | Hall and Waters | FAC2 0.71, geometric bias 1.38 | FAC2 0.7; bias 0.77 to 1.30 | not met |
| measurement | worst buoyancy ratio near a block | Hall and Waters | simulated 0.31, measured 0.21 | 0.14 to 0.31 | met |
| measurement | condenser re-entrainment | UC Davis tunnel | FAC2 0.44, order N-W-SW | FAC2 0.6; same order of directions | not met |
| simulation | chiller compounds, 25 to 65 m | Watson and de Charentenay | median ratio 1.22 | 0.67 to 1.5 | met |
| measurement | field condenser | Maulbetsch and co-authors | rise up to 8.8 F | within 0 to 10 F | met |
| measurement | air downwind of data centers | Sailor and co-authors | FAC2 0.00, mean ratio 0.15 | FAC2 0.5; bias within 50% | not met |
| held-out simulation | reduced model | 12 unseen runs | error 3.05 K, FAC2 0.75, bias 0.16 | 1.2 K, 0.9, 0.15; 70% of the best reference rule (5.7 K) | not met |
| held-out simulation | coverage of 90% intervals | 12 unseen runs | 42% | 82 to 97% | not met |

## Hypotheses

| | Estimate | Criterion | Outcome |
|---|---|---|---|
| H1a | n = 0.46 (0.34 to 0.59) | 95% interval inside 0.57 to 0.77 | undecided |
| H1b | p = -0.16 (-0.47 to 0.20) | 95% interval contains 1/3, half-width at most 0.12 | contradicted |
| H1c | fewer than two heat densities at low ventilation number; 0.44 at Fr = 4.2 | n above 0.77 for ventilation numbers up to 3 and at most 0.35 for Froude numbers from 2 | contradicted |
| H2 | 10 m/s: 0.46 (0.39 to 0.54); 4 m/s: 0.43 (0.36 to 0.51); 7 m/s: 0.42 (0.36 to 0.50) | rise at 200 m below 0.6 of the linear extrapolation, 95% bound | supported |
| H3 | simulated -0.21, wind tunnel -0.31 | elasticity at most 0.25 for F** from 0.05, in both | supported |
| H4 | above 1.1 in 0 of 9 climates at 10 kW/m2 and 0 of 9 at 20 kW/m2 | lower 95% bound above 1.1 in at least 6 of 9 climates | undecided |
| H5 | R1: 4.5% (3.3 to 5.9); R2: 7.0% (2.9 to 9.1); R3: 7.6% (2.4 to 11.9) | lower 90% bound of the median loss at least 2% in two of three cases | supported |
| H6 | 4.6 to 51.3; bound met in 20 of 21 | lower 95% bound of the leverage at least 5 wherever the limit is exceeded for 10 hours a year | undecided |
| H7 | 0 points favor merging and 420 favor separation, of 420 | both signs occur by at least 0.5 K with 90% intervals that exclude zero | contradicted |
