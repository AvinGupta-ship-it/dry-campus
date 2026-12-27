# Research Manual

**Thermal Self-Interference in Dry-Cooled Data Center Campuses: Scaling Laws, Regime Boundaries, and Usable-Capacity Limits**

Researcher: Avin Gupta

This manual is the authoritative specification of the research program. Linked specifications are part of it:

| File | Content |
|---|---|
| [`docs/specs/THEORY.md`](docs/specs/THEORY.md) | Derivations of propositions P1 to P7 and their checks |
| [`docs/specs/EXPERIMENT_REGISTER.yaml`](docs/specs/EXPERIMENT_REGISTER.yaml) | Machine-readable definition of experiments E01 to E22 |
| [`docs/specs/schemas.json`](docs/specs/schemas.json) | Data contracts (JSON Schema) |
| [`docs/specs/DESIGN_CHANGES.md`](docs/specs/DESIGN_CHANGES.md) | Every change of the design during execution, its reason, and what had been observed at that point |
| [`sources/SOURCE_REGISTRY.csv`](sources/SOURCE_REGISTRY.csv) | Every external source, its access test, reading depth, terms and limitations |
| [`sources/CYRUSONE_CONTEXT.csv`](sources/CYRUSONE_CONTEXT.csv) | Every company-specific fact, its evidence class and what it does not establish |
| [`feasibility/`](feasibility/FEASIBILITY.md) | Pilot computations used to select the problem and set ranges |

Source identifiers such as [S04] refer to the registry. Company records such as [C10] refer to the context file.

---

## 1. Project identity and abstract

### 1.1 Identity

| Item | Value |
|---|---|
| Framework | Two packages, `drywake` and `ventles` |
| `drywake` | Predicts intake air temperature of dry heat-rejection plants from unit to campus scale and converts it to cooling power, usable IT capacity and chiller-free limits |
| `ventles` | Large-eddy simulation of heat-rejection arrays in the atmospheric surface layer, on a CPU workstation |
| Naming check | Neither name exists on PyPI or in the conda-forge linux-64 index (both queried 26 December 2026); a scholarly search for "drywake" returned no works. Names are rechecked before release |
| Affiliation | Independent research from public information. No company commissioned, reviewed or endorsed it |

### 1.2 Central research question

> **What sets the temperature of the air that a dry-cooled data center ingests, and when does the facility's own rejected heat, and not the regional climate, determine its usable IT capacity and the limit of chiller-free operation?**

### 1.3 Scientific abstract

Data centers are moving from evaporative cooling to dry heat rejection. A dry plant rejects all of its heat to air, then draws that same air back through its condensers. Design practice treats the ambient temperature at the intake as an external boundary condition with a nominal allowance added. This program treats it as an outcome of the facility. It develops and tests a theory in which intake temperature rise is governed by three competing processes: lateral ventilation of the intake layer, buoyant lofting of the discharge, and wind capture of the plume. The theory predicts a worst wind speed, a worst-case rise that grows with heat-rejection density at a power approaching two thirds, saturation of the rise with array length, and saturation of the warming that one building imposes on the next. These predictions are tested with large-eddy simulation, against wind-tunnel measurements of buoyant releases near buildings, wind-tunnel and field evidence from air-cooled condensers, an independent 252-case CFD study of chiller compounds, and the first published field measurements around operating data centers. The validated model is combined with multi-decade hourly observations and public equipment curves to quantify lost IT capacity at fixed site power, the hours of mechanical cooling a warm-water plant still needs, and the heat-rejection density at which chiller-free operation stops being possible. Representative cases are anchored in CyrusOne's publicly documented dry-cooled portfolio.

### 1.4 Engineering mechanism and expected categories of outcome

The mechanism is **thermal self-interference**: the coupling of a heat-rejection array to its own discharge through the local atmosphere. The program delivers scaling relations with uncertainty, a regime map, a validated reduced-order model, conditional capacity results for representative campuses, two software packages, one major manuscript, and industry-facing translations. Outcomes may be positive, negative or bounding. Section 3.4 states what each would mean.

### 1.5 Relationship to infrastructure class, to CyrusOne, and to others

The infrastructure class is the multi-building campus that rejects all heat to air through air-cooled chillers or dry coolers. CyrusOne reports that 79 percent of its capacity exclusively uses air-cooled chillers and that air-based cooling will be used for all new facilities [C01, C02]. Its Chandler, Arizona campus is one of four sites in the first published field study of air temperature downwind of data centers [C10 to C12]. The physics applies to any operator of this class.

---

## 2. Selection of the problem

### 2.1 What the public record shows about CyrusOne

| Finding | Evidence | Consequence for the program |
|---|---|---|
| Dry heat rejection is the company's standard, applied to all six facilities opened in 2025 | [C01 to C03] | Heat rejection to air is the infrastructure class that matters |
| Design PUE of the standard dry design is 1.18 to 1.28 depending on climate | [C04] | Annual overhead is climate-dependent; peak-hour overhead is not published |
| The company states that avoiding evaporation can raise design PUE | [C08] | The energy side of dry cooling is acknowledged; the capacity side is not quantified |
| Campus scale is rising: 169 MW IT on 34 ha in Chandler; a 400 MW supply agreement in Bosque County, Texas; about 600 MW on about 280 acres in Sangamon County, Illinois | [C10, C13, C14] | Site-average heat release is of order 500 to 650 W/m², concentrated on a few percent of the area |
| The high-density offering includes liquid, air and hybrid cooling with zero water consumption | [C16] | Warm-water, chiller-free heat rejection is a relevant future branch |
| No public source gives intake temperature, layout, chiller selection or load at any site | all | Cases must be representative, never replicas |

### 2.2 What the scientific record shows

**Established.** Rise and dispersion of buoyant plumes; lift-off of buoyant releases near the ground and near buildings [S02, S03]; the existence of recirculation in air-cooled condensers and its dependence on wind speed and direction [S05 to S07, S38]; steep growth of dry-cooling power with ambient temperature, which strands compute under a site power limit [S09].

**Recently opened.** Sailor and co-authors made the first field measurements of air temperature downwind of data centers and found mean downwind warming of roughly 0.5 to 1.0 K over five traverses, detectable to 500 m, with a maximum of 2.2 K [S01]. Mesoscale and satellite studies address regional warming [S10, S11]. All of this work looks outward, at neighbors.

**Contradictory or missing.**

1. *No general law links intake rise to heat density, size and wind.* The only multi-parameter study of chiller compounds found in the search fitted a straight line in compound length at one wind speed and stated that the interaction is too complex for a physics-based model [S04]. Extrapolated to a 200 m array, that line gives a 61 K mean rise, which is not physical.
2. *Published magnitudes conflict.* That study implies a 5 K mean rise for a 25 m compound. Field measurements at a utility-scale power-plant condenser usually stayed below 3 °F (1.7 K), with excursions of 4 to 10 °F [S06].
3. *Plume theory and field data conflict.* The published lift-off relation, applied to the conditions of the field study, predicts ground-level warming below 0.001 K for a 36 MW facility where 0.9 K was reported (THEORY, section 9). An independent plume-model attempt reports the same failure: a merged plume gives about 0.004 K against an observed mean of 0.80 K [S08].
4. *The measured warming does not follow heat release.* The 36 MW site and the 169 MW campus produced similar warming at similar wind speed [S01]. Passive mixing would predict warming in proportion to heat per unit width. Five traverses with different seasons, widths and unknown loads cannot settle the point, but they do not support proportionality.
5. *Capacity studies treat ambient temperature as external* [S09].

### 2.3 Candidate problems considered

Ratings: ● strong, ◐ partial, ○ weak. "Validation" means independent public measurements that test the mechanism itself.

| Candidate | Novelty | Consequence | CyrusOne evidence | Validation | Workstation | Informative if refuted | Decision |
|---|---|---|---|---|---|---|---|
| **A. Thermal self-interference of dry campuses** | ● | ● | ● | ◐ | ● | ● | **Selected** |
| B. Compute stranded by hot-weather cooling at fixed site power | ○ framework published in 2026 [S09] | ● | ● | ◐ | ● | ◐ | Rejected as the center; kept as a consequence of A |
| C. Power swings of synchronized AI training and buffering | ◐ very active [S46, S47] | ● | ○ | ○ production traces are private | ● | ◐ | Rejected |
| D. Regime transition from chillers to 45 °C liquid cooling | ○ core result published [S44, S45] | ● | ◐ | ◐ | ● | ○ | Rejected as the center; A changes its answer |
| E. Marginal against average overhead, using open telemetry of a supercomputing center [S48] | ◐ | ◐ | ◐ | ● | ● | ◐ | Rejected: excellent data, but mainly a metrics result |
| F. Water and energy trade-off of heat rejection | ○ crowded; peak water capacity now analyzed [S41] | ● | ● | ◐ | ● | ○ | Rejected |
| G. Warming of neighborhoods by data centers | ○ four 2026 studies [S01, S08, S10, S11] | ● | ● | ◐ | ◐ | ◐ | Rejected: outward problem already occupied |
| H. Heat reuse and exergy limits | ○ thermodynamics established | ◐ | ○ | ◐ | ● | ○ | Rejected |
| I. Thermal ride-through at extreme rack density | ◐ | ● | ○ | ○ transient plant data are private | ● | ◐ | Rejected |

Candidate A is selected because it is the only one in which (i) the governing quantity is currently handled by an unexplained allowance, (ii) published theory, simulation and measurement disagree by more than a factor of three, (iii) a published measurement exists at a named campus of the anchor company, and (iv) every outcome, including a null one, informs design practice.

### 2.4 Feasibility evidence

Pilot computations were run before commitment. They are exploratory and are not used to confirm any hypothesis. Details, code and raw output are in [`feasibility/`](feasibility/FEASIBILITY.md).

**The mechanism is large and has the predicted shape.** Twenty-three coarse large-eddy runs of a chiller compound gave mean intake rises of 3 to 16 K. At every heat density the rise peaked at an intermediate wind speed.

| Heat density | Worst wind speed | Mean rise at worst wind |
|---|---|---|
| 5 kW/m² | 5.2 m/s | 4.6 K |
| 10 kW/m² | 5.9 m/s | 9.3 K |
| 20 kW/m² | 9.3 m/s | 14.4 K |

Between 5 and 20 kW/m² the worst-case rise grew as q^0.82 and the worst wind speed as q^0.42, above the asymptotic 2/3 and 1/3 and falling toward them, as the theory requires for partly side-ventilated compounds. An independent published rule gives 17 K for the densest case where the pilot gives about 14 K.

**Downwind warming saturates.** Raising heat fourfold changed the warming 20 m downwind by a factor between 0.57 and 1.65, depending on wind. In winds up to 5 m/s more heat gave less warming. Wind-tunnel data read from [S02] show the same saturation. This is a candidate explanation for observation 4 of section 2.2.

**Rise saturates with length.** Extending the compound from 64 to 96 m added nothing at 3 m/s and 2 K at 8 m/s. The first closure tried for this effect failed the test and was replaced; three closures are now carried.

**Hot hours are windy hours.** At all nine stations examined, the median wind in the hottest 0.4% of hours exceeds the all-hours median: 5.1 against 2.6 m/s in Phoenix, 4.6 against 4.1 m/s at Dallas Fort Worth. The design hour therefore sits closer to the worst wind than an average hour does.

**The consequence is material.** With public chiller curves, a 5 K rise costs 3.4 to 4.3% of usable IT power at fixed site power. A 2 K rise multiplies the hours above 39 °C by 1.7 in Phoenix, 3.4 in Waco and 5.5 in San Antonio.

**It is computable.** The kernel runs at 88 ns per cell per step on one core, so the full simulation program needs about 560 core-hours.

These runs used short averaging and an idealized layout. Halving the grid spacing in one case changed the mean rise by +16%. Their magnitudes are not results.

---

## 3. Scientific case and engineering significance

### 3.1 Physical meaning

An air-cooled chiller or dry cooler moves about 0.08 kg/s of air per kilowatt of heat at a 12 K air-side rise. At the heat densities of modern chiller compounds, 15 to 25 kW/m² [S04], the plant demands a downward airflow of 1 to 2 m/s averaged over its whole footprint. That air cannot all arrive from the sides. Some must descend through the space where the plant has just discharged hot air. How hot the intake becomes depends on a race between three velocities: the wind, the buoyancy velocity of the discharge u_B = (gβσL)^(1/3), and the fan discharge velocity. For a compound of 20 kW/m² and 60 m length these are all between 3 and 10 m/s. No one of them can be neglected, which is why simple rules fail.

At campus scale the discharge of one building passes over the next. Strong buoyancy lifts it clear. Strong wind bends it down into the building wake. A campus therefore has a wind speed at which it interferes with itself most.

### 3.2 Why it is consequential

* **Capacity at fixed site power.** Public air-cooled chiller curves [S20] give about 2.9 percent more compressor power and 1.2 to 1.8 percent less capacity per kelvin of intake rise near design conditions. At 43 °C ambient, a 5 K rise removes about 3.6 to 4.0 percent of usable IT power at fixed site supply. At 400 MW that is of order 10 MW of IT load. A 1 K rise removes 0.7 to 0.8 percent. The published disagreement in magnitude therefore spans most of the range between negligible and decisive.
* **Chiller-free operation.** Liquid-cooled platforms now accept coolant at up to about 45 °C [S44], and the case for removing chillers rests on ambient temperature staying a few kelvin below the coolant temperature. Self-heating consumes that margin directly. In 2021 to 2025 observations at Dallas Fort Worth, a uniform 2 K rise multiplies the annual hours above 39 °C by 3.6. The same 2 K changes chiller power by 6 percent.
* **Density.** If intake rise saturates with size, campuses can grow. If it does not, there is a maximum heat-rejection density for a dry site, and land becomes a thermal resource.
* **Layout.** Whether plants should be spread out or concentrated depends on which regime holds, and the two regimes give opposite advice.

### 3.3 What is new

1. A closed theory of intake rise that contains the linear, saturated, buoyancy-controlled and momentum-controlled regimes as limits (P1, P2).
2. The worst-wind law: a wind speed of maximum interference that grows as q^(1/3) and a worst-case rise that approaches q^(2/3) from above, with its limits.
3. An explanation, or a demonstrated failure to explain, of why field warming lies between complete lift-off and passive mixing (P3, E15).
4. The result that heat release at the power-limited state is fixed by the electrical supply, which makes the coupled capacity problem explicit and rules out thermal runaway there (P5).
5. The leverage relation between self-heating and chiller-free hours (P6) evaluated on joint wind and temperature records.
6. A consolidation boundary for campus layout (P7).

The existence of recirculation, the existence of a worst wind for some condenser arrays, and the lift-off of buoyant plumes are prior knowledge and are credited as such.

### 3.4 What different outcomes would mean

| Outcome | Meaning |
|---|---|
| Scaling law confirmed and validated | Intake allowance becomes a calculation; a single number per site, the worst-wind rise, replaces case-by-case simulation at concept stage |
| Rise saturates with length and downwind warming saturates with heat | The atmosphere does not limit campus size at practical density; concern shifts to compound design |
| Rise does not saturate | A finite maximum heat-rejection density exists for dry sites; the program reports it with uncertainty |
| Rise is below 1 K for all practical geometries | Current allowances are conservative and strand capacity; also a useful result |
| Large-eddy simulation and measurements cannot be reconciled | The published lift-off relation does not transfer to fragmented low-momentum sources; the program states the validity limit and withholds campus-scale claims |

### 3.5 Scope of conclusions

General: scaling exponents, regime definitions, P5 and P6. Class-specific: closure constants, regime boundaries and capacity losses for arrays inside the simulated ranges of section 5.C. Conditional: every number for a representative campus. Outside scope: any statement about the measured performance, layout or margin of an operating facility.

---

## 4. Hypotheses, estimands and falsifiability

**Primary estimands.** θ̄ is the airflow-weighted mean intake rise of an array, and θ̂ the rise of its most affected unit, both as averages over a stationary 10-minute-equivalent window, in kelvin above the undisturbed upwind temperature at intake height. θ_max is the maximum of θ̄ over wind speed at fixed direction. N_v* is the ventilation number of THEORY section 3 at the worst wind, with h_c set to the intake opening height. δ is the fractional loss of usable IT power at fixed site power, Eq. (14) of THEORY.

Pilot results informed the ranges and the wording of H1, H2, H3 and H4. In particular they exposed the edge-ventilated correction to the 2/3 law, which the first form of the theory lacked. The confirmatory simulations therefore use geometries and random seeds not used in the pilot.

| ID | Statement | Type | Supported if | Contradicted if | Test |
|---|---|---|---|---|---|
| **H1a** | For compounds at practical density (10 to 27 kW/m², Fr_a ≤ 1, N_v* ≥ 5) at fixed geometry and air-side rise, θ_max ∝ q^n with n = 2/3, an intermediate asymptote | theory, tested by simulation | 95% interval of n lies in [0.57, 0.77] | interval excludes [0.57, 0.77] | E08 |
| **H1b** | In the same set, U* ∝ q^p with p = 1/3 | as above | 95% interval of p overlaps 1/3 and has half-width ≤ 0.12 | interval excludes 1/3 | E08 |
| **H1c** | Outside that set the exponent moves as predicted: n > 0.77 for N_v* ≤ 3, and n ≤ 0.35 for Fr_a ≥ 2 | theory | both one-sided 95% bounds hold | either bound fails | E08, E10 |
| **H2** | Mean rise saturates with length; at L = 200 m it is less than 60% of the linear extrapolation from L ≤ 60 m | model-conditioned prediction | ratio's upper 95% bound < 0.6 | lower bound > 0.8 | E09 |
| **H3** | At fixed wind, warming imposed on a downwind building saturates with upstream heat: elasticity e ≤ 0.25 for F** ≥ 0.05 | theory, wind-tunnel test | e ≤ 0.25 in both the digitized measurements and the simulations, within uncertainty | e > 0.5 in either | E04, E13 |
| **H4** | Hot hours are worse than average hours for self-heating because they are windier: Ω = E[θ̄ given T∞ ≥ T99.6]/E[θ̄] > 1.1 | empirical, model-conditioned | lower 95% bound > 1.1 in at least 6 of the 9 study climates | upper bound < 1.0 in at least 5 | E17 |
| **H5** | For compounds at 15 to 25 kW/m² the median δ at T99.6 is at least 2% | scenario-conditioned | lower 90% bound of the median ≥ 2% in at least 2 of 3 anchor cases | upper bound < 1% in all | E18 |
| **H6** | Moving from chillers to a 45 °C chiller-free loop raises the relative sensitivity to self-heating at least fivefold: Γ_L ≥ 5 | derived, evaluated on observations | lower 95% bound of Γ_L ≥ 5 in every climate with at least 10 h/yr above T_b | upper bound < 2 in any such climate | E19 |
| **H7** | A sign change of Δ_net exists: some layouts gain from consolidation and others from dispersion, each by at least 0.5 K | model-conditioned prediction | both signs occur with 90% intervals excluding zero | one sign throughout | E14, E21 |
| **H8** | Exploratory. Which of M1 to M4 (THEORY, section 9) accounts for the field warming? | exploratory | reported as retained and rejected mechanisms, with no confirmatory claim | – | E15 |

**Thresholds.** The 2% level in H5 corresponds to 8 MW at 400 MW, a scale that would change equipment selection. The 0.5 K level in H7 is about one third of the usual upper range of field recirculation at the condenser plant of [S06]. It is comparable with the numerical uncertainty allowed for a 5 K rise in section 8, so H7 rests on paired runs with common settings, whose differences are better resolved than their absolute values. The interval in H1a separates 2/3 from 0, 0.5 and 1. The pilot already gives 0.82 averaged over 5 to 20 kW/m², because its sparser cases are only partly interior-ventilated; H1a is therefore a test of the intermediate asymptote and H1c a test of the departures on both sides of it.

**Statistical treatment.** Simulations are deterministic realizations of a chaotic flow. Their uncertainty is sampling error (batch means), discretization error (grid study) and closure error (alternative subgrid models). These are combined in quadrature. Exponents are estimated by weighted regression of ln θ_max on ln q. No significance test is applied to parameter sweeps as if they were independent experiments. H1a to H7 are seven families; the manuscript reports all of them, whatever the result.

**Non-identifiable cases.** H1b cannot be identified if fewer than three of the seven heat densities show an interior maximum inside the simulated wind range. H3 cannot be generalized beyond building aspect ratios of 1 to 8. H8 cannot be resolved between M1 and M4 if the simulated retention is within a factor of two of the field value for both.

---

## 5. Research components

Common conventions for all components: SI units internally; temperatures in kelvin for thermodynamics and in °C only at interfaces; heat to air and electrical power carried as separate typed quantities; every parameter carries a value, a unit, an evidence class and an uncertainty model.

**Evidence classes.** 1: public statement about a named facility, market or company standard. 2: independent measurement. 3: engineering inference from public climate or equipment data. 4: representative archetype from published research. 5: hypothetical scenario used to test a mechanism.

### 5.A Evidence, system definition and physical accounting

**Purpose.** Fix what is conserved, where boundaries lie, and what is known.

**System boundary.** The control volume contains the IT load, conversion equipment, cooling plant and heat-rejection array. Electricity C enters. Heat leaves as Q_r to the array air and Q_o by other routes (transformers, generators, envelope, exported heat).

    C = P_IT + P_conv + P_cool + P_aux,      C = Q_r + Q_o  (steady state),     χ = Q_r / C.

**Definitions used throughout.**

| Quantity | Definition | Not to be confused with |
|---|---|---|
| P_IT | electrical power entering IT equipment | critical load capacity, nameplate |
| PUE_pk | C/P_IT at an instant | annualized PUE |
| ω | cooling electrical power per unit cooling load, including condenser fans and pumps | COP of the compressor alone |
| T∞ | undisturbed upwind air temperature at intake height | airport temperature at 2 m; the offset is a modeled uncertainty |
| q | heat rate divided by plan area of the array | site-average heat release, 20 to 50 times smaller |
| Usable IT capacity | largest P_IT that satisfies the site power limit and the thermal capacity limit at a stated ambient condition | contracted or reserved power |

**Double-counting rule.** Conversion losses released indoors add to the cooling load; those released in the yard do not, but both count in C. Compressor and condenser-fan power add to Q_r.

**Outputs.** Source registry, context records, unit registry, nomenclature module. **Acceptance:** AC-01 to AC-05.

### 5.B Governing theory

**Purpose.** Provide the relations that every later component tests or uses. The full derivation is in THEORY; the working set is:

    u_B = (gβ σ L)^(1/3),  Λ = u_B/U,  K = U/w_0,  Fr_a = w_0/(gβ ΔT0 φ L)^(1/2),  F** = Λ³/π
    θ/ΔT0 = R(K, Fr_a; Γ)                                                         P1
    dM/dx = w_d + w_l − w_s,   M dθ/dx = w_d (θ_d − θ) − w_l θ,   θ_d = r_d(θ + ΔT0) f(x)   P2
    θ_ji = Q_i/(ρ c_p U R²) · exp(−c F**^m) · D(x/H, F**)                           P3
    Q_r = χ C at the power-limited state                                            P5
    ∂ ln H/∂θ = f(T_b)/S(T_b)                                                       P6

**Validity domain.** Boussinesq for ΔT0 ≤ 16 K; neutral or unstable daytime approach flow; flat terrain; H between 3 and 25 m; L between 20 and 300 m. Outside it the code refuses to extrapolate and returns a typed error.

**Limiting cases.** Zero heat (θ = 0); infinite wind (passive limit); zero wind with one isolated unit (θ → 0); infinite array (interior limit).

**Acceptance:** AC-06, AC-07 (all checks TH-1 to TH-8 pass).

### 5.C High-fidelity simulation of heat-rejection arrays (`ventles`)

**Purpose.** Supply controlled experiments in which one mechanism varies at a time. Published data cannot do this.

**Equations.** Filtered incompressible Boussinesq equations:

    ∂u_i/∂x_i = 0
    ∂u_i/∂t + ∂(u_i u_j)/∂x_j = −∂π/∂x_i + ∂/∂x_j[2 ν_t S_ij] + gβ θ δ_i3 + f_i
    ∂θ/∂t + ∂(u_j θ)/∂x_j = ∂/∂x_j[(ν_t/Pr_t) ∂θ/∂x_j] + s_θ

θ here is the local temperature excess over the undisturbed profile. For runs with a convective boundary layer, a background surface heat flux and capping inversion are added.

**Numerics.**

| Element | Specification |
|---|---|
| Grid | staggered; uniform horizontal spacing Δ; vertical spacing uniform through the units (to 9 m for yards, 26 m for roofs), then stretched |
| Momentum advection | second-order central, conservative form |
| Scalar advection | third-order upwind-biased with Koren limiter |
| Time integration | three-stage Runge–Kutta [S32], Courant number 1.3 |
| Pressure | direct: FFT in x and y, tridiagonal in z, FFTW [S33]; the stages use the pressure gradient of the previous step and one incremental projection closes each step |
| Subgrid model | anisotropic minimum dissipation [S31], constant 0.3 for second-order schemes, eddy viscosity limited at the diffusive stability bound; alternative: Smagorinsky, C_s = 0.13, with Richardson-number correction and wall damping |
| Surface | logarithmic wall model, z0 = 0.03 to 0.5 m |
| Inflow | periodic domain with a fringe zone over the last 20% that restores the logarithmic mean wind plus turbulence from a precomputed neutral surface layer, carried along at the local mean speed, and removes heat |
| Buildings | axis-aligned blocks; oblique wind imposed by rotating the array on a refined grid |
| Units | fan cells with prescribed w_0; casing faces impermeable; heat added in the casing so that air leaving a unit is ΔT0 warmer than air entering it |

**Domain and resolution.** Production grid 1.5 m by 1.0 m: three cells across a discharge strip and a lane of 4.5 m, two over the intake height. The convergence study halves the spacing to 0.75 m and enlarges the domain by factors of 1.5 and 2 in every direction. Upstream fetch, side clearance and lid height are set per campaign and tested in E07.

**Unit representation.** Real chillers are about 2.2 m wide with lanes of 1.1 to 2.6 m [S04, Table 1 and Table 3]. Resolving them over a whole campus is not affordable, so production runs merge adjacent rows into strips of 4.5 m or wider at the same discharge fraction and heat density. Whether this is legitimate is tested, not assumed: a pitch series on a 36 m compound refines the strips from 9 m to 2.25 m on a 0.56 m grid. If the mean rise changes by more than 15% between 4.5 m and 2.25 m, a pitch correction is fitted and its uncertainty is carried into every result.

**Campaigns.**

| Campaign | Geometry | Varied | Runs |
|---|---|---|---|
| C1 compounds | L 16 to 200 m, W 20 to 126 m, lane width 3 to 12 m, yard or roof at 6 to 20 m | q 3 to 30 kW/m², U 1 to 14 m/s, ΔT0 6 to 16 K, wind across or along the lanes | 18 training + 12 held out |
| C2 one-factor lines | fixed base geometry of 63 m by 63 m | q and U (49, 24 at other ΔT0, 12 at a wider lane, 4 without buoyancy), L (13), airflow (4), lanes, intake height, screens and direction (9), mounting (6) | 121 |
| Pitch series | 36 m by 36 m compound | strip width 2.25, 4.5, 9 m at fixed discharge fraction | 3 |
| C3 campus | 1 to 3 roof-mounted blocks in line, spacing S/H 2 to 12 | heat 4 to 32 kW/m², U 4 to 11 m/s | 22 |
| C4 convective boundary layer | single block, 1.2 km high domain on a 15 m grid | the wind and surface heat flux of three field traverses with four mechanism switches | 12 |
| Validation and convergence | V3 (18), V5 (4), V6 (12), E07 (40) | grid, domain, seed, time step, subgrid model | 74 |

C1 uses a scrambled Sobol sequence over heat density, wind speed, length, width, lane width, air-side rise, mounting height and direction, with geometry rounded to the grid. Held-out points come from a separate sequence and are not compared with the model until it is frozen.

**Outputs.** θ(x, y) at intakes, θ̄, θ̂, profiles of M(x) and θ_d(x), fluxes through each control surface, downwind θ at 2 m and at intake height, batch-mean errors.

**Failure modes and response.** Under-resolved lanes: use the grid study to define the minimum lane width reported. Fringe contamination: reject any run with residual inflow θ above 1% of θ̄. Heat closure outside 2%: reject and rerun with a longer sample. Sampling windows are 60 to 130 s of flow after spin-up, which is many turnover times of the lanes; the sampling error comes from the integral time scale of the array mean.

**Acceptance:** AC-08 to AC-13.

### 5.D Environmental and load boundary conditions

**Purpose.** Supply the joint distribution of temperature, wind speed, direction and stability at which self-heating is evaluated.

**Data.** NOAA Global Hourly observations [S19], 2006 to 2025, routine hourly reports, quality flags 1 and 5 only.

| Station | ID | Role |
|---|---|---|
| Phoenix Sky Harbor | 72278023183 | anchor R1 |
| Waco | 72256013959 | anchor R2 |
| Springfield, Illinois | 72439093822 | anchor R3 |
| Dallas Fort Worth, San Antonio, Washington Dulles, Chicago O'Hare, Omaha, Columbus | 72259003927, 72253012921, 72403093738, 72530094846, 72550014942, 72428014821 | transfer climates in documented company markets |

**Processing.** UTC storage; one record per hour, nearest to the hour; wind reduced from anemometer height to array height with a logarithmic profile and site roughness class; calms assigned a uniform distribution below the sensor threshold and propagated as uncertainty; stability from solar elevation, ceiling and wind, mapped to an inverse Obukhov length. Missing hours stay missing. A year enters extreme statistics only if completeness is at least 90% in each of June, July, August and September.

**Design temperatures.** Empirical T99.6 and T_x(20), the 20-year return value from a generalized extreme value fit to annual maxima with profile-likelihood intervals.

**Load.** The central results use steady full load, because intake air responds within minutes and design conditions persist for hours. Part-load cases scale q and airflow together (variable-speed fans) or q alone (fixed fans). No workload trace is attributed to any operator.

**Acceptance:** AC-14 to AC-16.

### 5.E Calibration, identification and validation

**Purpose.** Turn theory and simulation into a predictive model with stated error.

| Parameter set | Status |
|---|---|
| g, c_p, ρ(T, p), κ | fixed |
| Geometry, q, ΔT0, U | inputs |
| Intake layer: c1 to c4 (exchange), c5 (side supply), c6 (sheltering length over lane width), its factor for wind along the lanes, c7 (supply on roofs), edge lengths ℓ_f and ℓ_y, exchange depth ℓ_m (three closures) | calibrated on C1 and C2 training runs; closure chosen on training runs only |
| Wake kernel: c, m, a0, a1 | calibrated on C3; priors centered on the published fit with 30% standard deviation |
| Merging length for pooled buoyancy | calibrated on C3 |
| Chiller curves | fixed from [S20]; rating point varied over the range in [S04] |
| Field retention factor | never calibrated; compared only |

**Method.** Bayesian calibration with Student-t likelihood (4 degrees of freedom) on ln(θ_model/θ_LES), per-run sampling error, and one discrepancy term per campaign. Sampling by an affine-invariant ensemble with 64 walkers, at least 50 autocorrelation times after burn-in, checked against a maximum a posteriori fit and a Laplace approximation. Identifiability by profile likelihood; a parameter whose 95% profile interval spans more than a factor of 5 is fixed at its prior mean and reported as non-identified.

**Separation of evidence.** Calibration uses `ventles` training runs only. Held-out runs, wind-tunnel data, the 2019 compound study, condenser data and field traverses are never used to fit or to choose among closures.

**Acceptance:** AC-17 to AC-20.

### 5.F Coupled mechanisms and controlled comparisons

**Purpose.** Show which processes matter and where.

Matched comparisons change one element and hold all else identical, including total heat, airflow and wind:

| Comparison | Isolates |
|---|---|
| Buoyancy on or off (gβ = 0) | lofting |
| Discharge momentum on or off at equal airflow (φ varied) | jet penetration |
| Intake from sides or from below a raised deck | lateral supply |
| Yard-mounted or roof-mounted | building wake |
| One merged block or m separated blocks at equal heat and airflow | consolidation |
| Fixed intake temperature or recirculating intake | self-coupling |
| Neutral or convective boundary layer | downmixing |

**Baselines.** B0: no self-heating. B1: fixed allowance (1, 2, 3 and 5 K). B2: linear length rule of [S04], Eqs. 2 and 3. B3: merged buoyant plume with Briggs rise. B4: passive wake model (𝓛 = 1). B5: steady RANS with the standard k–ε model in OpenFOAM [S40].

**Plant coupling.** Chiller plant: capacity and energy-input-ratio curves as functions of leaving water and intake temperature. Dry cooler: Q = ε(NTU, C_r) C_min (T_w,in − T_in), counter-crossflow effectiveness, fan power proportional to the cube of speed within 30 to 100% of rated speed. Hybrid plant: dry coolers with trim chillers in series. All three deliver the same cooling load to the same supply temperature within a comparison.

**Acceptance:** AC-21, AC-22.

### 5.G Design space, feasibility limits and layout

**Purpose.** Convert predictions into limits and boundaries, with uncertainty.

**G1. Usable capacity.** For each hour t and case, solve P_IT(t) from THEORY Eq. (13) and the chiller capacity limit. Report the distribution of δ at T99.6, T_x(20) and over the year.

**G2. Chiller-free density limit.** Find the largest q such that

    Pr[ T∞ + θ(q, U, dir) > T_supply − A ] ≤ α,   α ∈ {0, 1, 10, 100 h/yr},   T_supply ∈ {35, 40, 45} °C.

One-dimensional monotone root finding, bracketed over the validity domain; "no limit inside the domain" is an admissible answer.

**G3. Consolidation.** For fixed total heat and fixed site area, choose number of blocks m, block length L, spacing S and orientation ψ to minimize heat-weighted θ at design hours, subject to lane width, intake height and setback bounds. Search: exhaustive enumeration on a discrete grid (at most 2 × 10⁵ layouts per case), so that no solver error enters. Report the Pareto set of land use against capacity loss, and the sign map of Δ_net.

**G4. Robustness.** Repeat G1 to G3 over the posterior and the climate resamples. A recommendation is reported only if it holds in at least 90% of draws.

No layout is a design. All results are conditional on the archetype and require qualified engineering review before any practical use.

**Acceptance:** AC-23 to AC-25.

### 5.H Regimes, limits and discovery

**Purpose.** State the general result.

1. **Regime map** in (Fr_a, K) at fixed geometry class, and in (N_v, Λ) for length effects, with the boundary defined as the locus where two mechanisms contribute equally to ∂ ln θ̄. Boundary uncertainty is drawn as a band.
2. **Scaling collapse.** θ̄/θ_B against Λ for Fr_a ≤ 1, and θ̄/ΔT0 against K for Fr_a ≥ 2. Collapse quality is the ratio of residual to total variance of ln θ̄; residuals are examined against every design variable.
3. **Breakdown.** Locate the lane width, height, stability and direction at which each law fails by more than 30%.
4. **Alternative explanations.** Each apparent law is re-fitted with free exponents, with q replaced by σ/ΔT0, and with the wind-only and geometry-only null models. The law stands only if its predictive error on held-out runs is lower than each alternative.

A fitted correlation is not called a law. The term is used only for exponents that follow from P1 and survive test 4.

**Acceptance:** AC-26, AC-27.

### 5.I Company-grounded cases and transfer

Layouts are synthetic. Published site totals fix only the heat scale and the climate. The cases do not describe the equipment, arrangement, margin or performance of any CyrusOne facility.

| | R1 Sonoran colocation campus | R2 North-central Texas campus | R3 Central Illinois campus |
|---|---|---|---|
| Public anchor | Chandler campus: 169 MW IT, 34 ha [C10] | 400 MW supply agreement, Bosque County [C13] | about 600 MW, about 280 acres, closed-loop cooling [C14] |
| Evidence class of anchor | 2 | 1 | 1 (third-party) |
| Climate | Phoenix | Waco | Springfield |
| Why it is informative | highest temperatures; median wind in the hottest hours is twice the annual median; the only case with field measurements | long hot season with mostly south-southeasterly wind in the hottest hours; a 400 MW supply scale | short hot season; highest total heat; tests whether self-heating matters in a mild climate |
| Site-average heat release | 650 W/m² at an assumed PUE of 1.3 (the assumption made in [S01]) | not derived: site area is not established from a primary source | 530 W/m² if all 600 MW becomes heat on site |
| Unknown | load, layout, equipment, setpoints | IT load, cooling design, layout | final building count, equipment, load |
| Modeled assumptions (class 4 or 5) | compound density 10 to 25 kW/m²; roof or yard mounting; block count 4 to 10; PUE_pk from component curves | same | same |

**Transfer cases.** The six other climates of section 5.D with identical archetypes, and an operator-neutral case at 1 GW.

**Case matrix.** For each case the output table carries the public fact, its class, the boundary condition used, the assumed range, the mechanism tested, the result with interval, and whether the conclusion is general or conditional.

**Acceptance:** AC-28 to AC-30.

---

## 6. Integration

### 6.1 Dependency graph

```mermaid
flowchart LR
  A[5.A Evidence and accounting] --> B[5.B Theory]
  A --> D[5.D Climate and load]
  B --> C[5.C Large-eddy simulation]
  C --> E[5.E Calibration]
  B --> E
  E --> V[8 Independent validation]
  V --> F[5.F Coupling and ablation]
  D --> G[5.G Capacity, limits, layout]
  F --> G
  E --> H[5.H Regimes and laws]
  G --> I[5.I Representative cases]
  H --> I
  V -. restricts claims .-> H
  V -. restricts claims .-> I
```

### 6.2 Quantities exchanged

| From | To | Quantity | Unit |
|---|---|---|---|
| 5.D | 5.G | T∞, U, direction, 1/L_O by hour | K, m/s, deg, 1/m |
| 5.C | 5.E | θ̄, θ̂, θ(x), M(x), batch error | K, m²/s |
| 5.E | 5.G, 5.H | posterior samples of closure constants | mixed |
| 5.G | 5.G | Q_r = χC (explicit, no iteration at the power limit) | W |
| 5.G | 5.I | δ, H(T_b), q_max, Δ_net | –, h/yr, W/m², K |

### 6.3 Why every module is necessary

Theory without simulation cannot fix constants. Simulation without theory cannot generalize beyond its cases. Without wind-tunnel and field data the simulations are unverified. Without climate records the design relevance of a worst wind is unknown. Without the plant model a temperature rise has no engineering meaning. No electrical network model, market model, workload scheduler or room-scale airflow model is included, because none is needed to answer the question.

### 6.4 Uncertainty flow

One joint sample index runs through closure posterior, model discrepancy, plant parameters, archetype parameters and climate year. All comparisons between alternatives use the same index, so differences are paired.

---

## 7. Data architecture and provenance

**Storage tiers.** `data/raw` (immutable, checksummed, not redistributed unless licensed), `data/interim`, `data/processed` (Parquet), `results/` (Parquet and JSON with manifest), `sources/` (registry and context). Large simulation fields are reduced to profiles, slices and statistics before storage.

**Canonical records.** Defined as JSON Schema in [`docs/specs/schemas.json`](docs/specs/schemas.json): `source_record`, `context_record`, `parameter`, `archetype`, `climate_hour`, `les_case`, `les_result`, `benchmark_point`, `calibration_result`, `prediction`, `experiment`, `result_manifest`.

**Rules.**

* Every parameter record has `value`, `unit`, `evidence_class`, `source_id` and `uncertainty`.
* Origin is one of: measurement, company-reported aggregate, published simulation, published specification, digitized value, inference, assumption, new simulation, model prediction, derived.
* These pairs are never merged: IT and site power; thermal and electrical power; array and site heat density; airport and intake temperature; mean and most-affected rise; instantaneous and annualized PUE.
* Timestamps are UTC with a separate IANA zone; power averages over an hour are stored as energy divided by time.
* Averages of nonlinear metrics are computed from hourly values and never from averaged inputs.
* Digitized points carry pixel coordinates, axis calibration points, and a standard uncertainty from three independent passes.
* Each result file is accompanied by a manifest with input checksums, code version, parameter file, seed and platform. A changed input invalidates every downstream artifact through the workflow engine.
* Rejection: failed quality flag, out-of-range physical value, missing unit, or unregistered source.

**Acceptance:** AC-31 to AC-33.

---

## 8. Verification, validation and benchmarking

Two questions are kept apart: are the equations solved correctly (verification), and are they the right equations (validation).

### 8.1 Ladder

| Level | Test | Reference | Quantity | Status | Acceptance |
|---|---|---|---|---|---|
| **1 Mathematical** | V0a energy and mass closure in every run | exact | heat leaving the domain over heat added | verification | 1.00 ± 0.02 over the averaging window |
| | V0b theory identities | THEORY, section 10 | TH-1 to TH-8 | verification | all pass |
| **2 Numerical** | V0c Taylor–Green vortex; manufactured scalar solution | analytical | order of accuracy | verification | ≥ 1.8 momentum, ≥ 1.8 scalar in smooth regions |
| | V0d neutral surface layer | logarithmic law | dimensionless shear, 3Δ to 0.2 of domain height | verification | within 15% of 1 |
| | V0e grid, domain, averaging, Courant number | self-convergence [S29] | θ̄, θ̂, downwind θ | verification | grid convergence index ≤ 10% for θ̄, ≤ 15% for θ̂ |
| | V0f cross-code | OpenFOAM LES [S40], two cases | θ̄ | verification | within 15% or within combined uncertainty |
| **3 Component** | V1 plume in still air | [S16], [S17] | centerline exponents −1/3 (velocity), −5/3 (buoyancy) for a round source | validation | within 10% of the exponents |
| | V2 bent-over plume | [S14], [S15], [S18] | 2/3 rise exponent; rise coefficient | validation | exponent 0.67 ± 0.07; coefficient within 20% |
| | V8 chiller model | [S04] Table 3 | input power of six selections at 40 °C ambient | validation | all six inside the model's 90% parameter band |
| **4 Independent experiment** | **V3 buoyant release into a building wake** | Hall and Waters data in [S02], Fig. 4.1 | normalized concentration at 3 distances, 8 values of F**, 2 roughnesses | **primary validation of lofting** | FAC2 ≥ 0.7; mean log bias within ±0.26 (30%); predicted Λ* inside the measured bracket |
| | V6 condenser wind tunnel, neutral | [S05], Fig. 23 | total re-entrainment against wind speed, by direction | validation of capture without buoyancy | rank order of directions correct; FAC2 ≥ 0.6 |
| **5 Subsystem** | V5 chiller compounds | [S04], Eq. 2 and Table 3 | mean rise at 10 m/s against length | independent simulation | median ratio within 0.67 to 1.5 for L between 25 and 60 m; stated as code comparison, not truth |
| **6 Integrated** | V6b condenser field range | [S06] | magnitude of recirculation for the plant's geometry | bound | 80% of predicted hours between 0 and 3 °F, excursions reaching 4 to 10 °F |
| | **V7 field traverses** | [S01], Table 1, five traverses | mean downwind minus upwind air temperature | **field check** | FAC2 ≥ 0.5 and mean bias within ±50%; otherwise campus-scale absolute claims are withheld |
| **7 Transfer** | held-out `ventles` runs; roof against yard; oblique wind | this program | θ̄, θ̂ | prediction | see 8.3 |
| **8 Uncertainty** | coverage of 90% intervals on held-out runs | this program | empirical coverage | calibration | 82% to 97% |
| **9 Relevance** | context audit | [C01] to [C16] | wording against source | audit | no statement exceeds its record |

### 8.2 The central benchmark

The Hall and Waters measurements are the most direct public test of the mechanism: buoyant gas released from the faces or roof of a block in a simulated atmospheric boundary layer, with F** from 10⁻⁴ to 0.3. The report reproduces up to 48 conditions in one figure. It is digitized in three independent passes with axis calibration on six grid intersections; the estimated reading uncertainty is 10 to 15% of value and is carried in the likelihood ratio, not removed.

A hand reading of the near-field series, made for the pilot, already shows the predicted structure. The wind-scaled response peaks at F** ≈ 0.004 (Λ ≈ 0.23, bracket 0.15 to 0.32), against 0.28 from the published fit. At fixed wind the implied warming stops rising with heat above F** ≈ 0.03. These readings are superseded by the documented digitization in E04.

### 8.3 Performance measures

For predictions P and references O: FAC2, the fraction with 0.5 ≤ P/O ≤ 2; fractional bias FB; geometric mean bias; normalized mean square error [S27]; and root-mean-square error in kelvin. Reduced-order acceptance on held-out runs: RMSE of θ̄ ≤ 1.0 K or 20% of the mean, whichever is larger; FAC2 ≥ 0.9; |FB| ≤ 0.15; and RMSE at most 70% of the best of baselines B1 to B4.

Point values below 0.3 K are excluded from ratio measures and scored by absolute error, because ratios of near-zero temperatures carry no information.

### 8.4 What the benchmarks do not establish

No public measurement of condenser intake temperature inside a data center campus was found. V7 tests the plume near the ground downwind of a campus, not the intake. V5 is another simulation. V6b is a range from an abstract. If V3 passes and V7 fails, claims about single arrays stand and campus-to-campus magnitudes are reported as bounds between the passive and lofted limits.

**Acceptance:** AC-34 to AC-39.

---

## 9. Statistics, sensitivity and uncertainty

### 9.1 Sources of uncertainty

| Source | Representation | Propagation |
|---|---|---|
| Turbulent sampling | batch means, ≥ 12 batches longer than 3 integral times | likelihood |
| Discretization | grid convergence index as a one-sided relative term | added in quadrature |
| Subgrid closure | two models on 12 runs | log-normal factor |
| Closure constants | posterior | joint sampling |
| Reduced-order discrepancy | Gaussian process on ln(θ_LES/θ_model), Matérn 5/2, inputs of design C1 | predictive distribution |
| Component curves | rating COP 3.1 to 4.6 at 40 °C, the span of the six selections in [S04]; curve-shape factor ±10% on slope | uniform; joint |
| Archetype | bounds, not probabilities, for lane width, density, mounting, block count | nested outer loop; reported as envelopes |
| Weather year | stationary bootstrap [S30] over whole years for extremes and over 5-day mean blocks for hourly statistics | paired across alternatives |
| Airport to site offset | temperature ±1 K, wind factor 0.7 to 1.2 | uniform |
| Private operating information | not assigned a distribution; shown as scenario bounds | envelope |

### 9.2 Sensitivity

Morris screening on all inputs (20 trajectories), then Sobol first-order and total indices with N = 2,048 base samples on the reduced-order model for the inputs whose Morris mean exceeds 5% of the largest [S34]. Outputs: θ̄ at design hours, δ, q_max, Δ_net. Temperature and wind enter as one grouped input drawn from the joint record, which preserves their dependence. Index intervals come from 1,000 bootstrap resamples. Structural sensitivity compares the two-closure variants of P4, both subgrid models, and neutral against convective approach flow.

### 9.3 Inference rules

* Estimates with 95% intervals are reported for all hypotheses. The decision rules of section 4 are applied once, after the reduced-order model is frozen.
* Time steps, hours and swept parameters are never counted as independent samples of physics.
* Extremes use the block-bootstrap distribution of annual values.
* Extrapolation guard: predictions outside the convex hull of C1 in the transformed inputs are flagged and excluded from headline results.
* Learned components are limited to the discrepancy Gaussian process. It must reduce held-out RMSE by at least 10% to be kept.

**Acceptance:** AC-40 to AC-43.

---

## 10. Computational experiments

Full definitions with inputs, controls, methods, prerequisites, outputs and interpretation are in [`EXPERIMENT_REGISTER.yaml`](docs/specs/EXPERIMENT_REGISTER.yaml).

| ID | Question | Hypothesis | Output |
|---|---|---|---|
| E01 | Is the solver correct and of the stated order? | – | Table S1 |
| E02 | Does the neutral approach flow follow the logarithmic law? | – | Fig. S1 |
| E03 | Are plume exponents recovered in still air and crossflow? | – | Fig. S2 |
| E04 | Does simulation reproduce wind-tunnel lofting in a building wake? | H3 | Fig. 2 |
| E05 | Do two codes and the 2019 compound study agree? | – | Fig. S3 |
| E06 | Is wind-only capture right for the condenser wind tunnel? | – | Fig. S4 |
| E07 | Are results converged in grid, domain, sample and time step? | – | Table S2 |
| E08 | Do θ_max and U* follow the predicted powers of q? | H1a, H1b, H1c | Fig. 3 |
| E09 | Does rise saturate with length, and which exchange depth holds? | H2 | Fig. 4 |
| E10 | When does discharge momentum take control? | H1c | Fig. 3 |
| E11 | How do lanes, intake height, screens and direction change the constants? | – | Fig. S5 |
| E12 | Yard or roof: what does the building wake add? | – | Fig. S6 |
| E13 | How does downwind warming respond to heat at fixed wind? | H3 | Fig. 5 |
| E14 | Do block influences add linearly or by pooled buoyancy? | H7 | Fig. 5 |
| E15 | What holds heat near the ground in the field data? | H8 | Fig. 6 |
| E16 | How well does the reduced-order model predict unseen cases, and which terms matter? | – | Fig. 7, Table 2 |
| E17 | Are hot hours also high-interference hours? | H4 | Fig. 8 |
| E18 | How much IT capacity is lost at fixed site power? | H5 | Fig. 9, Table 3 |
| E19 | How does self-heating move the chiller-free limit? | H6 | Fig. 10 |
| E20 | What drives the uncertainty? | – | Fig. S7 |
| E21 | When should plants be consolidated? | H7 | Fig. 11 |
| E22 | Do results transfer, and do negative controls stay null? | all | Table S3 |

**Order of evidence.** E08 to E14 cannot be interpreted until E01 to E07 pass. E17 to E21 cannot be interpreted until E16 passes. E15 and V7 limit the wording of E18 to E21.

**Negative controls.** (i) gβ = 0 must remove the 2/3 exponent. (ii) Shuffling wind speeds within month must remove the hot-hour effect in E17. (iii) An isolated unit in open terrain at zero wind must give θ below 0.3 K. (iv) Replacing q by a label permuted across C1 runs must destroy the collapse.

**Tests of an apparent threshold.** Any threshold or sign change is re-estimated with the second subgrid model, with the finer grid on the bracketing runs, with both superposition closures, and with the posterior. It is reported only with the resulting interval.

---

## 11. Software architecture

### 11.1 Packages

| | `ventles` | `drywake` |
|---|---|---|
| Scientific purpose | controlled numerical experiments on heat-rejection arrays | prediction, capacity and limits |
| Independent use | any low-momentum buoyant source array: condensers, heat pumps, air-capture contactors, roof vents | concept design studies, climate screening, teaching |
| Core | C99 kernel, FFTW, thin Python layer | pure Python, NumPy, SciPy |
| Depends on the other | no | no; it reads `ventles` results through the data contract |

Two packages are justified because each has users who do not need the other, and because the compiled dependency should not burden the predictive package.

### 11.2 Repository

```
dry-campus/
├── RESEARCH_MANUAL.md
├── CITATION.cff  LICENSE  CHANGELOG.md  README.md  environment.lock.yml
├── packages/
│   ├── ventles/
│   │   ├── pyproject.toml
│   │   ├── src/ventles/{case.py, geometry.py, run.py, stats.py, io.py}
│   │   ├── csrc/{kernel.c, pressure.c, sgs.c, scalar.c, sources.c, kernel.h}
│   │   └── tests/{test_order.py, test_loglaw.py, test_heat_closure.py, test_masks.py}
│   └── drywake/
│       ├── pyproject.toml
│       ├── src/drywake/
│       │   ├── units.py  types.py  errors.py
│       │   ├── groups.py        # u_B, Λ, K, Fr_a, F**
│       │   ├── intake.py        # intake-layer model, P2
│       │   ├── wake.py          # wake kernel and superposition, P3, P4
│       │   ├── campus.py        # block layout, upwind-to-downwind solution
│       │   ├── climate.py       # observation reader, height transfer, extremes
│       │   ├── plant.py         # chiller, dry cooler, hybrid
│       │   ├── capacity.py      # P5, usable IT power
│       │   ├── limits.py        # chiller-free density limit, consolidation map
│       │   ├── calibrate.py     # posterior, identifiability
│       │   ├── discrepancy.py   # Gaussian process term
│       │   └── cli.py
│       └── tests/
├── analysis/{e01.py … e22.py, figures/, tables/}
├── sources/  data/  results/  feasibility/
├── docs/{specs/, guides/, validation/, api/}
├── paper/{main/, si/, industry/}
└── workflow/Snakefile
```

### 11.3 Public interfaces

```python
@dataclass(frozen=True)
class Array:
    length_m: float; width_m: float; height_m: float
    heat_w: float; air_rise_k: float
    discharge_fraction: float; intake_height_m: float
    lane_width_m: float; mounting: Literal["yard", "roof"]

@dataclass(frozen=True)
class Ambient:
    temperature_k: float; wind_m_s: float; direction_deg: float
    pressure_pa: float; inv_obukhov_1_m: float; roughness_m: float

@dataclass(frozen=True)
class IntakeRise:
    mean_k: float; worst_k: float; std_k: float
    regime: Literal["edge", "interior-buoyant", "interior-momentum", "passive"]
    extrapolated: bool

def intake_rise(a: Array, amb: Ambient, closure: Closure) -> IntakeRise: ...
def wake_rise(src: Array, amb: Ambient, x_m: float, y_m: float, closure: Closure) -> float: ...
def campus_rise(c: Campus, amb: Ambient, closure: Closure,
                superposition: Literal["linear", "pooled"] = "pooled") -> NDArray: ...
def worst_wind(a: Array, amb: Ambient, closure: Closure) -> tuple[float, float]: ...
def usable_it_power(site: Site, plant: Plant, t_intake_k: float) -> CapacityResult: ...
def chiller_free_density(spec: DryPlant, climate: Climate, layout: LayoutClass,
                         hours_allowed: float) -> DensityLimit: ...

class CoolingPlant(Protocol):
    def power_w(self, load_w: float, t_intake_k: float) -> float: ...
    def capacity_w(self, t_intake_k: float) -> float: ...
```

`ventles.run(case: Case, out: Path, threads: int, seed: int) -> Result` writes one Parquet file of statistics and one manifest. Cases are TOML files validated against `les_case`.

**Command line.** `drywake rise`, `drywake worst-wind`, `drywake capacity`, `drywake limit`, `drywake validate`; `ventles run`, `ventles verify`.

**Policies.** Exceptions `DomainError`, `UnitError`, `ProvenanceError`, `ConvergenceError`. Single precision in the kernel, double in statistics and pressure coefficients; a double-precision build is compared on two cases. One seed per case, recorded. Results are bitwise reproducible at fixed thread count and platform, and statistically reproducible otherwise. Semantic versioning; the closure posterior is a versioned data file with its own identifier.

**Extension points.** `CoolingPlant` protocol; closure objects; superposition strategies; subgrid model registry; climate readers. Each has at least two implementations in the core program.

---

## 12. Software engineering standards

`pyproject.toml` metadata; Python 3.11 to 3.13; C99 with GCC or Clang; wheels through cibuildwheel; `ruff`, `mypy --strict` on public modules; continuous integration on Linux and macOS with a clean-environment install test. License: BSD-3-Clause for `drywake`. `ventles` source is BSD-3-Clause; binaries that link FFTW are distributed under GPL-2.0-or-later terms, and a build option uses a permissively licensed FFT.

**Tests that must exist and pass.**

| Area | Test |
|---|---|
| Units | round trip of every engineering unit; rejection of a kW passed as W |
| Conservation | heat closure in kernel; C = Q_r + Q_o in every plant; no double counting of indoor losses |
| Kernel | order of accuracy; divergence below 1e−5 U/Δ; no flow through solids; θ bounds without sources |
| Theory | TH-1 to TH-8; limits of the intake model; monotonic decrease of 𝓛D |
| Plant | second-law bound on COP at every curve point; capacity and power monotonic in intake temperature inside the curve range; error outside 12.7 to 51.7 °C |
| Capacity | explicit solution equals fixed-point iteration to 1e−10; δ = 0 at θ = 0 |
| Climate | UTC conversion across daylight saving; calms; flag filtering; no use of future data in design temperatures for a stated year |
| Statistics | bootstrap coverage on synthetic series; Sobol indices on the Ishigami function |
| Regression | published result tables reproduced from manifests |

---

## 13. Documentation and reproducibility

**Documentation set.** Overview; theory; installation; quick start with a small verification case that is labeled as such; guides for one array, one campus and one climate; model validity and limits; validation report; data dictionary; experiment workflow; extension guide; citation.

**Workflow (Snakemake).** Targets: `sources`, `data`, `verify`, `les`, `calibrate`, `validate`, `experiments`, `uncertainty`, `figures`, `paper`, `release`. Two modes: `--config mode=check` runs coarse cases and unit tests and stamps every output "verification only"; `mode=full` produces the evidence. Precomputed `ventles` statistics are archived, so the full analysis can be regenerated without repeating simulations, and the simulations can be repeated from the case files.

**Acceptance:** AC-44 to AC-48.

---

## 14. Figures and tables

All figures are produced by scripts in `analysis/figures` from result files, as PDF and SVG, with colorblind-safe palettes, stated interval type and SI units.

| Item | Question | Content | Claim |
|---|---|---|---|
| Fig. 1 | What is the mechanism? | labeled schematic: intake layer, discharge, plume, wake capture; the three velocities; no depiction of a real site | – |
| Fig. 2 | Is lofting right? | (a) normalized concentration against F**, measured and simulated, 3 distances; (b) wind-scaled response with Λ* interval | CL1 |
| Fig. 3 | Is there a worst-wind law? | (a) θ̄ against U for seven q; (b) collapse θ̄/θ_B against Λ; (c) exponent against Fr_a | CL2 |
| Fig. 4 | Does size saturate the rise? | (a) θ̄ against L with linear rule and intake model; (b) θ(x) profiles | CL3 |
| Fig. 5 | Does heat upwind keep warming downwind? | (a) downwind θ against F** at fixed U; (b) superposition error | CL4 |
| Fig. 6 | Why does the field see 0.5 to 1 K? | measured traverses against passive, lofted and simulated values, by mechanism | CL5 |
| Fig. 7 | Can it be predicted cheaply? | held-out parity plot, coverage, ablation bars, baselines B1 to B5 | CL6 |
| Fig. 8 | Do climate and worst wind coincide? | joint density of U and T∞ with U* bands, nine climates | CL7 |
| Fig. 9 | What does it cost? | distribution of δ for R1 to R3, with public and assumed inputs marked | CL8 |
| Fig. 10 | What does it do to chiller-free cooling? | hours above T_b against θ; q_max against supply temperature | CL9 |
| Fig. 11 | Spread or concentrate? | sign map of Δ_net with uncertainty band | CL10 |
| Table 1 | regimes and scaling relations with validity ranges | | CL2, CL3 |
| Table 2 | validation scores at every level, including failures | | all |
| Table 3 | case matrix: public facts, assumptions, results | | CL8, CL9 |

---

## 15. Manuscripts

### 15.1 Main manuscript (required)

**Working title.** What a dry-cooled data center campus breathes: scaling laws for thermal self-interference in heat rejection to air.

**Question, gap, contribution.** As sections 1.2, 2.2 and 3.3.

**Structure.** Abstract; introduction; theory; simulation and validation; scaling and saturation; interaction between buildings; confrontation with field data; consequences for capacity and chiller-free cooling; representative campuses; discussion with limits; methods; availability statements; references.

**Supplement.** Derivations; solver verification; grid and closure studies; digitization record; full validation tables; prior and posterior; sensitivity; all cases; all hypotheses with outcome.

**Venue class.** Interdisciplinary engineering or energy journals, for example Nature Communications, Joule or Applied Energy; heat-transfer or wind-engineering journals if the result is mainly physical. Venue rules, including all required declarations, are read and met at submission.

**Claim and evidence matrix.**

| Claim (to be worded by the evidence) | Theory | Experiments | Independent benchmark | Uncertainty and robustness | Display |
|---|---|---|---|---|---|
| CL1 Simulation reproduces lofting from building wakes | P3 | E04 | V3 | digitization error, two closures | Fig. 2 |
| CL2 Worst-wind rise and speed follow stated powers of q | P1 | E08, E10 | V2, V3 | free-exponent refit, gβ = 0 control | Fig. 3 |
| CL3 Rise saturates with array length | P2 | E09 | V5 for L ≤ 60 m | lane width, subgrid model | Fig. 4 |
| CL4 Downwind warming saturates with heat | P3, P4 | E13, E14 | V3 | superposition closure | Fig. 5 |
| CL5 Mechanism of field retention | section 9 of THEORY | E15 | V7 | load and wind uncertainty | Fig. 6 |
| CL6 Reduced-order model predicts unseen arrays | P1 to P4 | E16 | held-out, V5, V6 | coverage, ablation | Fig. 7 |
| CL7 Hot hours favor self-heating | P1 | E17 | observations | shuffled-wind control | Fig. 8 |
| CL8 Capacity loss for representative campuses | P5 | E18 | V8 for the component | archetype envelope | Fig. 9 |
| CL9 Shift of the chiller-free limit | P6 | E19 | observations | climate bootstrap | Fig. 10 |
| CL10 Consolidation boundary | P7 | E14, E21 | none; model-conditioned | 90% sign stability | Fig. 11 |

### 15.2 Second manuscript (conditional)

A software and dataset article describing `ventles`, the simulation archive and the validation suite. It is written only if the archive supports use beyond this study, shown by at least one application to a non-data-center array.

### 15.3 Acceptance

Every number in the text resolves to a result file through a generated value table; every reference is confirmed against a bibliographic service and, for each claim taken from it, against its text; the LaTeX source compiles without errors; negative results appear in the main text (AC-49 to AC-52).

---

## 16. Industry-facing outputs

All are derived from the validated results, state their uncertainty, and say that the work is independent of CyrusOne.

| Output | Content | Limits |
|---|---|---|
| Technical report | problem, method, validation table including failures, regime map, worst-wind formula with range, R1 to R3 results | no site-specific savings |
| Applicability assessment | when the model can inform concept-stage intake allowance, compound spacing, and choice of supply temperature; what must be checked by site CFD, manufacturer data and measurement; qualified review | not a design basis |
| Executive technical summary | one page: what sets intake temperature, how large it is, what remains unknown | no commercial claims |
| Research summary and outreach draft | one-page summary; a short letter to an engineering research contact, prepared for the researcher to send | contact roles verified from public pages; nothing is sent |
| Dissemination scan | current scope and rules of relevant forums (ASHRAE technical committees and conferences, IEEE ITherm, Open Compute Project, ASME InterPACK) | no submission status implied |

**Acceptance:** AC-53, AC-54.

---

## 17. Software release and archiving

Each package release contains source archive, source distribution, wheels, `CITATION.cff`, license and third-party notices, changelog, validation report, checksums (SHA-256), and Zenodo metadata (`.zenodo.json`) with keywords, related identifiers and version. The simulation archive (case files, statistics, manifests) is deposited as a separate dataset because it has independent value. DOIs are recorded only after a deposit exists. Digitized values from S02 and S05 are released with attribution; company documents are cited and not redistributed.

**Acceptance:** AC-55 to AC-57.

---

## 18. Computational resources

**Measured basis.** The pilot kernel advances 0.69 million cells at 88 ns per cell per step on one core (three-stage time integration, four pressure solves per step), using 82 MB, about 120 bytes per cell. A 3.7-million-cell run that shared the machine for part of its duration cost roughly 130 ns per cell per step, so the core-hours below may rise by up to half on a machine with limited memory bandwidth.

| Campaign | Cells per run | Steps per run | Core-hours per run | Runs | Core-hours |
|---|---|---|---|---|---|
| C1 compounds, Δ = 1.5 m | 5 million | 7,500 | 0.9 | 120 | 110 |
| C2 lines, Δ = 1.5 m | 5 million | 7,500 | 0.9 | 160 | 147 |
| Grid study, Δ = 1.0 and 2.25 m | 17 and 1.5 million | 11,000 and 5,000 | 4.6 and 0.2 | 12 each | 57 |
| Pitch series, Δ = 0.55 m | 21 million | 15,000 | 7.7 | 4 | 31 |
| C3 campus, Δ = 3 m | 10 million | 7,500 | 1.8 | 40 | 73 |
| C4 convective layer, Δ = 10 m | 9 million | 6,000 | 1.3 | 20 | 26 |
| V1 to V6 validation | 2 to 10 million | 7,500 | 1.0 | 45 | 45 |
| **Total with 15% reruns** | | | | | **about 560** |

Peak memory is 1.2 GB per production run and 2.5 GB for the pitch series. Stored statistics are below 10 GB. Complexity per step is O(N log N) from the transforms; the reduced-order model evaluates one campus hour in under 1 ms, so 20 years by 9 climates by 2,000 posterior draws are run on a tabulated response surface.

**Essential and optional work.** Essential: V0 to V8, C1 to C4, E01 to E22. Optional refinement: resolved coil geometry, terrain, larger compounds at 0.55 m.

**Consequences of reduced fidelity.** Coils and fans are represented by jumps in heat and momentum, so fan-performance loss in crosswind is not predicted; θ is therefore a lower bound on the wind penalty of a real plant. Units are not swirl-resolved. Radiation and solar heating of the roof are omitted and bounded separately (roof sensible flux of 200 to 400 W/m² against array flux above 3,000 W/m²).

**Fallbacks.** If FFTW is unavailable: PocketFFT. If the conda OpenFOAM build fails: the distribution package. If a run exceeds memory: a narrower lateral domain, checked against the full width on one case, or a coarser grid with the wider discretization uncertainty that E07 assigns to it.

**Acceptance:** AC-58, AC-59.

---

## 19. Failure modes and responses

| Failure | Detection | Response |
|---|---|---|
| Wind-tunnel benchmark not reproduced | V3 below threshold | examine source momentum and inflow turbulence; then second closure and finer grid; if still failing, restrict claims to arrays without building wake |
| Field traverses not reproduced | V7 below threshold | report the discrepancy as a result; withhold absolute campus magnitudes; give passive and lofted bounds |
| No interior worst wind for some geometries | E08 | map where the maximum exists; H1b reported as non-identified there |
| Exponent differs from 2/3 | E08 interval | report the measured exponent; test mixed control through Fr_a |
| Merged strips do not represent real units | pitch series | fit a pitch correction, or restrict claims to the resolved pitch |
| Lane-scale flow unresolved | V0e | raise minimum lane width; state the limit |
| Closure constants non-identifiable | profile likelihood | fix at prior, widen discrepancy, drop the term if ablation shows no loss |
| Gaussian process extrapolates | hull test | exclude from headline results |
| Intake rise too uncertain to separate alternatives | overlap of 90% intervals | present the decision as undetermined and name the measurement that would resolve it |
| Company facts insufficient for a case | context audit | widen scenario bounds or drop the case |
| Company plans change | context audit at release | update the record and its date; results do not depend on the plan |
| Site electrical and thermal boundaries inconsistent in a source | accounting check | exclude the quantity |
| Capacity result dominated by component curve | Sobol index above 0.5 | report as component-limited |
| Layout optimum exploits a missing constraint | check of the enumerated optimum against setback, access and intake bounds | add the constraint and rerun |
| Source or dependency disappears | access test | archived copy where licensed; otherwise alternative in the registry |
| Safety, licensing or intellectual-property limit | review | omit the item and state the effect on claims |

A contradicted hypothesis is a result. Thresholds are not relaxed after results are seen; any change to the design is listed with its reason in `docs/specs/DESIGN_CHANGES.md` and in the supplement.

---

## 20. Acceptance criteria

| ID | Criterion |
|---|---|
| AC-01 | Every essential source has a passed access test and a stated reading depth |
| AC-02 | Every context record names date, scope, evidence class and what it does not establish |
| AC-03 | C = Q_r + Q_o closes to 1e−9 relative in every plant calculation |
| AC-04 | No indoor or yard loss is counted twice (unit test) |
| AC-05 | Every quantity in public interfaces carries a unit |
| AC-06 | TH-1 to TH-8 pass |
| AC-07 | Out-of-domain input raises `DomainError` |
| AC-08 | Heat closure 1.00 ± 0.02 in every retained run |
| AC-09 | Order of accuracy ≥ 1.8 |
| AC-10 | Grid convergence index ≤ 10% (θ̄) and ≤ 15% (θ̂) on 12 runs |
| AC-11 | Sampling error of θ̄ ≤ 3% |
| AC-12 | Logarithmic-law error ≤ 15% |
| AC-13 | Cross-code agreement within 15% or combined uncertainty; pitch series run and its effect carried into results |
| AC-14 | At least 18 of 20 years meet completeness for each anchor climate |
| AC-15 | Extremes carry 95% intervals |
| AC-16 | Joint wind and temperature dependence preserved (rank correlation error ≤ 0.02) |
| AC-17 | Effective sample size ≥ 1,000 per constant; split chains agree |
| AC-18 | Identifiability reported for every constant |
| AC-19 | Held-out data unopened until model freeze, shown by manifest order |
| AC-20 | No benchmark of section 8 used in fitting |
| AC-21 | Each comparison has equal heat, airflow and cooling service |
| AC-22 | Each retained model term raises held-out RMSE by ≥ 5% when removed |
| AC-23 | Explicit capacity solution matches iteration to 1e−10 |
| AC-24 | Layout search is exhaustive on its grid |
| AC-25 | Recommendations hold in ≥ 90% of draws |
| AC-26 | Scaling collapse explains ≥ 90% of the variance of ln θ̄ on held-out runs, or the shortfall is reported |
| AC-27 | Each law beats its three alternatives on held-out error |
| AC-28 | Every case input shows its evidence class |
| AC-29 | No sentence attributes a modeled value to an operating facility |
| AC-30 | General, class-specific and conditional conclusions are labeled |
| AC-31 | All records validate against schema |
| AC-32 | All raw files match checksums |
| AC-33 | Changing one input invalidates exactly its descendants |
| AC-34 | V3 thresholds met, or claims restricted as stated |
| AC-35 | V6 thresholds met, or stated as failed |
| AC-36 | V5 comparison reported with its status as code comparison |
| AC-37 | V7 scores reported for all five traverses |
| AC-38 | V8 inside the 90% band |
| AC-39 | All validation failures appear in Table 2 |
| AC-40 | Interval coverage 82% to 97% |
| AC-41 | Sobol index half-width ≤ 0.05 |
| AC-42 | Structural alternatives reported for each headline number |
| AC-43 | Prespecified decisions recorded for H1a to H7 |
| AC-44 | Clean-environment install on two platforms |
| AC-45 | All tests in section 12 pass |
| AC-46 | `mode=full` regenerates every figure and table from archived statistics |
| AC-47 | Check mode output is stamped and unusable in the manuscript build |
| AC-48 | Documentation examples execute in continuous integration |
| AC-49 | Every manuscript number resolves to a result file |
| AC-50 | Every reference verified |
| AC-51 | Manuscript and supplement compile without errors |
| AC-52 | All hypotheses reported, whatever the outcome |
| AC-53 | Industry documents contain no claim absent from the manuscript |
| AC-54 | Independence statement present; no implied endorsement |
| AC-55 | Release archives install and pass tests |
| AC-56 | Metadata validates; no unregistered DOI appears |
| AC-57 | License compatibility reviewed for every dependency and dataset |
| AC-58 | Essential computations complete within 900 core-hours and 8 GB of memory |
| AC-59 | No proprietary software or data required |

---

## 21. Extensions

Each extension is a separate scientific question that uses an interface already defined above. None is needed for the core claims.

| ID | Question | Method and new capability | Public data | Validation | Software and manuscript | Interface |
|---|---|---|---|---|---|---|
| X1 | How much does crosswind reduce fan flow, and how does it combine with recirculation? | actuator-disk fan with published fan curves in `ventles` | condenser field and fan literature | condenser field studies | fan module; heat-transfer paper | `Units` source terms |
| X2 | Do neighboring campuses form regional clusters of intake warming? | nested wake kernels with mesoscale wind; collective boundary-layer response | observations; open reanalysis | published urban studies | cluster module; atmospheric paper | `wake_rise` |
| X3 | How should intermittent evaporative assist be dispatched when self-heating and water limits interact? | constrained optimization with wet-bulb physics | observations; equipment curves | published adiabatic cooler tests | plant class; energy paper | `CoolingPlant` |
| X4 | Can plant layout and wind barriers be shaped to raise the loft threshold? | adjoint or Bayesian shape search on `ventles` | wind-tunnel barrier tests [S05] | barrier results in [S05] | layout optimizer; design paper | `Case` geometry |
| X5 | Does stored chilled water or battery support shift load out of worst-wind hours? | storage sizing on joint wind and temperature sequences | observations | analytical sizing limits | capacity module; systems paper | `usable_it_power` |
| X6 | Is self-interference the same law for direct air capture contactors and heat-pump parks? | sign and tracer change, same groups | published contactor and heat-pump studies | cold-air recirculation study [S49] | transfer study; fluid mechanics paper | `ventles` |
| X7 | How will design intake temperature change over an asset life? | nonstationary extremes combined with self-heating | climate-model archives | hindcast | climate module; resilience paper | `Climate` |
| X8 | What is the best pattern of operation when one block can be throttled in worst-wind hours? | linear program over the influence matrix | none beyond core | enumeration on small campuses | control module; operations paper | `campus_rise` |

**Requires resources beyond the core constraints.** Continuous intake-temperature and load measurements at an operating campus would turn V7 into a definitive test. A buoyant multi-block wind-tunnel campaign would do the same for P4. Both need collaboration and are not described as independently executable.

---

## 22. Actions that require the researcher

Creation of the public repository, archive deposits, manuscript submission, confirmation of authorship and declarations, and any contact with a company. Complete files are prepared before each of these. No scientific or technical task is assigned to the researcher.

---

## 23. References

Full records, identifiers, access tests and limitations are in [`sources/SOURCE_REGISTRY.csv`](sources/SOURCE_REGISTRY.csv). Works on which the scientific case rests:

1. [S01] Sailor DJ, Samareh Abolhassani S, Martin EP (2026). ASME J. Eng. Sustainable Buildings and Cities 7(2):024501. doi:10.1115/1.4071922
2. [S02] Hanna SR, Chang JC (1997). HGSYSTEM/UF6 model enhancements. doi:10.2172/491393
3. [S03] Hanna SR, Briggs GA, Chang JC (1998). J. Hazardous Materials 59:123–130. doi:10.1016/S0304-3894(97)00094-0
4. [S04] Watson B, de Charentenay J (2019). Building Simulation 2019, 600–607. doi:10.26868/25222708.2019.210349
5. [S05] White BR, Kim D, Bachman JC (2009). UC Davis report for EPRI
6. [S06] Maulbetsch JS, DiFilippo MN, O'Hagan J (2011). IMECE2011-63157. doi:10.1115/IMECE2011-63157
7. [S07] Maulbetsch JS, DiFilippo MN, Owen MTF, Kröger DG (2010). IHTC14-23250. doi:10.1115/IHTC14-23250
8. [S08] Zhang L (2026). Repository and manuscript in preparation, github.com/TensorBuildLab/data-center-heat-rejection
9. [S09] Ren S, Islam MA, Wierman A (2026). ACM Sustainability Week, 561–562. doi:10.1145/3765611.3815390
10. [S10] Zhang J et al. (2026). Preprint. doi:10.21203/rs.3.rs-10271868/v1
11. [S11] Marinoni A et al. (2026). arXiv:2603.20897
12. [S12] Hanna SR, Gifford FA (1975). Bull. Amer. Meteor. Soc. 56:1069–1076
13. [S19] NOAA NCEI Global Hourly; Smith A, Lott N, Vose R (2011). doi:10.1175/2011BAMS3015.1
14. [S20] OpenStudio Standards, ASHRAE 90.1 performance curves
15. [S21] CyrusOne 2026 Sustainability Report
16. [S38] Duvenhage K, Kröger DG (1996). doi:10.1016/S0167-6105(96)00082-7
17. [S41] Han Y, Li P, Wierman A, Ren S (2026). arXiv:2603.02705
18. [S44] Sadineni AC (2026). Hot Water for Hot Chips. doi:10.5281/zenodo.24210932
19. [S45] Ko YD et al. (2026). Modeling Liquid-Cooled Data Centers in EnergyPlus. arXiv:2610.33148
20. [S46] Choukse E et al. (2025). Power Stabilization for AI Training Datacenters. arXiv:2508.14318
21. [S47] Jensen D et al. (2026). EasyRider. arXiv:2604.15522
22. [S48] Borghesi A et al. (2023). M100 ExaData. Scientific Data 10:288. doi:10.1038/s41597-023-02174-3
