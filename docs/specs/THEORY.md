# Theory Specification: Thermal Self-Interference of Dry Heat-Rejection Arrays

This document derives propositions P1 to P7 used in `RESEARCH_MANUAL.md`. Each proposition states its assumptions, its limits, and the test that can break it. Every numerical value quoted here is reproducible from `feasibility/`.

## 1. Notation

| Symbol | Meaning | Unit |
|---|---|---|
| T∞ | undisturbed upwind dry-bulb temperature at intake height | K or °C |
| T_in | air temperature entering a heat-rejection unit | K or °C |
| θ = T_in − T∞ | intake temperature rise (self-heating) | K |
| ΔT0 | air-side temperature rise across a unit | K |
| Q_r | sensible heat rate released to outdoor air by the array | W |
| L, W | array length along the wind and width across it | m |
| q = Q_r/(LW) | heat-rejection density over the array plan area | W m⁻² |
| σ = q/(ρ c_p) | kinematic heat flux | K m s⁻¹ |
| gβ | buoyancy parameter, g/T∞ | m s⁻² K⁻¹ |
| b = gβ Q_r/(ρ c_p) | kinematic buoyancy flux | m⁴ s⁻³ |
| B = b/W = gβσL | buoyancy flux per unit crosswind width | m³ s⁻³ |
| u_B = B^(1/3) | buoyancy velocity | m s⁻¹ |
| u_m, ℓ_m | venting velocity and exchange depth of the intake-layer model | m s⁻¹, m |
| ℓ_s | sheltering length | m |
| ℓ_f, ℓ_y | fetch and edge lengths of the discharge layer | m |
| U | reference wind speed at array height | m s⁻¹ |
| φ | plan-area fraction occupied by fan discharge | – |
| w_0 | fan discharge velocity | m s⁻¹ |
| w_s = φ w_0 = σ/ΔT0 | airflow demand per unit plan area | m s⁻¹ |
| h_c | height of the intake layer | m |
| w_e | exchange velocity between the array and the air above it | m s⁻¹ |
| N_v = w_s L/(U h_c) | ventilation number: airflow demand over lateral supply | – |
| H | building or array height | m |
| Λ = u_B/U | buoyancy-to-wind ratio | – |
| K = U/w_0 | wind-to-discharge ratio | – |
| Fr_a = w_0/(gβ ΔT0 φ L)^(1/2) | array densimetric Froude number | – |
| F** = b/(π U³ W) = Λ³/π | published wake-buoyancy parameter | – |

The heat flux and airflow are linked by σ = φ w_0 ΔT0, which gives the identities

    u_B / w_0 = Fr_a^(−2/3),        Λ = Fr_a^(−2/3) / K.

Only two of (Λ, K, Fr_a) are independent. F** follows the definition of Hanna and Chang (1997, Eq. 11), in which the buoyancy flux carries a factor 1/π.

## 2. P1: similarity and the worst-wind law

**Assumptions.** Neutral approach flow; fully turbulent flow with no molecular dependence; Boussinesq buoyancy (ΔT0/T∞ ≲ 0.05); fixed geometry Γ (shape, spacing, L/H, z0/H, wind direction); uniform q and ΔT0 over the array.

Dimensional analysis on (θ; σ, gβ, U, w_0, L, Γ) gives

    θ / ΔT0 = R(K, Fr_a; Γ).                                                   (1)

Define the buoyancy temperature scale

    θ_B = σ L / (h_c u_B) = B^(2/3) / (gβ h_c).                                 (2)

**Buoyancy-controlled, interior-ventilated limit.** Two conditions are needed for airflow to drop out of the problem: discharge momentum must be weak (Fr_a ≲ 1), and the intake must draw mostly from above and not from the sides, so that the amount of air drawn no longer matters (ventilation number N_v = w_s L/(U h_c) ≫ 1, section 3). Then Eq. (1) reduces to θ = θ_B Φ(Λ; Γ), and for any fixed geometry

    θ_max = max_U θ = θ_B · max_Λ Φ  ∝ q^(2/3),       U* = u_B/Λ*  ∝ q^(1/3).    (3)

The calm limit θ_calm = θ_B Φ(∞; Γ) carries the same 2/3 exponent, because u_B is then the only velocity scale.

**Edge-ventilated correction.** When N_v at the worst wind, written N_v*, is of order one or smaller, the rise also grows with the airflow demand. Section 3 gives θ ≈ σ w_s L/(2 w_e U h_c). At fixed Λ both w_e and U scale with u_B, so θ ∝ q² / q^(2/3) = q^(4/3) at fixed ΔT0. The exponent therefore starts above 2/3 at low heat density and falls toward 2/3 as N_v* increases. U* follows q^(1/3) from above in the same way.

**Momentum-controlled limit (Fr_a → ∞).** θ = ΔT0 Ψ(K; Γ). At fixed ΔT0 the worst-wind rise does not depend on q (exponent 0), and U* ∝ w_0 ∝ q.

**Strong-wind passive limit (Λ → 0, K → ∞).** θ = [σL/(U h_c)] Φ_p(Γ): exponent 1 at fixed U.

**Consequence.** The local exponent n = ∂ ln θ_max/∂ ln q identifies the mechanism: near 4/3 edge-ventilated, 2/3 interior-ventilated with buoyant exchange, 0 momentum-controlled. The 2/3 law is an intermediate asymptote: at fixed ΔT0, discharge velocity grows in proportion to q while u_B grows only as q^(1/3), so sufficiently dense arrays leave it for the momentum limit. The width of the 2/3 range depends on c2/c3 and is a result to be measured, not assumed.

**When an interior maximum exists.** θ must fall on both sides of Λ*: toward calm because the discharge lofts away, and toward strong wind because mixing and lateral supply dilute it. An array whose response is monotonic in U has no worst wind and falsifies this part of P1.

## 3. P2: intake-layer ventilation and saturation with length

Treat the air between the roof (or ground) and the discharge plane as a layer of height h_c that supplies the units. Let M(x) = u_c h_c be its along-wind volume flux per unit width, w_s the intake demand, w_d the downdraft that makes up the deficit, w_l the supply from the two sides, all per unit plan area, and θ_d the temperature rise of the downdraft air. Side air enters at θ = 0.

    dM/dx = w_d + w_l − w_s                                                  (mass)  (4)
    d(Mθ)/dx = w_d θ_d − w_s θ   ⇒   M dθ/dx = w_d (θ_d − θ) − w_l θ         (heat)  (5)

**Closure 1, lateral supply.** Units and casings exert drag, so the along-wind supply decays over a sheltering length ℓ_s: M = c7 U h_c exp(−x/ℓ_s), with c7 = 1 on the ground and free on a roof, where the wind also reaches the intakes from below the deck edge. Drag of a canopy of obstacles decays the wind over a length proportional to the open fraction over the frontal area per unit volume. For parallel strips the open fraction over the frontal area per unit plan area is s/h_k, with s the width of the lanes and h_k the height of the casings, and the layer has the height h_c, so ℓ_s ∝ s h_c/h_k. With the casing height fixed this gives ℓ_s = c6 s (h_c/2 m) [1 + (a − 1) sin²γ], where γ is the angle between the wind and the length axis and a accounts for wind along the lanes. Side inflow is driven by the venting velocity: w_l = 2 c5 u_m h_c/W. Hence w_d = max(0, w_s − w_l − M/ℓ_s).

**Closure 2, exchange above the array.** Downdraft air is a mixture of clean air and air just discharged by the units. If r_d is the discharged fraction,

    θ_d = r_d (θ + ΔT0) f(x),    f = [1 − exp(−x/ℓ_f)] [1 − exp(−W/ℓ_y)].        (6a)

The factor f describes the edges. Discharged air leaves each unit as a jet and spreads across the lanes only over a distance ℓ_f, so the lanes behind the upwind edge still draw fresh air from between the plumes. Outside air reaches in from the two sides over a width ℓ_y. In the developed interior of a wide array f = 1 and all heat leaves through the air above it at exchange velocity w_e, so θ = θ_d = σ/w_e. Substituting in (6a) gives r_d = w_s/(w_s + w_e), with

    w_e³ = (c1 U)³ + (c2 u_m)³ min(1, c4 u_m/U) + c3³ φ w_0³,    u_m = (gβ σ ℓ_m)^(1/3).   (6b)

The three terms are wind-driven mixing, buoyant venting and discharge momentum. The factor min(1, c4 u_m/U) carries the capture of the plume by wind, which bends the discharge over the array and weakens venting. This term creates the worst wind. The same r_d is used along the whole array. This is an assumption, tested by comparing modeled and simulated θ(x).

**Origin of f.** The first form of the model had f = 1. On the training runs it overpredicted short and narrow arrays by up to a factor of two and underpredicted long ones. The edge factors were added on that evidence, before any held-out run was compared with the model.

**Exchange depth ℓ_m.** Theory does not fix the depth over which discharge buoyancy accelerates the venting. Three closures are carried: ℓ_m = L (the array vents as one plume), ℓ_m = min(L, W), and ℓ_m constant, set by the pitch of the units (they vent as separate plumes). E09 is designed to separate them, because they give different length dependence of θ and U*. At fixed geometry ℓ_m/L is constant, so P1 does not depend on the choice. If ℓ_m is constant, only its products with c2, c4 and c5 enter the model. It is then set to 20 m, and c2, c4 and c5 refer to that value.

**Limits.** With N_v = w_s L/(U h_c):

    N_v ≪ 1, f = 1:   mean θ ≈ r_d ΔT0 N_v / 2      (edge-ventilated, linear in L)       (7)
    N_v ≪ 1, L ≪ ℓ_f: mean θ ≈ r_d ΔT0 N_v L / (6 ℓ_f)      (quadratic in L)              (7a)
    N_v ≫ 1:   θ → θ_∞ = σ / w_e             (interior-limited, no longer growing with L)  (8)

In the interior limit in calm air, buoyancy control gives θ_∞ = σ^(2/3)/[c2 (gβ ℓ_m)^(1/3)], the 2/3 exponent of P1. Momentum control gives θ_∞ = φ^(2/3) ΔT0/c3, independent of q. P1 and P2 are therefore consistent.

**Relation to existing design guidance.** Watson and de Charentenay (2019) fitted mean rise as a linear function of compound length at 10 m/s for 15 to 25 kW m⁻². Between ℓ_f and the interior limit the model is close to that form; Eq. (8) bounds it. Their fit evaluated at L = 200 m gives 61 K, five times the air-side rise of the units, which shows the need for the bound.

## 4. P3: wake kernel and saturation of downwind influence

For a receptor at distance x downwind of block i,

    θ_ji = [Q_i/(ρ c_p U R_i²)] · 𝓛(F**) · D(x/H, F**)                            (9)
    𝓛 = exp(−c F**^m)
    D = [a0 + a1 (x/H)² + F**² (x/H)⁴ + (π σ_y σ_z/R²)³]^(−1/3)
    R² = H^(4/3) · min(W, 8H)^(2/3)

The published wind-tunnel fit has c = 6, m = 0.4, a0 = 0.037, a1 = 0.03 and is described by its authors as a conservative best fit. This program re-estimates (c, m, a0, a1) with uncertainty.

**(a) Worst wind at fixed heat.** Where D varies slowly with F**, maximizing Λ𝓛 gives

    Λ*^(3m) = π^m / (3 m c).                                                     (10)

With the published constants Λ* = 0.283, so U* = 3.5 u_B. Including D at x/H = 12 gives Λ* = 0.241 and U* = 4.2 u_B.

**(b) Saturation at fixed wind.** The heat elasticity of downwind warming is

    e = ∂ ln θ_ji/∂ ln Q_i = 1 − m c F**^m + ∂ ln D/∂ ln F**.                      (11)

Ignoring D, e = 0 at F**_c = (m c)^(−1/m) = 0.112. Including D, the peak moves to F** = 0.085 at x/H = 1.2 and 0.023 at x/H = 12. Beyond it, adding heat upwind does not add warming downwind at that wind speed.

## 5. P4: superposition

If blocks act as passive sources, θ_j = Σ_i θ_ji. Buoyant plumes that merge conserve the sum of their buoyancy flux, so the lift-off factor must use the merged F**. Two closures are carried and compared: linear superposition of Eq. (9), and buoyancy-pooled superposition, in which blocks whose plume widths overlap share one F**. The test is E14.

## 6. P5: heat release at the power-limited state

Let C be the site electrical limit, a the non-cooling electrical overhead per unit IT power, a_in the part of it released indoors, and ω(T_in) the cooling electrical power per unit cooling load.

    P_IT (1 + a) + ω(T_in) P_IT (1 + a_in) ≤ C                                   (12)

All site electricity becomes heat. Let χ be the fraction reaching the array air (transformer and other yard losses, and any exported heat, reduce it). **When Eq. (12) binds, Q_r = χC.** The heat released is set by the electrical supply and not by cooling efficiency. Therefore θ = θ(χC, U, layout) is known before the thermal plant is solved, the coupled problem is explicit, and no thermal runaway can occur at the power-limited state.

The usable IT power and the fractional loss follow:

    P_IT = C / [1 + a + (1 + a_in) ω(T∞ + θ)]                                    (13)
    δ = 1 − P_IT(θ)/P_IT(0) ≈ (1 + a_in) ω s_E θ / PUE_pk,    s_E = ∂ ln ω/∂T_in (14)

Below the limit the loop gain is G = (∂θ/∂Q_r)(∂P_cool/∂T_in). Uniqueness needs G < 1. For θ of 5 to 10 K with the public air-cooled chiller curves, G is 0.04 to 0.07.

A second limit applies when chillers run out of capacity: P_IT(1 + a_in) ≤ N Q_ref CAPFT(T_in). The binding limit is the smaller of the two.

## 7. P6: leverage of self-heating on chiller-free operation

Let T_b be the intake temperature above which a dry cooler cannot make the required supply temperature, T_b = T_supply − A, with approach A. Annual hours needing mechanical cooling are H(T_b) = 8766 · Pr(T∞ + θ > T_b). For small uniform θ,

    ∂ ln H/∂θ = f(T_b)/S(T_b) = λ(T_b),                                          (15)

the hazard rate of the site temperature distribution at T_b. Ambient temperature has a bounded or light upper tail, so λ increases with T_b. Raising coolant temperature removes hours of mechanical cooling and at the same time increases the proportional effect of each kelvin of self-heating on the hours that remain. The leverage ratio is Γ_L = λ(T_b)/s_E.

θ depends on wind, so the exact statement is H = Σ_t 1[T∞(t) + θ(U_t, dir_t) > T_b], evaluated on the joint record. Eq. (15) is used for interpretation only.

Chiller-free operation at a design extreme T_x requires θ(U, dir | T_x) ≤ T_supply − A − T_x. The self-heating limit on heat-rejection density is the q that makes this an equality.

## 8. P7: consolidation against dispersion

Compare m equal blocks along the wind, each with buoyancy parameter F, against one merged block of parameter mF on the same width. With G(F) = F 𝓛(F) D(F), downwind warming is proportional to m G(F) when dispersed (linear superposition) and to G(mF) when merged. Since 𝓛D decreases with F,

    G(mF) < m G(F)   for all F > 0, m > 1,                                       (16)

so merging always lowers downwind warming within this model. Merging also lengthens or densifies the block and raises its own θ by P2. The net effect on heat-weighted θ is

    Δ_net = [θ_self(merged) − θ_self(block)] − [Σ downwind(dispersed) − downwind(merged)].   (17)

A sign change of Δ_net divides layouts that should consolidate from layouts that should disperse. Its position in (Λ, S/H, N_v) is the design boundary sought in E21. If Δ_net has one sign over the admissible domain, no such boundary exists and hypothesis H7 fails.

## 9. Field discrepancy to be explained

Applying Eq. (9) with the published constants to a facility of the size of the 36 MW site measured by Sailor et al. (2026), with an assumed 100 m by 12 m cross-section, U = 1.5 m/s and x = 300 m, gives F** = 1.2 and a predicted rise below 0.001 K. The passive form of the same equation gives 17 K. The reported rise is 0.9 K, about 5 percent of the passive value. Complete lift-off and passive mixing are both excluded by the observation. The intermediate retention has four candidate explanations, tested in E15:

* **M1** wake and edge-vortex capture of part of the plume;
* **M2** convective downmixing in the daytime boundary layer;
* **M3** fragmented, low-momentum discharge that rises as many weak plumes and not as one strong plume;
* **M4** background surface-temperature contrast unrelated to the data center.

A bound already constrains M2. Heat from a 220 MW source mixed through a 1500 m boundary layer over a 1000 m width at 2 m/s raises air temperature by 0.07 K, an order of magnitude below the observed values.

## 10. Symbolic and numerical checks

| Check | Requirement |
|---|---|
| TH-1 | σL/(h_c u_B) − B^(2/3)/(gβ h_c) = 0 identically |
| TH-2 | u_B/w_0 = Fr_a^(−2/3) identically |
| TH-3 | Eq. (5) follows from (4) and the conservative heat balance |
| TH-4 | Numerical integration of (4) to (6b) with w_l = 0 approaches (7) and (7a) at N_v = 0.01 and (8) at N_v = 100 within 2 percent |
| TH-5 | Eq. (10) matches direct maximization of Λ𝓛 to 1e−4 |
| TH-6 | Eq. (14) matches the exact loss from (13) to second order in θ |
| TH-7 | Eq. (16) holds on a dense grid of F and m for all parameter draws |
| TH-8 | With c3 = 0, exponents computed from (4) to (6b) lie within 0.05 of 2/3 and 1/3 at N_v* above 30; with c3 > 0 the rise exponent falls below 2/3 at high q |

## 11. Outcome of the tests

| Proposition | Outcome |
|---|---|
| P1, worst wind | A worst wind exists and is created by buoyancy. It lies near 5 m/s and does not follow q^(1/3). The exponent of the largest rise in heat density is 0.46 (0.34 to 0.59) between 11 and 22 kW/m², below 2/3, and falls as Fr_a grows |
| P2, saturation with length | Confirmed. A constant exchange depth fits best. The edges need two further lengths, about 10 m and 18 m |
| P3, saturation of downwind warming | Confirmed for F** ≥ 0.05 in simulations and wind-tunnel data. In stronger wind warming still grows, less than in proportion to heat |
| P4, superposition | Pooled buoyancy is best on the training pairs. Its error on the pair set aside exceeds that of no interaction, so effects between blocks are known to about 1 K |
| P5, heat release at the power limit | Holds by construction. In hot climates the operating envelope of the chillers is reached first |
| P6, leverage | The bound of 5 is met in 20 of 21 combinations of climate and supply temperature |
| P7, consolidation | Merging lowers downwind warming but raises the heat-weighted intake temperature at every point examined. No sign change was found |
