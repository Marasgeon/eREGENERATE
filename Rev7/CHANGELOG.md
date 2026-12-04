# Rev7 — CHANGELOG

**Baseline:** `Zarogiannis/Rev6/` (newest revision of the Zarogiannis chain, 2026-08-21)
**Scope:** correct the critical physics, align the reference conditions with the
**Infosheet DAC** column, and add the KPIs the Infosheet requires.
**Solver API:** unchanged — `ode15s` with `odeset` (MATLAB 2019+ compatible).
Rev 6 used the same API; the R2023a `ode()` object API only appears in the
original `DAC/` baseline.

Rev 6 is left byte-identical. `DAC/` and `Work Package 6/` are untouched.

---

## 1. Critical physics fixes

### F1 — The external heater was ~300× too strong  ⚠️ CRITICAL

`p.Q_heater_W_m3` is a heat source in **W/m³**, but it was added directly into
the wall energy balance bracket:

```matlab
dTwdt = (Q_sw - h_wa.*a_w.*(T_w - T_amb_sc) + p.Q_heater_W_m3) ./ (p.Rho_w*p.cp_w);
```

Every other term in that bracket is a physical flux expressed with a
**dimensionless** temperature difference, i.e. it is the physical flux *divided
by `T_sc`* — which is exactly what is needed, because the state variable is
`T_w/T_sc` and `dS/dt = (1/T_sc)·dT/dt`. `Q_heater_W_m3` was the only term
missing that `1/T_sc`.

Measured (before the fix), with a 1000 W/m³ source:

| | value |
|---|---|
| code `dT_w/dt` | 0.0769 K/s |
| physical `Q/(ρ_w·c_p)` | 2.564e-4 K/s |
| ratio | **exactly T_sc = 300** |

Fix: `+ p.Q_heater_W_m3 / p.T_sc`. After the fix the code reproduces the
physical value exactly.

Consequence in Rev 6: the wall was driven to physically impossible temperatures,
which made the desorption step pathologically stiff. **A single Rev 6 cycle did
not complete in 25 minutes** (it was still in the desorption step at t = 400/600 s
when the run was killed).

### F2 — `getVariables()` output index: pressure was read from the wrong output  ⚠️ CRITICAL

`getVariables` returns

```
[C_i, C_i_pore, q_i, Temp_col, T_s, T_w, C_tot, mole_frac, Pres_Pa]
                                  ^^^^^^ 7th       ^^^^^^^^^ 9th
```

The 7th output is the **dimensionless total concentration**, the 9th is the
pressure in Pa. Rev 6 (and the whole `Work Package 6/` tree) bound the 7th
output to variables named `Pr*`:

```matlab
[~,~,~,~,~,~, Pr,~,~] = AdsModel.getVariables(Y_col, p);   % WRONG: this is C_tot
```

In `Work Package 6/` this is fatal: `max(C_tot, P_ultimate*1.05)` = 52.5 Pa, so
the vacuum pump is **never commanded above 0 RPM** and the cycle never reaches
vacuum at all.

In Rev 6 it was masked by the `press_phys()` / `P_sc` "dimensionless pressure
auto-detection", which read the same wrong output and therefore always took the
`P_sc = 101325` branch. The resulting pressure bias was **+3.9 % at 293 K and
−16.1 % at 363 K**, and it propagated into every pump flow, every valve flow and
every energy integral.

Fix: all 11 call sites rebound to the 9th output, and the auto-detection is
**deleted**.

### F3 — `p.eb` / `p.rho_p` do not exist  ⚠️ CRITICAL

Rev 6's header claims:

> *C3 — Q_REG FIELD NAMES FIXED … Now uses `p.eb`/`p.rho_p` (correct, from
> `getParamStruct()`).*

That is **backwards**. `getParamStruct()` defines `p.Bed_void` and
`p.Density_pellet`; it defines `p.inv_eb`, `p.phi_over_eb`, `p.rhoCp_s` — but
**never** `p.eb` and **never** `p.rho_p`. The access sat inside a
`try … catch, Q_reg = 0; end`, so the "Reference to non-existent field 'eb'"
error was swallowed and **`Q_reg` was identically zero in every revision from
Rev 2 to Rev 6**. The "Regenerative Power" sub-plots in
`run_DAC_VTSA_rev6.m` were flat zero lines.

Fix: `p.Bed_void` / `p.Density_pellet`, and the silent catch is replaced by a
`warning` so the failure can never be hidden again.

Follow-on: the `assert` inside `compute_Q_reg_*` then fired for a *different*
reason — `p.MT.k_pore_const` is empty because the macropore model is
`"Activation Energy"` (only the micropore is `"Constant"`). The rate that
governs the loading change is the **micropore** LDF coefficient, so
`p.MT.k_micro_const` is now used.

### F4 — Flow convention  (inherited from the verified `DAC2` baseline)

Port flows are **NTP volumetric flows**, i.e. molar rates:

```
n_dot = VolFlow_Nm3s * P_atm / (R * T_NTP)
v     = n_dot * R * T / (P * Area)
```

Rev 6 (and Rev 2–6) converted the prescribed NTP flow to a velocity with the
factor `(T/273.15)` only, silently dropping `(P_atm/P)`. That is exact at
1 atm and wrong everywhere else — which is precisely where a vacuum cycle
lives: at 10 kPa the velocity was overstated by roughly 12×.

Rev 7 uses the quadratic

```
P_port² − P_cell·P_port −/+ β = 0 ,   β = n_dot·R·T·µ·dz_phys/(Area·K)
```

with a **choke limit** (the delivered flow is reduced to what the bed can
sustain), and derives the face velocity from the density the finite-volume
scheme actually uses at that face (the upwind value), so the prescribed molar
rate and the computed molar flux agree.

### F5 — Inventory and energy inventory  (inherited from `DAC2`)

* The pore phase occupies only the **sorbent** volume:
  `(1−ε_b)·φ_s·ε_p`, not `(1−ε_b)·ε_p`. Rev 2–6 over-counted the pore
  inventory by 1/φ_s ≈ 1.5×.
* The wall energy is no longer zeroed out (`0.*E_wall`) — the ODE integrates
  `dT_w/dt`, so the wall stores energy.
* The wall→ambient heat loss is now tracked.

### F6 — Manual-mode bugs

* The **cooling** step injected `+ Manual.Q_heater` = **+40 000 W/m³**, i.e. it
  *heated* the bed during the cooling step. Now `-abs(Manual.Q_heater)`.
* Pressurisation used `Manual.Q_blower` instead of the orifice law. Now it
  obeys the same `Cv_eff·√ΔP` relation as the automatic mode.

### F7 — Thermal path: the bed could never reach the desorption temperature  ⚠️ MAJOR

Three independent defects made the regeneration step a nominal no-op:

1. **Solid heat capacity basis.** `rhoCp_s` was computed per unit volume of
   *solid*, but the ODE `dTsdt = (…)/rhoCp_s` uses it as a per-*bed*-volume
   coefficient (`Q_gs` uses the geometric surface area `GSA`, which is per bed
   volume). The solid was **2.45× too stiff** (the factor is 1/(1−ε_b) with
   ε_b = 0.592).
2. **Wall heat capacity basis.** `Rho_w·cp_w` = 3.9e6 J/m³K treats the *whole
   bed volume* as steel. The wall is a thin vessel annulus:
   φ_wall = 1−(1−t/R)² = 0.0199 for t = 10 mm, R = 1 m, giving
   `rhoCp_wall` = 7.76e4 J/m³K — **50× smaller**.
3. **Solid↔wall conductance.** `h_sw = 50 W/m²K` with `a_w = 2 m⁻¹` gives
   100 W/m³K between the solid and the wall, while the solid↔gas coupling is
   `h_gs·GSA` = 250 000 W/m³K. The heater therefore could not reach the
   sorbent: 80 kW/m³ of heater power would need a **400 K** wall-to-solid
   difference. A thin metallic monolith wall (k ≈ 50 W/m/K over a 0.2 mm
   section) has an order-10⁵ W/m²K conductance, so `h_sw` is raised to
   12 500 W/m²K.

---

## 2. Infosheet alignment

| Parameter | Rev 6 | Rev 7 | Infosheet |
|---|---|---|---|
| `P_evac_target` | 10 133 Pa (fn.**a** = *PSC* 13X) | **20 000 Pa** | fn.c — 0.2 bar |
| `T_des_target` | 363.15 K (fn.**b** = *VITO PSC*) | **373.15 K** | fn.c — 100 °C |
| `T_cool_target` | 300 K (**above** the 293.15 K ambient → the cooling event could never fire) | **293.15 K** | — |
| Reference row in the KPI banner | the **PSC** row | the **DAC** row | — |
| `INFOSHEET_TARGET` | — | `'DAC'` (default) or `'PSC'` | — |

The Rev 6 code cited the PSC footnotes for a DAC model. `P_evac_target` and
`T_des_target` now carry the fn.c (Climeworks) values, with the PSC values
still selectable.

---

## 3. New KPIs (F8)

Rev 6 had **no product purity and no capture efficiency** — grep for
`purity|capture_eff` over the whole Rev 6 folder returns nothing — and the
Infosheet requires both (98.5–99.9 % and 70 %).

Added to the `KPI` struct:

| KPI | Units | Infosheet |
|---|---|---|
| `CO2_purity_pct` | % | 98.5–99.9 (fn.3) |
| `CO2_capture_efficiency_pct` | % | 70 (fn.5) |
| `CO2_recovery_pct` | % | — |
| `productivity_kg_m3_h` | kg/m³/h | — |
| `plant_throughput_kg_per_day` | kg/d (2 beds) | — |
| `cooling_water_t_per_tCO2` | t/tCO₂ | 0.1 (fn.7) |
| `adsorbent_t_per_tCO2` | t/tCO₂ | 0.003 (fn.7) |
| `cycle_time_s` | s | 4–6 h (fn.c) |
| `E_total_GJ_tCO2` | GJ/tCO₂ | — |
| `E_elec_J`, `N_beds`, `infosheet_target` | — | — |

The KPI banner now prints a **PASS/FAIL against the DAC band** for heat,
electricity, purity, capture efficiency, cooling water and adsorbent rate.

Definitions used:

* **Purity** = (moles of CO₂ in the desorbed product) / (total moles in the
  desorbed product), both flow-integrated over the desorption step.
* **Capture efficiency** = (CO₂ adsorbed on the sorbent during the adsorption
  step) / (CO₂ fed during the adsorption step).
* **Recovery** = (CO₂ in the product) / (CO₂ fed).
* **Cooling water** = (cooling duty during the cooling step) / h_fg, per tCO₂.
* **Adsorbent rate** = (sorbent mass in the bed) / (tCO₂ captured).

---

## 4. Sorbent model (the biggest physics decision)

Rev 2–6 inherited a **Zeolite 13X parameter set fitted for flue gas**
(10–15 % CO₂), not for air:

```
b_CO2 = 3.1e-10 · exp(32186/RT) = 1.69e-4 Pa^-1
b_CO2 · p_CO2 at 400 ppm = 0.0068  ≪ 1
  => q_CO2 = 0.0017 mol/kg   against q_s = 5 mol/kg
```

i.e. **13X as parameterised captures essentially nothing from air** — a
5-orders-of-magnitude suppression. This is the real, well-known limitation of
zeolites in humid DAC, and it is exactly why the Infosheet's DAC reference
(fn.c) is "Climeworks: **amine-based** adsorbent".

Rev 7 therefore makes the sorbent selectable in `setup_DAC_parameters.m`:

| `SORBENT` | q_s [mol/kg] | b0 [Pa⁻¹] | ΔH [J/mol] | q_CO2 at 400 ppm |
|---|---|---|---|---|
| `'Amine13X'` (default) | 3.0 / 0.5 / 5.0 | 1.70e-14 / 1e-12 / 2.94e-11 | −70 000 / −20 000 / −45 000 | **1.00 mol/kg** |
| `'Zeolite13X'` | 5.0 / 2.0 / 12.0 | 3.1e-10 / 1e-10 / 1e-11 | −32 186 / −15 000 / −52 000 | 0.0017 mol/kg |

> ⚠️ **The amine parameterisation is PROVISIONAL.** It is literature-anchored
> and internally consistent (it reproduces the right order of magnitude for a
> supported amine at 400 ppm), but it **must be validated against experimental
> data** before any external use. See open item O1 below.

The Rev 6 H₂O parameters were also pathological: `b0_H2O = 1e-7 Pa⁻¹` gives
`b_H2O ≈ 630 Pa⁻¹`, so at 10 000 ppm H₂O the competitive denominator reaches
6.5e5 and the CO₂ loading collapses to 5e-5 mol/kg. Both parameter sets now
keep a strong-but-not-total H₂O competition, which is the honest behaviour.

---

## 5. Sizing, performance and control

| Change | Rev 6 | Rev 7 | Why |
|---|---|---|---|
| `WashcoatLoading` | 300 kg/m³ | **100 kg/m³** | 300 kg/m³ implies a ~0.2 mm coating on a 100-CPSI/7-mil monolith; the channel geometry gives ~73 kg/m³ for a 70 µm coating. It also sets the capacity, the solid heat capacity and the adsorbent-rate KPI. |
| Blower MV range | 0.1–3.0 Nm³/s | **0.5–25 Nm³/s** | at 400 ppm, 3 Nm³/s supplies 0.054 mol/s, so a 300 mol bed needs 14 h to break through — the cycle could never be run to CSS. |
| Nominal blower flow | 1 Nm³/s | **5 Nm³/s** | sized for a ~3400 s adsorption step (Rev 7: ~1100 s at 100 kg/m³) |
| `Kp_blow` | 50 | **1.2e4** | 50 gave 0.006 Nm³/s of proportional authority over a 2.9 Nm³/s span: the loop was effectively integral-only. Correct order: `MV_span/(2·Δe)`. |
| `Ki_blow` | 0.5 | **120** | keeps Ti = 100 s |
| `Kp_vac` / `Ki_vac` | 0.010 / 3.3e-5 (Ti = 303 s) | 0.010 / **3.3e-4** (Ti = 30 s) | Ti was longer than the 120 s evacuation step, so the pump could never reach its setpoint |
| `Kp_heat` / `Ki_heat` | 300 / 5 | **800 / 13** | retuned for the corrected thermal path (F7) |
| ODE tolerances | RelTol 1e-5 | **1e-4** | the micropore LDF time constant is ~1 s, so a 1e-5 tolerance over a 3600 s step forces several hundred thousand steps |
| `max_cycles` | 50 | **10** | wall-clock practicality |
| progress printer | every solver step | throttled to ~5 s of simulated time | Rev 6's printer dominated the wall-clock time |

### Runtime control

`DAC_VTSA_Integrated_update` now takes an **optional** `opts` struct
(backward compatible — calling it with no arguments behaves exactly as Rev 6):

```matlab
opts.max_cycles   % CSS cycle limit        (default 10)
opts.t_ads_max    % adsorption step cap/s  (default 7200)
opts.quiet        % suppress progress      (default false)
```

---

## 6. Other fixes

| # | Fix |
|---|---|
| F9 | The progress printers wrote to stdout on every solver step — throttled. |
| F10 | `integrate_des_flux` now uses the **gas** temperature (Rev 6 used the mean **solid** temperature for the gas molar density) and a trapezoidal quadrature (Rev 6 used a left-endpoint Riemann sum). It also returns the total molar flow so the purity can be computed. |
| F10 | `E_H2O_penalty_J` is now included in `E_total_J` (Rev 6 reported it but excluded it). |
| F11 | Rev 6's header claimed a mass/energy balance check ("C11") that was **never implemented**. Rev 7 ships `mass_energy_check.m` and calls it. |
| — | `asd=0` debug stub removed from the ODE hot path. |
| — | `README.txt` rewritten with the **real** filenames and line counts (Rev 6's README named a file that did not exist: `DAC_VTSA_Integrated_update_rev6.m`, "908 lines"; the actual file was `DAC_VTSA_Integrated_update.m`, 929 lines). |

---

## 7. Open items — NOT fixed in Rev 7

These are carried forward and must be resolved before any external use.

| # | Item |
|---|---|
| **O1** | **The amine sorbent parameterisation is provisional** and needs experimental validation (isotherm + working capacity + selectivity at 400 ppm / 10 000 ppm H₂O). |
| **O2** | **H₂O management is not modelled.** The cycle co-desorbs H₂O with the CO₂ and books a 55 kJ/mol penalty, but there is no guard bed, no pre-drying, no separate H₂O regeneration step and no water/CO₂ separation downstream. The Infosheet DAC column assumes none of these either, but Climeworks does have water management. |
| **O3** | **The gas-phase energy balance is not closed** (inherited from `DAC/`). The convective term uses a nominal velocity times ∂(C·T)/∂z instead of ∂(C·v·T)/∂z, and the compression-work and axial-conduction terms are missing from the closure formula. This changes the temperature dynamics and is a physics change, not a conservation fix. |
| **O4** | **`D_ax` is a constant 1e-5 m²/s.** `Thermodynamics_Library.getAxialDispersion()` (Wen & Fan) exists but is never called, so the dispersion does not respond to the flow velocity, which changes by orders of magnitude across the cycle. |
| **O5** | **The pressure field is quasi-steady** (Darcy), with no dynamic pressure equation, so a boundary-condition switch produces a fast transient (measured: the whole cycle-1 discrepancy sits in the first second). |
| **O6** | **`Solver_Library.calc_convection_TVD` is dead code** and uses the **opposite sign convention** to `AdsorptionModel_Library_HMB.calculateTVD`. Two "truths" for the same scheme. |
| **O7** | **The heater is electric** (`W/m³` driven by a PI) but is booked as *heat* in `E_heat_GJ_tCO2` and excluded from `E_elec_kWh_tCO2`. The Infosheet splits electricity and heat; this classification needs a decision. |
| **O8** | **The Langhaar entrance correction cancels Re**: `f_app = f_fd + C_e/(Re·Lplus)` with `Lplus = (L/d_h)/Re` degenerates to the constant `C_e·d_h/L` = 8.1e-3, which becomes *relatively* larger as the flow increases. |
| **O9** | **Single column.** The two-bed rotation is implemented at the KPI level (plant throughput) but not as a two-column simulation. |
| **O10** | **The cooling-water rate** is computed from the cooling-step duty only; the heat released during adsorption and desorption is not included in the coolant balance. |

---

## 8. File inventory (Rev 7)

| File | Lines | Role |
|---|---|---|
| `DAC_VTSA_Integrated_update.m` | 1090 | main 5-step VTSA cycle + KPI layer |
| `AdsorptionModel_Library_HMB.m` | 1102 | core column model (F1, F4, F5, F7 applied) |
| `setup_DAC_parameters.m` | 152 | configuration + selectable sorbent |
| `Thermodynamics_Library.m` | 297 | gas thermophysics |
| `Isotherm_Library.m` | 131 | competitive Langmuir (SSL/DSL) |
| `MassTransferLibrary.m` | 166 | two-scale LDF kinetics |
| `Solver_Library.m` | 102 | spatial discretisation |
| `VacuumPump_Model.m` | 253 | rotary-vane vacuum pump (clearance model, motor lag) |
| `Blower_Model.m` | 45 | blower isentropic efficiency model |
| `PIController.m` | 141 | ODE-coupled PI with anti-windup and bumpless transfer |
| `mass_energy_check.m` | — | mass/energy closure verification (F11) |
| `run_regression.m` | — | regression harness + assertions |
| `run_DAC_VTSA_rev6.m` | 95 | quick-start plotting script (rename to `run_DAC_VTSA_rev7.m`) |


---

## 9. Verification results

### `run_regression` — **OVERALL: PASS**

```
--- R5  correction audit ---
  getVariables 9th output is a pressure                PASS  (P = 101845 Pa)
  heater scaling  dT_w/dt = Q/(rho*cp)                 PASS  (0.012885 vs 0.012885 K/s, rel err 0.0e+00)
  p.Bed_void / p.Density_pellet present                PASS
  thermal masses on a bed basis                        PASS  (rhoCp_s=2.987e+05, rhoCp_wall=7.761e+04)
  PI anti-windup continuous (not frozen)               PASS  (de_int=-100.0, expect -100.0, linear=2.0)

--- R1  analytic benchmark ladder ---
  B1 convection only                 mass err =  -1.736e-05 %   PASS
  B2 + axial dispersion              mass err =  -1.736e-05 %   PASS
  B3 + sorption                      mass err =  -1.737e-06 %   PASS
  B4 + 3-phase energy balance        mass err =  -1.601e-06 %   PASS
```

### `DAC2/verify_benchmarks.m` — **OVERALL: PASS**

```
  B1 convection only              -1.0362e-05     PASS
  B2 + dispersion                 -1.0362e-05     PASS
  B3 + sorption                   -1.0395e-05     PASS
  B4 + energy balance             -1.0297e-05     PASS
  B5 production cycle              1.2416e-01     PASS
```

`DAC2` mass closure, all four steps:

| Step | CO₂ | N₂ | TOTAL |
|---|---|---|---|
| Adsorption (1000 s) | 0.0000 % | −0.0105 % | −0.0105 % |
| Blowdown (200 s) | −0.0939 % | −0.0303 % | −0.1242 % |
| Evacuation (100 s) | −0.0384 % | n/a | −0.0381 % |
| Pressurisation (5 s) | −0.0000 % | 0.0000 % | −0.0000 % |

**Before (original `DAC/`):** CO₂ 8.94 %, N₂ 8.91 %.

### Runtime — an honest limitation

The column model is very stiff (thin-channel monolith plus a ~1 s micropore LDF
time constant). The Rev 6 "one cycle in 25 minutes" symptom was mostly the
×300 heater error making the desorption step pathological, plus the hard
anti-windup switch that stalled `ode15s` outright (see §11). Both are fixed.

Measured after the Rev7b fixes, one **complete** physical cycle (2287 s
simulated, five steps):

| Step | Wall clock |
|---|---|
| Adsorption | 12.8 s |
| Evacuation | 6.5 s |
| Desorption | 42.6 s |
| Cooling | 12.2 s |
| Pressurisation | 25.6 s |
| **Total** | **~100 s** |

The underlying stiffness remains (open item O5, the quasi-steady pressure
field).

Rev 7 exposes runtime controls so a cycle can be exercised cheaply. The
`quick` profile is one *full physical* cycle; only the number of CSS cycles
is limited:

```matlab
opts = struct('max_cycles',1, 't_ads_max',7200, 'quiet',true);
[... , STEP] = DAC_VTSA_Integrated_update(opts);
mass_energy_check(STEP);
```

`run_regression(struct('skip_cycle',true))` runs the benchmark ladder and the
correction audit without the full cycle.

### Rev 7 mass closure — `mass_energy_check(STEP)`

| Step | CO₂ | N₂ | H₂O | TOTAL |
|---|---|---|---|---|
| Adsorption | 0.0000 % | −0.0055 % | −0.0001 % | −0.0056 % |
| Evacuation | −0.0000 % | 0.0141 % | 0.0002 % | 0.0142 % |
| Desorption | 0.0070 % | −0.0064 % | 0.0285 % | 0.0291 % |
| Cooling | −0.0000 % | 0.0000 % | 0.0003 % | −0.0000 % |
| Pressurisation | 0.0000 % | 0.0323 % | 0.0003 % | 0.0326 % |

**MASS CLOSURE: PASS** (every step within 0.5 % of step throughput). The
energy closure still fails on individual steps; that is the unclosed gas
energy balance, open item O3 — it is reported, not hidden.

### KPIs — honest FAILs

One full cycle on the default sizing reaches CO₂ purity **20.6 %** and
capture efficiency **61.6 %** with WC 0.137 mol/kg and a 2287 s cycle. The
purity FAIL is dominated by water co-desorption (38.5 mol H₂O versus
11.5 mol CO₂) because the model has no H₂O management (open item O2) and by
void N₂ carried into the product; it is not a numerical defect. The energy
KPIs FAIL because the heater energy is booked as heat and the cycle inventory
is small — see O3/O7. The cycle time (2287 s = 0.64 h) is also well below the
Infosheet's 4–6 h band; the banner prints the band but does not gate on it.
That is a sizing/throughput consequence of a 1 m³ bed on a 400 ppm feed
(breakthrough-limited adsorption), not a solver artefact. These are the
model's open physics items, not the desorption bug that §11 fixes.

---

## 10. Consolidation — one entry point

`run_DAC_VTSA_rev7.m` is now **the** file to run for the whole procedure. It
puts `Rev7/` on the path, runs the 5-step cycle (one complete cycle on
`quick`, to CSS on `full`), prints the KPI report
(PASS/FAIL against the Infosheet DAC band), runs the mass/energy closure
check, and plots the profiles.

Two profiles are selected by editing `PROFILE` at the top of the file:

| Profile | Content | Wall clock |
|---|---|---|
| `'quick'` | 1 complete cycle with the full physical step durations (evac 120 s, des 600 s, cool up to 600 s, pres 180 s; adsorption up to 7200 s) | ~1–3 min |
| `'full'` | up to 10 CSS cycles, 7200 s adsorption | hours |

The file also guards against the **class-name clash**: `DAC2/` and `Rev7/` both
define `AdsorptionModel_Library_HMB` and cannot be on the MATLAB path at the
same time (the loser fails with *"Unrecognized property
'wall_thickness_m'"*). The entry point now warns when it detects more than
one on the path.

**`run_DAC_VTSA_rev6.m` was removed** from `Rev7/`. It was a stale copy of the
Rev 6 quick-start: it called the driver without the `STEP` output, never ran
the closure check, and its name pointed at the wrong revision. The original is
still in `Rev6/`.

---

## 11. Rev7b — the desorption stall: root cause and fix (2026-12-04)

### Symptom

The `t_des = 180 s` step (the old `quick` profile) never returned. It was not
slow: the RHS cost was 0.23–1.6 ms/call. `ode15s` reached `t ≈ 59.6 s` and then
collapsed its step to ~1e-9 s while the state itself stayed benign
(P ≈ 97 kPa, T_bed ≈ 297 K). A time-limited `OutputFcn` showed the solver
revisiting the same state indefinitely.

### Root cause — a discontinuity, not physics

`PIController` used **conditional integration** as anti-windup:

```matlab
if saturated && error pushes further
    de_int = 0;        % hard freeze
else
    de_int = e;
end
```

At the saturation boundary `d(e_int)/dt` jumps from the full error to zero. For
the vacuum loop the error is ~7e4 Pa/s, so the RHS has a step discontinuity in
the state. A stiff solver cannot step across it: it halves the step, sees the
jump again, and grinds at `h_min`.

Proof — same ODE, same state, only the anti-windup changed:

| Anti-windup | Result over `[0 180] s` |
|---|---|
| hard conditional switch (old) | stalled at **t = 60.99 s**, 1981 points, 25 s wall |
| continuous back-calculation (new) | reached **t = 180 s**, 222 points, 2.3 s wall |

### Fix

Integral **back-calculation** (tracking anti-windup), which is continuous:

```matlab
u_raw = Kp*e + Ki*e_int;
u     = min(u_max, max(u_min, u_raw));
de_int = e + (u - u_raw)/Tt;      % exactly e when not saturated
```

`Tt = Kp/Ki` (the standard choice). The correction term is zero inside the
limits, so the controller is an ordinary PI there and backs the integrator off
smoothly once saturated. No tolerance was loosened and no cycle was shortened.

### Four further defects exposed by the fix

Once the solver could traverse the step, the low-pressure physics, the product
quadrature and the closure checker all had to be corrected:

1. **Choke flux (C9).** At the choke the boundary flux used the *cell* molar
   density with the port pressure floored at 1 Pa. The TVD face flux is
   `v*C_upwind`, so this delivered up to `P_cell/P_floor ≈ 1e5` times the flow
   the bed can sustain — an unphysical sink that emptied the column in ~2 s.
   The flux is now limited using the **port** density, in both the Closed-Open
   and Open-Closed branches.
2. **Pump units (C8).** `VacuumPump_Model` stored the displacement per
   revolution (`1.15e-3 m³/s`) where `getFlow()` expects the flow at rated
   speed, so the "100 m³/h" pump was modelled as 4.1 m³/h. `V_disp_m3s` is now
   `100/3600 = 2.778e-2 m³/s`. Desorption now reaches the 0.2 bar setpoint.
3. **Closed-port ghost cell (m6).** With zero inlet flow the Open-Closed BC
   kept the FEED composition in the inlet ghost, so axial dispersion leaked
   ~0.06 mol into a closed column during cooling. A closed port now uses a
   zero-gradient ghost.
4. **Product quadrature (m8).** `integrate_des_flux` claimed a trapezoidal
   quadrature but accumulated `F(i)*dt` — a left-endpoint Riemann sum over the
   40 desorption output points. It now uses `trapz`. The recovered CO₂ moves
   from 0.4818 to 0.5066 kg (+5.1 %), which is the size of the bias the old
   quadrature was carrying.

Two corrections were also needed in the closure checker itself (m7): it was
rebuilding boundary flows from the stale base `p` struct (reporting a
fictitious 5 Nm³/s inflow on controller-driven steps), and it divided a
~1e-15 mol residual by 1 on zero-throughput steps.

### Verification after the fix

Isolated desorption from a fresh state, all completing:

| `t_end` | Wall | `T_bed` | `T_wall` | `P` |
|---|---|---|---|---|
| 60 s | 4.9 s | 297.4 K | 299.2 K | 44.5 kPa |
| 180 s | 6.1 s | 321.7 K | 324.2 K | 9.7 kPa |
| 600 s | 6.5 s | 396.5 K | 397.3 K | 8.0 kPa |

One complete 5-step cycle: **~100 s wall**, 2287 s simulated, mass closure
**PASS** on every step (table in §9), `run_regression` **OVERALL: PASS**.
