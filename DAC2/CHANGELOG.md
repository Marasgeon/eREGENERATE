# DAC2 — CHANGELOG

**Baseline:** `OneDrive_2026-05-08/DAC/` (the 7 files listed in `Original file list.txt`)
**Purpose:** make the non-isothermal PSA model conserve mass and energy, and make
the verification trustworthy.
**Solver API:** unchanged — R2023a+ `ode` object with the `cvodesstiff` (SUNDIALS
CVODE) backend is retained deliberately.

---

## 1. The headline defect: a spurious 8.94 % "mass error"

The original code reported a mass-balance error of **8.94 % (CO₂)** and
**8.91 % (N₂)** on the adsorption step. The model was in fact conservative — the
*verification script* was wrong.

### Root cause

`input_file_nonisothermal.m` mutated one shared parameter struct `p` from step to
step:

```matlab
% step 2 (blowdown)      p.Outlet.VolFlow_Nm3s = 1;
% step 3 (evacuation)    p.Inlet.VolFlow_Nm3s  = -0.5;
% step 4 (pressurisation) p.Inlet.VolFlow_Nm3s = 1;   <-- survives into post-processing
```

`mass_energy_check.m` then re-derived the **adsorption** step's boundary fluxes by
calling `getBC('Open-Open', ...)` with that leftover `p`. Because
`p.Inlet.VolFlow_Nm3s` was now `1` instead of the correct `0.9105`, the inlet face
velocity came out as

```
v_inlet = 1 * (300/273.15) / 1 = 1.0983 m/s      (correct value: 1.0000 m/s)
```

and the outlet face velocity stayed at 1.0000 m/s, so the reported error was

```
(1.0983 - 1.0000) / 1.0983 = 8.94 %      <-- exactly the observed value
```

### Fixes

1. **Per-step parameter copies** (`p_ads`, `p_blo`, `p_evac`, `p_pres`). The shared
   `p` is never mutated; each step owns its copy and the copies are kept for the
   verification.
2. **New `AdsorptionModel_Library_HMB.get_port_flux()`** — computes the boundary
   molar and enthalpy fluxes with the *identical* ghost-cell and upwind treatment
   used by `calculateTVD`, so the check can no longer disagree with the scheme.

---

## 2. Other defects fixed

| # | Defect | File | Fix |
|---|--------|------|-----|
| 1 | NTP→actual volume conversion omitted the `(P_atm/P)` factor; exact only at 1 atm, wrong by up to ~10× during blowdown / evacuation / pressurisation | `AdsorptionModel_Library_HMB.m` `getBC` | Port flows are now specified as **NTP molar rates**; the port pressure follows from a quadratic (see §3) |
| 2 | Face velocity derived from the *port* density while the flux uses the *upwind cell* density ⇒ O(T_port/T_cell) inconsistency (≈6 % on the evacuation step) | `getBC` | Velocity now derived from the upwind density actually used by the scheme |
| 3 | Blowdown/evacuation unstable — a fixed NTP flow is unsustainable as the bed empties, and the pressure diverged | `getBC` | Choking logic: the delivered flow is reduced to what the bed can sustain |
| 4 | `get_inventory` pore phase used `(1−ε_b)·ε_p` instead of `(1−ε_b)·φ_s·ε_p` ⇒ pore inventory over-counted by 1/φ_s ≈ 1.5× | `AdsorptionModel_Library_HMB.m` | Sorbent volume fraction applied |
| 5 | `get_energy_inventory` zeroed the wall energy (`0.*E_wall`) although the ODE integrates `dT_w/dt` | `AdsorptionModel_Library_HMB.m` | Wall included |
| 6 | `q_loss_amb` allocated but never filled ⇒ ambient heat loss absent from the energy closure | `mass_energy_check.m` | Wall→ambient loss computed and included |
| 7 | `Thermo.molecules{k}` cell-indexing on a string array | `mass_energy_check.m` | `Thermo.molecules(:)` |
| 8 | `asd=0` debug stub executed on **every** ODE evaluation | `AdsorptionModel_Library_HMB.m` | Removed |
| 9 | Verification only checked the adsorption step | `mass_energy_check.m` | All four steps checked |
| 10| Uniform 1 s output grid could not resolve the BC-switch transient ⇒ spurious residual in the first interval only (measured +5.48 mol out of 40.3 mol on the evacuation step) | `input_file_nonisothermal.m` | **Graded** output grids, dense at the start of each step |

---

## 3. The flow convention (made explicit)

Port flows are **volumetric flows at NTP (0 °C, 101325 Pa)**, i.e. molar rates:

```
n_dot = VolFlow_Nm3s * P_atm / (R * T_NTP)              [mol/s]
v     = n_dot * R * T / (P * Area)                      [m/s]
```

Darcy's law across one cell face couples the port pressure to the flow:

```
P_port^2 - P_cell*P_port -/+ beta = 0 ,  beta = n_dot*R*T*mu*dz_phys/(Area*K)
```

solved for the physical root, with a **choke limit** (`P_port = P_cell/2`, flow
reduced) when the bed cannot supply the requested rate.

The velocity is derived from the density the finite-volume scheme actually uses at
that face (the upwind value), so the prescribed molar rate and the computed molar
flux agree exactly.

---

## 4. Results

Closure on the 10 % CO₂ / 90 % N₂ feed, 1 m × 1 m² monolith column, 30 cells:

| Step | BC | CO₂ err | N₂ err | TOTAL err | absolute residual |
|------|-----|---------|--------|-----------|-------------------|
| Adsorption (1000 s) | Open-Open | **0.0000 %** | −0.0105 % | −0.0105 % | −4.28 mol of 40 624 |
| Blowdown (200 s) | Closed-Open | −0.0939 % | −0.0303 % | −0.1242 % | −0.61 mol of 491 |
| Evacuation (100 s) | Open-Closed | −0.0384 % | n/a (1.2e-4 mol) | −0.0381 % | −0.015 mol of 40 |
| Pressurisation (5 s) | Open-Closed | −0.0000 % | 0.0000 % | −0.0000 % | 8e-9 mol of 223 |

**Before (original `DAC/`):** CO₂ 8.94 %, N₂ 8.91 % on the adsorption step.

### Energy closure — still open, and honestly reported

The energy closure is **not** yet satisfactory (−7.4 % on the adsorption step,
much worse on the others). Two separate causes, both **physics** issues in the
model rather than verification errors:

1. The gas-phase convective term in `Balances` uses a nominal velocity times
   `∂(C·T)/∂z` instead of `∂(C·v·T)/∂z`, and the energy-density scaling in the
   bracket is inconsistent with the `1/T_sc` factor that the solid and wall
   balances apply. The three phase balances therefore do not sum to a closed
   total-energy balance.
2. The compression `work_term` and the axial-conduction `heat_disp` terms are
   present in the ODE but were never included in the closure formula.

Fixing these means re-deriving the gas energy balance, which changes the
temperature dynamics — a **physics** change, not a conservation fix, and out of
scope for the DAC2 brief. It is logged as the first item for Rev7.

---

## 5. Files

| File | Status |
|------|--------|
| `AdsorptionModel_Library_HMB.m` | modified — BC/flow convention, inventory, energy inventory, `get_port_flux`, debug stub removed |
| `input_file_nonisothermal.m` | modified — per-step parameter copies, graded output grids |
| `mass_energy_check.m` | rewritten — `get_port_flux`-based, all four steps, wall loss, robust normalisation |
| `Isotherm_Library.m` | unchanged |
| `MassTransferLibrary.m` | unchanged |
| `Solver_Library.m` | unchanged |
| `Thermodynamics_Library.m` | unchanged |
| `verify_benchmarks.m` | **new** — analytic benchmark ladder + regression assertions |

## 6. Known limitations carried forward

* The gas-phase energy balance is not closed (see §4).
* `getAxialDispersion()` (Wen & Fan) exists in `Thermodynamics_Library` but is
  never called; `D_ax = 1e-5 m²/s` is constant.
* `Solver_Library.calc_convection_TVD` is a duplicate of the TVD scheme in
  `AdsorptionModel_Library_HMB.calculateTVD` with the **opposite sign convention**
  and is dead code.
* The pressure field is quasi-steady (Darcy) with no dynamic pressure equation,
  so a boundary-condition switch produces a fast transient.
* `WashcoatLoading = 300 kg/m³` is roughly 4× what a 7-mil washcoat on a
  100-CPSI monolith can physically carry (~70 kg/m³).
