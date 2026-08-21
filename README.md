# eREGENERATE
eREGENERATE Direct Air Capture (DAC) MATLAB Simulation
This repository contains a **non-isothermal, multicomponent, fixed-bed adsorption column model** implemented in MATLAB. The primary application is **Direct Air Capture (DAC)** of CO₂ via a **4-step Pressure Swing Adsorption (PSA) cycle**: Adsorption → Blowdown → Evacuation → Pressurisation.

# Expert Engineering Report: Direct Air Capture (DAC) MATLAB Simulation Suite

**Date:** 2026-06-02  
**Project:** Work Package 6 (EREGENERATE)  
**Reviewer:** Senior Engineer / Simulation Architect  
**Scope:** Complete code audit and technical analysis of non-isothermal PSA/DAC simulation files.

---

## 1. Executive Summary

This repository contains a **non-isothermal, multicomponent, fixed-bed adsorption column model** implemented in MATLAB. The primary application is **Direct Air Capture (DAC)** of CO₂ via a **4-step Pressure Swing Adsorption (PSA) cycle**: Adsorption → Blowdown → Evacuation → Pressurisation.

The suite comprises 7 MATLAB files (~2,100 lines total). The code is architecturally well-organized, performance-optimized for MATLAB’s JIT compiler, and designed to minimize class dispatch overhead during ODE integration — a common bottleneck in dynamic simulations.

---

## 2. File Inventory

| # | Filename | Lines | Role |
|---|----------|-------|------|
| 1 | `input_file_nonisothermal.m` | 247 | Main driver / orchestration script |
| 2 | `AdsorptionModel_Library_HMB.m` | 845 | Core column model (mass & energy balances) |
| 3 | `Thermodynamics_Library.m` | 297 | Gas-phase thermophysics & transport properties |
| 4 | `MassTransferLibrary.m` | 166 | LDF mass-transfer coefficients |
| 5 | `Isotherm_Library.m` | 131 | Multicomponent Langmuir isotherms |
| 6 | `Solver_Library.m` | 102 | Spatial discretisation (TVD / UDS) |
| 7 | `mass_energy_check.m` | 171 | Mass & energy balance closure verification |

---

## 3. Detailed File Analysis

### 3.1 `input_file_nonisothermal.m` — The Orchestrator

This is the **entry point** and executable driver. It assembles all sub-models, initializes geometry, and executes the sequential PSA cycle.

#### Configuration Data
| Property | Value | Notes |
|----------|-------|-------|
| Adsorbent | Zeolite 13X | ρ = 1100 kg/m³, ε = 0.38, τ = 3.0 |
| Pellet size | 1.5 mm | Bead diameter |
| Crystal size | 10 nm | Micropore diffusion length |
| Column length | 1 m | Area = 1 m² |
| Structure | Monolith | 100 CPSI, 7 mil web |
| Cells (Nc) | 30 | Uniform discretisation |
| Feed | 10% CO₂, 90% N₂ | 300 K, 1 atm |

#### PSA Cycle Steps
The script solves the ODE system **four times sequentially**, using the final state of one step as the initial condition for the next. It uses MATLAB’s `ode` object (modern interface) with the stiff solver `cvodesstiff`.

| Step | Time | Boundary Type | Flow Direction | Purpose |
|------|------|---------------|----------------|---------|
| **Adsorption** | 1000 s | Open-Open | Co-current (feed in) | Capture CO₂ on column |
| **Blowdown** | 200 s | Closed-Open | Outlet purge | Depressurise to atmosphere |
| **Evacuation** | 100 s | Open-Closed | Counter-current (negative) | Vacuum desorption |
| **Pressurisation** | 5 s | Open-Closed | Co-current (feed in) | Re-pressurise to operating pressure |

#### Key Design Pattern: Parameter Struct Closure
```
p = AdsorptionModel.getParamStruct();
func_ads = @(t,y) AdsorptionModel.getODEvector(t,y,p,'Open-Open');
```
This is a **critical performance optimization**. `getParamStruct()` is called once per step. The resulting struct `p` is captured by value in the ODE handle. Inside the ODE loop, MATLAB accesses `p.field` (fast struct field access) rather than `obj.property` (slow class dispatch + dynamic lookup). The authors claim this is **3–5× faster** in MATLAB.

---

### 3.2 `Thermodynamics_Library.m` — The Gas Physics Engine

A comprehensive thermophysical property library for multicomponent gas mixtures.

#### Supported Species
Built-in database (Chapman-Enskog / Poling-Prausnitz data):
- CO₂, N₂, O₂, H₂O, CH₄, H₂, Ar

#### Key Methods (Static)
| Method | Physics | Algorithm |
|--------|---------|-----------|
| `getPressure` | Ideal gas law | `P = C_tot · R · T` |
| `getMolarDensity` | Inverse ideal gas | `ρ = P / (R·T)` |
| `Viscosity` | Mixture viscosity | Chapman-Enskog + Neufeld collision integral + **Wilke mixing rule** |
| `getMixtureHeatCapacity` | Mixture Cp | Polynomial (`A + BT + CT²`) with mole-fraction weighting |
| `getBinaryDiffusivity` | Binary D_ij | Chapman-Enskog / Neufeld (full [Nk×Nk×Nc] tensor) |
| `getMixDiffusion` | Mixture D_im | Wilke-Lee / Fairbanks-Wilke approximation |
| `getAxialDispersion` | Axial dispersion | Wen & Fan: `D_ax = (D_mix/ε_b)(2 + 0.5·Sc·Re_p)` |

#### Performance Architecture
All **pairwise mixing matrices** are pre-computed once in `getParamStruct()`:
- `sig_ij_sq` = [(σ_i+σ_j)/2]² (collision cross-section)
- `eps_k_ij` = √(ε_i·ε_j) (combined energy)
- `MW_fact` = √(1/M_i + 1/M_j)
- `MW_mat` = M_j / M_i
- `Wilke_denom_const` = √[8(1+M_i/M_j)]

These are [Nk×Nk] arrays. When broadcast against [Nk×Nk×Nc] temperature arrays, MATLAB expands them without data copies.

**Short-circuit flags:** `Constant_HeatCapacity` and `Constant_Viscosity` allow the user to bypass expensive polynomial/Wilke evaluations and use simple averages — useful for scoping studies.

---

### 3.3 `MassTransferLibrary.m` — LDF Kinetics Engine

Implements **Linear Driving Force (LDF)** kinetics for **two-scale mass transfer resistance**:
1. **Macropore (pellet) diffusion** — from bulk gas into zeolite pellets
2. **Micropore (crystal) diffusion** — from pellet surface into zeolite crystals

#### Supported Models per Phase
| Model | Formula | Use Case |
|-------|---------|----------|
| `Constant` | `k = user-specified` [s⁻¹] | Fast screening, isothermal runs |
| `Activation Energy` | `k = D₀·exp(-Ea/RT)` | Temperature-dependent diffusion |

#### Geometry Factors (Pre-Computed)
```matlab
GF_pore    = LDF_factor / (tortuosity * diff_dimension^2);   % [m⁻²]
GF_crystal = 15 / crystal_size^2;                             % [m⁻²]
```
- The coefficient **15** is exact for a sphere in the LDF approximation.
- For monoliths, the LDF factor defaults to **3** (thin slab approximation) set by the main model.

#### Key Static Method: `LDF(T_K, p_mt)`
- Returns a `[2Nk × Nc]` matrix: rows 1:Nk = macropore `k_p`, rows Nk+1:2Nk = micropore `k_c`
- Fully vectorised: single `exp()` call for Arrhenius mode
- No element-wise loops — JIT-optimised

---

### 3.4 `Isotherm_Library.m` — Equilibrium Adsorption

Provides competitive multicomponent Langmuir isotherms.

#### Supported Types
1. **SSL** (Single-Site Langmuir)
   ```
   b_i = b₀,i · exp(-ΔH_i / RT)
   q_i = (q_s,i · b_i · P_i) / (1 + Σ_j b_j · P_j)
   ```
2. **DSL** (Dual-Site Langmuir)
   ```
   q_i = q_i,Site1 + q_i,Site2
   ```
   Both sites are independent competitive Langmuir terms summed together.

#### Pre-Computation Optimization
In `getParamStruct()`, `ΔH/R` is **pre-divided**:
```matlab
p_iso.par3R = obj.par3 / obj.R;  % [K]
```
The hot-path then computes `exp(-par3R ./ T)` instead of `exp(-par3 ./ (R*T))` — **eliminating one division per component per cell per timestep**. At Nc=30 and thousands of timesteps, this is a meaningful saving.

#### Additional Method: `getSlope`
Returns the **diagonal Jacobian** `dq_i/dP_i` for SSL. This is useful for stability analysis or implicit timestepping.

---

### 3.5 `Solver_Library.m` — Spatial Discretisation

Handles **convection** and **dispersion** on the 1D finite-volume grid (Nc=30 cells).

#### Convection Schemes
| Scheme | Order | Stability | Notes |
|--------|-------|-----------|-------|
| **TVD** (default) | 2nd order | TVD-bounded | Van Leer flux limiter; sharp fronts without oscillation |
| **UDS** | 1st order | Unconditionally stable | More diffusive; good for first guesses |

#### TVD Implementation Details
- **Ghost-cell extension:** `[U_in, U, U_out]` via single `cat()` call
- **Van Leer limiter:** `φ(r) = (r + |r|) / (1 + |r|)`
- **Branchless velocity decomposition:**
  ```
  v_sum = v + |v| = 2·max(v,0)
  v_dif = v - |v| = 2·min(v,0)
  ```
  This replaces directional `if` statements with pure arithmetic, allowing the JIT to vectorise efficiently.

#### Dispersion
Standard FVM Fickian diffusion with mole-fraction driving force:
```
J_disp = -D_ax · C_tot · dy/dz
```

---

### 3.6 `AdsorptionModel_Library_HMB.m` — The Core Column Model (845 lines)

This is the **central simulation kernel**. It implements the complete non-isothermal fixed-bed adsorber with a **3-phase energy balance** (gas / solid / wall).

#### State Vector Layout (Dimensionless)
The ODE state vector is flattened and dimensionless. Total length = `(3Nk + 3) × Nc`.

| Block | Length | Variable | Physical Meaning |
|-------|--------|----------|----------------|
| 1 | `Nk·Nc` | `C_i` | Gas-phase concentrations |
| 2 | `Nk·Nc` | `C_i_pore` | Macropore concentrations |
| 3 | `Nk·Nc` | `q_i` | Adsorbed-phase loadings |
| 4 | `Nc` | `T_g` | Gas temperature |
| 5 | `Nc` | `T_s` | Solid temperature |
| 6 | `Nc` | `T_w` | Wall temperature |

#### Key Instance Methods

##### `Initialise_AdsorptionModel`
- Sets up column geometry, computes initial **pressure profile** from Darcy’s law (linear estimate)
- Handles **monolith-specific geometry**:
  - Computes effective open frontal area
  - Computes washcoat thickness and sorbent volume fraction
  - Sets `LDF_factor = 3` (slab approximation for thin washcoat)
  - Computes hydraulic resistance constant `K` from channel geometry

##### `getParamStruct`
**The most important method for performance.** It:
- Packs all parameters into a flat struct `p`
- Pre-computes scalar combinations (`inv_eb`, `phi_over_eb`, `por_c_sc`, `rhoCp_s`, `dH_scaled`)
- Calls sub-library `getParamStruct()` to embed pre-computed thermo, isotherm, and mass-transfer data
- Returns `p` which is then captured in the ODE closure

##### `getODEvector`
The **main ODE right-hand side** called by the solver thousands of times per step.
1. **Unpack** state vector into `[Nk×Nc]` matrices and `[1×Nc]` vectors
2. **Derive** secondary variables (`C_tot`, mole fractions, physical pressure)
3. **Apply** boundary conditions (`getBC`) → updates port pressures, temperatures, computes face velocities
4. **Evaluate** all balance equations (`Balances`) → returns time derivatives

#### Key Static Methods

##### `getBC` — Boundary Conditions & Velocity
Applies step-specific boundary conditions and computes the Darcy velocity profile on all `Nc+1` cell faces.

| Type | Inlet | Outlet |
|------|-------|--------|
| `Open-Open` | Prescribed flow → compute inlet P | Extrapolate T, y |
| `Closed-Open` | Closed (v=0) | Prescribed flow → compute outlet P |
| `Open-Closed` | Prescribed flow → compute inlet P | Closed (v=0) |

**Velocity from Darcy:**
```
v = (K / v_sc) · (ΔP / μ) / (dz · L)
```
`K` is the monolith hydraulic resistance constant derived from channel opening.

##### `Balances` — The Governing Equations
This is the mathematical core. It is divided into four sections:

**Section A — Solid-Phase Mass Balances**
```matlab
% LDF coefficients (temperature-dependent if Arrhenius)
LDF_all = MassTransferLibrary.LDF(T_phys, p.MT);

% Equilibrium loading from isotherm
P_pore = C_i_pore .* c_sc .* R .* T_phys;
q_eq = Isotherm_Library.getAmountAdsorbed(T_phys, P_pore, p.Iso);

% Driving forces
PoreFlux    = k_p  * por * c_sc * (C_bulk - C_pore)
CrystalFlux = k_c  * q_sc        * (q_eq  - q)

% Solid-phase ODEs
dC_pore/dt = (PoreFlux - rho_p * CrystalFlux) / (por * c_sc)
dq/dt      = CrystalFlux / q_sc
```

**Section B — Convective Fluxes (Single TVD Call)**
To halve function-call overhead, species concentrations `[Nk×Nc]` and energy density `[1×Nc]` are **stacked into one `[Nk+1 × Nc]` matrix**. A single call to `calculateTVD` computes both mass and energy convection simultaneously.

**Section C — Gas-Phase Mass Balance**
```matlab
dC_i/dt = -(v_sc/L)/eb * conv_c ...        % convection
        + (eb*Dax/L²) * (c_tot_sc/c_sc) * disp_c ...  % axial dispersion
        - ((1-eb)/eb) * phi_s * PoreFlux / c_sc;       % interfacial transfer to pores
```

**Section D — Energy Balances (Gas / Solid / Wall)**

*Gas energy:*
```matlab
work_term = eb * Cv_g * C_tot * T * d(C_tot)/dt   % compression work
conv_e    = (Cp_g * c_tot_sc * v_sc / L) * conv_e_raw
heat_disp = (Lambda_ax / L²) * d²T/dz²             % axial conduction
Q_gs      = h_gs * GSA * (T_s - T_g)               % gas-solid heat exchange

dT_g/dt = (-work + heat_disp - conv_e + Q_gs) / (eb * Cv_g * c_tot_sc * C_tot)
```

*Solid energy:*
```matlab
Q_ads = phi_s * rho_p * sum(|ΔH_i|/T_sc * dq_i/dt, 1)   % exothermic heat release
Q_sw  = h_sw * a_w * (T_s - T_w)                        % solid-wall transfer

dT_s/dt = (Q_ads - Q_gs - Q_sw) / rhoCp_s
```
Note: `rhoCp_s` (solid thermal mass) is **pre-computed** in `getParamStruct()` and is time-invariant.

*Wall energy:*
```matlab
dT_w/dt = (Q_sw - h_wa * a_w * (T_w - T_amb)) / (rho_w * cp_w)
```

##### `calculateTVD` — Branchless TVD Scheme
A highly optimized, branchless implementation of the Van Leer TVD scheme.

**Algorithm:**
1. Ghost-cell extension: `U_ext = [U_in, U, U_out]`
2. Low-order flux: `Flux_LO = 0.5*(v_sum*U_L + v_dif*U_R)` (pure upwind)
3. Smoothness ratio `r = num/den` computed with branchless sign arithmetic
4. Van Leer limiter: `φ = (r + |r|) / (1 + |r|)`
5. High-order correction: `Flux_TVD = Flux_LO + 0.5*|v|*φ*ΔU`
6. Divergence: `conv_term = (Flux_TVD(:,2:end) - Flux_TVD(:,1:end-1)) / dz`

**Why branchless?** MATLAB’s JIT compiler cannot efficiently vectorise code inside `if` statements when the condition varies per element. By replacing `if v>0` with arithmetic (`v_sum = v + |v|`), the entire TVD stencil becomes a single vectorised expression — eligible for SIMD acceleration.

#### Mass & Energy Inventory Methods
- `get_inventory(comp_idx, Y, p)`: Computes total moles of a component across all phases (bulk gas + pore + adsorbed solid)
- `get_energy_inventory(Y, p)`: Computes total internal energy of gas + solid + wall

These are used by `mass_energy_check.m` for conservation verification.

---

### 3.7 `mass_energy_check.m` — Diagnostic & Verification

A post-processing script that verifies **mass and energy conservation** by integrating boundary fluxes over time and comparing them to the change in internal inventory.

#### Mass Balance
```
Total In  = ∫ (v_in · Area · C_in · y_in) dt
Total Out = ∫ (v_out · Area · C_out · y_out) dt
ΔInventory = n(t_end) - n(t_start)
Error = (In - Out - ΔInventory) / In × 100%
```

#### Energy Balance
```
Total E In  = ∫ (v_in · Area · C_in · Cp_g · T_in) dt
Total E Out = ∫ (v_out · Area · C_out · Cp_g · T_out) dt
Q_ads_gen   = Σ |ΔH_i| · Δn_ads,i
ΔE_accum    = E(t_end) - E(t_start)
Error = (E_in - E_out + Q_gen - ΔE_accum) / (E_in + Q_gen) × 100%
```

#### Stoichiometric Residence Time
```
τ_st = (L / v_feed) · (1 + (W_load · q_feed) / C_feed)
```
This is the characteristic time for the adsorption wave to propagate through the bed, accounting for the adsorbed-phase holdup.

---

## 4. Overall System Architecture

```
┌─────────────────────────────────────────────────────────────┐
│  PSA Cycle: Adsorption → Blowdown → Evacuation → Pressurise │
│  (Sequential ODE solves, final state → next initial condition)│
└─────────────────────────────────────────────────────────────┘
                              │
                              ▼
┌─────────────────────────────────────────────────────────────┐
│   NON-ISOTHERMAL FIXED-BED ADSORBER (1D, Nc=30 cells)       │
│                                                             │
│  GAS PHASE                                                  │
│    • Convection: TVD (Van Leer flux limiter)                │
│    • Axial Dispersion: Fickian (mole-fraction driving force)│
│    • Ideal gas law                                          │
│    • Gas-solid heat transfer: h_gs · GSA · (T_s - T_g)      │
│                                                             │
│  SOLID PHASE                                                │
│    • Macropore LDF: k_p · (C_bulk - C_pore)                 │
│    • Micropore LDF: k_c · (q_eq - q)                        │
│    • Equilibrium: Competitive Langmuir (SSL / DSL)          │
│    • Heat of adsorption: |ΔH| · dq/dt  (exothermic)         │
│    • Solid-wall heat transfer: h_sw · a_w · (T_s - T_w)     │
│                                                             │
│  WALL PHASE                                                 │
│    • Heat conduction (axial)                                │
│    • Wall-ambient loss: h_wa · a_w · (T_w - T_amb)          │
└─────────────────────────────────────────────────────────────┘
                              │
                              ▼
┌─────────────────────────────────────────────────────────────┐
│  Sub-Libraries                                              │
│  • Thermodynamics_Library  → μ, Cp, D_ij, D_mix, D_ax       │
│  • Isotherm_Library      → q_eq, dq/dP                      │
│  • MassTransferLibrary     → k_pore, k_crystal              │
│  • Solver_Library          → TVD/UDS convection, FVM disp   │
└─────────────────────────────────────────────────────────────┘
```

---

## 5. Key Engineering Assumptions

| #   | Assumption                           | Impact / Risk                                                                                                                                                                                    |
| --- | ------------------------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| 1   | **Ideal gas law**                    | Valid at ~1 atm, 300 K. Low risk for DAC. Fails at high pressure or near CO₂ critical point.                                                                                                     |
| 2   | **Constant pressure drop (Darcy)**   | Pressure profile updated via Darcy’s law at each BC call, but axial pressure variation is not dynamically coupled to the energy balance (no `∂P/∂t` term). Acceptable for low Mach number flows. |
| 3   | **LDF approximation**                | Replaces intraparticle diffusion PDEs with algebraic rate laws. Valid when diffusion time scale << cycle time. Risk: inaccurate for very fast cycles or large pellets.                           |
| 4   | **No radial gradients**              | 1D axial model. Risk: significant for large-diameter columns or highly exothermic adsorption. Monolith channels reduce radial variation.                                                         |
| 5   | **3-phase energy balance**           | Gas, solid, and wall tracked separately. This is **rigorous** and captures thermal waves correctly.                                                                                              |
| 6   | **Constant heat capacities**         | Optional flag; if disabled, polynomial Cp(T) is used. Default is constant for speed.                                                                                                             |
| 7   | **No co-adsorbed water competition** | DAC from humid air would require H₂O in the mixture. Current model uses CO₂/N₂ only.                                                                                                             |

---

## 6. Performance & Code Quality Assessment

### Strengths
1. **Architectural clarity:** Well-separated libraries (Thermo, Isotherm, Mass Transfer, Solver) with clear interfaces.
2. **Performance-conscious design:**
   - Parameter struct closure eliminates object dispatch in the ODE loop.
   - Pre-computed scalar combinations (`inv_eb`, `rhoCp_s`, `dH_scaled`) avoid repeated arithmetic.
   - Pre-divided activation energies and enthalpies (`EaR`, `ΔH/R`) save one division per cell per step.
   - Vectorised static methods — no element-wise `for` loops in the hot path.
3. **Branchless TVD:** The `calculateTVD` method is a textbook example of MATLAB JIT-friendly code.
4. **Modularity:** Easy to swap isotherm types (SSL↔DSL), convection schemes (TVD↔UDS), or mass transfer models (Constant↔Arrhenius).
5. **Verification:** `mass_energy_check.m` provides rigorous conservation auditing.

### Areas for Improvement / Technical Debt
1. **Hard-coded constants:** `R = 8.314` appears in multiple files. A single `Constants.m` or shared config would reduce duplication.
2. **Magic numbers:** LDF geometry factor `15` (sphere) and `3` (slab) are embedded as literals. Named constants would improve readability.
3. **Dimensionless scaling:** The scaling (`c_sc`, `T_sc`, `v_sc`) is applied manually throughout `Balances()`. This is error-prone. A dedicated `Scale.m` utility or dimensionless wrapper would be safer.
4. **Pressure coupling:** The model assumes pressure is quasi-steady (Darcy) rather than solving a dynamic momentum balance. For blowdown/evacuation steps with rapid pressure transients, a dynamic pressure equation (`∂P/∂t`) may be needed.
5. **No error handling:** `getBC` and `Balances` have no guards against non-physical states (negative concentrations, temperatures below 0 K). In production, these should clamp or error-out gracefully.
6. **Memory allocation in ODE loop:** While `reshape` is cheap, some intermediate arrays (e.g., `y_ext`, `C_tot_ext`) are built fresh on every RHS evaluation. Pre-allocating workspace buffers would reduce GC pressure.
7. **`#codegen` pragma:** `calculateTVD` includes a `codegen` pragma, suggesting intent for MATLAB Coder deployment. However, the rest of the suite uses dynamic class features (`handle` classes) which are not Coder-compatible. This is inconsistent.
8. **`asd=0` debug stub:** Line 234–236 in `AdsorptionModel_Library_HMB.m` contains a debug breakpoint condition (`if tt > 1e-2; asd=0; end`). This should be removed for production.

### Maintainability Score: B+
The code is well-commented, logically structured, and performance-oriented. Minor clean-up (constants extraction, debug stub removal, input validation) would elevate it to an A.

---

## 7. Mathematical Model Summary

### Gas-Phase Mass Balance (Dimensionless)
1. Remove the `asd=0` debug stub.
2. Extract universal constants (`R`) to a shared file.
3. Add input validation (non-negative concentrations, physical temperature bounds).
4. Consider extending to 3+ components (H₂O for humid air, O₂ for realistic air).
5. Evaluate whether a dynamic pressure equation is needed for rapid blowdown steps.
6. Add unit tests for each library (`TestIsotherm.m`, `TestThermo.m`) to catch regressions.```
dC_i/dt = -(v_sc/L)/ε_b · conv(C_i) + (ε_b·D_ax/L²)·(c_tot_sc/c_sc)·disp(C_i)
          - ((1-ε_b)/ε_b)·φ_s·k_p·por·(C_i - C_i,pore) / c_sc
```

### Pore-Phase Mass Balance
```
dC_i,pore/dt = [k_p·por·c_sc·(C_i - C_i,pore) - ρ_p·k_c·q_sc·(q_eq - q_i)] / (por·c_sc)
```

### Adsorbed-Phase Mass Balance
```
dq_i/dt = k_c · (q_eq,i - q_i)
```

### Gas Energy Balance
```
dT_g/dt = [-work + λ_ax·∂²T/∂z² - Cp_g·c_tot_sc·(v_sc/L)·conv(T) + h_gs·GSA·(T_s - T_g)]
          / [ε_b·Cv_g·c_tot_sc·C_tot]
```

### Solid Energy Balance
```
dT_s/dt = [φ_s·ρ_p·Σ(|ΔH_i|·dq_i/dt) - h_gs·GSA·(T_s - T_g) - h_sw·a_w·(T_s - T_w)] / ρCp_s
```

### Wall Energy Balance
```
dT_w/dt = [h_sw·a_w·(T_s - T_w) - h_wa·a_w·(T_w - T_amb)] / (ρ_w·cp_w)
```

---

## 8. Conclusion

This MATLAB suite is a **competent, performance-optimized implementation** of a non-isothermal PSA column model for Direct Air Capture. It correctly handles:
- Multicomponent competitive adsorption (Langmuir SSL/DSL)
- Two-scale LDF mass transfer (macropore + micropore)
- Three-phase non-isothermal energy balances
- PSA cycle sequencing (Adsorption / Blowdown / Evacuation / Pressurisation)
- TVD spatial discretisation for sharp fronts

The authors have clearly prioritised **runtime performance** through struct closures, pre-computed constants, and branchless vectorisation. This is appropriate for a model that must integrate thousands of ODE timesteps per cycle.

**Recommended next steps:**
1. Remove the `asd=0` debug stub.
2. Extract universal constants (`R`) to a shared file.
3. Add input validation (non-negative concentrations, physical temperature bounds).
4. Consider extending to 3+ components (H₂O for humid air, O₂ for realistic air).
5. Evaluate whether a dynamic pressure equation is needed for rapid blowdown steps.
6. Add unit tests for each library (`TestIsotherm.m`, `TestThermo.m`) to catch regressions.

---

**End of Report**
