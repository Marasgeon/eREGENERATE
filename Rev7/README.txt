============================================================
 Rev 7 — Complete File List
 DAC VTSA Cycle Simulation (Direct Air Capture)
 Supersedes Rev 6 (2026-08-21)
============================================================

 THE ONE FILE TO RUN FOR THE WHOLE PROCEDURE:

    run_DAC_VTSA_rev7

 It puts Rev7/ on the path, runs the full 5-step VTSA cycle (one complete
 cycle on 'quick', to cyclic steady state on 'full'), prints the KPI report
 (with PASS/FAIL against the Infosheet DAC band), runs the mass/energy
 balance closure check, and plots the profiles.

 Edit PROFILE at the top of that file:
    'quick'  ~ 1-3 min   (ONE complete physical cycle) — use this first
    'full'   hours       (up to 10 CSS cycles, 7200 s adsorption)

 The step durations are PHYSICAL (evacuation 120 s, desorption 600 s,
 cooling up to 600 s, pressurisation 180 s); 'quick' only limits the number
 of CSS cycles to one.  Do NOT shorten t_des: the combined bed + vessel
 thermal mass needs ~300-400 s at the 80 kW/m3 heater ceiling to reach the
 373 K setpoint, so a 180 s desorption cannot work.

 NOTE: the column model is very stiff (thin-channel monolith plus a ~1 s
 micropore LDF time constant).  Measured on the reference machine: one
 complete cycle (2287 s simulated, five steps) takes ~100 s of wall clock,
 of which adsorption ~13 s and desorption ~43 s.  That is a property of the
 inherited stiffness, not of the Rev 7 fixes (open item O5).

 To drive the model directly instead (advanced):

    addpath('Rev7');
    opts = struct('max_cycles',1,'t_ads_max',7200,'quiet',true);
    [Y_css, t_profiles, Y_profiles, KPI, CTRL_LOG, STEP] = ...
        DAC_VTSA_Integrated_update(opts);
    mass_energy_check(STEP);        % closure report (needs STEP)

 For manual mode (debugging), set ControlMode = 'Manual' at the
 "DUAL-MODE CONTROL" block near the top of the driver.

 Regression harness (benchmark ladder + correction audit):

    run_regression(struct('skip_cycle',true))   % fast: ~1 min
    run_regression                                 % also runs one cycle

 CLASS-NAME CLASH: DAC2/ and Rev7/ both define a class named
 AdsorptionModel_Library_HMB and CANNOT be on the MATLAB path at the same
 time.  rmpath the one you do not want.


 FILE INVENTORY
============================================================
 #  File Name                             Lines   Purpose
 ── ───────────────────────────────────────── ───── ───────────────────────────
 1  DAC_VTSA_Integrated_update.m             1186   Main cycle (5 steps) + KPI layer
 2  AdsorptionModel_Library_HMB.m            1169   Core column model
 3  Thermodynamics_Library.m                  297   Thermodynamic properties
 4  VacuumPump_Model.m                        262   Vacuum pump physics class
 5  MassTransferLibrary.m                     166   Mass transfer models
 6  Isotherm_Library.m                        131   Isotherm models (SSL/DSL)
 7  PIController.m                            176   PI controller with anti-windup
 8  Solver_Library.m                          101   ODE solver (TVD, etc.)
 9  setup_DAC_parameters.m                    194   Parameter setup + sorbent select
10  Blower_Model.m                             45   Blower power model
11  mass_energy_check.m                       175   Mass/energy closure report
12  run_regression.m                           261   Regression harness + assertions
13  run_DAC_VTSA_rev7.m                        159   THE entry point (run this)
14  CHANGELOG.md                                 —   Full change register
15  README.txt                                   —   This file


 REV 7 BUG FIXES  (full detail in CHANGELOG.md)
============================================================
 CRITICAL
  C1  Heater was ~300x too strong (missing 1/T_sc in the wall energy
      balance).  Measured: dT_w/dt was 0.0769 K/s for a 1000 W/m3 source
      instead of 2.564e-4 K/s.  A single Rev 6 cycle did not finish in
      25 minutes because of it.
  C2  getVariables() output index: Pres_Pa is the NINTH output, not the
      seventh (the seventh is the dimensionless C_tot).  All 11 call sites
      fixed.  The "dimensionless pressure auto-detection" that masked the
      bug (and applied a +3.9 %/-16.1 % pressure bias) is deleted.
  C7  DESORPTION HANG (Rev7b).  PIController used a hard conditional
      anti-windup: d(e_int)/dt jumped from the full error (~7e4 Pa/s in
      the vacuum loop) to 0 at the saturation boundary.  ode15s cannot
      step across that discontinuity and ground at the minimum step.
      Measured on the identical ODE: hard switch stalled at t = 61 s
      (1981 points, 25 s wall); continuous back-calculation reached the
      full 180 s in 2.3 s (222 points).  Replaced with the continuous
      tracking form d(e_int)/dt = e + (u_clamped - u_raw)/Tt.
  C8  VACUUM PUMP UNITS (Rev7b).  VacuumPump_Model stored the displacement
      PER REVOLUTION (1.15e-3 m3/s) where getFlow() expects the flow at
      rated speed, so the 100 m3/h pump was modelled 24x too small
      (4.1 m3/h) and could not evacuate the 1 m3 bed in 120 s.
      V_disp_m3s is now 100/3600 = 2.778e-2 m3/s.
  C9  CHOKE FLUX (Rev7b).  At the low-pressure choke the boundary used
      the CELL molar density with the port pressure floored at 1 Pa,
      giving an outflow up to P_cell/P_floor ~1e5 times too large.  The
      flux is now limited with the PORT density, so the choke saturates
      the flow instead of emptying the column.
  C3  p.eb / p.rho_p do not exist in the parameter struct - Rev 6's
      "C3 fix" replaced the CORRECT names p.Bed_void / p.Density_pellet
      with non-existent ones, and the try/catch hid it, so every Q_reg
      log was identically zero from Rev 2 to Rev 6.
  C4  Flow convention: NTP molar rates, port pressure from a quadratic
      with a choke limit, face velocity from the upwind density the
      scheme actually uses.
  C5  Inventory: pore phase occupies the sorbent volume only (was
      over-counted 1.5x).  Wall energy included.  Wall->ambient loss
      now tracked.
  C6  Manual mode: the COOLING step injected +40 000 W/m3, i.e. it HEATED
      the bed.  Pressurisation ignored the orifice law.

 MAJOR
  M1  Thermal path: rhoCp_s was per unit volume of SOLID but used as a
      per-BED-volume coefficient (2.45x too stiff); the wall heat
      capacity treated the whole bed as steel (50x too large); h_sw was
      100 W/m3/K against a solid-gas coupling of 250 000 W/m3/K, so the
      heater could not reach the sorbent at all.
  M2  Infosheet alignment: the reference conditions were the PSC
      footnotes (fn.a 0.1 bar, fn.b 90 degC).  Now fn.c (0.2 bar,
      100 degC).  T_cool_target was 300 K, ABOVE the 293.15 K ambient.
  M3  Sorbent: the inherited 13X parameter set was fitted for FLUE GAS
      (10-15 % CO2); at 400 ppm it gives q_CO2 = 0.0017 mol/kg against
      q_s = 5, i.e. no capture at all.  A selectable, documented amine
      parameterisation (the Infosheet's fn.c technology) is now the
      default.  See CHANGELOG.md open item O1 - PROVISIONAL.
  M4  Missing KPIs: CO2 purity, capture efficiency, recovery,
      productivity, cooling-water rate, adsorbent rate, cycle time and
      2-bed plant throughput.  Rev 6 had NO purity and NO capture
      efficiency at all.  The banner now prints PASS/FAIL against the
      Infosheet DAC band.
  M5  Sizing: washcoat loading 300 -> 100 kg/m3 (300 implies a ~0.2 mm
      coating on a 100-CPSI/7-mil monolith), blower MV range and
      nominal flow rescaled so the bed can actually break through.
  M6  PI gains retuned: Kp_blow was effectively integral-only, the
      vacuum PI had Ti = 303 s on a 120 s step, the heater PI was tuned
      against the broken thermal path.
  M7  Runtime: progress printers throttled, tolerances relaxed for the
      CSS loop, max_cycles 50 -> 10.
  M8  Pressurisation orifice (Rev7b): Cv_eff 2.2e-3 -> 1.2e-4
      Nm3/s/Pa^0.5.  The old value filled the 0.774 m3 void in under 1 s,
      i.e. the step was being skipped in practice; the new value gives a
      ~180 s pressurisation, and the step is output on 200 points so the
      closure quadrature is resolved.

 MINOR
  m1  asd=0 debug stub removed from the ODE hot path.
  m2  Desorption flux integral uses the GAS temperature (was the mean
      SOLID temperature) and a trapezoidal quadrature (was a
      left-endpoint Riemann sum).
  m3  E_H2O_penalty_J is now included in E_total_J.
  m4  README lists the REAL filenames and line counts (Rev 6's README
      named a file that did not exist).
  m5  Mass/energy balance check actually implemented (Rev 6's header
      claimed it as "C11" but it was never written).
  m6  Closed port ghost cell (Rev7b): with zero inlet flow the Open-Closed
      BC kept the FEED composition in the inlet ghost cell, so axial
      dispersion leaked ~0.06 mol of feed into a closed column during
      cooling.  A closed port now uses a zero-gradient ghost.
  m7  Closure checker (Rev7b): rebuilds the algebraic boundary flow that
      the RHS actually applied at each output point (the stored p_*
      structs hold the base copies), and passes zero-throughput steps on
      an absolute residual instead of dividing ~1e-15 mol by 1.
  m8  Desorbed-product quadrature (Rev7b): integrate_des_flux now really
      uses trapz (it claimed to, but accumulated left-endpoint Riemann
      sums).  Recovered CO2 moves 0.482 -> 0.507 kg (+5.1 %).


 DEPENDENCIES
============================================================

 All files must be on the MATLAB path. No external toolbox dependencies
 except MATLAB's ODE solvers (ode15s — part of base MATLAB).

 Physics libraries: AdsorptionModel_Library_HMB, Isotherm_Library,
   Solver_Library, MassTransferLibrary, Thermodynamics_Library

 Component models: PIController, Blower_Model, VacuumPump_Model

 Configuration: setup_DAC_parameters


 NOTES
============================================================

 - setup_DAC_parameters.m configures the ternary CO2/N2/H2O system on a
   washcoated monolith with 30 cells and the TVD solver.  The sorbent is
   selectable via SORBENT = 'Amine13X' (default) | 'Zeolite13X'.

 - The cycle maps onto the Infosheet's canonical VTSA steps as
       Step 1 Adsorption    -> Infosheet "adsorption"
       Step 2 Evacuation    -> Infosheet "evacuation" (free gas removal)
       Step 3 Desorption    -> Infosheet "desorption" (vacuum + heat)
       Step 4 Cooling       -> Infosheet "cooling"
       Step 5 Pressurisation-> closing sub-step of the cycle

 - Rev 6's library and driver are left byte-identical; see CHANGELOG.md
   for the full register and for the ten OPEN ITEMS that Rev 7 does NOT
   fix (H2O management, the unclosed gas energy balance, constant D_ax,
   the dead duplicate TVD, heater energy classification, and others).

============================================================
 END OF FILE
============================================================
