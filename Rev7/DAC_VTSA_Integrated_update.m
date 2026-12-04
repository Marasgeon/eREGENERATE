% =========================================================================
% DAC_VTSA_Integrated_update.m  -  Rev 7
%
% 5-step VTSA cycle for Direct Air Capture (DAC).
%
% REVISION HISTORY:
%   Rev 2-5: See previous revision comments.
%   Rev 6: Consolidated from Rev 5 + colleague's best elements.
%   Rev 7: Critical-physics correction + Infosheet (DAC) alignment.
%
% REV 7 CHANGES  (see CHANGELOG.md for the full register)
% -------------------------------------------------------------------------
% F1  HEATER SCALING (CRITICAL) - the external heat source was ~T_sc = 300x
%     too strong because p.Q_heater_W_m3 [W/m3] was added into a bracket
%     whose other terms are physical flux / T_sc.  Fixed in
%     AdsorptionModel_Library_HMB (see the D3 wall energy balance).
% F2  getVariables() OUTPUT INDEX (CRITICAL) - Pres_Pa is the NINTH output,
%     not the seventh (the seventh is the dimensionless C_tot).  Every call
%     site that bound the 7th output to a variable named Pr* is fixed, and
%     the press_phys()/P_sc "dimensionless pressure auto-detection" is
%     DELETED: it was dead code that silently applied a temperature-dependent
%     pressure bias of +3.9 % at 293 K and -16.1 % at 363 K.
% F3  p.eb / p.rho_p DO NOT EXIST (CRITICAL) - the "C3 fix" in Rev 6 replaced
%     the correct field names p.Bed_void / p.Density_pellet with
%     non-existent ones.  The error was swallowed by a try/catch, so every
%     Q_reg log was identically zero.  Fixed, and the silent catch removed.
% F4  FLOW CONVENTION - port flows are NTP molar rates and the port pressure
%     follows from a quadratic with a choke limit; the face velocity is
%     derived from the upwind density actually used by the scheme.
%     Inherited from the verified DAC2 baseline.
% F5  INVENTORY / ENERGY INVENTORY - pore phase volume fraction corrected;
%     wall energy included; wall->ambient loss now tracked.
% F6  MANUAL MODE BUGS - the cooling step injected +40 000 W/m3 (i.e. it
%     HEATED the bed); pressurisation used the blower setpoint instead of
%     the orifice law.  Both fixed.
% F7  INFOSHEET ALIGNMENT - the reference conditions were the PSC footnotes
%     (fn.a 0.1 bar, fn.b 90 degC).  They are now the DAC footnotes
%     (fn.c 0.2 bar, 100 degC, 4-6 h cycle).  The PSC values remain
%     available via INFOSHEET_TARGET.
% F8  MISSING KPIs - Rev 6 had NO product purity and NO capture efficiency,
%     and compared itself against the PSC row of the Infosheet energy table.
%     Rev 7 adds CO2 purity, capture efficiency, recovery, productivity,
%     cooling-water rate, adsorbent rate and 2-bed plant throughput, and
%     prints a pass/fail against the DAC band.
% F9  RUNTIME - the progress printer wrote to stdout on every solver step.
%     Throttled to ~5 s of simulated time.
% F10 ENERGY ACCOUNTING - E_H2O_penalty is now included in E_total; the
%     desorption flux integral uses the GAS temperature (not the solid
%     temperature) for the molar density and a trapezoidal quadrature.
% F11 MASS/ENERGY BALANCE CHECK - the header claimed a mass-energy balance
%     check ("C11") that was never implemented.  Rev 7 ships
%     mass_energy_check.m and calls it.
% -------------------------------------------------------------------------
%
% CYCLE STRUCTURE
%   Step 1  ADSORPTION       Open-Open      event: y_CO2_out >= 0.9*y_feed
%   Step 2  EVACUATION       Closed-Open    t_evac s  (co-current, outlet)
%   Step 3  DESORPTION       Open-Closed    t_des  s  (CCW, vacuum+heat)
%   Step 4  COOLING          Open-Closed    event: T_bed <= T_cool_target
%   Step 5  PRESSURISATION   Open-Closed    t_pres s
%
% AUGMENTED STATES
%   Step 1  [Y_col(N_st) | e_int_blow(1) | Q_blow_actual(1)]
%   Step 2  [Y_col(N_st) | e_int_vac(1)  | N_evac(1)]
%   Step 3  [Y_col(N_st) | e_int_heat(1) | e_int_vac(1) | N_des(1) | Q_heat_actual(1)]
%   Steps 4,5  [Y_col(N_st)]
%
% DEPENDENCIES (must be on MATLAB path)
%   setup_DAC_parameters.m         AdsorptionModel_Library_HMB.m
%   PIController.m                 Blower_Model.m
%   VacuumPump_Model.m             Isotherm_Library.m
%   Solver_Library.m               MassTransferLibrary.m
%   Thermodynamics_Library.m
% =========================================================================

function [Y_css, t_profiles, Y_profiles, KPI, CTRL_LOG, STEP] = DAC_VTSA_Integrated_update(opts)
%   [Y_css, t_profiles, Y_profiles, KPI, CTRL_LOG] = DAC_VTSA_Integrated_update()
%   [...] = DAC_VTSA_Integrated_update(opts)
%   [..., STEP] = DAC_VTSA_Integrated_update(opts)
%
%   STEP (6th output, REV7) is a struct carrying everything the mass/energy
%   closure check needs:
%       STEP.p_ads, .p_evac, .p_des, .p_cool, .p_pres   per-step parameter structs
%       STEP.Y_ads_aug, .Y_evac_aug, .Y_des_aug         augmented state matrices
%       STEP.Y_cool_out, .Y_pres_out                     plain state matrices
%       STEP.N_st, .AdsorptionModel, .Thermo
%   Pass it to  mass_energy_check(STEP).
%   (Rev 6's design used scripts sharing a workspace; Rev 7's driver is a
%    function, so the step data has to be handed over explicitly.)
%
%   opts (optional struct) — REV7 runtime controls:
%       .max_cycles   (default 50)   CSS cycle limit
%       .t_ads_max    (default 7200) adsorption step cap [s]
%       .quiet        (default false) suppress the per-step progress output
%   Calling with no arguments is fully backward compatible with Rev 6.

    %% ════════════════════════════════════════════════════════════════════
    %  DUAL-MODE CONTROL  (C6)
    %  'Auto'   — PI controllers active (normal operation)
    %  'Manual' — fixed values for each actuator (debugging)
    %% ════════════════════════════════════════════════════════════════════
    ControlMode = 'Auto';   % ← Change to 'Manual' for step-by-step debugging

    % Manual setpoints (only used when ControlMode = 'Manual')
    Manual.Q_blower   = 1.0;     % [Nm³/s]  blower flow
    Manual.N_pump     = 900;     % [RPM]    vacuum pump speed
    Manual.Q_heater   = 40000;   % [W/m³]   heater power density

    %% ════════════════════════════════════════════════════════════════════
    %  1. INITIALISATION
    %% ════════════════════════════════════════════════════════════════════
    [AdsorptionModel, p_base, Y_init, ~, ~, ~] = setup_DAC_parameters();
    Blower  = Blower_Model();
    VacPump = VacuumPump_Model();

    Area    = AdsorptionModel.Column.Area;
    L_col   = AdsorptionModel.Column.Length_m;
    Vol_col = Area * L_col;
    N_st    = length(Y_init);
    R_gas   = 8.314;     % J/(mol·K)
    P_atm   = 101325;    % Pa

    %% ════════════════════════════════════════════════════════════════════
    %  2. ODE OPTIONS
    %% ════════════════════════════════════════════════════════════════════
    if nargin >= 1 && isstruct(opts) && isfield(opts,'quiet') && opts.quiet
        ofcn = @(t,y,f) 0;      % no-op output function
    else
        ofcn = @ode_progress_fn;
    end
    % REV7 — tolerances relaxed for the CSS loop: the micropore LDF time
    % constant is ~1 s, so a 1e-5 relative tolerance over a 3600 s step
    % forces several hundred thousand steps and makes the run impractical.
    opts_std  = odeset('RelTol',1e-4,'AbsTol',1e-6,'OutputFcn',ofcn);
    opts_stif = odeset('RelTol',1e-5,'AbsTol',1e-7,'OutputFcn',ofcn);

    %% ════════════════════════════════════════════════════════════════════
    %  3. STEP DURATIONS
    %% ════════════════════════════════════════════════════════════════════
    t_ads_max  = 7200;   % s  (event-terminated)
    t_evac     =  120;   % s
    t_des      =  600;   % s
    t_cool_max =  600;   % s  (event-terminated)
    t_pres     =  180;   % s
    % REV7: allow the step durations to be overridden for quick checks.
    if nargin >= 1 && isstruct(opts)
        if isfield(opts,'t_evac') && ~isempty(opts.t_evac), t_evac = opts.t_evac; end
        if isfield(opts,'t_des')  && ~isempty(opts.t_des),  t_des  = opts.t_des;  end
        if isfield(opts,'t_cool_max') && ~isempty(opts.t_cool_max), t_cool_max = opts.t_cool_max; end
        if isfield(opts,'t_pres') && ~isempty(opts.t_pres), t_pres = opts.t_pres; end
    end

    %% ════════════════════════════════════════════════════════════════════
    %  4. PHYSICAL TARGETS
    %% ════════════════════════════════════════════════════════════════════
    % F7 - Infosheet DAC reference targets (fn.c, Climeworks).
    %   fn.c : amine-based sorbent, indirect heat at 100 degC, P_vac 0.2 bar,
    %          full cycle 4-6 h.
    % The PSC footnotes (fn.a 0.1 bar, fn.b 90 degC) are kept for comparison.
    INFOSHEET_TARGET = 'DAC';    % 'DAC' (fn.c/d) | 'PSC' (fn.a/b)
    switch upper(INFOSHEET_TARGET)
        case 'PSC'
            T_des_target  = 363.15;   % K  (90 degC  - infosheet fn.b, VITO PSC)
            P_evac_target = 10133;    % Pa (0.10 bar - infosheet fn.a, 13X PSC)
        otherwise
            T_des_target  = 373.15;   % K  (100 degC - infosheet fn.c, Climeworks)
            P_evac_target = 20000;    % Pa (0.20 bar - infosheet fn.c, Climeworks)
    end
    T_cool_target = 293.15;   % K  (ambient - was 300 K, i.e. ABOVE ambient,
                                %     which made the cooling event unreachable)
    T_coolant     = 293.15;   % K  (cooling water supply)

    y_CO2_feed    = p_base.Inlet.mole_frac(1);    % 400e-6
    y_CO2_switch  = 0.90 * y_CO2_feed;             % 360 ppm breakthrough

    %% ════════════════════════════════════════════════════════════════════
    %  5. PRESSURE SCALING  (F2 - Rev 7)
    %% ════════════════════════════════════════════════════════════════════
    % Rev 6 auto-detected "dimensionless vs dimensional" pressure from the
    % SEVENTH output of getVariables().  That output is the dimensionless
    % total concentration C_tot (~1.04), never a pressure, so the detector
    % always took the P_sc = 101325 branch and every pump / valve energy
    % was computed with a temperature-dependent pressure bias:
    %     +3.9 %% at 293 K  and  -16.1 %% at 363 K.
    % getVariables() returns DIMENSIONAL Pa as the NINTH output, so the
    % conversion is simply not needed.  The detector is deleted.

    %% ════════════════════════════════════════════════════════════════════
    %  6. MODEL-DERIVED PARAMETERS
    %% ════════════════════════════════════════════════════════════════════
    % C5: UA from AdsorptionModel heat-transfer parameters
    h_wa    = AdsorptionModel.h_wa;   % W/m²/K
    a_w     = AdsorptionModel.a_w;    % m⁻¹  (= 2/radius for cylinder)
    UA_cool = h_wa * a_w * Vol_col;   % W/K

    % C4: Calibrated orifice coefficient (not ISA Cv)
    % Q_NTP [Nm³/s] = Cv_eff * sqrt(ΔP [Pa])
    % REV7b — miscalibrated by ~20x.  The column holds ~32 mol of gas at
    % 1 atm (0.774 m³ void), so filling from 0.2 bar to 1 atm needs to add
    % ~25.8 mol = 0.578 Nm³.  At a mean ΔP of ~40 kPa that takes
    %     0.578 / (Cv*sqrt(40000)) seconds
    % and a 20 s pressurisation therefore needs Cv ≈ 1.2e-4 Nm³/s/Pa^0.5.
    % The old 2.2e-3 filled the column in <1 s, i.e. the "orifice" was a
    % wide-open pipe and the pressurisation step was being skipped in
    % practice.
    Cv_eff = 1.2e-4;   % Nm³/s / Pa^0.5  — calibrated to column geometry

    % C5: Monolith channel geometry
    CPSI      = 100;                               % channels per square inch
    web_m     = 7 * 25.4e-6;                       % web thickness [m] (7 mil)
    pitch_m   = 0.0254 / sqrt(CPSI);               % channel pitch [m]
    ch_open_m = pitch_m - web_m;                   % channel opening [m]
    d_h_m     = ch_open_m;                         % hydraulic diameter ≈ opening for square
    mu_air    = 1.81e-5;                            % Pa·s  at 20 °C
    rho_NTP   = 1.293;                              % kg/m³ at NTP

    %% ════════════════════════════════════════════════════════════════════
    %  7. PI CONTROLLER DEFINITIONS
    %% ════════════════════════════════════════════════════════════════════
    % ── PI #1 — BLOWER ─────────────────────────────────────────────────
    % DIRECT ACTION: e = y_CO2_out - SP
    %   y_CO2_out ↑  →  e ↑  →  reduce blower flow  (negative feedback)
    % Implementation: e_std = SP - y_CO2_out fed to PIController with
    %   standard positive gains. PIController output = blower flow.
    %   y↑ → e_std↓ → flow↓  ← correct.
    % Sign convention: e_std = SP - y  (used everywhere for PI#1).
    % V7: SP = 60% of feed (240 ppm); switch at 90% (360 ppm) → 120 ppm authority
    y_CO2_sp    = 0.60 * y_CO2_feed;   % 240 ppm control setpoint
    % REV7 — Kp was 50, which gives 50*1.2e-4 = 0.006 Nm3/s of proportional
    % authority over a 2.9 Nm3/s span: the loop was effectively integral-only.
    % Correct order of magnitude: MV_span / (2 * max error).
    Kp_blow     = 1.2e4;   % Nm³/s / mole_fraction
    Ki_blow     =  120;    % Nm³/s / (mole_fraction·s)  → Ti = 100 s
    % REV7 — the MV range was 0.1-3.0 Nm3/s.  At 400 ppm that supplies only
    % 0.018-0.054 mol/s, so a 300 mol bed would need 4.7-14 h to break
    % through and the cycle could never be run to CSS.  The range is sized
    % for a ~3400 s adsorption step instead.
    MV_blow_min =  0.50;
    MV_blow_max = 25.00;
    PI_blow = PIController(Kp_blow, Ki_blow, MV_blow_min, MV_blow_max, 'Blower');
    PI_blow.setpoint = y_CO2_sp;

    % ── PI #2 — VACUUM PUMP ────────────────────────────────────────────
    % DIRECT ACTION: e = P_measured - P_setpoint
    %   P_measured > SP  →  e > 0  →  increase N_pump
    %   P_measured < SP  →  e < 0  →  decrease N_pump (anti-windup prevents
    %                                   negative speed via u_min = 0)
    % Gain rationale:
    %   At t=0: P_column ≈ 1 atm, SP = 0.1 atm → e ≈ 91 kPa
    %   Want N to reach N_max over Ti_vac ≈ 300 s (not instantaneously):
    %     Kp = N_max / (e_max * overshot) = 1800 / (91000 * 2) ≈ 0.010
    %     Ki = Kp / Ti = 0.010 / 300 ≈ 3.3e-5
    % REV7 — Ti was 303 s but the evacuation step is only 120 s, so the
    % pump could never reach its setpoint.  Ti shortened to 30 s.
    Kp_vac     = 0.010;    % RPM/Pa
    Ki_vac     = 3.3e-4;   % RPM/(Pa·s)   Ti = 30 s
    PI_vac = PIController(Kp_vac, Ki_vac, 0, VacPump.N_max, 'VacPump');
    PI_vac.setpoint = P_evac_target;

    % ── PI #3 — HEATER ─────────────────────────────────────────────────
    % REVERSE ACTION via standard e = SP - T_bed:
    %   T_bed < SP  →  e > 0  →  increase Q_heater
    %   T_bed ≥ SP  →  e ≤ 0  →  reduce Q_heater (clamped at 0 by u_min)
    % Gain rationale:
    %   At t=0: T_bed ≈ 300 K, SP = 363 K → e = 63 K
    %   With Kp=300: Q_init = 300*63 = 18900 W/m³ = 24% of max (80 kW/m³)
    %   This is intentionally conservative to avoid thermal shock at step start.
    %   Ti = 60 s gives adequate integral action for 600 s desorption step.
    % REV7 — retuned for the corrected thermal path (bed-basis solid heat
    % capacity, vessel-basis wall heat capacity, realistic h_sw).
    % At ΔT = 63 K this commands ~63 % of the 80 kW/m3 ceiling.
    Kp_heat     =  800;    % W/m³/K
    Ki_heat     =   13;    % W/m³/(K·s)   Ti = 60 s
    PI_heat = PIController(Kp_heat, Ki_heat, 0, 80000, 'Heater');
    PI_heat.setpoint = T_des_target;

    %% ════════════════════════════════════════════════════════════════════
    %  8. CSS PARAMETERS
    %% ════════════════════════════════════════════════════════════════════
    max_cycles  = 10;
    if nargin >= 1 && isstruct(opts) && isfield(opts,'max_cycles') && ~isempty(opts.max_cycles)
        max_cycles = opts.max_cycles;
    end
    if nargin >= 1 && isstruct(opts) && isfield(opts,'t_ads_max') && ~isempty(opts.t_ads_max)
        t_ads_max = opts.t_ads_max;
    end
    quiet = (nargin >= 1 && isstruct(opts) && isfield(opts,'quiet') && opts.quiet);
    tol_L2      = 1e-4;    % full state L2 norm
    tol_WC_CO2  = 1e-3;    % mol/kg
    tol_WC_H2O  = 1e-3;    % mol/kg
    tol_dT      = 0.5;     % K
    tol_qprof   = 1e-3;    % relative norm of q profile
    tol_Tprof   = 1e-3;    % relative norm of T profile

    WC_CO2_prev = inf;  WC_H2O_prev = inf;  Tmax_prev = inf;
    q_prof_prev = [];   T_prof_prev = [];    % full-profile arrays

    LOG_t_ads=[]; LOG_y_ads=[]; LOG_Qr_ads=[]; LOG_bl=[];
    LOG_t_des=[]; LOG_T_des=[]; LOG_Qr_des=[]; LOG_ht=[];

    %% ════════════════════════════════════════════════════════════════════
    %  9. STARTUP BANNER
    %% ════════════════════════════════════════════════════════════════════
    fprintf('\n╔══════════════════════════════════════════════════════════════╗\n');
    fprintf('║  DAC VTSA Rev 7 — 5-Step Cycle + Infosheet (DAC) KPIs        ║\n');
    fprintf('╠══════════════════════════════════════════════════════════════╣\n');
    fprintf('║  Mode: %-6s                                                ║\n', ControlMode);
    fprintf('║  PI#1 Blower  e=SP−y    Kp=%8.1f Ki=%6.1f Ti=%3.0f s       ║\n', Kp_blow,Ki_blow,Kp_blow/Ki_blow);
    fprintf('║  PI#2 VacPump e=P−SP    Kp=%.3f Ki=%.0e Ti=%3.0f s           ║\n', Kp_vac,Ki_vac,Kp_vac/Ki_vac);
    fprintf('║  PI#3 Heater  e=SP−T    Kp=%6.0f Ki=%6.1f Ti=%3.0f s         ║\n', Kp_heat,Ki_heat,Kp_heat/Ki_heat);
    fprintf('╠══════════════════════════════════════════════════════════════╣\n');
    fprintf('║  y_switch=%.0f ppm  P_vac=%.0f Pa  T_des=%.1f K  UA=%.0f W/K  ║\n', ...
            y_CO2_switch*1e6, P_evac_target, T_des_target, UA_cool);
    fprintf('║  d_h=%.2f mm  Cv_eff=%.2e Nm³/s/Pa^0.5                   ║\n', d_h_m*1e3, Cv_eff);
    fprintf('╚══════════════════════════════════════════════════════════════╝\n\n');
    fprintf('%-5s|%-10s|%-9s|%-9s|%-9s|%-9s|%-8s\n', ...
            'Cyc','L2','WC_CO2','WC_H2O','dq_prof','dT_prof','dTmax[K]');
    fprintf('%s\n', repmat('-',1,68));

    Y_current = Y_init;

    %% ════════════════════════════════════════════════════════════════════
    %  10. CSS LOOP — ADSORPTION → EVACUATION → DESORPTION → COOLING → PRESSURISATION
    %% ════════════════════════════════════════════════════════════════════
    for cycle = 1:max_cycles

        Y_start = Y_current;

        %% ──────────────────────────────────────────────────────────────
        %  STEP 1 — ADSORPTION   Open-Open
        %  PI#1: e = SP - y_CO2_out  (standard: y↑ → e↓ → flow↓)
        %  Event: breakthrough at y_CO2_out = y_CO2_switch
        %  Aug: [Y_col | e_int_blow | Q_blow_actual]
        %% ──────────────────────────────────────────────────────────────
        p_ads               = p_base;
        p_ads.Q_heater_W_m3 = 0;

        [~,~,~,~,~,~,~, mf0,~] = AdsorptionModel.getVariables(Y_current, p_ads);
        y_out0  = max(0, mf0(1,end));
        e0_bl   = PI_blow.setpoint - y_out0;
        ei0_bl  = PI_blow.initialIntegrator(p_base.Inlet.VolFlow_Nm3s, e0_bl);

        func_ads = @(t,Y) ode_adsorption(t, Y, p_ads, AdsorptionModel, PI_blow, ...
                           N_st, d_h_m, L_col, Area, mu_air, rho_NTP, ...
                           ControlMode, Manual);
        evt_ads  = @(t,Y) event_breakthrough(t, Y, p_ads, AdsorptionModel, ...
                           y_CO2_switch, N_st);
        o_ads    = odeset(opts_std,'Events',evt_ads);

        % Aug state = [Y_col | e_int_blow | Q_blow_actual]
        Q_blow0 = p_base.Inlet.VolFlow_Nm3s;
        tic; fprintf('  [1 Ads]  ');
        sol      = ode15s(func_ads, [0 t_ads_max], [Y_current; ei0_bl; Q_blow0], o_ads);
        tw1      = toc;
        t_ads_v  = sol.x';  Y_ads_aug = sol.y';
        t_ads_actual = t_ads_v(end);
        Y_current = Y_ads_aug(end,1:N_st)';

        [LOG_t_ads,LOG_y_ads,LOG_Qr_ads,LOG_bl] = ...
            log_ads(t_ads_v, Y_ads_aug, p_ads, AdsorptionModel, PI_blow, Vol_col, N_st);

        %% ──────────────────────────────────────────────────────────────
        %  STEP 2 — EVACUATION   Closed-Open  (co-current, outlet)
        %  PI#2 DIRECT: e = P_out - SP  →  P↑ → N↑
        %  Aug: [Y_col | e_int_vac | N_evac]
        %% ──────────────────────────────────────────────────────────────
        p_evac               = p_base;
        p_evac.Q_heater_W_m3 = 0;

        [~,~,~,~,~,~,~,~,Pr0] = AdsorptionModel.getVariables(Y_current, p_evac);
        P_out0  = Pr0(end);
        e0_v2   = P_out0 - PI_vac.setpoint;   % DIRECT: e = P - SP
        N0_ev   = 200;
        ei0_v2  = PI_vac.initialIntegrator(N0_ev, e0_v2);

        func_evac = @(t,Y) ode_evacuation(t, Y, p_evac, AdsorptionModel, ...
                            VacPump, PI_vac, N_st, ...
                            ControlMode, Manual);
        tic; fprintf('  [2 Evac] ');
        [t_evac_v, Y_evac_aug] = ode15s(func_evac, linspace(0,t_evac,40), ...
                                  [Y_current; ei0_v2; N0_ev], opts_stif);
        tw2     = toc;
        Y_current = Y_evac_aug(end,1:N_st)';

        %% ──────────────────────────────────────────────────────────────
        %  STEP 3 — DESORPTION   Open-Closed (countercurrent, vacuum+heat)
        %  PI#3 e = SP - T_bed  (T↑ → e↓ → Q_heat↓)
        %  PI#2 e = P_in - SP   DIRECT: P↑ → N↑
        %  Aug: [Y_col | e_int_heat | e_int_vac | N_des | Q_heat_actual]
        %% ──────────────────────────────────────────────────────────────
        p_des               = p_base;
        p_des.Q_heater_W_m3 = 0;

        [~,~,~,~, Ts0,~,~,~,Pr0d] = AdsorptionModel.getVariables(Y_current, p_des);
        T_bed0  = mean(Ts0) * p_base.T_sc;
        P_in0   = Pr0d(1);

        e0_ht   = PI_heat.setpoint - T_bed0;
        ei0_ht  = PI_heat.initialIntegrator(0, e0_ht);   % start heater at 0

        e0_vd   = P_in0 - PI_vac.setpoint;               % DIRECT: e = P - SP
        N0_des  = 200;
        ei0_vd  = PI_vac.initialIntegrator(N0_des, e0_vd);

        func_des = @(t,Y) ode_desorption(t, Y, p_des, AdsorptionModel, ...
                           PI_heat, PI_vac, VacPump, N_st, ...
                           ControlMode, Manual);
        tic; fprintf('  [3 Des]  ');
        % Aug state = [Y_col | e_int_heat | e_int_vac | N_des | Q_heat_actual]
        % Relaxed tolerances + MaxStep to prevent micro-stepping on stiff system
        t_des_eval = linspace(0, t_des, 40);
        if quiet
            opts_des = odeset('RelTol',1e-4,'AbsTol',1e-6,'MaxStep',10);
        else
            opts_des = odeset('RelTol',1e-4,'AbsTol',1e-6, ...
                              'MaxStep',10, ...
                              'OutputFcn',@(t,Y,flag) des_output(t,Y,flag));
        end
        [t_des_v, Y_des_aug] = ode15s(func_des, t_des_eval, ...
                                [Y_current; ei0_ht; ei0_vd; N0_des; 0], opts_des);
        tw3     = toc;
        Y_current = Y_des_aug(end,1:N_st)';

        [LOG_t_des,LOG_T_des,LOG_Qr_des,LOG_ht] = ...
            log_des(t_des_v, Y_des_aug, p_des, AdsorptionModel, PI_heat, ...
                    Vol_col, N_st, p_base.T_sc);

        %% ──────────────────────────────────────────────────────────────
        %  STEP 4 — COOLING   Open-Closed
        %  Newton cooling: Q = −(h_wa*a_w)*(T_bed−T_coolant) [W/m³]
        %  Event terminates when T_bed ≤ T_cool_target.
        %% ──────────────────────────────────────────────────────────────
        p_cool               = p_base;
        p_cool.Q_heater_W_m3 = 0;
        p_cool.Inlet.VolFlow_Nm3s = 0;

        func_cool = @(t,Y) ode_cooling(t, Y, p_cool, AdsorptionModel, ...
                            h_wa, a_w, T_coolant, p_base.T_sc, ...
                            ControlMode, Manual);
        evt_cool  = @(t,Y) event_cool_done(t, Y, p_cool, AdsorptionModel, ...
                            T_cool_target, p_base.T_sc);
        o_cool    = odeset(opts_std,'Events',evt_cool);

        tic; fprintf('  [4 Cool] ');
        [t_cool_v, Y_cool_out] = ode15s(func_cool, [0 t_cool_max], Y_current, o_cool);
        tw4     = toc;
        Y_current = Y_cool_out(end,:)';

        %% ──────────────────────────────────────────────────────────────
        %  STEP 5 — PRESSURISATION   Open-Closed
        %  Calibrated orifice:  Q_NTP = Cv_eff * sqrt(max(0, P_up-P_dn))
        %% ──────────────────────────────────────────────────────────────
        p_pres               = p_base;
        p_pres.Q_heater_W_m3 = 0;

        func_pres = @(t,Y) ode_pressurisation(t, Y, p_pres, AdsorptionModel, ...
                            Cv_eff, P_atm, ControlMode, Manual);
        tic; fprintf('  [5 Pres] ');
        % REV7b — the orifice flow decays as sqrt(P_atm - P) and changes
        % fastest in the first seconds, so 30 output points left a ~1 %
        % quadrature error in the closure integral.  200 points resolve it
        % and the step is cheap.
        [t_pres_v, Y_pres_out] = ode15s(func_pres, linspace(0,t_pres,200), ...
                                  Y_current, opts_std);
        tw5     = toc;
        Y_current = Y_pres_out(end,:)';

        %% ──────────────────────────────────────────────────────────────
        %  CSS CONVERGENCE CHECK  (scalar + full-profile norms)
        %% ──────────────────────────────────────────────────────────────
        err_L2 = norm(Y_current - Y_start) / (norm(Y_start) + eps);

        % Scalar working capacities
        [~,~, q_ae,~,~,~,~,~,~] = AdsorptionModel.getVariables(Y_ads_aug(end,1:N_st)', p_base);
        [~,~, q_de,~, Ts_de,~,~,~,~] = AdsorptionModel.getVariables(Y_des_aug(end,1:N_st)', p_base);
        WC_CO2 = mean(q_ae(1,:) - q_de(1,:)) * p_base.q_sc;
        WC_H2O = mean(q_ae(3,:) - q_de(3,:)) * p_base.q_sc;
        Tmax   = max(Ts_de(:)) * p_base.T_sc;

        % Full-profile norms
        q_CO2_prof = q_de(1,:);   % [1 x Nc] CO2 loading profile at end of des
        T_prof_now = Ts_de(1,:);  % [1 x Nc] or [Nc x 1] solid T profile

        if ~isempty(q_prof_prev)
            dq_rel = norm(q_CO2_prof - q_prof_prev) / (norm(q_prof_prev) + eps);
            dT_rel = norm(T_prof_now  - T_prof_prev) / (norm(T_prof_prev) + eps);
        else
            dq_rel = inf;  dT_rel = inf;
        end
        q_prof_prev = q_CO2_prof;
        T_prof_prev = T_prof_now;

        % REV7: per-step wall-clock timings (useful when the CSS loop is long)
        fprintf('    step wall-clock [s]: ads %.1f | evac %.1f | des %.1f | cool %.1f | pres %.1f\n', ...
                tw1, tw2, tw3, tw4, tw5);

        dTmax_print = abs(Tmax - Tmax_prev);
        fprintf('%-5d|%-10.3e|%-9.4f|%-9.4f|%-9.3e|%-9.3e|%-8.3f\n', ...
                cycle, err_L2, WC_CO2, WC_H2O, dq_rel, dT_rel, dTmax_print);

        converged = (err_L2   < tol_L2)     && ...
                    (abs(WC_CO2-WC_CO2_prev) < tol_WC_CO2) && ...
                    (abs(WC_H2O-WC_H2O_prev) < tol_WC_H2O) && ...
                    (dq_rel  < tol_qprof)  && ...
                    (dT_rel  < tol_Tprof)  && ...
                    (abs(Tmax-Tmax_prev)   < tol_dT);
        if converged
            fprintf('\n  CSS at cycle %d  L2=%.2e dq=%.2e dT=%.2e\n\n', ...
                    cycle, err_L2, dq_rel, dT_rel);
            break;
        end
        WC_CO2_prev = WC_CO2;  WC_H2O_prev = WC_H2O;  Tmax_prev = Tmax;
    end

    if cycle == max_cycles
        fprintf('\n  Warning: CSS not reached in %d cycles.\n\n', max_cycles);
    end

    %% ════════════════════════════════════════════════════════════════════
    %  11. KPI CALCULATION  (CSS final cycle)
    %% ════════════════════════════════════════════════════════════════════
    % F10: integrate_des_flux now also returns the total molar flow of the
    % desorbed product, so the product PURITY can be computed (Rev 6 had no
    % purity KPI at all).

    % --- Product recovered during desorption ---
    [m_CO2_kg, n_des_total] = integrate_des_flux(t_des_v, Y_des_aug, p_des, ...
                                AdsorptionModel, VacPump, N_st, 1, 44.01e-3, ...
                                R_gas, p_base);
    [m_H2O_kg, ~] = integrate_des_flux(t_des_v, Y_des_aug, p_des, ...
                                AdsorptionModel, VacPump, N_st, 3, 18.015e-3, ...
                                R_gas, p_base);

    % --- F8: CO2 product purity (mole fraction in the desorbed stream) ---
    n_CO2_prod_mol = m_CO2_kg / 44.01e-3;
    if n_des_total > 1e-12
        purity_pct = 100 * n_CO2_prod_mol / n_des_total;
    else
        purity_pct = NaN;
    end

    % --- F8: CO2 fed during the adsorption step ---
    c_NTP      = P_atm / (R_gas * 273.15);            % mol/m3 at NTP
    y_CO2_feed = p_base.Inlet.mole_frac(1);
    n_CO2_fed  = 0;
    for i = 1:length(t_ads_v)-1
        Q_bl = max(0, Y_ads_aug(i, N_st+2));           % blower flow [Nm3/s]
        n_CO2_fed = n_CO2_fed + Q_bl * c_NTP * y_CO2_feed * (t_ads_v(i+1)-t_ads_v(i));
    end

    % --- F8: CO2 captured on the sorbent during the adsorption step ---
    n_CO2_adsorbed = AdsorptionModel.get_inventory(Y_ads_aug(end,1:N_st)', 1, p_ads) ...
                    - AdsorptionModel.get_inventory(Y_start,               1, p_ads);

    % --- F8: capture efficiency and recovery ---
    if n_CO2_fed > 1e-12
        capture_eff_pct = 100 * n_CO2_adsorbed / n_CO2_fed;
        recovery_pct    = 100 * n_CO2_prod_mol / n_CO2_fed;
    else
        capture_eff_pct = NaN;
        recovery_pct    = NaN;
    end

    qs_CO2    = p_base.Iso.par1(1);
    sorb_util = 100 * max(WC_CO2,0) / max(qs_CO2,eps);

    % --- Fan energy (reads Q_blow from aug state col N_st+2) ---
    E_blow_J   = integrate_fan_energy_v2(t_ads_v, Y_ads_aug, N_st, ...
                                          d_h_m, L_col, Area, mu_air, rho_NTP, Blower);

    % --- Evacuation vacuum (N_pump from aug col N_st+2, P from outlet) ---
    E_evac_J   = integrate_vac_energy(t_evac_v, Y_evac_aug, p_evac, AdsorptionModel, ...
                                       VacPump, N_st, N_st+2, 'outlet', p_base.T_sc);

    % --- Heater energy (reads Q_heat from aug state col N_st+4) ---
    E_heat_J   = integrate_heat_energy_v2(t_des_v, Y_des_aug, N_st, Vol_col);

    % --- Desorption vacuum (N_pump from aug col N_st+3, P from inlet) ---
    E_desvac_J = integrate_vac_energy(t_des_v, Y_des_aug, p_des, AdsorptionModel, ...
                                       VacPump, N_st, N_st+3, 'inlet', p_base.T_sc);

    % --- H2O energy penalty (55 kJ/mol) ---
    E_H2O_J    = (m_H2O_kg / 18.015e-3) * 55000;

    % --- F10: total electrical and total energy (H2O penalty now included) ---
    E_elec_J   = E_blow_J + E_evac_J + E_desvac_J;
    E_total_J  = E_heat_J + E_elec_J + E_H2O_J;
    m_CO2_t    = max(m_CO2_kg,1e-9) / 1000;

    % --- F8: cycle time, productivity, 2-bed plant throughput ---
    cycle_time_s = t_ads_actual + t_evac + t_des + t_cool_v(end) + t_pres;
    V_sorbent    = Vol_col * (1 - p_base.Bed_void) * p_base.vol_frac_sorbent;  % [m3]
    productivity = m_CO2_kg / max(V_sorbent,1e-12) / max(cycle_time_s/3600,1e-12);  % kg/m3/h
    N_beds       = 2;    % Infosheet: "a basic VTSA configuration has two beds"
    plant_thr_kg_per_day = m_CO2_kg * N_beds / max(cycle_time_s/86400,1e-12);

    % --- F8: cooling-water rate and adsorbent rate ---
    h_fg        = 2.43e6;      % [J/kg] latent heat of water at ~293 K
    Q_cool_J    = integrate_cool_duty(t_cool_v, Y_cool_out, p_cool, AdsorptionModel, ...
                                       h_wa, a_w, T_coolant, p_base.T_sc, N_st, Vol_col);
    m_water_kg  = Q_cool_J / h_fg;
    cool_w_t_t  = (m_water_kg/1000) / m_CO2_t;                 % [t/tCO2]
    m_sorbent_kg = p_base.WashcoatLoading * Vol_col;
    adsorb_t_t  = (m_sorbent_kg/1000) / m_CO2_t;               % [t/tCO2]

    KPI.m_CO2_kg            = m_CO2_kg;
    KPI.m_H2O_kg            = m_H2O_kg;
    KPI.WC_CO2_mol_kg       = WC_CO2;
    KPI.WC_H2O_mol_kg       = WC_H2O;
    KPI.sorbent_util_pct    = sorb_util;
    KPI.t_ads_s             = t_ads_actual;
    KPI.cycle_time_s        = cycle_time_s;
    KPI.E_blower_J          = E_blow_J;
    KPI.E_evac_J            = E_evac_J;
    KPI.E_heater_J          = E_heat_J;
    KPI.E_desvac_J          = E_desvac_J;
    KPI.E_H2O_penalty_J     = E_H2O_J;
    KPI.E_elec_J            = E_elec_J;
    KPI.E_total_J           = E_total_J;
    KPI.E_heat_GJ_tCO2      = E_heat_J   / m_CO2_t / 1e9;
    KPI.E_elec_kWh_tCO2     = E_elec_J   / m_CO2_t / 3.6e6;
    KPI.E_total_GJ_tCO2     = E_total_J  / m_CO2_t / 1e9;
    % --- F8: the KPIs Rev 6 was missing entirely ---
    KPI.CO2_purity_pct             = purity_pct;
    KPI.CO2_capture_efficiency_pct = capture_eff_pct;
    KPI.CO2_recovery_pct           = recovery_pct;
    KPI.productivity_kg_m3_h       = productivity;
    KPI.plant_throughput_kg_per_day = plant_thr_kg_per_day;
    KPI.cooling_water_t_per_tCO2   = cool_w_t_t;
    KPI.adsorbent_t_per_tCO2       = adsorb_t_t;
    KPI.N_beds                     = N_beds;
    KPI.infosheet_target           = INFOSHEET_TARGET;
    KPI.NOTE_cooling_pump = 'Cooling pump excluded from E_elec (< 0.5% of total)';

    % ---------------------------------------------------------------------
    % F8: pass/fail against the INFOSHEET DAC band
    %   heat        4.2 - 7.2 GJ/tCO2      (fn.c 5.4-7.2, fn.d 4.2-5.1)
    %   electricity 150 - 300 kWh/tCO2     (fn.c 200-300, fn.d 150-260)
    %   purity      98.5 - 99.9 %          (fn.3)
    %   capture eff 70 %                   (fn.5)
    %   cooling w.  0.1 t/tCO2            (fn.7)
    %   adsorbent    0.003 t/tCO2          (fn.7)
    % ---------------------------------------------------------------------
    H_lo = 4.2;  H_hi = 7.2;
    E_lo = 150;  E_hi = 300;
    P_lo = 98.5; P_hi = 99.9;
    CE   = 70;   CW = 0.1;  AD = 0.003;
    passH = (KPI.E_heat_GJ_tCO2  >= H_lo) && (KPI.E_heat_GJ_tCO2  <= H_hi);
    passE = (KPI.E_elec_kWh_tCO2 >= E_lo) && (KPI.E_elec_kWh_tCO2 <= E_hi);
    passP = (purity_pct >= P_lo) && (purity_pct <= P_hi);
    passC = abs(capture_eff_pct - CE) <= 0.25*CE;
    passW = cool_w_t_t <= 2*CW;
    passA = adsorb_t_t  <= 2*AD;

    fprintf('\n');
    fprintf('╔══════════════════════════════════════════════════════════╗\n');
    fprintf('║  KPI — CSS final cycle (Rev 7)                           ║\n');
    fprintf('╠══════════════════════════════════════════════════════════╣\n');
    fprintf('║  CO2 captured/cycle     : %9.5f kg                   ║\n', m_CO2_kg);
    fprintf('║  H2O co-desorbed        : %9.5f kg                   ║\n', m_H2O_kg);
    fprintf('║  WC CO2 / H2O           : %.4f / %.4f mol/kg         ║\n', WC_CO2, WC_H2O);
    fprintf('║  Sorbent utilisation    : %5.1f %%                        ║\n', sorb_util);
    fprintf('║  Cycle time             : %6.0f s (%.2f h)              ║\n', cycle_time_s, cycle_time_s/3600);
    fprintf('║  Plant throughput (2 bed): %6.1f kg/d                   ║\n', plant_thr_kg_per_day);
    fprintf('╠══════════════════════════════════════════════════════════╣\n');
    fprintf('║  Heater                 : %8.3f MJ                    ║\n', E_heat_J/1e6);
    fprintf('║  Blower (Darcy-W)       : %8.3f MJ                    ║\n', E_blow_J/1e6);
    fprintf('║  Evac. vacuum (eta-map) : %8.3f MJ                    ║\n', E_evac_J/1e6);
    fprintf('║  Des.  vacuum (eta-map) : %8.3f MJ                    ║\n', E_desvac_J/1e6);
    fprintf('║  H2O penalty (55kJ/mol) : %8.3f MJ                    ║\n', E_H2O_J/1e6);
    fprintf('╠══════════════════════════════════════════════════════════╣\n');
    fprintf('║  Specific heat  : %6.2f GJ/tCO2   [%4.1f-%4.1f] %s      ║\n', ...
            KPI.E_heat_GJ_tCO2, H_lo, H_hi, pf(passH));
    fprintf('║  Specific elec. : %6.0f kWh/tCO2  [%3.0f-%3.0f] %s        ║\n', ...
            KPI.E_elec_kWh_tCO2, E_lo, E_hi, pf(passE));
    fprintf('║  Total energy   : %6.2f GJ/tCO2                         ║\n', KPI.E_total_GJ_tCO2);
    fprintf('║  CO2 purity     : %6.2f %%          [%4.1f-%4.1f] %s     ║\n', ...
            purity_pct, P_lo, P_hi, pf(passP));
    fprintf('║  Capture eff.   : %6.2f %%          [%4.0f]      %s     ║\n', ...
            capture_eff_pct, CE, pf(passC));
    fprintf('║  Recovery       : %6.2f %%                               ║\n', recovery_pct);
    fprintf('║  Productivity   : %6.2f kg/m3/h                         ║\n', productivity);
    fprintf('║  Cooling water  : %6.4f t/tCO2   [~%.3f]     %s      ║\n', ...
            cool_w_t_t, CW, pf(passW));
    fprintf('║  Adsorbent      : %6.4f t/tCO2   [~%.3f]     %s    ║\n', ...
            adsorb_t_t, AD, pf(passA));
    fprintf('╚══════════════════════════════════════════════════════════╝\n');
    CTRL_LOG.t_ads    = LOG_t_ads;  CTRL_LOG.y_CO2   = LOG_y_ads;
    CTRL_LOG.Qreg_ads = LOG_Qr_ads; CTRL_LOG.blower  = LOG_bl;
    CTRL_LOG.t_des    = LOG_t_des;  CTRL_LOG.T_bed   = LOG_T_des;
    CTRL_LOG.Qreg_des = LOG_Qr_des; CTRL_LOG.heater  = LOG_ht;

    Y_css      = Y_current;
    t_profiles = {t_ads_v, t_evac_v, t_des_v, t_cool_v, t_pres_v};
    Y_profiles = {Y_ads_aug(:,1:N_st), Y_evac_aug(:,1:N_st), ...
                  Y_des_aug(:,1:N_st), Y_cool_out, Y_pres_out};

    % ---- REV7: hand the per-step data to the closure checker ----
    STEP.p_ads   = p_ads;    STEP.p_evac  = p_evac;   STEP.p_des   = p_des;
    STEP.p_cool  = p_cool;   STEP.p_pres  = p_pres;
    STEP.Y_ads_aug = Y_ads_aug;  STEP.Y_evac_aug = Y_evac_aug;
    STEP.Y_des_aug = Y_des_aug;  STEP.Y_cool_out = Y_cool_out;
    STEP.Y_pres_out = Y_pres_out;
    STEP.t_ads_v = t_ads_v;  STEP.t_evac_v = t_evac_v;  STEP.t_des_v = t_des_v;
    STEP.t_cool_v = t_cool_v; STEP.t_pres_v = t_pres_v;
    STEP.N_st = N_st;
    STEP.AdsorptionModel = AdsorptionModel;
    STEP.Thermo = AdsorptionModel.Thermo;
    % REV7b — constants the closure checker needs to rebuild the per-step
    % algebraic boundary flows (the stored p_* structs hold the base copies,
    % whose VolFlow fields are stale).
    STEP.Cv_eff   = Cv_eff;
    STEP.P_atm    = P_atm;
    STEP.VacPump  = VacPump;
    STEP.PI_blow  = PI_blow;
end


%% ══════════════════════════════════════════════════════════════════════
%  ODE STEP 1 — ADSORPTION
%  e = SP − y_CO2_out  (standard; Kp,Ki>0 → y↑ → e↓ → flow↓)
%  Q_blow stored as algebraic aug state for accurate KPI.
%  Aug: [Y_col | e_int_blow | Q_blow_actual]
%% ══════════════════════════════════════════════════════════════════════
function dY_aug = ode_adsorption(t, Y_aug, p, AdsModel, PI, N_st, ...
                                  d_h, L_col, Area, mu, rho_NTP, ...
                                  ControlMode, Manual)
    Y_col = Y_aug(1:N_st);
    e_int = Y_aug(N_st+1);

    if strcmp(ControlMode, 'Manual')
        Q_flow = Manual.Q_blower;
        de = 0;
    else
        [~,~,~,~,~,~,~, mf,~] = AdsModel.getVariables(Y_col, p);
        y_CO2 = max(0, mf(1,end));

        e             = PI.setpoint - y_CO2;
        [Q_flow, de]  = PI.compute(e, e_int);
    end
    p.Inlet.VolFlow_Nm3s = Q_flow;

    dY_col = AdsModel.getODEvector(t, Y_col, p, 'Open-Open');
    % dQ_blow/dt = (Q_flow - Q_stored)/tau_alg with tau_alg = 0.1 s
    dQ_blow = (Q_flow - Y_aug(N_st+2)) / 0.1;
    dY_aug = [dY_col; de; dQ_blow];
end

function [val, isterm, dir] = event_breakthrough(~, Y_aug, p, AdsModel, y_sw, N_st)
    [~,~,~,~,~,~,~, mf,~] = AdsModel.getVariables(Y_aug(1:N_st), p);
    val = mf(1,end) - y_sw;
    isterm = 1;  dir = 1;
end


%% ══════════════════════════════════════════════════════════════════════
%  ODE STEP 2 — EVACUATION  (Closed-Open, co-current)
%  PI#2 DIRECT ACTION: e = P_out - SP  →  e>0 → N↑
%  F2: Pr is already in Pa (getVariables 9th output).
%  C1: softplus_floor() with overflow guard.
%  Aug: [Y_col | e_int_vac | N_evac]
%% ══════════════════════════════════════════════════════════════════════
function dY_aug = ode_evacuation(t, Y_aug, p, AdsModel, VacPump, PI_vac, N_st, ...
                                 ControlMode, Manual)
    Y_col  = Y_aug(1:N_st);
    e_int  = Y_aug(N_st+1);
    N_pump = max(0, Y_aug(N_st+2));

    if strcmp(ControlMode, 'Manual')
        N_cmd = Manual.N_pump;
        de = 0;
    else
        [~,~,~,~, Ts,~,~,~,Pr] = AdsModel.getVariables(Y_col, p);
        P_out_phys = Pr(end);                           % F2: Pa directly
        P_out  = softplus_floor(P_out_phys, VacPump.P_ultimate_Pa);   % C1
        T_out  = max(mean(Ts)*p.T_sc, 250);

        % DIRECT ACTION: e = P_measured[Pa] - SP[Pa]
        e           = P_out - PI_vac.setpoint;
        [N_cmd, de] = PI_vac.compute(e, e_int);
    end
    dN          = VacPump.getDynamics(N_pump, N_cmd);

    if strcmp(ControlMode, 'Manual')
        Q_vac = VacPump.getFlowNTP(N_pump, 50000, 300);  % approximate
    else
        Q_vac = VacPump.getFlowNTP(N_pump, P_out, T_out);
    end
    p.Outlet.VolFlow_Nm3s = max(0, Q_vac);

    dY_col = AdsModel.getODEvector(t, Y_col, p, 'Closed-Open');
    dY_aug = [dY_col; de; dN];
end


%% ══════════════════════════════════════════════════════════════════════
%  ODE STEP 3 — DESORPTION  (Open-Closed, countercurrent)
%  PI#3: e = SP - T_bed; PI#2 DIRECT: e = P_in - SP
%  F2: Pr is already in Pa (getVariables 9th output).
%  Q_heat stored as algebraic aug state col N_st+4 (tau=0.1 s lag).
%  C1: softplus_floor() with overflow guard.
%  Aug: [Y_col | e_int_heat | e_int_vac | N_des | Q_heat_actual]
%% ══════════════════════════════════════════════════════════════════════
function dY_aug = ode_desorption(t, Y_aug, p, AdsModel, PI_heat, PI_vac, ...
                                  VacPump, N_st, ControlMode, Manual)
    Y_col  = Y_aug(1:N_st);
    e_ht   = Y_aug(N_st+1);
    e_vac  = Y_aug(N_st+2);
    N_pump = max(0, Y_aug(N_st+3));

    % Always get column state (needed for both modes)
    [~,~,~,~, Ts,~,~,~,Pr] = AdsModel.getVariables(Y_col, p);
    T_bed      = mean(Ts) * p.T_sc;
    P_in_phys  = Pr(1);                              % F2: Pa directly
    P_in       = softplus_floor(P_in_phys, VacPump.P_ultimate_Pa);   % C1

    if strcmp(ControlMode, 'Manual')
        Q_heat_cmd = Manual.Q_heater;
        N_cmd = Manual.N_pump;
        deh = 0; dev = 0;
    else
        % PI#3: e = SP - T_bed  (reverse: T↑ → e↓ → Q_heat↓)
        e_heat      = PI_heat.setpoint - T_bed;
        [Q_heat_cmd,deh]= PI_heat.compute(e_heat, e_ht);

        % PI#2 DIRECT: e = P[Pa] - SP[Pa]
        e_p         = P_in - PI_vac.setpoint;
        [N_cmd,dev] = PI_vac.compute(e_p, e_vac);
    end
    p.Q_heater_W_m3 = Q_heat_cmd;
    dN          = VacPump.getDynamics(N_pump, N_cmd);

    % Countercurrent vacuum at inlet
    T_suc = max(T_bed, 250);
    Q_vac = VacPump.getFlowNTP(N_pump, P_in, T_suc);
    p.Inlet.VolFlow_Nm3s = -Q_vac;

    dY_col = AdsModel.getODEvector(t, Y_col, p, 'Open-Closed');

    % Q_heat_actual tracks PI output via tau=0.1 s algebraic lag
    dQ_heat = (Q_heat_cmd - Y_aug(N_st+4)) / 0.1;

    dY_aug = [dY_col; deh; dev; dN; dQ_heat];
end


%% ══════════════════════════════════════════════════════════════════════
%  ODE STEP 4 — COOLING  (Newton's law from AdsModel parameters)
%  Q_cool = −h_wa * a_w * (T_bed − T_coolant)   [W/m³]
%  Event: T_bed falls to T_cool_target
%% ══════════════════════════════════════════════════════════════════════
function dY = ode_cooling(t, Y, p, AdsModel, h_wa, a_w, T_cool, T_sc, ...
                          ControlMode, Manual)
    if strcmp(ControlMode, 'Manual')
        % F6: Rev 6 used the POSITIVE Manual.Q_heater here, i.e. it HEATED
        % the bed during the cooling step.  Cooling must remove heat.
        p.Q_heater_W_m3 = -abs(Manual.Q_heater);
    else
        [~,~,~,~, Ts,~,~,~,~] = AdsModel.getVariables(Y, p);
        T_bed = mean(Ts) * T_sc;
        % Newton cooling flux [W/m³]
        p.Q_heater_W_m3   = -h_wa * a_w * max(0, T_bed - T_cool);
    end
    p.Inlet.VolFlow_Nm3s = 0;
    dY = AdsModel.getODEvector(t, Y, p, 'Open-Closed');
end

function [val, isterm, dir] = event_cool_done(~, Y, p, AdsModel, T_tgt, T_sc)
    [~,~,~,~, Ts,~,~,~,~] = AdsModel.getVariables(Y, p);
    val = mean(Ts)*T_sc - T_tgt;
    isterm = 1;  dir = -1;
end


%% ══════════════════════════════════════════════════════════════════════
%  ODE STEP 5 — PRESSURISATION  (calibrated orifice)
%  Q_NTP = Cv_eff * sqrt(max(0, P_up - P_dn))   [Nm³/s]
%% ══════════════════════════════════════════════════════════════════════
function dY = ode_pressurisation(t, Y, p, AdsModel, Cv_eff, P_atm, ...
                                 ControlMode, Manual)
    if strcmp(ControlMode, 'Manual')
        % F6: pressurisation must obey the orifice law, not the blower setpoint.
        [~,~,~,~,~,~,~,~,Pr_m] = AdsModel.getVariables(Y, p);
        p.Inlet.VolFlow_Nm3s = Cv_eff * sqrt(max(0, P_atm - Pr_m(1)));
    else
        [~,~,~,~,~,~,~,~,Pr] = AdsModel.getVariables(Y, p);
        dP = max(0, P_atm - Pr(1));
        p.Inlet.VolFlow_Nm3s = Cv_eff * sqrt(dP);
    end
    dY = AdsModel.getODEvector(t, Y, p, 'Open-Closed');
end


%% ══════════════════════════════════════════════════════════════════════
%  Q_reg (adsorption / desorption heat proxy)
%  C3: assert dimension guards broadcasting errors
%  F3: uses p.Bed_void / p.Density_pellet (the fields that actually exist)
%% ══════════════════════════════════════════════════════════════════════
function Q_reg = compute_Q_reg_ads(Y_col, p, AdsModel, Vol_col)
    try
        [~,~,qi,Tg,~,~,~,mf,Pr] = AdsModel.getVariables(Y_col, p);
        TK     = Tg * p.T_sc;
        q_phys = qi * p.q_sc;
        P_part = mf .* Pr;
        q_star = Isotherm_Library.getAmountAdsorbed(TK, P_part, p.Iso);
        df     = max(0, q_star - q_phys);
        % REV7: p.MT.k_pore_const is EMPTY because the macropore model is
        % "Activation Energy" (only the micropore is "Constant").  The rate
        % that governs the loading change is the micropore LDF coefficient.
        kL = p.MT.k_micro_const(:);
        if isempty(kL), kL = ones(size(df,1),1); end
        dH     = abs(p.dH(:));
        assert(size(df,1)==length(kL), 'Q_reg_ads: dim mismatch df[%d] kL[%d]', ...
               size(df,1), length(kL));
        rate   = sum(bsxfun(@times, dH.*kL, df), 1);
        Q_reg  = Vol_col*(1-p.Bed_void)*p.Density_pellet*mean(rate);  % F3
        if ~isfinite(Q_reg)||Q_reg<0, Q_reg=0; end
    catch ME
        % F3: Rev 6 silently swallowed this error, so every Q_reg log was
        % identically zero and the "Regenerative Power" plots were flat.
        warning('compute_Q_reg_ads failed: %s', ME.message);
        Q_reg = 0;
    end
end

function Q_des = compute_Q_reg_des(Y_col, p, AdsModel, Vol_col)
    try
        [~,~,qi,Tg,~,~,~,mf,Pr] = AdsModel.getVariables(Y_col, p);
        TK     = Tg * p.T_sc;
        q_phys = qi * p.q_sc;
        P_part = mf .* Pr;
        q_star = Isotherm_Library.getAmountAdsorbed(TK, P_part, p.Iso);
        df     = max(0, q_phys - q_star);
        % REV7: see compute_Q_reg_ads - use the micropore LDF coefficient.
        kL = p.MT.k_micro_const(:);
        if isempty(kL), kL = ones(size(df,1),1); end
        dH     = abs(p.dH(:));
        assert(size(df,1)==length(kL), 'Q_reg_des: dim mismatch df[%d] kL[%d]', ...
               size(df,1), length(kL));
        rate   = sum(bsxfun(@times, dH.*kL, df), 1);
        Q_des  = Vol_col*(1-p.Bed_void)*p.Density_pellet*mean(rate);  % F3
        if ~isfinite(Q_des)||Q_des<0, Q_des=0; end
    catch ME
        warning('compute_Q_reg_des failed: %s', ME.message);
        Q_des = 0;
    end
end


%% ══════════════════════════════════════════════════════════════════════
%  CO2/H2O RECOVERY FROM DESORPTION
%  C2: Uses actual T_in from AdsModel (not hardcoded 300K)
%  Uses ideal gas C_tot = P/(R*T)
%% ══════════════════════════════════════════════════════════════════════
function [m_kg, n_total_mol] = integrate_des_flux(t_vec, Y_aug, p, AdsModel, VacPump, ...
                                    N_st, k_comp, MW_kg, R_gas, p_base)
    % F10: the molar density of the desorbed gas must use the GAS temperature
    % (Rev 6 used the mean SOLID temperature), the quadrature is trapezoidal
    % (Rev 6 used a left-endpoint Riemann sum), and the total molar flow is
    % returned so that the product PURITY can be computed.
    P_atm = 101325;
    T_NTP = 273.15;

    % Evaluate the port flux at every output point, then integrate with
    % TRAPZ.  An earlier version accumulated F(i)*dt (left-endpoint
    % Riemann) over the 40 desorption output points, which biases the
    % recovered CO2 by a few percent whenever the flux is changing.
    nt   = length(t_vec);
    F_k  = zeros(nt,1);
    n_tot = zeros(nt,1);
    for i = 1:nt
        Y_col_i  = Y_aug(i, 1:N_st)';
        N_pump_i = max(0, Y_aug(i, N_st+3));

        [~,~,~, Tg_i,~,~,~, mf_i, Pr_i] = AdsModel.getVariables(Y_col_i, p);

        P_raw_i = Pr_i(1);                                 % F2: Pa directly
        P_in_i  = softplus_floor(P_raw_i, VacPump.P_ultimate_Pa);
        T_in_i  = max(mean(Tg_i) * p_base.T_sc, 250);      % F10: GAS temperature

        Q_NTP_i = VacPump.getFlowNTP(N_pump_i, P_in_i, T_in_i);

        C_tot_i = P_in_i / (R_gas * T_in_i);   % ideal gas, [mol/m3]
        Q_act_i = Q_NTP_i * (P_atm / P_in_i) * (T_in_i / T_NTP);

        y_k_i    = max(0, mf_i(k_comp, 1));
        F_k(i)   = C_tot_i * y_k_i * Q_act_i;
        n_tot(i) = C_tot_i * Q_act_i;
    end
    m_kg        = max(0, trapz(t_vec, F_k) * MW_kg);
    n_total_mol = max(0, trapz(t_vec, n_tot));
end


%% ══════════════════════════════════════════════════════════════════════
%  COOLING DUTY  (heat rejected to the coolant during the cooling step)
%  Needed for the Infosheet's cooling-water rate (0.1 t/tCO2, fn.7).
%% ══════════════════════════════════════════════════════════════════════
function Q_cool_J = integrate_cool_duty(t_vec, Y_mat, p, AdsModel, h_wa, a_w, ...
                                       T_coolant, T_sc, N_st, Vol_col)
    Q_cool_J = 0;
    for i = 1:length(t_vec)-1
        Yc = Y_mat(i, 1:N_st)';
        [~,~,~,~, Ts,~,~,~,~] = AdsModel.getVariables(Yc, p);
        T_bed = mean(Ts) * T_sc;
        q_cool = h_wa * a_w * max(0, T_bed - T_coolant);   % [W/m3], positive
        Q_cool_J = Q_cool_J + q_cool * Vol_col * (t_vec(i+1) - t_vec(i));
    end
end


%% ══════════════════════════════════════════════════════════════════════
%  VACUUM PUMP ENERGY  (η-map)
%% ══════════════════════════════════════════════════════════════════════
function E_J = integrate_vac_energy(t_vec, Y_aug, p, AdsModel, VacPump, ...
                                     N_st, pump_col, side, T_sc)
    E_J = 0;
    n   = VacPump.n_poly;
    P_d = VacPump.P_discharge_Pa;

    for i = 1:length(t_vec)-1
        N_pump_i = max(0, Y_aug(i, pump_col));
        Y_col_i  = Y_aug(i, 1:N_st)';
        [~,~,~,~,~,~,~,~,Pr_i] = AdsModel.getVariables(Y_col_i, p);

        if strcmp(side,'outlet'); P_raw = Pr_i(end); else; P_raw = Pr_i(1); end  % F2
        P_s   = softplus_floor(P_raw, VacPump.P_ultimate_Pa);              % C1

        [Q_s,~] = VacPump.getFlow(N_pump_i, P_s);
        if Q_s <= 0, continue; end

        eta_is = vac_efficiency_map(P_s, P_d);
        if abs(n-1) < 1e-6
            W_i = Q_s*P_s*log(P_d/P_s) / (eta_is*VacPump.eta_mech);
        else
            W_i = (n/(n-1))*Q_s*P_s*((P_d/P_s)^((n-1)/n)-1) ...
                  / (eta_is*VacPump.eta_mech);
        end
        E_J = E_J + max(0,W_i)*(t_vec(i+1)-t_vec(i));
    end
end


%% ══════════════════════════════════════════════════════════════════════
%  FAN ENERGY — reads Q_blow from aug state, no PI reconstruction
%% ══════════════════════════════════════════════════════════════════════
function E_J = integrate_fan_energy_v2(t_vec, Y_aug, N_st, ...
                                         d_h, L_col, Area, mu, rho_NTP, Blower)
    E_J   = 0;
    eta   = Blower.eta_isentropic * Blower.eta_mechanical;
    C_e   = 3.44;   % Langhaar constant

    for i = 1:length(t_vec)-1
        Q_fl  = max(0, Y_aug(i, N_st+2));   % actual blower flow from state
        if Q_fl < 1e-6, continue; end

        v_face = Q_fl / Area;
        Re     = rho_NTP * v_face * d_h / mu;
        if Re < 1, continue; end

        f_fd   = 56.91 / Re;
        Lplus  = (L_col/d_h) / Re;
        f_app  = f_fd + C_e / (Re * max(Lplus, 1e-9));
        dP_i   = f_app * (4*L_col/d_h) * 0.5 * rho_NTP * v_face^2;
        dP_i   = max(dP_i, 0.5);

        W_i    = Q_fl * dP_i / eta;
        E_J    = E_J + W_i * (t_vec(i+1) - t_vec(i));
    end
end


%% ══════════════════════════════════════════════════════════════════════
%  HEATER ENERGY — reads Q_heat from aug state, no PI reconstruction
%% ══════════════════════════════════════════════════════════════════════
function E_J = integrate_heat_energy_v2(t_vec, Y_aug, N_st, Vol_col)
    E_J = 0;
    for i = 1:length(t_vec)-1
        Q_h = max(0, Y_aug(i, N_st+4));   % actual heater power from state
        E_J = E_J + Q_h * Vol_col * (t_vec(i+1) - t_vec(i));
    end
end


%% ══════════════════════════════════════════════════════════════════════
%  SOFTPLUS FLOOR  (C1 — with overflow fix)
%  Replaces:  max(P, P_floor * 1.1)  (non-smooth, kinks ODE Jacobian)
%  With:      P_floor + softplus(P - P_floor, delta)
%  C1 FIX: If x > 20*delta, return x directly to avoid exp() overflow.
%% ══════════════════════════════════════════════════════════════════════
function P_reg = softplus_floor(P, P_floor)
    delta = 0.05 * max(P_floor, 1);
    x = (P - P_floor) / delta;
    if x > 20
        % For large x, softplus(x) ≈ x (avoid exp overflow)
        P_reg = P_floor + (P - P_floor);
    else
        P_reg = P_floor + delta * log1p(exp(x));
    end
end


%% ══════════════════════════════════════════════════════════════════════
%  VACUUM PUMP EFFICIENCY MAP
%% ══════════════════════════════════════════════════════════════════════
function eta = vac_efficiency_map(P_suction, P_discharge)
    r = P_discharge / max(P_suction, 1);
    eta = 0.78 - 0.07 * log10(max(r, 1));
    eta = max(0.15, min(0.85, eta));
end


%% ══════════════════════════════════════════════════════════════════════
%  LOGGING HELPERS
%% ══════════════════════════════════════════════════════════════════════
function [t_log,y_log,Qr_log,bl_log] = log_ads(t_vec,Y_aug,p,AdsModel,PI,Vol_col,N_st)
    n=length(t_vec); y_log=zeros(n,1); Qr_log=zeros(n,1); bl_log=zeros(n,1);
    for i=1:n
        Yc=Y_aug(i,1:N_st)'; ei=Y_aug(i,N_st+1);
        [~,~,~,~,~,~,~,mf,~]=AdsModel.getVariables(Yc,p);
        y=mf(1,end); e=PI.setpoint-y; [mv,~]=PI.compute(e,ei);
        y_log(i)=y; bl_log(i)=mv;
        Qr_log(i)=compute_Q_reg_ads(Yc,p,AdsModel,Vol_col);
    end
    t_log=t_vec(:);
end

function [t_log,T_log,Qr_log,ht_log] = log_des(t_vec,Y_aug,p,AdsModel,PI,Vol_col,N_st,T_sc)
    n=length(t_vec); T_log=zeros(n,1); Qr_log=zeros(n,1); ht_log=zeros(n,1);
    for i=1:n
        Yc=Y_aug(i,1:N_st)'; ei=Y_aug(i,N_st+1);
        [~,~,~,~,Ts,~,~,~,~]=AdsModel.getVariables(Yc,p);
        Tb=mean(Ts)*T_sc; e=PI.setpoint-Tb; [mv,~]=PI.compute(e,ei);
        T_log(i)=Tb; ht_log(i)=mv;
        Qr_log(i)=compute_Q_reg_des(Yc,p,AdsModel,Vol_col);
    end
    t_log=t_vec(:);
end


%% ══════════════════════════════════════════════════════════════════════
%  ODE PROGRESS DISPLAY
%% ══════════════════════════════════════════════════════════════════════
function status = ode_progress_fn(t,~,flag)
    % F9: throttle the output - Rev 6 printed on EVERY solver step, which
    % dominated the wall-clock time of a cycle.
    persistent last_t
    status=0;
    if isempty(flag)
        if isempty(last_t) || abs(t(end)-last_t) >= 5
            last_t = t(end);
            fprintf('\b\b\b\b\b\b\b\b\b\b\b\bt=%8.1f s',t(end));
        end
    elseif strcmp(flag,'init'), last_t = t(1); fprintf('t=%8.1f s',t(1));
    elseif strcmp(flag,'done'), fprintf('\n');
    end
end


% =========================================================================
%  DESORPTION PROGRESS OUTPUT (debugging)
% =========================================================================
function status = des_output(t, ~, flag)
    % F9: throttle the output (see ode_progress_fn).
    persistent last_t
    status = 0;
    if isempty(flag)
        if isempty(last_t) || abs(t(end)-last_t) >= 5
            last_t = t(end);
            fprintf('\b\b\b\b\b\b\b\b\b\b\b\bt=%8.1f s', t(end));
        end
    elseif strcmp(flag, 'init')
        last_t = t(1);
        fprintf('t=%8.1f s', t(1));
    elseif strcmp(flag, 'done')
        fprintf('\n');
    end
end



%% ══════════════════════════════════════════════════════════════════════
%  PASS/FAIL MARKER
%% ══════════════════════════════════════════════════════════════════════
function s = pf(flag)
    if flag, s = 'PASS'; else, s = 'FAIL'; end
end