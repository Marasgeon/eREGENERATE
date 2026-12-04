% =========================================================================
% run_DAC_VTSA_rev7.m   —   THE entry point for the Rev 7 VTSA DAC model
% =========================================================================
% This is the ONE file to run for the whole procedure:
%
%     addpath('Rev7');   % or just run this file from the Rev7 folder
%     run_DAC_VTSA_rev7
%
% It does, in order:
%   1. puts Rev7/ on the MATLAB path and checks for class-name clashes
%   2. runs the full 5-step VTSA cycle  (adsorption -> evacuation ->
%      desorption -> cooling -> pressurisation), to cyclic steady state on
%      the full profile or for one complete cycle on the quick profile
%   3. prints the KPI report, including PASS/FAIL against the Infosheet
%      DAC band
%   4. runs the mass / energy balance closure check
%   5. plots the cycle profiles
%
% -------------------------------------------------------------------------
% PROFILES  (edit PROFILE below, or set it in the caller)
% -------------------------------------------------------------------------
%   'quick'  ~ 1-3 min wall clock     ONE complete physical cycle.
%            The step durations are the physical defaults; only the number
%            of CSS cycles is limited to one.  Use this for a first look,
%            for checking a parameter change, or for a regression run.
%   'full'   hours of wall clock       up to 10 CSS cycles, 7200 s
%            adsorption.  Only run this deliberately.
%
%   The column model is VERY stiff (thin-channel monolith plus a ~1 s
%   micropore LDF time constant).  Measured after the Rev7b fixes: one
%   complete cycle (2287 s simulated) takes ~104 s of wall clock, of which
%   adsorption ~14 s and desorption ~44 s.  That is a property of the
%   inherited stiffness, not of the Rev 7 fixes (open item O5).
%
% -------------------------------------------------------------------------
% CLASS-NAME CLASH WARNING
% -------------------------------------------------------------------------
%   DAC2/ and Rev7/ both define a class named AdsorptionModel_Library_HMB.
%   They CANNOT be on the MATLAB path at the same time — whichever was added
%   last wins, and the other then fails with
%       "Unrecognized property 'wall_thickness_m'"
%   This script checks for that and warns you.
% =========================================================================

%% ---- Profile -------------------------------------------------------
PROFILE = 'quick';     % 'quick' | 'full'
% -------------------------------------------------------------------------

fprintf('\n==============================================================\n');
fprintf(' DAC VTSA Rev 7 — full procedure\n');
fprintf('==============================================================\n');

%% ---- 1. Path + clash check -----------------------------------------
this_dir = fileparts(mfilename('fullpath'));
if isempty(this_dir), this_dir = pwd; end
addpath(this_dir);

hits = which('AdsorptionModel_Library_HMB','-all');
if numel(hits) > 1
    warning('run_DAC_VTSA_rev7:moreThanOne', ...
        ['More than one AdsorptionModel_Library_HMB is on the path:\n  %s\n' ...
         'DAC2/ and Rev7/ define the same class name and cannot coexist. ' ...
         'rmpath the one you do not want.'], strjoin(hits, sprintf('\n  ')));
end

switch upper(PROFILE)
    case 'FULL'
        opts = struct('max_cycles', 10, 't_ads_max', 7200, 'quiet', false);
        fprintf('Profile: FULL   (up to 10 CSS cycles, 7200 s adsorption) — hours\n');
    otherwise
        % QUICK = ONE complete physical cycle.  The step durations are the
        % physical defaults (evac 120 s, des 600 s, cool max 600 s, pres
        % 180 s); only the number of CSS cycles is limited to one.  Do NOT
        % shorten t_des here: the combined solid+vessel thermal mass is
        % ~3.8e5 J/m3K over 1 m3, so heating from 293 K to 373 K at the
        % 80 kW/m3 heater ceiling needs ~300 s of full power.  A 180 s
        % desorption physically cannot reach the setpoint.
        opts = struct('max_cycles', 1, 't_ads_max', 7200, 'quiet', true);
        fprintf('Profile: QUICK  (1 full cycle) — a few minutes\n');
end

%% ---- 2. Run the cycle ----------------------------------------------
t0 = tic;
[~, t_profiles, Y_profiles, KPI, CTRL_LOG, STEP] = DAC_VTSA_Integrated_update(opts);
t_total = toc(t0);
fprintf('\nCycle finished in %.1f s (%.2f h)\n', t_total, t_total/3600);

%% ---- 3. KPI report --------------------------------------------------
fprintf('\n=== FINAL RESULTS ===\n');
fprintf('CO2 captured per cycle   : %.5f kg\n', KPI.m_CO2_kg);
fprintf('H2O co-desorbed          : %.5f kg\n', KPI.m_H2O_kg);
fprintf('CO2 product purity       : %.2f %%      [Infosheet DAC 98.5-99.9]\n', KPI.CO2_purity_pct);
fprintf('CO2 capture efficiency   : %.2f %%      [Infosheet DAC 70]\n', KPI.CO2_capture_efficiency_pct);
fprintf('CO2 recovery             : %.2f %%\n', KPI.CO2_recovery_pct);
fprintf('Working capacity CO2     : %.4f mol/kg\n', KPI.WC_CO2_mol_kg);
fprintf('Sorbent utilisation      : %.1f %%\n', KPI.sorbent_util_pct);
fprintf('Cycle time               : %.0f s (%.2f h)  [Infosheet fn.c 4-6 h]\n', ...
        KPI.cycle_time_s, KPI.cycle_time_s/3600);
fprintf('--- Energy ---\n');
fprintf('Heater                   : %.3f MJ\n', KPI.E_heater_J/1e6);
fprintf('Blower                   : %.3f MJ\n', KPI.E_blower_J/1e6);
fprintf('Evacuation vacuum        : %.3f MJ\n', KPI.E_evac_J/1e6);
fprintf('Desorption vacuum        : %.3f MJ\n', KPI.E_desvac_J/1e6);
fprintf('H2O penalty              : %.3f MJ\n', KPI.E_H2O_penalty_J/1e6);
fprintf('--- Specific Energy ---\n');
fprintf('Specific heat            : %.2f GJ/tCO2  [Infosheet DAC 4.2-7.2]\n', KPI.E_heat_GJ_tCO2);
fprintf('Specific electrical      : %.0f kWh/tCO2 [Infosheet DAC 150-300]\n', KPI.E_elec_kWh_tCO2);
fprintf('Specific total           : %.2f GJ/tCO2\n', KPI.E_total_GJ_tCO2);
fprintf('--- Other ---\n');
fprintf('Cooling water            : %.4f t/tCO2  [Infosheet 0.1]\n', KPI.cooling_water_t_per_tCO2);
fprintf('Adsorbent                : %.4f t/tCO2  [Infosheet 0.003]\n', KPI.adsorbent_t_per_tCO2);
fprintf('Productivity             : %.2f kg/m3/h\n', KPI.productivity_kg_m3_h);
fprintf('Plant throughput (2 bed) : %.1f kg/day\n', KPI.plant_throughput_kg_per_day);

%% ---- 4. Mass / energy balance closure --------------------------------
fprintf('\n');
mass_energy_check(STEP);

%% ---- 5. Plots --------------------------------------------------------
% Under `matlab -batch` there is no display, and figure creation is the
% peak-memory point of the whole run; skip it there so an automated run
% cannot be OOM-killed after the physics has already converged.
if batchStartupOptionUsed
    fprintf('\n(matlab -batch: profile plots skipped)\n');
else
figure('Name','DAC VTSA Rev 7 — Profiles');

subplot(2,3,1);
plot(t_profiles{1}, CTRL_LOG.y_CO2*1e6, 'b-', 'LineWidth', 1.5);
xlabel('Time [s]'); ylabel('y_{CO2,out} [ppm]');
title('Adsorption — CO2 Breakthrough'); grid on;

subplot(2,3,2);
plot(t_profiles{1}, CTRL_LOG.blower, 'b-', 'LineWidth', 1.5);
xlabel('Time [s]'); ylabel('Q_{blower} [Nm³/s]');
title('Adsorption — Blower Flow'); grid on;

subplot(2,3,3);
plot(t_profiles{3}, CTRL_LOG.T_bed, 'r-', 'LineWidth', 1.5);
xlabel('Time [s]'); ylabel('T_{bed} [K]');
title('Desorption — Bed Temperature'); grid on;

subplot(2,3,4);
plot(t_profiles{3}, CTRL_LOG.heater, 'r-', 'LineWidth', 1.5);
xlabel('Time [s]'); ylabel('Q_{heater} [W/m³]');
title('Desorption — Heater Power'); grid on;

subplot(2,3,5);
plot(t_profiles{1}, CTRL_LOG.Qreg_ads, 'b-', 'LineWidth', 1.5);
xlabel('Time [s]'); ylabel('Q_{reg,ads} [W]');
title('Adsorption — Regenerative Power'); grid on;

subplot(2,3,6);
plot(t_profiles{3}, CTRL_LOG.Qreg_des, 'r-', 'LineWidth', 1.5);
xlabel('Time [s]'); ylabel('Q_{reg,des} [W]');
title('Desorption — Regenerative Power'); grid on;

sgtitle('DAC VTSA Rev 7 — Cycle Profiles');
end
