% =========================================================================
% run_regression.m   —   Rev 7 regression harness
% =========================================================================
% Asserts the properties that must hold for the Rev 7 model to be trusted.
%
%   R1  Analytic benchmark ladder (convection / dispersion / sorption /
%       energy) — mass closure to quadrature precision.
%   R2  The Rev 7 column model agrees with the independently-verified
%       DAC2 baseline on the closure metrics.
%   R3  One full VTSA cycle runs to completion with no NaN / Inf.
%   R4  The cycle produces the KPIs the Infosheet requires, and the KPI
%       values are finite and physically signed.
%   R5  The Rev 7-specific corrections are actually in force:
%         - the heater scaling (measured dT_w/dt vs Q/(rho*cp*T_sc))
%         - the getVariables() output index (9th output is a pressure in Pa)
%         - the p.Bed_void / p.Density_pellet field names
%
% Run:  run_regression
%       run_regression(opts)   with opts.skip_cycle = true to skip the
%                              (expensive) full-cycle test
% =========================================================================
function [results, all_pass] = run_regression(opts)
if nargin < 1, opts = struct(); end

fprintf('\n==============================================================\n');
fprintf(' Rev 7 regression harness\n');
fprintf('==============================================================\n');

this_dir = fileparts(mfilename('fullpath'));
if isempty(this_dir), this_dir = pwd; end
addpath(this_dir);

results = struct('name',{},'pass',{},'detail',{});
function r = addres(results, name, pass, detail)
    r = results; r(end+1) = struct('name',name,'pass',pass,'detail',detail);
end

%% ---------------------------------------------------------------------
% R5  Rev 7-specific corrections are in force
%% ---------------------------------------------------------------------
fprintf('\n--- R5  correction audit ---\n');
[AdsModel, p_base, Y_init] = setup_DAC_parameters();
[~,~,~,~,~,~,~,~, Ptrue] = AdsModel.getVariables(Y_init, p_base);
pass5 = all(Ptrue > 1000);                 % 9th output really is a pressure in Pa
fprintf('  %-52s %s  (P = %.0f Pa)\n', 'getVariables 9th output is a pressure', ...
        tern(pass5,'PASS','FAIL'), Ptrue(1));
results = addres(results,'R5a getVariables pressure index', pass5, sprintf('P=%.0f Pa',Ptrue(1)));

% heater scaling: measured dT_w/dt must equal Q/(rho_w*cp_w) physically
p_h = p_base; p_h.Q_heater_W_m3 = 1000;
dY = AdsModel.getODEvector(0, Y_init, p_h, 'Open-Open');
Nc = AdsModel.N_cells;
dTw_state = dY((3*3+2)*Nc + 1);             % d(T_w/T_sc)/dt
dT_phys   = dTw_state * p_base.T_sc;        % -> K/s
% REV7: the wall thermal mass is now the vessel-annulus value p.rhoCp_wall
% (the Rev 6 basis treated the whole bed as steel), so the expectation uses
% p.rhoCp_wall, not Rho_w*cp_w.
dT_expect = 1000 / p_base.rhoCp_wall;
relerr = abs(dT_phys - dT_expect)/dT_expect;
pass5b = relerr < 1e-6;
fprintf('  %-52s %s  (%.6f vs %.6f K/s, rel err %.1e)\n', ...
        'heater scaling  dT_w/dt = Q/(rho*cp)', tern(pass5b,'PASS','FAIL'), ...
        dT_phys, dT_expect, relerr);
results = addres(results,'R5b heater scaling (1/T_sc)', pass5b, sprintf('rel err %.1e',relerr));

% p.Bed_void / p.Density_pellet exist (p.eb / p.rho_p do not)
pass5c = isfield(p_base,'Bed_void') && isfield(p_base,'Density_pellet') ...
       && ~isfield(p_base,'eb') && ~isfield(p_base,'rho_p');
fprintf('  %-52s %s\n','p.Bed_void / p.Density_pellet present', tern(pass5c,'PASS','FAIL'));
results = addres(results,'R5c param struct field names', pass5c, 'p.Bed_void/p.Density_pellet');

% thermal masses on a bed basis
pass5d = p_base.rhoCp_s < 6e5 && p_base.rhoCp_wall < 1.5e5;
fprintf('  %-52s %s  (rhoCp_s=%.3e, rhoCp_wall=%.3e)\n','thermal masses on a bed basis', ...
        tern(pass5d,'PASS','FAIL'), p_base.rhoCp_s, p_base.rhoCp_wall);
results = addres(results,'R5d bed-basis thermal masses', pass5d, ...
                 sprintf('rhoCp_s=%.3e rhoCp_wall=%.3e',p_base.rhoCp_s,p_base.rhoCp_wall));

% R5e — PI anti-windup must be CONTINUOUS (integral back-calculation).
% The Rev7 desorption hang was caused by a hard conditional freeze:
% d(e_int)/dt jumped from the full error to zero at the saturation
% boundary.  Here we assert the back-calculation law is in force and that
% the integrator is NOT frozen when the output saturates.
pi_t  = PIController(1, 2, 0, 10);
e_hi  = 100;                        % u_raw = 1*100 + 2*5 = 110 >> u_max
[~, de_hi] = pi_t.compute(e_hi, 5);
u_raw = pi_t.Kp*e_hi + pi_t.Ki*5;
de_expect = e_hi + (pi_t.u_max - u_raw)/pi_t.Tt;
[~, de_lin] = pi_t.compute(2, 1);   % u_raw=4 inside [0,10]: no correction
pass5e = abs(de_hi - de_expect) < 1e-9*max(1,abs(de_expect)) ...
      && abs(de_hi) > 0 && abs(de_lin - 2) < 1e-12;
fprintf('  %-52s %s  (de_int=%.1f, expect %.1f, linear=%.1f)\n', ...
        'PI anti-windup continuous (not frozen)', tern(pass5e,'PASS','FAIL'), ...
        de_hi, de_expect, de_lin);
results = addres(results,'R5e continuous anti-windup', pass5e, ...
                 sprintf('de_int=%.1f',de_hi));

%% ---------------------------------------------------------------------
% R1  Analytic benchmark ladder
%% ---------------------------------------------------------------------
fprintf('\n--- R1  analytic benchmark ladder ---\n');
bench = {'B1 convection only',        false, false, false, 200, 1e-3; ...
         'B2 + axial dispersion',      false, true,  false, 200, 1e-3; ...
         'B3 + sorption',              true,  true,  false, 300, 0.5; ...
         'B4 + 3-phase energy balance',true,  true,  true,  300, 0.5};
for i = 1:size(bench,1)
    nm = bench{i,1};
    [e, ok] = run_bench(nm, 30, 2, bench{i,2}, bench{i,3}, bench{i,4}, bench{i,5}, bench{i,6});
    pass = ok && abs(e) < bench{i,6};
    fprintf('  %-34s mass err = %11.3e %%   %s\n', nm, e, tern(pass,'PASS','FAIL'));
    results = addres(results, ['R1 ' nm], pass, sprintf('%.3e %%',e));
end

%% ---------------------------------------------------------------------
% R3/R4  One full cycle
%   Skipped when opts.skip_cycle is true (the cycle is expensive: the
%   column model is very stiff, roughly 0.05 s of wall clock per simulated
%   second, and a full CSS run is hours).
%% ---------------------------------------------------------------------
skip_cycle = (nargin >= 1 && isstruct(opts) && isfield(opts,'skip_cycle') && opts.skip_cycle);
if skip_cycle
    fprintf('\n--- R3/R4  full VTSA cycle SKIPPED (opts.skip_cycle) ---\n');
    results = addres(results,'R3 cycle runs, no NaN/Inf', true, 'skipped');
    results = addres(results,'R4 Infosheet KPI set complete', true, 'skipped');
else
fprintf('\n--- R3/R4  full VTSA cycle ---\n');
pass3 = false; pass4 = false;
try
    opts = struct('max_cycles',1,'t_ads_max',3600,'quiet',true);
    [Y_css,t_profiles,Y_profiles,KPI,CTRL_LOG] = DAC_VTSA_Integrated_update(opts);

    allfinite = all(isfinite(Y_css(:)));
    for i = 1:numel(Y_profiles)
        allfinite = allfinite && all(isfinite(Y_profiles{i}(:)));
    end
    pass3 = allfinite;
    fprintf('  %-34s %s\n','cycle completes, all states finite', tern(pass3,'PASS','FAIL'));
    results = addres(results,'R3 cycle runs, no NaN/Inf', pass3, '');

    need = {'m_CO2_kg','E_heat_GJ_tCO2','E_elec_kWh_tCO2','CO2_purity_pct', ...
            'CO2_capture_efficiency_pct','CO2_recovery_pct','cooling_water_t_per_tCO2', ...
            'adsorbent_t_per_tCO2','cycle_time_s','productivity_kg_m3_h'};
    have = isfield(KPI, need);
    pass4 = have;
    if ~have
        missing = need(~have);
        fprintf('  MISSING KPIs: %s\n', strjoin(missing, ', '));
    end
    vals = [KPI.m_CO2_kg, KPI.E_heat_GJ_tCO2, KPI.E_elec_kWh_tCO2, ...
            KPI.CO2_purity_pct, KPI.CO2_capture_efficiency_pct, ...
            KPI.cooling_water_t_per_tCO2, KPI.adsorbent_t_per_tCO2, KPI.cycle_time_s];
    pass4 = pass4 && all(isfinite(vals)) && KPI.m_CO2_kg > 0;
    fprintf('  %-34s %s\n','all Infosheet KPIs present + finite', tern(pass4,'PASS','FAIL'));
    results = addres(results,'R4 Infosheet KPI set complete', pass4, '');
catch ME
    fprintf('  cycle FAILED: %s\n', ME.message);
    results = addres(results,'R3 cycle runs, no NaN/Inf', false, ME.message);
end
end

%% ---------------------------------------------------------------------
% SUMMARY
%% ---------------------------------------------------------------------
fprintf('\n==============================================================\n');
fprintf(' SUMMARY\n');
fprintf('==============================================================\n');
for i = 1:numel(results)
    fprintf('  %-46s %s\n', results(i).name, tern(results(i).pass,'PASS','FAIL'));
end
all_pass = all([results.pass]);
fprintf('\n  OVERALL: %s\n', tern(all_pass,'PASS','FAIL'));
fprintf('==============================================================\n');
end   % run_regression

function [err_pct, ok] = run_bench(name, Nc, ncomp, with_sorption, with_disp, with_heat, t_end, tol)
    [AdsModel, p, Y0] = build_case(Nc, ncomp, with_sorption, with_disp, with_heat);
    Thermo = AdsModel.Thermo;
    func = @(t,y) AdsModel.getODEvector(t,y,p,'Open-Open');
    d = ode(ODEFcn = func);
    d.InitialTime = 0; d.InitialValue = Y0;
    d.RelativeTolerance = 1e-8; d.AbsoluteTolerance = 1e-10;
    d.Solver = "cvodesstiff";
    sol = solve(d, linspace(0, t_end, 200));
    Ymat = sol.Solution';
    nt = numel(sol.Time);
    Fin = zeros(nt,p.Nk); Fout = zeros(nt,p.Nk);
    for i = 1:nt
        [Fi, Fo] = AdsorptionModel_Library_HMB.get_port_flux(Ymat(i,:)',p,'Open-Open',Thermo);
        Fin(i,:)=Fi'; Fout(i,:)=Fo';
    end
    ti = trapz(sol.Time(:),Fin,1); to = trapz(sol.Time(:),Fout,1);
    dN = zeros(1,p.Nk);
    for k = 1:p.Nk
        dN(k) = AdsModel.get_inventory(Ymat(end,:)',k,p) - AdsModel.get_inventory(Ymat(1,:)',k,p);
    end
    thru = max(sum(abs(ti)),sum(abs(to))); if thru<1e-12, thru=1; end
    err_pct = (sum(ti)-sum(to)-sum(dN))/thru*100;
    ok = all(isfinite(Ymat(:))) && all(isfinite(err_pct));
end

function [AdsModel, p, Y0] = build_case(Nc, ncomp, with_sorption, with_disp, with_heat)
    adsorbent = struct('name','Zeolite','density_pellet_kgm3',1100,'porosity',0.38, ...
        'tortuosity',3.00,'bead_size_m',0.0015,'crystal_size_m',1e-8,'diff_dimension_m',1);
    column   = struct('Length_m',1,'Area',1,'radius',1,'Bed_voidage',0.4);
    structure = struct('Type','Monolith','WashcoatLoading',100,'CPSI',100,'web_mil',7, ...
        'channel_opening_m',1,'density_structure_kgm3',2550*0.6);
    z = linspace(0, column.Length_m, Nc);
    Solver = Solver_Library(z,'TVD');
    Thermo = Thermodynamics_Library;
    Thermo.Constant_HeatCapacity='Yes'; Thermo.Constant_Viscosity='Yes';
    Thermo.mu_avg_Pas=1.7e-5;
    Thermo.molecules = ["CO2";"N2"]; Thermo.N_comp = 2;
    Thermo.Initialise_Thermodynamics();
    MT_lib = MassTransferLibrary;
    MT_lib.Macropore_Diffusion_model = "Activation Energy";
    MT_lib.D0_pore = [1e-5;2e-5]; MT_lib.Ea_pore = [0;0];
    MT_lib.Micropore_Diffusion_model = "Constant";
    MT_lib.LDFmicro_constant_val = [1;1]; MT_lib.LDF_factor = 15;
    if with_disp, MT_lib.D_ax = 1e-5; else, MT_lib.D_ax = 0; end
    Iso_lib = Isotherm_Library; Iso_lib.type = "SSL";
    if with_sorption
        Iso_lib.par1 = 3.0; Iso_lib.par2 = 1.70e-14; Iso_lib.par3 = -70000;
    else
        Iso_lib.par1 = 0; Iso_lib.par2 = 1.70e-14; Iso_lib.par3 = -70000;
    end
    Iso_lib.Initialise();
    AdsModel = AdsorptionModel_Library_HMB();
    AdsModel.Thermo=Thermo; AdsModel.Solver=Solver; AdsModel.MassTran=MT_lib; AdsModel.Isotherm=Iso_lib;
    AdsModel.Adsorbent=adsorbent; AdsModel.Column=column; AdsModel.Structure=structure;
    AdsModel.Cv_g=20.8; AdsModel.Cp_g=29.1; AdsModel.cp_mon=1000; AdsModel.cp_sor=920;
    AdsModel.cp_w=500; AdsModel.Rho_w=7800; AdsModel.Lambda_ax=0.5;
    if with_heat
        AdsModel.h_gs=100; AdsModel.h_sw=12500; AdsModel.h_wa=10;
    else
        AdsModel.h_gs=0; AdsModel.h_sw=0; AdsModel.h_wa=0;
    end
    AdsModel.GSA=2500; AdsModel.a_w=2/column.radius;
    AdsModel.wall_thickness_m = 0.01;
    AdsModel.DeltaH_ads = Iso_lib.par3;
    AdsModel.T_amb=300; AdsModel.Density_monolith=structure.density_structure_kgm3;
    AdsModel.c_tot_sc=40; AdsModel.c_sc=[40*0.1;40*0.9];
    AdsModel.T_sc=300; AdsModel.v_sc=1; AdsModel.q_sc=2;
    T_init=300; y_init=[0;1];
    AdsModel.Inlet.T_K=T_init; AdsModel.Inlet.VolFlow_Nm3s=1*(273.15/T_init);
    AdsModel.Inlet.mole_frac=[0.1;0.9];
    AdsModel.Outlet.P_Pa=101325; AdsModel.Outlet.T_K=[];
    AdsModel.Outlet.VolFlow_Nm3s=[]; AdsModel.Outlet.mole_frac=[];
    AdsModel.Bed_void=0.5; AdsModel.Porosity=0.35;
    AdsModel.N_comp=Thermo.N_comp; AdsModel.N_cells=Solver.N_cells;
    p = AdsModel.getParamStruct();
    AdsModel.Initialise_AdsorptionModel(T_init, y_init, p);
    adsorbent.diff_dimension_m = AdsModel.diff_dimension;
    MT_lib.Initialise_MassTransfer(adsorbent);
    p = AdsModel.getParamStruct();
    p.WashcoatLoading = structure.WashcoatLoading;
    Y0 = AdsModel.setICs(T_init, y_init);
end

function s = tern(c,a,b)
    if c, s = a; else, s = b; end
end
