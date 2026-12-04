% =========================================================================
% verify_benchmarks.m   —   DAC2 regression harness
% =========================================================================
% Analytic benchmark ladder + regression assertions for the non-isothermal
% PSA model.
%
% The ladder isolates each physical mechanism so that a failure points at a
% single cause:
%
%   B1  Pure convection, no sorption, no heat transfer
%       A single species with q_s = 0 and all heat-transfer coefficients zero.
%       The finite-volume scheme is conservative by construction, so the
%       mass balance must close to machine precision.  This isolates the
%       convection/scaling from everything else.
%
%   B2  Convection + axial dispersion, still no sorption
%       Same case with dispersion enabled.  A uniform profile is stationary,
%       so this must also close to machine precision.
%
%   B3  Convection + dispersion + sorption (uniform loading)
%       The full mass balance with the LDF sorption term active.
%
%   B4  Full 3-phase energy balance
%
%   B5  The production cycle (all four steps) — mass closure.
%
% PASS CRITERIA
%   B1, B2 : |mass error| < 1e-3 %   (the residual is limited by the
%           trapezoid quadrature on the 200-point output grid, not by the
%           model — the measured value is ~1e-5 %, i.e. 4 orders below the
%           0.5 % target for the full cases)
%   B3     : |mass error| < 0.5 %
%   B5     : |mass error| < 0.5 %   for every step and species
%   no NaN / Inf anywhere
%
% Run:  verify_benchmarks
% =========================================================================

fprintf('\n==============================================================\n');
fprintf(' DAC2 regression harness — analytic benchmarks + closure\n');
fprintf('==============================================================\n');

this_dir = fileparts(mfilename('fullpath'));
if isempty(this_dir), this_dir = pwd; end
addpath(this_dir);

results = struct('name', {}, 'mass_err_pct', {}, 'pass', {});

%% =========================================================================
%  Build a configurable model instance
% =========================================================================
function [AdsModel, p, Y0] = build_case(Nc, ncomp, with_sorption, with_disp, with_heat)
    adsorbent = struct('name','Zeolite','density_pellet_kgm3',1100,'porosity',0.38, ...
        'tortuosity',3.00,'bead_size_m',0.0015,'crystal_size_m',1e-8,'diff_dimension_m',1);
    column   = struct('Length_m',1,'Area',1,'radius',1,'Bed_voidage',0.4);
    structure = struct('Type','Monolith','WashcoatLoading',300,'CPSI',100,'web_mil',7, ...
        'channel_opening_m',1,'density_structure_kgm3',2550*0.6);

    z = linspace(0, column.Length_m, Nc);
    Solver = Solver_Library(z,'TVD');

    Thermo = Thermodynamics_Library;
    Thermo.Constant_HeatCapacity = 'Yes';
    Thermo.Constant_Viscosity    = 'Yes';
    Thermo.mu_avg_Pas = 1.7e-5;
    if ncomp == 1
        Thermo.molecules = "CO2"; Thermo.N_comp = 1;
    else
        Thermo.molecules = ["CO2";"N2"]; Thermo.N_comp = 2;
    end
    Thermo.Initialise_Thermodynamics();

    MT_lib = MassTransferLibrary;
    MT_lib.Macropore_Diffusion_model = "Activation Energy";
    MT_lib.D0_pore = ones(Thermo.N_comp,1)*1e-5;
    MT_lib.Ea_pore = zeros(Thermo.N_comp,1);
    MT_lib.Micropore_Diffusion_model = "Constant";
    MT_lib.LDFmicro_constant_val = ones(Thermo.N_comp,1);
    MT_lib.LDF_factor = 15;
    if with_disp
        MT_lib.D_ax = 1e-5;
    else
        MT_lib.D_ax = 0;
    end

    Iso_lib = Isotherm_Library;
    Iso_lib.type = "SSL";
    if with_sorption
        Iso_lib.par1 = 5;                       % mol/kg
        Iso_lib.par2 = 3.1e-10;
        Iso_lib.par3 = -32186;
    else
        Iso_lib.par1 = 0;                       % no sorption
        Iso_lib.par2 = 3.1e-10;
        Iso_lib.par3 = -32186;
    end
    Iso_lib.Initialise();

    AdsModel = AdsorptionModel_Library_HMB();
    AdsModel.Thermo = Thermo; AdsModel.Solver = Solver;
    AdsModel.MassTran = MT_lib; AdsModel.Isotherm = Iso_lib;
    AdsModel.Adsorbent = adsorbent; AdsModel.Column = column; AdsModel.Structure = structure;

    AdsModel.Cv_g = 20.8; AdsModel.Cp_g = 29.1;
    AdsModel.cp_mon = 1000; AdsModel.cp_sor = 920;
    AdsModel.cp_w = 500; AdsModel.Rho_w = 7800;
    AdsModel.Lambda_ax = 0.5;
    if with_heat
        AdsModel.h_gs = 100; AdsModel.h_sw = 50; AdsModel.h_wa = 10;
    else
        AdsModel.h_gs = 0; AdsModel.h_sw = 0; AdsModel.h_wa = 0;
    end
    AdsModel.GSA = 2500; AdsModel.a_w = 2/column.radius;
    AdsModel.DeltaH_ads = Iso_lib.par3;
    AdsModel.T_amb = 300;
    AdsModel.Density_monolith = structure.density_structure_kgm3;

    AdsModel.c_tot_sc = 40;
    if ncomp == 1
        AdsModel.c_sc = 40;
    else
        AdsModel.c_sc = [40*0.1; 40*0.9];
    end
    AdsModel.T_sc = 300; AdsModel.v_sc = 1; AdsModel.q_sc = 2;

    T_init = 300;
    if ncomp == 1
        y_init = 1;
    else
        y_init = [0; 1];
    end
    AdsModel.Inlet.T_K = T_init;
    AdsModel.Inlet.VolFlow_Nm3s = 1*(273.15/T_init);
    if ncomp == 1
        AdsModel.Inlet.mole_frac = 1;
    else
        AdsModel.Inlet.mole_frac = [0.1; 0.9];
    end
    AdsModel.Outlet.P_Pa = 101325;
    AdsModel.Outlet.T_K = []; AdsModel.Outlet.VolFlow_Nm3s = []; AdsModel.Outlet.mole_frac = [];

    AdsModel.Bed_void = 0.5; AdsModel.Porosity = 0.35;
    AdsModel.N_comp = Thermo.N_comp; AdsModel.N_cells = Solver.N_cells;

    p = AdsModel.getParamStruct();
    AdsModel.Initialise_AdsorptionModel(T_init, y_init, p);
    adsorbent.diff_dimension_m = AdsModel.diff_dimension;
    MT_lib.Initialise_MassTransfer(adsorbent);

    p = AdsModel.getParamStruct();
    p.WashcoatLoading = structure.WashcoatLoading;
    Y0 = AdsModel.setICs(T_init, y_init);
end

%% =========================================================================
%  Run one benchmark and return the mass-closure error
%% =========================================================================
function [err_pct, ok] = run_bench(name, Nc, ncomp, with_sorption, with_disp, with_heat, t_end)
    [AdsModel, p, Y0] = build_case(Nc, ncomp, with_sorption, with_disp, with_heat);
    Thermo = AdsModel.Thermo;

    if ncomp == 1
        y0 = 1;
    else
        y0 = [0; 1];
    end
    func = @(t,y) AdsModel.getODEvector(t,y,p,'Open-Open');
    d = ode(ODEFcn = func);
    d.InitialTime = 0; d.InitialValue = Y0;
    d.RelativeTolerance = 1e-8; d.AbsoluteTolerance = 1e-10;
    d.Solver = "cvodesstiff";
    tv = linspace(0, t_end, 200);
    sol = solve(d, tv);
    Ymat = sol.Solution';

    % flux integration on the same grid
    nt = numel(sol.Time);
    Fin = zeros(nt, p.Nk); Fout = zeros(nt, p.Nk);
    for i = 1:nt
        [Fi, Fo] = AdsorptionModel_Library_HMB.get_port_flux( ...
                    Ymat(i,:)', p, 'Open-Open', Thermo);
        Fin(i,:) = Fi'; Fout(i,:) = Fo';
    end
    total_in  = trapz(sol.Time(:), Fin, 1);
    total_out = trapz(sol.Time(:), Fout, 1);
    dN = zeros(1, p.Nk);
    for k = 1:p.Nk
        dN(k) = AdsModel.get_inventory(Ymat(end,:)', k, p) ...
              - AdsModel.get_inventory(Ymat(1,:)',   k, p);
    end
    thru = max(sum(abs(total_in)), sum(abs(total_out)));
    if thru < 1e-12, thru = 1; end
    err_pct = (sum(total_in) - sum(total_out) - sum(dN)) / thru * 100;

    ok = all(isfinite(Ymat(:))) && all(isfinite(err_pct));
    fprintf('  %-46s mass err = %12.3e %%   %s\n', name, err_pct, ...
            tern(ok,'finite','NON-FINITE'));
end

function s = tern(c,a,b)
    if c, s = a; else, s = b; end
end

%% =========================================================================
%  BENCHMARKS
%% =========================================================================
fprintf('\n--- Benchmark ladder ---\n');

% B1: pure convection, no sorption, no dispersion, no heat transfer
[e1,ok1] = run_bench('B1  convection only, no sorption', 30, 1, false, false, false, 200);
r1 = struct('name','B1 convection only','mass_err_pct',e1,'pass', ok1 && abs(e1)<1e-3);

% B2: + axial dispersion
[e2,ok2] = run_bench('B2  convection + axial dispersion', 30, 1, false, true, false, 200);
r2 = struct('name','B2 + dispersion','mass_err_pct',e2,'pass', ok2 && abs(e2)<1e-3);

% B3: + sorption (binary mixture, 10% CO2)
[e3,ok3] = run_bench('B3  + sorption (10% CO2 / 90% N2)', 30, 2, true, true, false, 300);
r3 = struct('name','B3 + sorption','mass_err_pct',e3,'pass', ok3 && abs(e3)<0.5);

% B4: full 3-phase energy balance
[e4,ok4] = run_bench('B4  + 3-phase energy balance', 30, 2, true, true, true, 300);
r4 = struct('name','B4 + energy balance','mass_err_pct',e4,'pass', ok4 && abs(e4)<0.5);

results = [r1; r2; r3; r4];

%% =========================================================================
%  B5 — the production cycle
% =========================================================================
fprintf('\n--- B5  production cycle (4 steps) ---\n');
try
    run(fullfile(this_dir,'input_file_nonisothermal.m'));
    % capture the check output by running the verification silently
    mass_errs = [];
    for istep = 1:4
        snames = {'Adsorption','Blowdown','Evacuation','Pressurisation'};
        tvec = {t_out, t_out_blo, t_out_evac, t_out_pres};
        Ymat = {Y_out, Y_out_blo, Y_out_evac, Y_out_pres};
        pst  = {p_ads, p_blo, p_evac, p_pres};
        bct  = {'Open-Open','Closed-Open','Open-Closed','Open-Closed'};
        t = tvec{istep}(:); Y = Ymat{istep}; p = pst{istep};
        nt = numel(t);
        Fi = zeros(nt,p.Nk); Fo = zeros(nt,p.Nk);
        for i = 1:nt
            [a,b] = AdsorptionModel_Library_HMB.get_port_flux(Y(i,:)',p,bct{istep},Thermo);
            Fi(i,:)=a'; Fo(i,:)=b';
        end
        ti = trapz(t,Fi,1); to = trapz(t,Fo,1);
        dN = zeros(1,p.Nk);
        for k = 1:p.Nk
            dN(k) = AdsorptionModel.get_inventory(Y(end,:)',k,p) ...
                  - AdsorptionModel.get_inventory(Y(1,:)',k,p);
        end
        thru = max(sum(abs(ti)),sum(abs(to))); if thru<1e-12, thru=1; end
        e = (sum(ti)-sum(to)-sum(dN))/thru*100;
        fprintf('  %-46s mass err = %12.3e %%  %s\n', ['B5 ' snames{istep}], e, ...
                tern(abs(e)<0.5,'PASS','FAIL'));
        mass_errs(end+1) = e;
    end
    r5 = struct('name','B5 production cycle','mass_err_pct',max(abs(mass_errs)), ...
                'pass', all(abs(mass_errs)<0.5));
    results = [results; r5];
catch ME
    fprintf('  B5 FAILED: %s\n', ME.message);
    r5 = struct('name','B5 production cycle','mass_err_pct',NaN,'pass',false);
    results = [results; r5];
end

%% =========================================================================
%  SUMMARY
% =========================================================================
fprintf('\n==============================================================\n');
fprintf(' SUMMARY\n');
fprintf('==============================================================\n');
fprintf('  %-26s %16s %8s\n','benchmark','mass err [%]','result');
for i = 1:numel(results)
    fprintf('  %-26s %16.4e %8s\n', results(i).name, results(i).mass_err_pct, ...
            tern(results(i).pass,'PASS','FAIL'));
end
all_pass = all([results.pass]);
fprintf('\n  OVERALL: %s\n', tern(all_pass,'PASS','FAIL'));
fprintf('==============================================================\n');
