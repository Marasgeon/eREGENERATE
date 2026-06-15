% =========================================================================
% input_file_nonisothermal.m
%
% Non-isothermal PSA cycle simulation: Adsorption → Blowdown → Evacuation
% → Pressurisation.
%
% PERFORMANCE CONVENTION:
%   getParamStruct() is called ONCE per step and passed into the ODE via a
%   closure.  This means the ODE solver never touches MATLAB class property
%   lookup (obj.X) during integration — struct field access is ~3-5x faster.
%   Any parameter that changes between steps (e.g. p.Outlet.VolFlow_Nm3s)
%   is modified on the struct directly before calling solve().
% =========================================================================

%% ---- Adsorbent properties ----
adsorbent = struct( ...
    'name',                'Zeolite', ...
    'density_pellet_kgm3', 1100, ...
    'porosity',            0.38, ...
    'tortuosity',          3.00, ...
    'bead_size_m',         0.0015, ...
    'crystal_size_m',      1e-8, ...
    'diff_dimension_m',    1);

%% ---- Column geometry ----
column = struct( ...
    'Length_m',   1, ...
    'Area',       1, ...
    'radius',     1, ...
    'Bed_voidage',0.4);

%% ---- Monolith structure ----
structure = struct( ...
    'Type',                   'Monolith', ...
    'WashcoatLoading',        300, ...
    'CPSI',                   100, ...
    'web_mil',                7, ...
    'channel_opening_m',      1, ...
    'density_structure_kgm3', 2550 * 0.6);

%% ---- Discretisation ----
Num_discretisation_cells = 30;
z      = linspace(0, column.Length_m, Num_discretisation_cells);
Solver = Solver_Library(z, 'TVD');

%% ---- Thermodynamics library ----
Thermo = Thermodynamics_Library;
Thermo.Constant_HeatCapacity = 'Yes';   % Use Cp_avg (faster; disable for rigour)
Thermo.Constant_Viscosity    = 'Yes';   % Use mu_avg (faster; disable for rigour)
Thermo.mu_avg_Pas            = 1.7e-5;
Thermo.molecules             = ["CO2"; "N2"];
Thermo.N_comp                = numel(Thermo.molecules);
Thermo.Initialise_Thermodynamics();     % Builds species property vectors

%% ---- Mass transfer library ----
MT_lib = MassTransferLibrary;
MT_lib.Macropore_Diffusion_model = "Activation Energy";
MT_lib.D0_pore                   = [1e-5; 2e-5];   % [Nk x 1] column
MT_lib.Ea_pore                   = [0;    0   ];   % zero Ea → constant D0
MT_lib.Micropore_Diffusion_model = "Constant";
MT_lib.LDFmicro_constant_val     = ones(Thermo.N_comp, 1);  % [s^-1]
MT_lib.LDF_factor                = 15;   % placeholder; overwritten for Monolith
MT_lib.D_ax                      = 1e-5;

%% ---- Isotherm library ----
Iso_lib      = Isotherm_Library;
Iso_lib.type = "SSL";
qs_molkg     = 5;
b0           = [3.1e-10; 1e-9];      % [Nk x 1] column
DeltaH       = [-32186; -14875];     % [Nk x 1] J/mol (negative = exothermic)
Iso_lib.par1 = qs_molkg;
Iso_lib.par2 = b0;
Iso_lib.par3 = DeltaH;
Iso_lib.Initialise();   % Forces column vectors; pre-divides ΔH/R in getParamStruct

%% ---- Adsorption model ----
AdsorptionModel = AdsorptionModel_Library_HMB();

% Link sub-libraries
AdsorptionModel.Thermo   = Thermo;
AdsorptionModel.Solver   = Solver;
AdsorptionModel.MassTran = MT_lib;
AdsorptionModel.Isotherm = Iso_lib;

% Link geometry structures
AdsorptionModel.Adsorbent = adsorbent;
AdsorptionModel.Column    = column;
AdsorptionModel.Structure = structure;

% ---- Energy balance parameters ----
AdsorptionModel.Cv_g      = 20.8;    % J/mol/K  (isochoric, approx diatomic mix)
AdsorptionModel.Cp_g      = 29.1;    % J/mol/K  (isobaric)
AdsorptionModel.cp_mon    = 1000;    % J/kg/K   (cordierite monolith)
AdsorptionModel.cp_sor    = 920;     % J/kg/K   (zeolite)
AdsorptionModel.cp_w      = 500;     % J/kg/K   (steel wall)
AdsorptionModel.Rho_w     = 7800;    % kg/m^3
AdsorptionModel.Lambda_ax = 0.5;     % W/m/K    (effective axial conductivity)
AdsorptionModel.h_gs      = 100;     % W/m^2/K  (gas–solid)
AdsorptionModel.h_sw      = 50;      % W/m^2/K  (solid–wall)
AdsorptionModel.h_wa      = 10;      % W/m^2/K  (wall–ambient / insulation)
AdsorptionModel.GSA       = 2500;    % m^2/m^3  (geometric surface area)
AdsorptionModel.a_w       = 2 / column.radius;  % m^-1 (wall area/volume)
AdsorptionModel.DeltaH_ads = DeltaH;             % linked to isotherm ΔH [J/mol]
AdsorptionModel.T_amb      = 300;    % K
AdsorptionModel.Density_monolith = structure.density_structure_kgm3;

% ---- Scaling parameters (set to reference/characteristic values) ----
AdsorptionModel.c_tot_sc = 40;              % mol/m^3  (reference total conc.)
AdsorptionModel.c_sc     = [40*0.1; 40*0.9]; % mol/m^3  (per-component reference)
AdsorptionModel.T_sc     = 300;             % K
AdsorptionModel.v_sc     = 1;               % m/s
AdsorptionModel.q_sc     = 2;              % mol/kg

%% ---- Initial conditions ----
T_init = 300;          % [K]
y_init = [0; 1];       % CO2 / N2 mole fractions (clean column, pure N2)

AdsorptionModel.Inlet.T_K           = T_init;
AdsorptionModel.Inlet.VolFlow_Nm3s  = 1 * (273.15 / T_init);  % volumetric at NTP
AdsorptionModel.Inlet.mole_frac     = [0.1; 0.9];  % feed: 10% CO2, 90% N2
AdsorptionModel.Outlet.P_Pa         = 101325;       % [Pa] outlet pressure (fixed)
AdsorptionModel.Outlet.T_K          = [];
AdsorptionModel.Outlet.VolFlow_Nm3s = [];
AdsorptionModel.Outlet.mole_frac    = [];

% Build initial parameter struct (used by Initialise and setICs)
% IMPORTANT: always call getParamStruct() AFTER all properties are set.
AdsorptionModel.Bed_void = 0.5; AdsorptionModel.Porosity = 0.35;
p = AdsorptionModel.getParamStruct();

% Initialise model geometry and pressure profile
AdsorptionModel.Initialise_AdsorptionModel(T_init, y_init,p);
AdsorptionModel.N_comp = Thermo.N_comp;

% Initialise mass transfer geometry factors (uses adsorbent.diff_dimension_m
% which may have been updated by Initialise_AdsorptionModel for Monolith case)
adsorbent.diff_dimension_m = AdsorptionModel.diff_dimension;
MT_lib.Initialise_MassTransfer(adsorbent);

% Build the flat IC vector (dimensionless)
IC_vector = AdsorptionModel.setICs(T_init, y_init);

%% =========================================================================
%  STEP 1 — ADSORPTION  (Open-Open, feed enters at inlet)
% =========================================================================
t_end_ads = 1000;   % [s]

% Rebuild param struct to capture any geometry updates from Initialise
p = AdsorptionModel.getParamStruct();
p.WashcoatLoading = structure.WashcoatLoading;

% ODE closure: captures 'p' by value — no object property lookup during solve
func_ads = @(t, y) AdsorptionModel.getODEvector(t, y, p, 'Open-Open');

d = ode(ODEFcn = func_ads);
d.InitialTime      = 0;
d.InitialValue     = IC_vector;
d.RelativeTolerance = 1e-6;
d.Solver           = "cvodesstiff";

fprintf('Solving adsorption step (0 → %d s)...\n', t_end_ads);
tic
sol      = solve(d, linspace(0, t_end_ads, 100));
t_ads    = toc;
fprintf('  Done in %.2f s\n', t_ads);

t_out = sol.Time;
Y_out = sol.Solution';

%% =========================================================================
%  STEP 2 — BLOWDOWN  (Closed-Open, outlet purge)
% =========================================================================
t_end_blo = 200;   % [s]

% Modify only the fields that change for this step
p.Outlet.VolFlow_Nm3s = 1;   % [Nm^3/s] prescribed outlet flow
% Inlet remains closed (enforced inside getBC for 'Closed-Open')

func_blo = @(t, y) AdsorptionModel.getODEvector(t, y, p, 'Closed-Open');

d = ode(ODEFcn = func_blo);
d.InitialTime       = 0;
d.InitialValue      = Y_out(end, :)';
d.RelativeTolerance = 1e-8;
d.Solver            = "cvodesstiff";

fprintf('Solving blowdown step (0 → %d s)...\n', t_end_blo);
tic
sol      = solve(d, linspace(0, t_end_blo, 1000));
t_blo    = toc;
fprintf('  Done in %.2f s\n', t_blo);

t_out_blo = sol.Time;
Y_out_blo = sol.Solution';

%% =========================================================================
%  STEP 3 — EVACUATION  (Open-Closed, reverse flow from inlet)
% =========================================================================
t_end_evac = 100;   % [s]

p.Inlet.VolFlow_Nm3s = -0.5;   % negative = counter-current (out through inlet)

func_evac = @(t, y) AdsorptionModel.getODEvector(t, y, p, 'Open-Closed');

d = ode(ODEFcn = func_evac);
d.InitialTime       = 0;
d.InitialValue      = Y_out_blo(end, :)';
d.RelativeTolerance = 1e-8;
d.Solver            = "cvodesstiff";

fprintf('Solving evacuation step (0 → %d s)...\n', t_end_evac);
tic
sol       = solve(d, linspace(0, t_end_evac, 100));
t_evac    = toc;
fprintf('  Done in %.2f s\n', t_evac);

t_out_evac = sol.Time;
Y_out_evac = sol.Solution';

%% =========================================================================
%  STEP 4 — PRESSURISATION  (Open-Closed, forward flow, outlet closed)
% =========================================================================
t_end_pres = 5;   % [s]

p.Inlet.VolFlow_Nm3s = 1;   % forward flow to re-pressurise

func_pres = @(t, y) AdsorptionModel.getODEvector(t, y, p, 'Open-Closed');

d = ode(ODEFcn = func_pres);
d.InitialTime       = 0;
d.InitialValue      = Y_out_evac(end, :)';
d.RelativeTolerance = 1e-8;
d.Solver            = "cvodesstiff";

fprintf('Solving pressurisation step (0 → %d s)...\n', t_end_pres);
tic
sol       = solve(d, linspace(0, t_end_pres, 100));
t_pres    = toc;
fprintf('  Done in %.2f s\n', t_pres);

t_out_pres = sol.Time;
Y_out_pres = sol.Solution';

fprintf('\nAll steps complete.\n');
fprintf('  Adsorption: %.2f s | Blowdown: %.2f s | Evacuation: %.2f s | Pressurisation: %.2f s\n', ...
        t_ads, t_blo, t_evac, t_pres);

