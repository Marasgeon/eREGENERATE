function [AdsorptionModel, p, IC_vector, adsorbent, column, structure] = setup_DAC_parameters()
    % setup_DAC_parameters.m
    %
    % Configures the Direct Air Capture (DAC) VTSA cycle parameters.
    % Models a ternary mixture: CO2, N2, H2O on Zeolite 13X.

    %% ---- Setup Sorbent, Column, Structure ----
    adsorbent = struct('name', 'Zeolite 13X', 'density_pellet_kgm3', 1100, ...
        'porosity', 0.38, 'tortuosity', 3.00, 'bead_size_m', 0.0015, ...
        'crystal_size_m', 1e-8, 'diff_dimension_m', 1);

    column = struct('Length_m', 1, 'Area', 1, 'radius', 1, 'Bed_voidage', 0.4);

    % REV7 — WashcoatLoading is the mass of sorbent per m3 of bed.  Rev 2-6
    % used 300 kg/m3, which corresponds to a ~0.2 mm coating on the channel
    % walls of a 100-CPSI / 7-mil monolith and is 3x heavier than a typical
    % 70 um coating (~73 kg/m3 from the channel geometry:
    %     perimeter 4*2.362 mm * t_coat / (pitch^2) ).
    % It also sets the sorbent capacity, the solid heat capacity and the
    % adsorbent-rate KPI, and 300 kg/m3 makes the cycle far too long to run
    % to CSS.  100 kg/m3 (~70 um coating) is used instead.
    structure = struct('Type', 'Monolith', 'WashcoatLoading', 100, ...
        'CPSI', 100, 'web_mil', 7, 'channel_opening_m', 1, ...
        'density_structure_kgm3', 2550 * 0.6);

    %% ---- Discretisation & Thermodynamics ----
    z      = linspace(0, column.Length_m, 30);
    Solver = Solver_Library(z, 'TVD');

    Thermo = Thermodynamics_Library;
    Thermo.Constant_HeatCapacity = 'Yes';
    Thermo.Constant_Viscosity    = 'Yes';
    Thermo.mu_avg_Pas            = 1.7e-5;
    
    % TERNARY MIXTURE: CO2, N2, H2O
    Thermo.molecules             = ["CO2"; "N2"; "H2O"];
    Thermo.N_comp                = 3;
    Thermo.Initialise_Thermodynamics();

    %% ---- Mass Transfer ----
    MT_lib = MassTransferLibrary;
    MT_lib.Macropore_Diffusion_model = "Activation Energy";
    % D0 for CO2, N2, H2O
    MT_lib.D0_pore                   = [1e-5; 2e-5; 1.5e-5];
    MT_lib.Ea_pore                   = [0; 0; 0];
    MT_lib.Micropore_Diffusion_model = "Constant";
    MT_lib.LDFmicro_constant_val     = [1; 1; 1];
    MT_lib.LDF_factor                = 15;
    MT_lib.D_ax                      = 1e-5;

    %% ---- Isotherms (Zeolite 13X + H2O) ----
    % References for Zeolite 13X (approximated for DAC conditions):
    % Component 1: CO2
    % Component 2: N2
    % Component 3: H2O (Very strong affinity, high heat of adsorption)
    
    %% ---- Sorbent selection (REV7) ----
    %  The Infosheet's DAC reference (fn.c) is "Climeworks: amine-based
    %  adsorbent".  The Zeolite 13X parameter set that Rev 2-6 inherited was
    %  fitted for FLUE GAS (10-15 % CO2), NOT for 400 ppm air:
    %
    %      b_CO2 = 3.1e-10*exp(32186/RT) = 1.69e-4 Pa^-1
    %      b_CO2 * p_CO2 at 400 ppm  = 0.0068  <<  1
    %      => q_CO2 = 0.0017 mol/kg against q_s = 5 mol/kg
    %
    %  i.e. 13X as parameterised captures essentially NOTHING from air.  That
    %  is the real, well-known limitation of zeolites in humid DAC, and it is
    %  exactly why Climeworks uses a supported amine.
    %
    %  SORBENT options:
    %    'Amine13X'  - default.  Supported-amine parameterisation matched to
    %                   the Infosheet's fn.c reference.  PROVISIONAL: the
    %                   numbers are literature-anchored and internally
    %                   consistent, but they MUST be validated against
    %                   experimental data before any external use (see
    %                   CHANGELOG.md open item O1).
    %    'Zeolite13X'- the Rev 6 parameter set, kept for continuity and for
    %                   the flue-gas comparison.
    SORBENT = 'Amine13X';

    Iso_lib      = Isotherm_Library;
    Iso_lib.type = "SSL";
    % par1 = qs [mol/kg], par2 = b0 [Pa^-1], par3 = dH [J/mol] (negative)
    % REV7 — the Rev 6 H2O parameters made the model degenerate.
    % With b0_H2O = 1e-7 Pa^-1 the Langmuir affinity b_H2O = b0*exp(-dH/RT)
    % reaches ~630 Pa^-1, so at 10 000 ppm H2O (p_H2O ~ 1013 Pa) the
    % competitive denominator becomes 1 + b_CO2*p_CO2 + b_H2O*p_H2O
    %     ~ 1 + 6.9 + 6.5e5
    % and the CO2 loading collapses to q_CO2 ~ 5e-5 mol/kg against
    % q_s = 5 mol/kg — a 5-orders-of-magnitude suppression, i.e. the model
    % could capture no CO2 at all.  The values below are anchored on
    % literature 13X water data and keep the strong-but-not-total H2O
    % competition that is the real limitation of zeolites in humid DAC.
    % The Infosheet's DAC reference (fn.c) uses an AMINE sorbent, which is
    % NOT modelled here — see CHANGELOG.md, open item O1.
    switch upper(SORBENT)
        case 'AMINE13X'
            % Supported amine (Infosheet fn.c reference technology).
            %   CO2 : carbamate-forming amine, strong affinity, dH ~ -70 kJ/mol
            %   H2O : adsorbed but far less selectively than on a zeolite
            %   Chosen so that b_CO2*p_CO2 ~ 2 at 400 ppm and 293 K, i.e.
            %   q_CO2 ~ 1 mol/kg of sorbent at the DAC feed composition.
            Iso_lib.par1 = [3.0; 0.5; 5.0];                    % qs  [mol/kg]
            Iso_lib.par2 = [1.70e-14; 1e-12; 2.94e-11];        % b0  [Pa^-1]
            Iso_lib.par3 = [-70000; -20000; -45000];           % dH  [J/mol]
        otherwise   % 'Zeolite13X' — the Rev 6 flue-gas parameter set
            Iso_lib.par1 = [5.0; 2.0; 12.0];                    % qs  [mol/kg]
            Iso_lib.par2 = [3.1e-10; 1e-10; 1e-11];            % b0  [Pa^-1]
            Iso_lib.par3 = [-32186; -15000; -52000];           % dH  [J/mol]
    end
    Iso_lib.par4 = []; Iso_lib.par5 = []; Iso_lib.par6 = [];
    Iso_lib.Initialise();

    %% ---- Adsorption Model Assembly ----
    AdsorptionModel = AdsorptionModel_Library_HMB();
    AdsorptionModel.Thermo   = Thermo;
    AdsorptionModel.Solver   = Solver;
    AdsorptionModel.MassTran = MT_lib;
    AdsorptionModel.Isotherm = Iso_lib;

    AdsorptionModel.Adsorbent = adsorbent;
    AdsorptionModel.Column    = column;
    AdsorptionModel.Structure = structure;

    % Thermal properties
    AdsorptionModel.Cv_g = 20.8; AdsorptionModel.Cp_g = 29.1;
    AdsorptionModel.cp_mon = 1000; AdsorptionModel.cp_sor = 920;
    AdsorptionModel.cp_w = 500; AdsorptionModel.Rho_w = 7800;
    AdsorptionModel.Lambda_ax = 0.5; AdsorptionModel.h_gs = 100;
    % REV7 — h_sw was 50 W/m2/K, which with a_w = 2 m^-1 gives only
    % 100 W/m3/K between the solid and the wall, while the solid-gas
    % coupling is h_gs*GSA = 250 000 W/m3/K.  The heater could therefore
    % not reach the sorbent: 80 kW/m3 of heater power would need a
    % 400 K wall-to-solid difference.  A thin metallic monolith wall
    % (k ~ 50 W/m/K over a 0.2 mm section) has an order-10^5 W/m2/K
    % conductance, so h_sw is raised accordingly.
    AdsorptionModel.h_sw = 12500; AdsorptionModel.h_wa = 10;
    AdsorptionModel.GSA = 2500; AdsorptionModel.a_w = 2;
    AdsorptionModel.wall_thickness_m = 0.01;   % steel vessel wall [m]
    AdsorptionModel.DeltaH_ads = Iso_lib.par3;
    AdsorptionModel.T_amb = 293.15; % 20 °C Ambient
    AdsorptionModel.Density_monolith = structure.density_structure_kgm3;

    % Scaling parameters
    AdsorptionModel.c_tot_sc = 40;
    AdsorptionModel.c_sc     = [1; 39; 1]; % Sc factors
    AdsorptionModel.T_sc     = 300;
    AdsorptionModel.v_sc     = 1;
    AdsorptionModel.q_sc     = 2;

    %% ---- Initial Conditions (Start of CSS) ----
    T_init = 293.15;
    y_init = [0; 1; 0]; % Initially empty bed (pure N2)

    % DAC Feed Conditions: 400 ppm CO2, 10,000 ppm H2O, balance N2
    AdsorptionModel.Inlet.T_K           = T_init;
    % REV7 — nominal blower flow.  Sized so the bed (300 kg of sorbent at
    % ~1 mol/kg CO2 working capacity) breaks through in ~3400 s:
    % 5 Nm3/s of 400 ppm air = 0.089 mol/s of CO2.
    AdsorptionModel.Inlet.VolFlow_Nm3s  = 5; % Nm3/s
    AdsorptionModel.Inlet.mole_frac     = [400e-6; 1 - 400e-6 - 10000e-6; 10000e-6];
    
    AdsorptionModel.Outlet.P_Pa         = 101325;
    AdsorptionModel.Outlet.T_K          = [];
    AdsorptionModel.Outlet.VolFlow_Nm3s = [];
    AdsorptionModel.Outlet.mole_frac    = [];

    % NOTE: these two assignments are OVERWRITTEN by
    % Initialise_AdsorptionModel (monolith case): Bed_void becomes 0.592
    % and Porosity 0.38.  Kept here for clarity, but they have no effect.
    % REV7: the washcoat loading is the mass of sorbent per m3 of bed, and
    % it sets the solid heat capacity, the sorbent inventory and the
    % adsorbent rate KPI together.  300 kg/m3 is used throughout Rev 2-7.
    AdsorptionModel.Bed_void = 0.5; AdsorptionModel.Porosity = 0.35;
    
    % Pre-set dimensions so first getParamStruct() has them
    AdsorptionModel.N_comp = Thermo.N_comp;
    AdsorptionModel.N_cells = Solver.N_cells;
    
    p_temp = AdsorptionModel.getParamStruct();
    p_temp.WashcoatLoading = structure.WashcoatLoading;

    AdsorptionModel.Initialise_AdsorptionModel(T_init, y_init, p_temp);

    adsorbent.diff_dimension_m = AdsorptionModel.diff_dimension;
    MT_lib.Initialise_MassTransfer(adsorbent);
    
    % Now get the FINAL parameter struct that will be passed to ODE solver
    p = AdsorptionModel.getParamStruct();
    p.WashcoatLoading = structure.WashcoatLoading;
    p.Q_heater_W_m3 = 0; % No heating initially
    
    IC_vector = AdsorptionModel.setICs(T_init, y_init);
end
