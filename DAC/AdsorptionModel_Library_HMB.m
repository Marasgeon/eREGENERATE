classdef AdsorptionModel_Library_HMB < handle
    % AdsorptionModel_Library_HMB
    % ============================================================
    % Non-isothermal, fixed-bed adsorption column model using:
    %   - Competitive multicomponent Langmuir isotherms (SSL / DSL)
    %   - Linear Driving Force (LDF) mass transfer (pore + crystal)
    %   - TVD (Total Variation Diminishing) convection scheme
    %   - Three-phase energy balances (gas / solid / wall)
    %
    % STATE VECTOR ORDER  (flattened, dimensionless):
    %   [ C_i      (Nk*Nc) ]   Gas-phase concentrations
    %   [ C_i_pore (Nk*Nc) ]   Macropore concentrations
    %   [ q_i      (Nk*Nc) ]   Adsorbed-phase loadings
    %   [ T_g      (Nc)    ]   Gas temperature
    %   [ T_s      (Nc)    ]   Solid temperature
    %   [ T_w      (Nc)    ]   Wall temperature
    %
    % SPEED ARCHITECTURE:
    %   - getParamStruct() is called ONCE before each simulation step and
    %     packs all parameters into a plain struct 'p'.  The ODE function
    %     closes over 'p' so no object property lookup happens inside the
    %     hot loop — property access via 'obj.' is ~3-5x slower than
    %     struct field access in MATLAB.
    %   - All sub-library methods (Isotherm, MassTransfer, Thermo) are
    %     called as STATIC methods with pre-built parameter structs, which
    %     avoids class dispatch overhead on every ODE evaluation.
    %   - The TVD scheme (calculateTVD) is fully branchless and allocation-
    %     minimal; it handles co- and counter-current flow without 'if'
    %     statements by using sign-arithmetic.
    %   - LDF and isotherm computations inside Balances() are fully
    %     vectorised over components (Nk) and cells (Nc) simultaneously.
    %   - Pre-computed scalars (e.g. 1/eb, phi_s/eb, LDF geometry factors)
    %     are stored in 'p' so Balances() reads them without recomputation.
    % ============================================================

    properties
        % ---- Discretisation & bookkeeping ----
        N_comp          % Number of species                               (integer)
        N_cells         % Number of spatial cells                         (integer)
        Const_PressureDrop  % Hydraulic resistance constant (Darcy)       (scalar)

        % ---- Thermal properties ----
        Cv_g            % Isochoric molar heat capacity of gas  [J/mol/K]
        Cp_g            % Isobaric  molar heat capacity of gas  [J/mol/K]
        cp_mon          % Specific heat of monolith structure   [J/kg/K]
        cp_sor          % Specific heat of sorbent (zeolite)    [J/kg/K]
        cp_w            % Specific heat of column wall          [J/kg/K]
        Rho_w           % Density of column wall                [kg/m^3]
        Lambda_ax       % Effective axial thermal conductivity  [W/m/K]
        h_gs            % Gas-to-solid heat transfer coefficient [W/m^2/K]
        h_sw            % Solid-to-wall heat transfer coefficient[W/m^2/K]
        h_wa            % Wall-to-ambient heat transfer coeff.  [W/m^2/K]
        GSA             % Geometric surface area (gas/solid)    [m^2/m^3]
        a_w             % Wall surface-to-volume ratio          [m^-1]
        DeltaH_ads      % Isosteric heats of adsorption (|ΔH|)  [J/mol] — Nk x 1
        T_amb           % Ambient (environment) temperature      [K]
        Density_monolith% Monolith bulk density                  [kg/m^3]

        % ---- State variables (stored for post-processing only) ----
        C_tot           % Dimensionless total concentration       [1 x Nc]
        C_i             % Dimensionless component concentrations  [Nk x Nc]
        mole_frac       % Mole fractions                          [Nk x Nc]
        C_i_pore        % Dimensionless pore concentrations       [Nk x Nc]
        q_i             % Dimensionless adsorbed loadings         [Nk x Nc]
        q_eq_i          % Dimensionless equilibrium loadings      [Nk x Nc]
        vel             % Dimensionless superficial velocity      [1 x Nc+1]
        Temp_col        % Dimensionless gas temperature           [1 x Nc]
        PoreFlux        % Mass flux into pellet pores             [Nk x Nc]
        CrystalFlux     % Mass flux into crystals                 [Nk x Nc]
        Pres_Pa         % Physical pressure profile               [1 x Nc]

        % ---- Dimensionless scaling parameters ----
        c_tot_sc        % Reference total concentration           [mol/m^3]
        c_sc            % Reference component concentrations      [mol/m^3] Nk x 1
        q_sc            % Reference adsorbed loadings             [mol/kg]
        T_sc            % Reference temperature                   [K]
        v_sc            % Reference velocity                      [m/s]

        % ---- Sub-library handles ----
        Solver          % Solver_Library  (discretisation)
        Thermo          % Thermodynamics_Library
        MassTran        % MassTransferLibrary
        Isotherm        % Isotherm_Library

        % ---- Port specifications ----
        Inlet           % struct with T_K, VolFlow_Nm3s, mole_frac, P_Pa, Conc
        Outlet          % struct with P_Pa, T_K, VolFlow_Nm3s, mole_frac, Conc

        % ---- Geometry data structs (set by user) ----
        Adsorbent       % struct: porosity, density, tortuosity, crystal_size, etc.
        Column          % struct: Length_m, Area, radius, Bed_voidage
        Structure       % struct: Type, WashcoatLoading, CPSI, web_mil, ...

        % ---- Derived geometry scalars (set by Initialise) ----
        Porosity
        Density_pellet
        diff_dimension
        dz
        Bed_void
        Area
        Length_m
        vol_frac_sorbent
    end

    % =========================================================================
    %  INSTANCE METHODS
    % =========================================================================
    methods

        function Initialise_AdsorptionModel(obj, T_initial, y_initial, p)
            % Initialise_AdsorptionModel
            % ------------------------------------------------------------------
            % One-time setup: extract geometry, compute initial pressure profile.
            % Must be called BEFORE setICs() and getParamStruct().
            %
            % INPUTS:
            %   T_initial  [K]          — scalar initial temperature
            %   y_initial  [Nk x 1]     — initial mole fractions
            %   p          struct        — parameter struct (from getParamStruct)

            obj.N_cells = obj.Solver.N_cells;
            obj.N_comp  = obj.Thermo.N_comp;

            % ---- Adsorbent geometry ----
            Prop = obj.Adsorbent;
            obj.Porosity        = Prop.porosity;
            obj.Density_pellet  = Prop.density_pellet_kgm3;
            obj.diff_dimension  = Prop.diff_dimension_m;
            obj.dz              = obj.Solver.dz;

            % ---- Column geometry ----
            Prop2 = obj.Column;
            obj.Bed_void  = Prop2.Bed_voidage;
            obj.Area      = Prop2.Area;
            obj.Length_m  = Prop2.Length_m;

            % ---- Structure type ----
            Prop3 = obj.Structure;
            switch Prop3.Type
                case 'Monolith'
                    % Monolith geometry: compute effective open frontal area,
                    % washcoat thickness, and sorbent volume fraction.
                    pitch           = 1/sqrt(Prop3.CPSI)*0.0254;          % pitch [m]
                    wall_thick      = Prop3.web_mil/1000 * 0.0254;        % wall  [m]
                    channel_opening = pitch - wall_thick;                  % bare channel [m]

                    % Sorbent volume fraction within the total solid volume
                    obj.vol_frac_sorbent = Prop3.WashcoatLoading / obj.Density_pellet / ...
                        (Prop3.WashcoatLoading / obj.Density_pellet + ...
                         (1 - channel_opening^2 / pitch^2));

                    % Corrected open frontal area (accounts for washcoat deposit)
                    obj.Bed_void = channel_opening^2 / pitch^2 - ...
                                   Prop3.WashcoatLoading / obj.Density_pellet;

                    % Coated channel opening and diffusion length
                    Prop3.channel_opening_m = sqrt(obj.Bed_void) * pitch;
                    obj.diff_dimension      = (channel_opening - Prop3.channel_opening_m) / 2;

                    % Monolith uses slab-LDF factor (3 for thin washcoat)
                    obj.MassTran.LDF_factor     = 3;
                    obj.Const_PressureDrop      = Prop3.channel_opening_m^2 / 28.45;
            end

            % ---- Initial pressure profile (linear estimate from Darcy's law) ----
            % Pressure is calculated back from Outlet (known) to Inlet.
            mu    = obj.Thermo.Viscosity(T_initial, y_initial, p.Thermo);
            v_ref = obj.Inlet.VolFlow_Nm3s * (T_initial / 273.15) / obj.Area;
            dP    = (v_ref * mu * obj.Solver.dz * obj.Length_m) / obj.Const_PressureDrop;

            % Linear ramp: Outlet (index end) = p_out,  Inlet (index 1) = p_out + N*dP
            obj.Pres_Pa = obj.Outlet.P_Pa + (obj.N_cells + 1 : -1 : 0) * dP;
        end

        function IC_vector = setICs(obj, Initial_T_K, Initial_y)
            % setICs — Build the flattened dimensionless initial condition vector.
            %
            % Assumes the column is initially at uniform temperature and
            % composition, with the pore phase in equilibrium with the bulk.

            p_t   = obj.Thermo.getParamStruct();
            p_iso = obj.Isotherm.getParamStruct();
            Nk    = obj.N_comp;
            Nc    = obj.N_cells;

            % Internal cell pressures (strip ghost points at ends)
            P_profile = obj.Pres_Pa(2:end-1);   % [1 x Nc]

            % ---- Gas-phase concentrations [Nk x Nc] ----
            C_tot_profile = Thermodynamics_Library.getMolarDensity(P_profile, Initial_T_K, p_t);
            C_i_init      = (Initial_y(:) .* C_tot_profile) ./ obj.c_sc(:);

            % ---- Pore concentrations — initialise at bulk equilibrium ----
            Ci_pore_init  = C_i_init;

            % ---- Adsorbed-phase loadings [Nk x Nc] ----
            P_partial = P_profile .* Initial_y(:);         % partial pressures [Pa]
            q_phys    = Isotherm_Library.getAmountAdsorbed(Initial_T_K, P_partial, p_iso);
            q_i_init  = q_phys ./ obj.q_sc(:);

            % ---- Temperatures (all phases start equal) ----
            T_dimless     = Initial_T_K / obj.T_sc;
            Temp_col_init = T_dimless * ones(1, Nc);

            % ---- Assemble flat vector (order must match getODEvector unpacking) ----
            IC_vector = [
                C_i_init(:);        % Nk*Nc : gas concentrations
                Ci_pore_init(:);    % Nk*Nc : pore concentrations
                q_i_init(:);        % Nk*Nc : adsorbed loadings
                Temp_col_init(:);   % Nc    : gas temperature
                Temp_col_init(:);   % Nc    : solid temperature
                Temp_col_init(:)    % Nc    : wall temperature
            ];
        end

        function ODEvector = getODEvector(obj, tt, ODEvar, p, type)
            % getODEvector — Main ODE right-hand side called by the solver.
            %
            % INPUTS:
            %   ODEvar  [Nstate x 1]  — current state vector (dimensionless)
            %   p       struct         — parameter struct built by getParamStruct()
            %   type    string         — boundary condition type:
            %                           'Open-Open' | 'Closed-Open' | 'Open-Closed'
            %
            % OUTPUT:
            %   ODEvector [Nstate x 1] — time derivatives of all state variables
            %
            % HOT-PATH NOTES:
            %   - All struct accesses (p.Nk, p.Nc, …) are faster than obj.Nk
            %     because MATLAB resolves plain structs without class dispatch.
            %   - Sub-library calls (Isotherm, MassTransfer) are static — zero
            %     object overhead.
            %   - getBC and Balances are static — eligible for JIT inlining.
            if tt > 1e-2;
                asd=0;
            end
            Nk = p.Nk;
            Nc = p.Nc;

            % ==== 1. Unpack state vector ====
            % Reshape flat vector back into [Nk x Nc] matrices and [1 x Nc] rows.
            % Index arithmetic is pre-computable by the JIT; avoid cell-array loops.
            C_i      = reshape(ODEvar(1         : Nk*Nc),         Nk, Nc);
            C_i_pore = reshape(ODEvar(Nk*Nc+1   : 2*Nk*Nc),       Nk, Nc);
            q_i      = reshape(ODEvar(2*Nk*Nc+1 : 3*Nk*Nc),       Nk, Nc);
            Temp_col = reshape(ODEvar(3*Nk*Nc+1 : (3*Nk+1)*Nc),   1,  Nc);
            T_s      = reshape(ODEvar((3*Nk+1)*Nc+1 : (3*Nk+2)*Nc), 1, Nc);
            T_w      = reshape(ODEvar((3*Nk+2)*Nc+1 : (3*Nk+3)*Nc), 1, Nc);

            % ==== 2. Derived secondary variables ====
            % Total dimensionless concentration: C_tot = Σ(c_sc_i * C_i) / c_tot_sc
            C_tot     = sum(C_i .* p.c_sc, 1) ./ p.c_tot_sc;       % [1 x Nc]
            mole_frac = (C_i .* p.c_sc)    ./ (C_tot .* p.c_tot_sc); % [Nk x Nc]

            % Physical pressure from ideal gas law [Pa]
            Pres_Pa = Thermodynamics_Library.getPressure( ...
                C_tot .* p.c_tot_sc, Temp_col .* p.T_sc, p.Thermo);  % [1 x Nc]

            % ==== 3. Boundary conditions + velocity profile ====
            [Pres_Pa, vel, p] = AdsorptionModel_Library_HMB.getBC( ...
                type, Temp_col, Pres_Pa, mole_frac, p, obj.Thermo);

            % ==== 4. Balance equations → ODE derivatives ====
            ODEvector = AdsorptionModel_Library_HMB.Balances( ...
                C_i, C_i_pore, q_i, Temp_col, T_s, T_w, ...
                C_tot, mole_frac, Pres_Pa, vel, p);
        end

        function [C_i, C_i_pore, q_i, Temp_col, T_s, T_w, C_tot, mole_frac, Pres_Pa] = ...
                getVariables(obj, ODEvar, p)
            % getVariables — Unpack state vector for post-processing.
            % Same logic as getODEvector step 1-2, exposed as a public method.

            Nk = obj.N_comp;
            Nc = obj.N_cells;

            C_i      = reshape(ODEvar(1         : Nk*Nc),           Nk, Nc);
            C_i_pore = reshape(ODEvar(Nk*Nc+1   : 2*Nk*Nc),         Nk, Nc);
            q_i      = reshape(ODEvar(2*Nk*Nc+1 : 3*Nk*Nc),         Nk, Nc);
            Temp_col = reshape(ODEvar(3*Nk*Nc+1 : (3*Nk+1)*Nc),     1,  Nc);
            T_s      = reshape(ODEvar((3*Nk+1)*Nc+1 : (3*Nk+2)*Nc), 1,  Nc);
            T_w      = reshape(ODEvar((3*Nk+2)*Nc+1 : (3*Nk+3)*Nc), 1,  Nc);

            C_tot     = sum(C_i .* p.c_sc,    1) ./ p.c_tot_sc;
            mole_frac = (C_i .* p.c_sc) ./ (C_tot .* p.c_tot_sc);
            Pres_Pa   = Thermodynamics_Library.getPressure( ...
                            C_tot .* p.c_tot_sc, Temp_col .* p.T_sc, p.Thermo);

            % Cache for external queries
            obj.C_tot     = C_tot;
            obj.mole_frac = mole_frac;
            obj.Pres_Pa   = Pres_Pa;
        end

        function M = getMassMatrix(obj)
            % getMassMatrix — Identity mass matrix (all equations are differential).
            % Extend here if any pore equations become algebraic (DAE).
            Nk = obj.N_comp;
            Nc = obj.N_cells;
            M  = eye((3 * Nk + 3) * Nc);   % +3 for T_g, T_s, T_w blocks
        end

        function p = getParamStruct(obj)
            % getParamStruct — Pack ALL model parameters into a plain struct.
            %
            % CALLING CONVENTION:
            %   Call this ONCE before each simulation step, then pass 'p' via
            %   closure into the ODE function:
            %       p    = model.getParamStruct();
            %       func = @(t,y) model.getODEvector(t, y, p, 'Open-Open');
            %
            % This avoids repeated obj.property lookups inside the ODE hot loop.
            % MATLAB's JIT can optimise struct field reads far more aggressively
            % than dynamic class property dispatch.
            %
            % PRE-COMPUTED COMBINATIONS stored here (never recomputed in Balances):
            %   p.inv_eb          = 1 / Bed_voidage
            %   p.phi_over_eb     = vol_frac_sorbent / Bed_voidage
            %   p.por_c_sc        = Porosity .* c_sc            (for PoreFlux)
            %   p.inv_LDF_denom   = 1 / (Porosity .* c_sc)      (for dciporedt)
            %   p.rho_p_q_sc      = Density_pellet .* q_sc       (for CrystalFlux)
            %   p.dH_over_Tsc     = |ΔH| / T_sc                 (for Q_ads scaling)

            % ---- Meta & geometry ----
            p.Nk       = obj.N_comp;
            p.Nc       = obj.N_cells;
            p.dz       = obj.dz;
            p.Length_m = obj.Length_m;
            p.Area     = obj.Area;
            p.Bed_void = obj.Bed_void;

            % ---- Scaling ----
            p.c_sc     = obj.c_sc(:);   % force column
            p.c_tot_sc = obj.c_tot_sc;
            p.q_sc     = obj.q_sc;
            p.T_sc     = obj.T_sc;
            p.v_sc     = obj.v_sc;

            % ---- Thermal ----
            p.Cv_g     = obj.Cv_g;
            p.Cp_g     = obj.Cp_g;
            p.Lambda_ax= obj.Lambda_ax;
            p.h_gs     = obj.h_gs;
            p.h_sw     = obj.h_sw;
            p.h_wa     = obj.h_wa;
            p.GSA      = obj.GSA;
            p.a_w      = obj.a_w;
            p.dH       = abs(obj.DeltaH_ads(:));  % ensure positive, column
            p.T_amb    = obj.T_amb;

            % ---- Solid / structure ----
            p.Density_monolith = obj.Density_monolith;
            p.cp_mon           = obj.cp_mon;
            p.Density_pellet   = obj.Density_pellet;
            p.cp_sor           = obj.cp_sor;
            p.vol_frac_sorbent = obj.vol_frac_sorbent;
            p.Porosity         = obj.Porosity;
            p.Rho_w            = obj.Rho_w;
            p.cp_w             = obj.cp_w;
            p.diff_dimension   = obj.diff_dimension;
            p.Const_PressureDrop = obj.Const_PressureDrop;

            % =========================================================
            % PRE-COMPUTED COMBINATIONS — evaluated ONCE here, used
            % directly in Balances() without recomputation every ODE call.
            % =========================================================
            eb  = obj.Bed_void;
            phi = obj.vol_frac_sorbent;
            por = obj.Porosity;
            csc = obj.c_sc(:);
            qsc = obj.q_sc;

            p.inv_eb         = 1 / eb;               % scalar
            p.phi_over_eb    = phi / eb;              % scalar
            p.one_minus_phi  = 1 - phi;               % for rhoCp_s

            % Pore flux scaling:  PoreFlux = LDFp * por * csc * (C_i - C_ipore)
            p.por_c_sc       = por .* csc;            % [Nk x 1]

            % Pore balance denominator:  dciporedt / (por * csc)
            p.inv_por_c_sc   = 1 ./ (por .* csc);    % [Nk x 1]

            % Crystal flux: LDFc * qsc * (q_eq - q)
            p.q_sc_col       = qsc(:);                % [Nk x 1] column

            % Adsorption heat source:  Q_ads ∝ rho_p * Σ(|ΔH_i| * dq_i/dt)
            % dH is already abs(); scale by 1/T_sc for dimensionless energy balance
            p.dH_scaled      = abs(obj.DeltaH_ads(:)) .*obj.q_sc/ obj.T_sc;  % [Nk x 1]

            % Solid thermal mass (time-invariant) [J/m^3/K]
            %   rhoCp_s = (1-phi)*rho_m*cp_m + phi*rho_p*cp_s
            p.rhoCp_s = (1 - phi) * obj.Density_monolith * obj.cp_mon + ...
                         phi      * obj.Density_pellet    * obj.cp_sor;

            % =========================================================
            % SUB-LIBRARY PARAMETER STRUCTS
            % Each sub-struct is built once here and passed into static calls.
            % =========================================================
            p.Thermo = obj.Thermo.getParamStruct();
            p.Iso    = obj.Isotherm.getParamStruct();
            p.MT     = obj.MassTran.getParamStruct();

            % ---- Ports (may be updated inside getBC during simulation) ----
            p.Inlet  = obj.Inlet;
            p.Outlet = obj.Outlet;
        end

        function n = get_inventory(obj, Y, comp_idx, p)
            % Compute total molar inventory of component comp_idx [mol]
            [C_i, Ci_p, q_i, ~, ~, ~] = obj.getVariables(Y', p);
            C_phys  = C_i(comp_idx,:)  * p.c_sc(comp_idx);
            Cp_phys = Ci_p(comp_idx,:) * p.c_sc(comp_idx);
            q_phys  = q_i(comp_idx,:)  * p.q_sc;
            V_cell  = p.Area * p.dz * p.Length_m;
            n_bulk  = sum(p.Bed_void          * C_phys  * V_cell);
            n_pore  = sum((1-p.Bed_void) * p.Porosity * Cp_phys * V_cell);
            n_solid = sum(p.WashcoatLoading* q_phys * V_cell);
            n = n_bulk + n_pore + n_solid;
        end

        function E_inv = get_energy_inventory(obj, Y_row,p)
            [C_i, ~, q_i, T_g, T_s, T_w] = obj.getVariables(Y_row',p);
            Nc = obj.N_cells;
            V_cell = obj.Area * (obj.dz * obj.Length_m);
            vol_frac_sorbent = p.vol_frac_sorbent;

            % Scaling
            T_sc = obj.T_sc; c_sc = obj.c_sc; q_sc = obj.q_sc;

            % 1. Energy in Gas Phase (J)
            % U_g = sum( eps * C_tot * Cv_g * T_g )
            C_tot_phys = sum(C_i .* c_sc, 1);
            E_gas = sum(obj.Bed_void * C_tot_phys * obj.Cv_g .* (T_g * T_sc) * V_cell);

            % 2. Energy in Solid Phase (Monolith + Sorbent + Adsorbate)
            % U_s = sum( [(1-eps)*rho_m*cp_m + phi*rho_p*cp_s + (1-eps)*phi*Cp_g*q] * T_s )
            thermal_mass_solid = (1-vol_frac_sorbent)*obj.Density_monolith*obj.cp_mon + ...
                vol_frac_sorbent*obj.Density_pellet*obj.cp_sor; % + ...
            % obj.Adsorbent.porosity*vol_frac_sorbent*sum(c_sc .* C_i_pore, 1);
            E_solid = sum(thermal_mass_solid .* (T_s * T_sc) * V_cell);

            % 3. Energy in Wall (J)
            E_wall = sum(obj.Rho_w * obj.cp_w * (T_w * T_sc) * V_cell);

            E_inv = E_gas + E_solid + 0.*E_wall;
        end

    end  % instance methods

    % =========================================================================
    %  STATIC METHODS  (hot-path, no object dispatch overhead)
    % =========================================================================
    methods (Static)

        function [Pres_Pa, vel, p] = getBC(type, Temp_col, Pres_Pa, mole_frac, p, Thermo)
            % getBC — Apply boundary conditions and compute face velocity profile.
            %
            % Updates port pressures, temperatures and compositions in 'p',
            % then computes the Darcy velocity on all Nc+1 cell faces.
            %
            % SPEED NOTES:
            %   - Viscosity is called ONCE for all inlet faces using vectorised
            %     [T_in, T_cell_1, …, T_cell_Nc] to avoid a separate scalar call
            %     for the inlet ghost point.
            %   - Struct 'p' is passed by value in MATLAB; fields are updated
            %     and the modified struct is returned.

            T_sc = p.T_sc;
            v_sc = p.v_sc;
            dz   = p.dz;
            L    = p.Length_m;
            Area = p.Area;
            K    = p.Const_PressureDrop;

            % ------------------------------------------------------------------
            % Apply step-type boundary conditions
            % ------------------------------------------------------------------
            switch type
                case "Open-Open"
                    % Inlet: prescribed volumetric flow → compute inlet pressure
                    mu_in = Thermo.Viscosity(p.Inlet.T_K, mole_frac(:,1), p.Thermo);
                    p.Inlet.P_Pa = Pres_Pa(1) + ...
                        p.Inlet.VolFlow_Nm3s * (Temp_col(1)*T_sc / 273.15) / Area / K ...
                        .* mu_in .* dz .* L;
                    % Outlet: extrapolate from last cell
                    p.Outlet.T_K       = Temp_col(end) * T_sc;
                    p.Outlet.mole_frac = mole_frac(:,end);

                case "Closed-Open"
                    % Inlet: closed (no flow)
                    p.Inlet.VolFlow_Nm3s = 0;
                    p.Inlet.P_Pa         = Pres_Pa(1);
                    p.Inlet.T_K          = Temp_col(1) * T_sc;
                    p.Inlet.mole_frac    = mole_frac(:,1);
                    % Outlet: prescribed volumetric flow → compute outlet pressure
                    T_out     = Temp_col(end) * T_sc;
                    mu_out    = Thermo.Viscosity(T_out, mole_frac(:,end), p.Thermo);
                    v_out     = p.Outlet.VolFlow_Nm3s * (T_out / 273.15) / Area;
                    dP_out    = (v_out * mu_out * dz * L) / K;
                    p.Outlet.P_Pa      = Pres_Pa(end) - dP_out;
                    p.Outlet.T_K       = T_out;
                    p.Outlet.mole_frac = mole_frac(:,end);

                case "Open-Closed"
                    % Inlet: prescribed flow → compute inlet pressure
                    T_in      = p.Inlet.T_K;
                    mu_in     = Thermo.Viscosity(T_in, p.Inlet.mole_frac, p.Thermo);
                    v_in      = p.Inlet.VolFlow_Nm3s * (T_in / 273.15) / Area;
                    dP_in     = (v_in * mu_in * dz * L) / K;
                    p.Inlet.P_Pa          = Pres_Pa(1) + dP_in;
                    % Outlet: closed — sync ghost cell to last cell (kills TVD overshoot)
                    p.Outlet.VolFlow_Nm3s = 0;
                    p.Outlet.P_Pa         = Pres_Pa(end);
                    p.Outlet.T_K          = Temp_col(end) * T_sc;
                    p.Outlet.mole_frac    = mole_frac(:,end);
            end

            % ------------------------------------------------------------------
            % Boundary molar densities (from updated port pressures & temps)
            % ------------------------------------------------------------------
            rho_bd = Thermodynamics_Library.getMolarDensity( ...
                [p.Inlet.P_Pa, p.Outlet.P_Pa], ...
                [p.Inlet.T_K,  p.Outlet.T_K], p.Thermo);
            p.Inlet.Conc  = rho_bd(1);
            p.Outlet.Conc = rho_bd(2);

            % ------------------------------------------------------------------
            % Face velocity profile via Darcy's law
            % ------------------------------------------------------------------
            % Build extended pressure vector including ghost inlet and outlet
            Pres_Pa_ext = [p.Inlet.P_Pa, Pres_Pa(:)', p.Outlet.P_Pa];  % [1 x Nc+2]

            % Viscosity on inlet face + all Nc internal left-faces (Nc+1 total)
            % Vectorised single call — avoids separate scalar inlet call.
            T_mu = [Temp_col(1), Temp_col] * T_sc;          % [1 x Nc+1]
            y_mu = [mole_frac(:,1), mole_frac];              % [Nk x Nc+1]
            mu   = Thermo.Viscosity(T_mu, y_mu, p.Thermo);  % [1 x Nc+1]

            % Darcy: v = K/mu * (ΔP/Δz) / L,  dimensionless with v_sc
            vel = (K / v_sc) .* ...
                  (Pres_Pa_ext(1:end-1) - Pres_Pa_ext(2:end)) ./ mu ./ (dz * L);

            Pres_Pa = Pres_Pa_ext;   % return extended vector for TVD ghost cells
        end

        function ODEvector = Balances(C_i, C_i_pore, q_i, Temp_col, T_s, T_w, ...
                C_tot, mole_frac, Pres_Pa, vel, p)
            % Balances — Compute all time derivatives for the non-isothermal column.
            %
            % STRUCTURE:
            %   Section A — Solid-phase (LDF + isotherm):  dciporedt, dqidt
            %   Section B — Convection (TVD, single call for mass + energy)
            %   Section C — Gas-phase mass balance:         dcidt
            %   Section D — Energy balances:                dTgdt, dTsdt, dTwdt
            %
            % SPEED NOTES:
            %   - All scalar unpacking from 'p' at the top eliminates repeated
            %     struct field lookups within arithmetic expressions below.
            %   - TVD is called ONCE for [C_i; U_energy] stacked matrix so the
            %     function overhead and memory allocation happen only once.
            %   - LDF and isotherm are static vectorised calls — no loops.
            %   - Pre-computed combinations in 'p' (inv_eb, por_c_sc, rhoCp_s,
            %     dH_scaled) replace repeated multiplications every ODE call.

            % ---- Unpack meta ----
            Nk = p.Nk;  Nc = p.Nc;  dz = p.dz;  L = p.Length_m;
            eb = p.Bed_void;

            % ---- Unpack scaling (local aliases avoid repeated struct lookup) ----
            c_sc     = p.c_sc;      % [Nk x 1]
            c_tot_sc = p.c_tot_sc;  % scalar
            q_sc     = p.q_sc_col;  % [Nk x 1]  (column, pre-forced in getParamStruct)
            T_sc     = p.T_sc;
            v_sc     = p.v_sc;

            % ---- Unpack pre-computed combinations ----
            inv_eb       = p.inv_eb;        % 1/eb
            por_c_sc     = p.por_c_sc;      % por .* c_sc  [Nk x 1]
            inv_por_c_sc = p.inv_por_c_sc;  % 1/(por.*c_sc) [Nk x 1]
            dH_scaled    = p.dH_scaled;     % |ΔH|*q_sc/T_sc    [Nk x 1]
            rhoCp_s      = p.rhoCp_s;       % solid thermal mass [J/m^3/K]
            phi_s        = p.vol_frac_sorbent;
            rho_p        = p.Density_pellet;

            % =========================================================
            % A. SOLID-PHASE MASS BALANCES
            % =========================================================

            % Physical gas temperature [K]  (broadcast to [1 x Nc])
            T_phys = Temp_col .* T_sc;   % [1 x Nc]

            % --- A1. LDF coefficients  [2Nk x Nc] ---
            % Static call — single vectorised exp() for Arrhenius models.
            LDF_all    = MassTransferLibrary.LDF(T_phys, p.MT);
            LDFPore    = LDF_all(1:Nk,    :);   % macropore  [Nk x Nc]
            LDFCrystal = LDF_all(Nk+1:end,:);   % micropore  [Nk x Nc]

            % --- A2. Equilibrium loading from isotherm ---
            % Pore partial pressure: P_pore = C_pore * c_sc * R * T  [Pa]
            P_pore    = C_i_pore .* c_sc .* 8.314 .* T_phys;   % [Nk x Nc]
            q_eq_phys = Isotherm_Library.getAmountAdsorbed(T_phys, P_pore, p.Iso); % [Nk x Nc]
            q_eq_dim  = q_eq_phys ./ q_sc;                      % dimensionless [Nk x Nc]

            % --- A3. Driving forces ---
            % Pore flux  [mol/m^3_pore/s]:  k_p * por * c_sc * (C_bulk - C_pore)
            PoreFlux    = LDFPore .* por_c_sc .* (C_i - C_i_pore);    % [Nk x Nc]
            % Crystal flux [mol/kg/s]:        k_c * q_sc * (q_eq - q)
            CrystalFlux = LDFCrystal .* q_sc .* (q_eq_dim - q_i);     % [Nk x Nc]

            % --- A4. Pore mass balance  d(C_pore)/dt ---
            % (PoreFlux - rho_p * CrystalFlux) / (por * c_sc)
            dciporedt = (PoreFlux - rho_p .* CrystalFlux) .* inv_por_c_sc;  % [Nk x Nc]

            % --- A5. Crystal loading balance  d(q)/dt ---
            % dq_dim/dt = CrystalFlux / q_sc  (crystal flux already in mol/kg/s)
            dqidt = CrystalFlux ./ q_sc;    % [Nk x Nc]

            % =========================================================
            % B. CONVECTIVE FLUXES — SINGLE TVD CALL (mass + energy)
            % =========================================================
            % Stack species concentrations [Nk x Nc] and energy density [1 x Nc]
            % into one matrix so TVD is only called once (halves function overhead).

            % Boundary concentration values for ghost cells
            C_in  = (p.Inlet.Conc  .* p.Inlet.mole_frac(:))  ./ c_sc;   % [Nk x 1]
            C_out = (p.Outlet.Conc .* mole_frac(:,end))       ./ c_sc;   % [Nk x 1]

            % Dimensionless energy density:  U_e = C_tot * T_g  (both dimensionless)
            U_e     = C_tot .* Temp_col;
            U_e_in  = (p.Inlet.Conc  / c_tot_sc) * (p.Inlet.T_K  / T_sc);
            U_e_out = (p.Outlet.Conc / c_tot_sc) * (p.Outlet.T_K / T_sc);

            % Single TVD call for [Nk+1 x Nc] combined matrix
            U_comb    = [C_i;  U_e  ];
            Uin_comb  = [C_in; U_e_in ];
            Uout_comb = [C_out;U_e_out];

            conv_comb = AdsorptionModel_Library_HMB.calculateTVD( ...
                U_comb, Uin_comb, Uout_comb, vel, dz);

            conv_c     = conv_comb(1:Nk, :);   % species convection  [Nk x Nc]
            conv_e_raw = conv_comb(Nk+1, :);   % energy convection   [1  x Nc]

            % =========================================================
            % C. GAS-PHASE MASS BALANCE
            % =========================================================
            % Axial dispersion (Fickian, with mole-fraction driving force)
            % Build extended concentration/mole-fraction arrays including ghosts
            C_ext     = [C_in,                C_i,   C_out                ];  % [Nk x Nc+2]
            C_tot_ext = [p.Inlet.Conc/c_tot_sc, C_tot, p.Outlet.Conc/c_tot_sc]; % [1 x Nc+2]

            % Mole fraction on extended grid
            y_ext  = (C_ext .* c_sc) ./ (C_tot_ext .* c_tot_sc);    % [Nk x Nc+2]
            dy_dz  = (y_ext(:,2:end) - y_ext(:,1:end-1)) ./ dz;     % [Nk x Nc+1]

            % Cell-face average total concentration (arithmetic mean)
            ct_int = 0.5 .* (C_tot_ext(1:end-1) + C_tot_ext(2:end)); % [1 x Nc+1]

            % Dispersion coefficient (constant here; extend if temperature-dependent)
            Dax     = p.MT.D_ax;
            Flux_d  = -Dax .* ct_int .* dy_dz;                       % [Nk x Nc+1]
            disp_c  = -(Flux_d(:,2:end) - Flux_d(:,1:end-1)) ./ dz;  % [Nk x Nc]

            % Gas-phase mass balance (dimensionless):
            %   dC_i/dt = -(v_sc/L)/eb * conv_c  +  eb*Dax/L^2 * disp_c
            %             - (1-eb)/eb * phi_s * PoreFlux / c_sc
            dcidt = -(v_sc / L) .* inv_eb .* conv_c ./ 1 ...   % convection
                  + (eb * Dax / L^2) .* (c_tot_sc ./ c_sc) .* disp_c ...  % dispersion
                  - ((1 - eb) * inv_eb) .* phi_s .* PoreFlux ./ c_sc;    % pore transfer

            % =========================================================
            % D. ENERGY BALANCES (Gas / Solid / Wall)
            % =========================================================
            Cv_g     = p.Cv_g;
            Cp_g     = p.Cp_g;
            Lambda_ax= p.Lambda_ax;
            h_gs     = p.h_gs;
            h_sw     = p.h_sw;
            h_wa     = p.h_wa;
            GSA      = p.GSA;
            a_w      = p.a_w;
            T_amb_sc = p.T_amb / T_sc;   % ambient temp in dimensionless units

            % ---- D1. Gas energy balance ----
            % Work term from compression:  eb * Cv_g * C_tot * T * d(C_tot)/dt
            dCt_dt    = sum(dcidt .* c_sc, 1) ./ c_tot_sc;   % [1 x Nc]
            work_term = eb .* Cv_g .* c_tot_sc .* Temp_col .* dCt_dt;

            % Scaled convective energy flux
            conv_e = (Cp_g * c_tot_sc * v_sc / L) .* conv_e_raw;  % [1 x Nc]

            % Axial heat conduction (second-order central difference)
            T_ext   = [p.Inlet.T_K/T_sc, Temp_col, p.Outlet.T_K/T_sc]; % [1 x Nc+2]
            dT_dz   = (T_ext(2:end) - T_ext(1:end-1)) ./ dz;            % [1 x Nc+1]
            heat_disp = (Lambda_ax / L^2) .* (dT_dz(2:end) - dT_dz(1:end-1)) ./ dz; % [1 x Nc]

            % Gas–solid heat exchange
            Q_gs  = h_gs .* GSA .* (T_s - Temp_col);    % [1 x Nc]

            % Gas energy ODE:
            %   dT_g/dt = (-work + disp - conv_e + Q_gs) / (eb * Cv_g * c_tot_sc * C_tot)
            dTgdt = (-work_term + heat_disp - conv_e + Q_gs) ./ ...
                    (eb .* Cv_g .* c_tot_sc .* C_tot);

            % ---- D2. Solid energy balance ----
            % Adsorption heat source:  Q_ads = phi_s * rho_p * Σ(|ΔH_i|/T_sc * dq_i/dt)
            % dH_scaled = |ΔH|q_sc/T_sc was pre-computed → avoids division every call
            Q_ads  = phi_s .* rho_p .* sum(dH_scaled .* dqidt, 1);  % [1 x Nc]
            Q_sw   = h_sw .* a_w .* (T_s - T_w);                    % solid→wall [1 x Nc]

            % Solid energy ODE:
            %   dT_s/dt = (Q_ads - Q_gs - Q_sw) / rhoCp_s
            % rhoCp_s is pre-computed (time-invariant) → one fewer multiply
            dTsdt = (Q_ads - Q_gs - Q_sw) ./ rhoCp_s;

            % ---- D3. Wall energy balance ----
            % Q_wa = h_wa * a_w * (T_w - T_amb_sc)
            dTwdt = (Q_sw - h_wa .* a_w .* (T_w - T_amb_sc)) ./ (p.Rho_w * p.cp_w);

            % =========================================================
            % ASSEMBLE ODE VECTOR (order must match state vector layout)
            % =========================================================
            ODEvector = [dcidt(:); dciporedt(:); dqidt(:); dTgdt(:); dTsdt(:); dTwdt(:)];
        end

        function conv_term = calculateTVD(U, U_in, U_out, vel, dz)
            %#codegen
            % calculateTVD — Branchless, allocation-minimal TVD convection scheme.
            %
            % Implements the Van Leer flux limiter for a 1-D finite-volume grid.
            % Handles co-current (vel > 0) and counter-current (vel < 0) flow
            % WITHOUT any if-statements, using sign-arithmetic decomposition.
            %
            % INPUTS:
            %   U      [Nk x Nc]   — cell-centred values (dimensionless)
            %   U_in   [Nk x 1]    — inlet ghost cell value
            %   U_out  [Nk x 1]    — outlet ghost cell value
            %   vel    [1  x Nc+1] — face velocities (dimensionless, signed)
            %   dz     scalar      — dimensionless cell size
            %
            % OUTPUT:
            %   conv_term [Nk x Nc] — divergence of the TVD flux:  dF/dz
            %
            % ALGORITHM OVERVIEW:
            %   Low-order (LO) flux  = pure first-order upwind  (unconditionally stable)
            %   High-order correction = 0.5 * |v| * φ(r) * ΔU   (Van Leer limiter)
            %   Final flux = LO + correction  (TVD-bounded)
            %
            % SPEED vs ORIGINAL:
            %   1. Ghost-cell extension is a SINGLE cat() call → one allocation.
            %   2. Branchless vel decomposition:
            %        v_sum = v + |v| = 2*max(v,0)   (selects upwind for LO)
            %        v_dif = v - |v| = 2*min(v,0)
            %      This replaces a direction-based switch with pure arithmetic.
            %   3. Van Leer limiter φ = (r+|r|)/(1+|r|) with eps in denominator
            %      is computed fully vectorised — no element-wise loop.
            %   4. phi_full is built with pre-allocated zeros + a single block
            %      assignment, which avoids an intermediate padcat/horzcat of
            %      different-sized arrays.
            %   5. The final flux divergence is a single element-wise subtraction
            %      — no temporary accumulator needed.

            [Nk, Nc] = size(U);

            % ---- 1. Extend state with ghost cells ----
            % U_ext: [Nk x Nc+2] where column 1 = inlet ghost, column Nc+2 = outlet ghost
            U_ext = [U_in(:), U, U_out(:)];

            % ---- 2. Low-order (upwind) flux on all Nc+1 faces ----
            % Branchless upwind selection:
            %   v_sum = v + |v| = 2*max(v,0)   → upwind left  value coefficient
            %   v_dif = v - |v| = 2*min(v,0)   → upwind right value coefficient
            v_abs = abs(vel);                                    % [1 x Nc+1]
            v_sum = vel + v_abs;                                 % 2*max(v,0)
            v_dif = vel - v_abs;                                 % 2*min(v,0)

            %   Flux_LO(f) = 0.5*(v_sum*U_L + v_dif*U_R)
            %              = max(v,0)*U_L + min(v,0)*U_R         (upwind)
            Flux_LO = 0.5 .* (v_sum .* U_ext(:, 1:Nc+1) + ...
                               v_dif .* U_ext(:, 2:Nc+2));       % [Nk x Nc+1]

            % ---- 3. Van Leer limiter on INTERNAL faces (2 … Nc) ----
            % Stencil slices (all from U_ext to avoid re-indexing U):
            %   j-1 : columns 1..Nc-1  →  U_ext(:,1:Nc-1)  "upwind-upwind"
            %   j   : columns 2..Nc    →  U_ext(:,2:Nc)     "upwind"
            %   j+1 : columns 3..Nc+1  →  U_ext(:,3:Nc+1)  "downwind"
            %   j+2 : columns 4..Nc+2  →  U_ext(:,4:Nc+2)  "downwind-downwind"
            U_jm1 = U_ext(:, 1:Nc-1);
            U_j   = U_ext(:, 2:Nc  );
            U_jp1 = U_ext(:, 3:Nc+1);
            U_jp2 = U_ext(:, 4:Nc+2);

            % Velocity sign on internal faces
            v_int = vel(2:Nc);                  % [1 x Nc-1]
            s     = sign(v_int);                % +1 (L→R) or -1 (R→L)

            % Branchless upwind/downwind differences:
            %   For s=+1 (L→R): num = U_j - U_jm1,  den = U_jp1 - U_j
            %   For s=-1 (R→L): num = U_jp1 - U_jp2, den = U_j - U_jp1
            du_L  = U_j   - U_jm1;   % [Nk x Nc-1]
            du_R  = U_jp1 - U_j;     % [Nk x Nc-1]
            du_RR = U_jp1 - U_jp2;   % [Nk x Nc-1]

            % Combined branchless numerator and denominator
            %   num = 0.5*[(1+s)*du_L + (1-s)*du_RR]
            %       = du_L  when s=+1,  du_RR when s=-1
            %   den = s * du_R
            %       = +du_R when s=+1, -du_R when s=-1
            num = 0.5 .* ((1 + s) .* du_L + (1 - s) .* du_RR);  % [Nk x Nc-1]
            den =                        s  .* du_R;               % [Nk x Nc-1]

            % Smoothness ratio r = num / den  (eps prevents 0/0)
            r  = num ./ (den + 1e-10);
            ar = abs(r);

            % Van Leer limiter:  φ(r) = (r + |r|) / (1 + |r|)
            %   Properties: φ(0)=0 (downwind extremum → revert to upwind)
            %               φ(1)=1 (smooth region → linear reconstruction)
            %               φ→2    (large r, over-compressive prevention)
            phi_int = (r + ar) ./ (1 + ar);                 % [Nk x Nc-1]

            % ---- 4. Embed limiter into full-width matrix ----
            % phi_full(:,1) = 0   (inlet face: first-order upwind, no correction)
            % phi_full(:,Nc+1) = 0 (outlet face: same reason)
            % phi_full(:,2:Nc) = phi_int (internal faces get the TVD correction)
            %
            % Pre-allocating zeros and assigning the interior block is faster
            % than horzcat([zeros, phi_int, zeros]) because MATLAB can reuse
            % the pre-allocated buffer without an extra copy.
            phi_full = zeros(Nk, Nc+1);          % [Nk x Nc+1]
            phi_full(:, 2:Nc) = phi_int;

            % ---- 5. High-order correction and final flux ----
            % Correction = 0.5 * |v| * φ * (U_R - U_L)
            % (The Courant-number factor (1 - |v|Δt/Δz) is omitted: we use the
            %  method-of-lines form where dt is handled by the ODE solver.)
            dU_face  = U_ext(:, 2:Nc+2) - U_ext(:, 1:Nc+1);       % [Nk x Nc+1]
            Flux_TVD = Flux_LO + 0.5 .* v_abs .* phi_full .* dU_face; % [Nk x Nc+1]

            % ---- 6. Divergence: net flux across each cell ----
            conv_term = (Flux_TVD(:, 2:Nc+1) - Flux_TVD(:, 1:Nc)) ./ dz;  % [Nk x Nc]
        end

    end  % static methods
end
