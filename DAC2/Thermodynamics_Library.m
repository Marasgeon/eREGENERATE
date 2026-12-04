classdef Thermodynamics_Library < handle
    % Thermodynamics_Library
    % ================================================================
    % Provides gas-phase thermophysical properties for multicomponent
    % mixtures: pressure, density, heat capacity, viscosity, and
    % binary/mixture diffusivities.
    %
    % SPEED ARCHITECTURE:
    %   - getParamStruct() pre-computes all pairwise matrices (sigma_ij,
    %     eps_k_ij, MW_mat, Wilke_denom_const) ONCE at setup time.
    %     These are [Nk x Nk] or [Nk x Nk x Nc] tensors that would be
    %     expensive to rebuild inside the ODE hot loop.
    %   - Static methods accept a plain struct (p_t) rather than the
    %     object handle, avoiding MATLAB class dispatch overhead on every
    %     ODE evaluation.
    %   - "Constant" flags (isConstCp, isConstMu) short-circuit expensive
    %     polynomial/Wilke evaluations when the user requests averaged values.
    %   - All static methods are fully vectorised over cells (Nc) and
    %     components (Nk) simultaneously; no element-wise loops appear.
    % ================================================================

    properties
        N_comp          % Number of species                       (integer)
        molecules       % Species names                           [Nk x 1] string
        R_JmolK = 8.314 % Universal gas constant                 [J/mol/K]

        % ---- Constant-property flags & fallback averages ----
        Constant_HeatCapacity   % 'Yes' | 'No'
        Constant_Viscosity      % 'Yes' | 'No'
        Cp_avg_JmolK            % Average molar Cp used when Constant_HeatCapacity='Yes'
        mu_avg_Pas              % Average viscosity  used when Constant_Viscosity='Yes'

        % ---- Species property table (populated by Initialise_Thermodynamics) ----
        SpeciesTable            % table with molecule data

        % ---- Per-species vectors [Nk x 1] ----
        Sigma       % Lennard-Jones collision diameter    [Å]
        eps_k       % LJ energy parameter / k_B           [K]
        MW          % Molecular weight                    [g/mol]
        CpA         % Cp polynomial coefficient A         [J/mol/K]
        CpB         % Cp polynomial coefficient B         [J/mol/K^2]
        CpC         % Cp polynomial coefficient C         [J/mol/K^3]
    end

    methods
        function Initialise_Thermodynamics(obj)
            % Initialise_Thermodynamics
            % -----------------------------------------------------------------
            % Populate per-species property vectors from the built-in data table
            % and force all vectors to column orientation.
            %
            % Called ONCE before simulation.  The resulting vectors feed into
            % getParamStruct() which pre-builds all pairwise mixing matrices.
            %
            % NOTE: Add new species to SpeciesTable below.  The Lennard-Jones
            % parameters (Sigma, eps_k) are taken from Chapman-Enskog theory
            % (Poling, Prausnitz, O'Connell, Table B.1).

            % ---- Built-in species database ----
            % Columns: Name | Sigma [Å] | eps/k [K] | MW [g/mol] | CpA | CpB | CpC
            data = {
                'CO2',  3.941, 195.2, 44.01,  18.86,  7.937e-2, -6.7834e-5;
                'N2',   3.798, 71.4,  28.014, 29.00,  2.199e-3,  5.723e-6;
                'O2',   3.467, 106.7, 32.00,  25.48,  1.520e-2, -7.155e-6;
                'H2O',  2.641, 809.1, 18.015, 32.24,  1.924e-3,  1.055e-5;
                'CH4',  3.758, 148.6, 16.043, 19.89,  5.024e-2,  1.269e-5;
                'H2',   2.827, 59.7,  2.016,  29.11, -1.916e-3,  4.003e-6;
                'Ar',   3.542, 93.3,  39.948, 20.786, 0,         0;
            };

            % ---- Extract properties for the requested molecules ----
            Nk = obj.N_comp;
            obj.Sigma = zeros(Nk,1);  obj.eps_k = zeros(Nk,1);
            obj.MW    = zeros(Nk,1);  obj.CpA   = zeros(Nk,1);
            obj.CpB   = zeros(Nk,1);  obj.CpC   = zeros(Nk,1);

            for i = 1:Nk
                mol  = obj.molecules(i);
                row  = find(strcmpi(data(:,1), mol), 1);
                if isempty(row)
                    error('Thermodynamics_Library: species "%s" not found in database.', mol);
                end
                obj.Sigma(i) = data{row,2};
                obj.eps_k(i) = data{row,3};
                obj.MW(i)    = data{row,4};
                obj.CpA(i)   = data{row,5};
                obj.CpB(i)   = data{row,6};
                obj.CpC(i)   = data{row,7};
            end

            % Force column vectors — guarantees correct broadcasting in static methods
            obj.Sigma = obj.Sigma(:); obj.eps_k = obj.eps_k(:);
            obj.MW    = obj.MW(:);    obj.CpA   = obj.CpA(:);
            obj.CpB   = obj.CpB(:);  obj.CpC   = obj.CpC(:);
        end

        function p_thermo = getParamStruct(obj)
            % getParamStruct — Build a lean parameter struct for hot-path static methods.
            %
            % KEY OPTIMISATIONS (evaluated ONCE here, reused every ODE call):
            %   sig_ij_sq  : ((σ_i + σ_j)/2)^2  — LJ collision cross-section [Å^2]
            %   eps_k_ij   : sqrt(ε_i/k * ε_j/k) — LJ combined energy parameter [K]
            %   MW_fact    : sqrt(1/Mi + 1/Mj)    — Chapman-Enskog MW factor
            %   MW_mat     : Mj/Mi                 — Wilke viscosity weight matrix
            %   Wilke_denom_const : sqrt(8*(1 + Mi/Mj)) — Wilke denominator constant
            %
            % All pairwise matrices are [Nk x Nk].  When broadcast against a
            % [Nk x Nk x Nc] temperature array they expand without data copies.

            % ---- Scalar flags & averages ----
            p_thermo.Nk        = obj.N_comp;
            p_thermo.R         = obj.R_JmolK;
            p_thermo.isConstCp = strcmp(obj.Constant_HeatCapacity, 'Yes');
            p_thermo.isConstMu = strcmp(obj.Constant_Viscosity,    'Yes');
            p_thermo.Cp_avg    = obj.Cp_avg_JmolK;
            p_thermo.mu_avg    = obj.mu_avg_Pas;

            % ---- Polynomial & pure-component properties ----
            p_thermo.CpA   = obj.CpA;
            p_thermo.CpB   = obj.CpB;
            p_thermo.CpC   = obj.CpC;
            p_thermo.MW    = obj.MW;
            p_thermo.Sigma = obj.Sigma;
            p_thermo.eps_k = obj.eps_k;

            % ---- PRE-COMPUTED PAIRWISE MATRICES ----
            % Binary diffusion collision integral constants (Chapman-Enskog)
            %   σ_ij = (σ_i + σ_j)/2    [Å]
            %   Dab ∝ 1 / (P * σ_ij^2 * Ω_D)
            p_thermo.sig_ij_sq = ((obj.Sigma + obj.Sigma') / 2).^2;  % [Nk x Nk] Å^2

            %   ε_ij/k = sqrt(ε_i/k * ε_j/k)  [K]
            p_thermo.eps_k_ij  = sqrt(obj.eps_k * obj.eps_k');        % [Nk x Nk] K

            %   MW factor: sqrt(1/Mi + 1/Mj)  (dimensionless)
            p_thermo.MW_fact   = sqrt((1 ./ obj.MW) + (1 ./ obj.MW')); % [Nk x Nk]

            % Wilke viscosity mixing rule constants
            %   phi_ij = [1 + (μ_i/μ_j)^0.5 * (Mj/Mi)^0.25]^2 / sqrt(8*(1+Mi/Mj))
            %   Mj/Mi:
            p_thermo.MW_mat = obj.MW' ./ obj.MW;                       % [Nk x Nk]
            %   sqrt(8*(1 + Mi/Mj)) = sqrt(8*(1 + 1/MW_mat)):
            p_thermo.Wilke_denom_const = sqrt(8 .* (1 + 1 ./ p_thermo.MW_mat)); % [Nk x Nk]
        end
    end

    methods (Static)

        function P_Pa = getPressure(C_tot, T_K, p_t)
            % Ideal gas law: P = C_tot * R * T
            % C_tot [mol/m^3], T_K [K] → P_Pa [Pa]
            P_Pa = C_tot .* p_t.R .* T_K;
        end

        function rho_n = getMolarDensity(P_Pa, T_K, p_t)
            % Ideal gas molar density: ρ = P / (R*T)  [mol/m^3]
            rho_n = P_Pa ./ (p_t.R .* T_K);
        end

        function mu_mix = Viscosity(T_K, y, p_t)
            % Viscosity — Mixture viscosity via the Wilke mixing rule.
            %
            % INPUTS:
            %   T_K  [1  x Nc]  or scalar — temperature [K]
            %   y    [Nk x Nc]            — mole fractions (columns sum to 1)
            %   p_t  struct               — parameter struct with pre-built matrices
            %
            % OUTPUT:
            %   mu_mix [1 x Nc]           — mixture dynamic viscosity [Pa·s]
            %
            % SPEED NOTES:
            %   - isConstMu flag short-circuits the full Wilke computation when
            %     a constant average is acceptable (typical for dilute N2/CO2).
            %   - Pure-component viscosities use the Chapman-Enskog formula with
            %     the Neufeld collision integral; all operations vectorised.
            %   - Wilke phi_ij is a 3-D tensor [Nk x Nk x Nc]; MATLAB's implicit
            %     broadcasting avoids explicit repmat calls.

            if p_t.isConstMu
                mu_mix = p_t.mu_avg;
                return
            end

            Nc = size(T_K, 2);
            Nk = p_t.Nk;

            % ---- Pure component viscosities [Nk x Nc] ----
            % Chapman-Enskog with Neufeld collision integral for μ:
            %   T* = T / (ε/k)
            %   Ω_μ = A/T*^B + C/exp(D*T*) + E/exp(F*T*)
            %   μ_i = 2.6693e-6 * sqrt(Mi*T) / (σ_i^2 * Ω_μ)
            T_star   = T_K ./ p_t.eps_k;                          % [Nk x Nc]
            omega_mu = (1.16145 ./ T_star.^0.14874)         + ...
                       (0.52487 ./ exp(0.7732  .* T_star))   + ...
                       (2.16178 ./ exp(2.43787 .* T_star));        % [Nk x Nc]
            mu_pure  = 2.6693e-6 .* sqrt(p_t.MW .* T_K) ./ ...
                       (p_t.Sigma.^2 .* omega_mu);                 % [Nk x Nc]

            % ---- Wilke interaction matrix phi_ij [Nk x Nk x Nc] ----
            % Reshape for outer-product broadcasting along dim 3
            mu_i = reshape(mu_pure, Nk, 1, Nc);   % column: species i
            mu_j = reshape(mu_pure, 1, Nk, Nc);   % row:    species j

            % phi_ij = [1 + (μi/μj)^0.5 * (Mj/Mi)^0.25]^2 / sqrt(8*(1+Mi/Mj))
            phi = (1 + (mu_i./mu_j).^0.5 .* (p_t.MW_mat).^(-0.25)).^2 ...
                  ./ p_t.Wilke_denom_const;                        % [Nk x Nk x Nc]

            % Wilke mixing: μ_mix = Σ_i [y_i * μ_i / Σ_j(y_j * phi_ij)]
            denom  = sum(reshape(y, 1, Nk, Nc) .* phi, 2);        % [Nk x 1 x Nc]
            mu_mix = sum((y .* mu_pure) ./ reshape(denom, Nk, Nc), 1); % [1 x Nc]
        end

        function Cp_mix = getMixtureHeatCapacity(T_K, y, p_t)
            % Mixture molar heat capacity via mole-fraction weighting.
            %
            % Polynomial:  Cp_i = A + B*T + C*T^2   [J/mol/K]
            % Mixture:     Cp_mix = Σ y_i * Cp_i
            if p_t.isConstCp
                Cp_mix = p_t.Cp_avg;
                return
            end
            Cp_pure = p_t.CpA + p_t.CpB .* T_K + p_t.CpC .* (T_K.^2); % [Nk x Nc]
            Cp_mix  = sum(y .* Cp_pure, 1);                               % [1  x Nc]
        end

        function Dab = getBinaryDiffusivity(T_K, P_Pa, p_t)
            % Binary diffusivity matrix via Chapman-Enskog / Neufeld correlation.
            %
            % OUTPUT: Dab [Nk x Nk x Nc]  — Dab(i,j,c) = D_ij in cell c  [m^2/s]
            %
            % SPEED NOTE: T_K and P_Pa are reshaped to 3-D once, then all pairwise
            % operations broadcast over the [Nk x Nk x Nc] tensor without loops.

            Nc    = size(T_K, 2);
            T_3D  = reshape(T_K,           1, 1, Nc);   % [1  x 1  x Nc]
            P_atm = reshape(P_Pa / 101325, 1, 1, Nc);   % [1  x 1  x Nc]

            % Reduced temperature T* = T / (ε_ij/k)  [Nk x Nk x Nc]
            T_star = T_3D ./ p_t.eps_k_ij;

            % Neufeld collision integral for diffusion:
            %   Ω_D = A/T*^B + C/exp(D*T*) + E/exp(F*T*) + G/exp(H*T*)
            omega_D = (1.06036 ./ T_star.^0.15610)          + ...
                      (0.19300 ./ exp(0.47635 .* T_star))    + ...
                      (1.03587 ./ exp(1.52996 .* T_star))    + ...
                      (1.76474 ./ exp(3.89411 .* T_star));   % [Nk x Nk x Nc]

            % Chapman-Enskog:  D_ij = 0.001858 * T^1.5 * sqrt(1/Mi+1/Mj)
            %                         / (P_atm * σ_ij^2 * Ω_D)   * 1e-8  [m^2/s]
            Dab = (0.001858 .* (T_3D.^1.5) .* p_t.MW_fact) ./ ...
                  (P_atm .* p_t.sig_ij_sq .* omega_D) .* 1e-8;  % [Nk x Nk x Nc]
        end

        function Dm = getMixDiffusion(T_K, P_Pa, y, p_t)
            % Mixture diffusivity of species i in the remaining mixture.
            %
            % Uses the Wilke-Lee / Fairbanks-Wilke approximation:
            %   1/D_im = Σ_{j≠i} (y_j / D_ij) / (1 - y_i)
            %
            % OUTPUT: Dm [Nk x Nc]  — mixture diffusivity [m^2/s]

            Dab              = Thermodynamics_Library.getBinaryDiffusivity(T_K, P_Pa, p_t);
            [Nk, ~, Nc]      = size(Dab);
            invDab           = 1 ./ Dab;

            % Zero out diagonal (self-diffusion terms are undefined/infinite)
            for i = 1:Nk
                invDab(i,i,:) = 0;
            end

            % Σ_j (y_j / D_ij)  [Nk x 1 x Nc] then reshape to [Nk x Nc]
            deno = sum(reshape(y, 1, Nk, Nc) .* invDab, 2);
            Dm   = (1 - y) ./ reshape(deno, Nk, Nc);   % [Nk x Nc]
        end

        function Dax = getAxialDispersion(T_K, P_Pa, y, vel, eb, p_t)
            % Axial dispersion coefficient including molecular and convective terms.
            %
            % Correlation (simplified Wen & Fan):
            %   D_ax = (D_mix/eb) * (2 + 0.5 * Sc * Re_p)
            %
            % OUTPUT: Dax [Nk x Nc]  [m^2/s]

            avgMW  = sum(y .* (p_t.MW / 1000), 1);                 % [1 x Nc] kg/mol
            rho_m  = (P_Pa .* avgMW) ./ (p_t.R .* T_K);            % [1 x Nc] kg/m^3
            mu     = Thermodynamics_Library.Viscosity(T_K, y, p_t); % [1 x Nc]
            Dm_mix = Thermodynamics_Library.getMixDiffusion(T_K, P_Pa, y, p_t); % [Nk x Nc]

            % Schmidt number:  Sc = (μ/ρ) / D_mix  [Nk x Nc]
            Sc  = (mu ./ rho_m) ./ Dm_mix;

            % Axial dispersion (Peclet-based correlation)
            Dax = (Dm_mix ./ eb) .* (2.0 + 0.5 .* Sc .* (rho_m .* vel ./ mu));
        end

    end  % static methods
end
