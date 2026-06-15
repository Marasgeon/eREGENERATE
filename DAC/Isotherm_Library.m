classdef Isotherm_Library < handle
    % Isotherm_Library: Provides multicomponent Langmuir isotherm calculations.
    %
    % Supported types:
    %   "SSL" - Single-Site Langmuir (competitive, multicomponent)
    %   "DSL" - Dual-Site Langmuir (competitive, multicomponent)
    %
    % SPEED NOTES:
    %   - Parameters are pre-divided by R in getParamStruct() so that
    %     exp(-ΔH/RT) reduces to exp(-par3R / T) — one less division per call.
    %   - All parameter arrays are forced to column vectors once at Initialise()
    %     so broadcasting against [1 x Nc] T and [Nk x Nc] P is zero-cost.
    %   - The switch statement in getAmountAdsorbed is the only branch;
    %     all inner arithmetic is fully vectorised over cells and components.

    properties
        type    % "SSL" or "DSL"
        par1    % Saturation capacity qs  [mol/kg]  — Nk x 1
        par2    % Pre-exponential b0      [Pa^-1]   — Nk x 1  (Site 1)
        par3    % Adsorption enthalpy ΔH  [J/mol]   — Nk x 1  (Site 1, negative)
        par4    % Saturation capacity qs2 [mol/kg]  — Nk x 1  (Site 2, DSL only)
        par5    % Pre-exponential b0_2    [Pa^-1]   — Nk x 1  (Site 2, DSL only)
        par6    % Adsorption enthalpy ΔH2 [J/mol]   — Nk x 1  (Site 2, DSL only)
        R = 8.314;  % Universal gas constant [J/mol/K]
    end

    methods
        function Initialise(obj)
            % Force all parameter arrays to column vectors once.
            % This guarantees correct broadcasting in static methods without
            % repeated reshaping during the hot simulation loop.
            obj.par1 = obj.par1(:); obj.par2 = obj.par2(:);
            obj.par3 = obj.par3(:); obj.par4 = obj.par4(:);
            obj.par5 = obj.par5(:); obj.par6 = obj.par6(:);
        end

        function p_iso = getParamStruct(obj)
            % Build a lean parameter struct for the static hot-path methods.
            %
            % KEY OPTIMISATION: par3 and par6 (enthalpies) are pre-divided by R
            % here, at setup time, so that every ODE call only computes
            %   exp(-par3R / T)   instead of   exp(-par3 / (R * T))
            % This removes one floating-point division per component per cell
            % per time step — significant at Nc = 30 and thousands of steps.
            p_iso.type = obj.type;

            % Site 1 parameters (all types)
            p_iso.par1  = obj.par1;           % qs        [mol/kg]
            p_iso.par2  = obj.par2;           % b0        [Pa^-1]
            p_iso.par3R = obj.par3 / obj.R;   % ΔH/R      [K]      ← pre-divided

            % Site 2 parameters (DSL only; harmless overhead for SSL)
            p_iso.par4  = obj.par4;           % qs2       [mol/kg]
            p_iso.par5  = obj.par5;           % b0_2      [Pa^-1]
            p_iso.par6R = obj.par6 / obj.R;   % ΔH2/R     [K]      ← pre-divided
        end
    end

    methods (Static)
        function q_eq_i = getAmountAdsorbed(T, P, p_iso)
            % Compute equilibrium loading for all components and cells.
            %
            % INPUTS (all dimensionless-free, physical units):
            %   T      : [1  x Nc]   Gas temperature [K]
            %   P      : [Nk x Nc]   Partial pressures [Pa]
            %   p_iso  : struct       Pre-built parameter struct (see getParamStruct)
            %
            % OUTPUT:
            %   q_eq_i : [Nk x Nc]   Equilibrium loading [mol/kg]
            %
            % SPEED NOTES:
            %   - b is computed once; denom accumulates via sum(b.*P, 1) which
            %     uses MATLAB's optimised column-reduction BLAS path.
            %   - For DSL, sites are independent so both denominators are
            %     computed in parallel; no extra memory is needed beyond b1/b2.

            switch p_iso.type
                case "SSL"
                    % Affinity coefficient: b = b0 * exp(-ΔH / RT)  [Nk x Nc]
                    % par3R = ΔH/R was pre-computed, so: b = b0 * exp(-par3R / T)
                    b = p_iso.par2 .* exp(-p_iso.par3R ./ T);

                    % Competitive Langmuir denominator:  1 + Σ(bj * Pj)  [1 x Nc]
                    denom = 1 + sum(b .* P, 1);

                    % Equilibrium loading:  q_i = (qs_i * b_i * P_i) / denom  [Nk x Nc]
                    q_eq_i = (p_iso.par1 .* b .* P) ./ denom;

                case "DSL"
                    % ---- Site 1 (same maths as SSL) ----
                    b1     = p_iso.par2 .* exp(-p_iso.par3R ./ T);
                    denom1 = 1 + sum(b1 .* P, 1);
                    q1     = (p_iso.par1 .* b1 .* P) ./ denom1;

                    % ---- Site 2 ----
                    b2     = p_iso.par5 .* exp(-p_iso.par6R ./ T);
                    denom2 = 1 + sum(b2 .* P, 1);
                    q2     = (p_iso.par4 .* b2 .* P) ./ denom2;

                    % Total loading is the sum of both sites
                    q_eq_i = q1 + q2;

                otherwise
                    % Unknown isotherm type — return zero loading
                    q_eq_i = zeros(size(P));
            end
        end

        function dqdP = getSlope(T, P, p_iso)
            % Analytical diagonal of the isotherm Jacobian: dq_i/dP_i  [Nk x Nc]
            %
            % For multicomponent SSL:
            %   dq_i/dP_i = [qs_i * b_i * (1 + Σ_{j≠i} b_j P_j)] / (1 + Σ b_j P_j)^2
            %
            % NOTE: This returns only the *diagonal* entries (self-sensitivity),
            % which is sufficient for LDF-based models where off-diagonal
            % coupling is handled implicitly.
            %
            % Currently implemented for SSL only.

            b       = p_iso.par2 .* exp(-p_iso.par3R ./ T);  % [Nk x Nc]
            sum_bP  = sum(b .* P, 1);                          % [1  x Nc]
            denom   = (1 + sum_bP).^2;                        % [1  x Nc]

            % Numerator:  qs_i * b_i * (1 + Σ b_j P_j  - b_i P_i)
            %           = qs_i * b_i * (cross-term denominator)
            numerator = p_iso.par1 .* b .* (1 + sum_bP - b .* P);
            dqdP      = numerator ./ denom;
        end
    end
end
