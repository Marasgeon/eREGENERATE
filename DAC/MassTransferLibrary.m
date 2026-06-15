classdef MassTransferLibrary < handle
    % MassTransferLibrary: Computes LDF mass-transfer coefficients for
    % macropore (pellet) and micropore (crystal) resistances.
    %
    % Supported models per phase:
    %   "Constant"          — k = user-specified constant  [s^-1]
    %   "Activation Energy" — k = GF * D0 * exp(-Ea / RT)
    %
    % SPEED NOTES:
    %   - Geometry factors (GF_Pore, GF_Crystal) are computed ONCE at
    %     Initialise_MassTransfer() and stored; they are never recomputed
    %     inside the ODE loop.
    %   - Activation energies are pre-divided by R in getParamStruct(), so
    %     the hot-path only evaluates exp(-EaR / T).
    %   - The LDF_factor / diff_dimension^2 combination that previously
    %     appeared inside Balances() is folded into GF_Pore at init time.
    %   - In the static LDF() method, "Constant" mode uses repmat() which
    %     MATLAB JIT-compiles efficiently; "Activation Energy" is one
    %     element-wise exp() call — no loop.
    %   - The two-row output [k_pore; k_micro] is assembled in one cat() so
    %     Balances() can slice it with a simple index range.

    properties
        % ---- Model selection flags ----
        Macropore_Diffusion_model   % "Constant" | "Activation Energy"
        Micropore_Diffusion_model   % "Constant" | "Activation Energy"

        % ---- User-supplied inputs ----
        LDF_factor              % Geometry factor numerator (e.g. 15 for sphere, 3 for slab)
        D_ax                    % Axial dispersion coefficient [m^2/s]  (scalar or [Nk x 1])
        LDF_constant_val        % Constant macropore k   [s^-1]        — [Nk x 1]
        LDFmicro_constant_val   % Constant micropore k   [s^-1]        — [Nk x 1]
        D0_pore                 % Pre-exponential pore diffusivity     [m^2/s] — [Nk x 1]
        Ea_pore                 % Activation energy, pore              [J/mol] — [Nk x 1]
        D0_micro                % Pre-exponential crystal diffusivity  [m^2/s] — [Nk x 1]
        Ea_micro                % Activation energy, crystal           [J/mol] — [Nk x 1]

        % ---- Pre-computed geometry factors (set by Initialise_MassTransfer) ----
        % GF_Pore    = LDF_factor / (tortuosity * diff_dimension^2)   [m^-2]
        % GF_Crystal = 15          /  crystal_size^2                  [m^-2]
        GeomFactor_Pore
        GeomFactor_Crystal
    end

    methods
        function Initialise_MassTransfer(obj, Adsorbent)
            % Pre-compute geometry scaling factors from adsorbent geometry.
            %
            % Called ONCE before the simulation starts.
            % These factors are expensive to recompute (division + power) so
            % they are stored and reused throughout the entire ODE integration.
            %
            % Pore factor:    GF_p = LDF_factor / (τ * r_p^2)
            %   where τ = tortuosity,  r_p = diff_dimension_m (e.g. pellet radius)
            %
            % Crystal factor: GF_c = 15 / r_c^2
            %   The coefficient 15 is exact for a sphere in the LDF approximation.

            obj.GeomFactor_Pore    = obj.LDF_factor / ...
                                     (Adsorbent.tortuosity * Adsorbent.diff_dimension_m^2);

            obj.GeomFactor_Crystal = 15 / Adsorbent.crystal_size_m^2;
        end

        function p_mt = getParamStruct(obj)
            % Build a lean parameter struct for the static hot-path LDF() method.
            %
            % KEY OPTIMISATION: Activation energies are pre-divided by R here
            % so the hot-path computes  exp(-EaR / T)  instead of
            % exp(-Ea / (R*T)) — eliminating one division per component per cell.
            %
            % Column-vector enforcement ensures correct broadcasting against
            % [1 x Nc] temperature arrays without reshape inside the ODE loop.

            R = 8.314;  % [J/mol/K]

            p_mt.MacroModel = obj.Macropore_Diffusion_model;
            p_mt.MicroModel = obj.Micropore_Diffusion_model;

            % ---- Constant-model coefficients ----
            p_mt.k_pore_const  = obj.LDF_constant_val(:);       % [Nk x 1]
            p_mt.k_micro_const = obj.LDFmicro_constant_val(:);  % [Nk x 1]

            % ---- Arrhenius coefficients (Ea pre-divided by R) ----
            p_mt.D0_p  = obj.D0_pore(:);          % Pre-exponential, pore   [m^2/s]
            p_mt.EaR_p = obj.Ea_pore(:)  / R;     % Ea/R, pore              [K]  ← pre-divided

            p_mt.D0_m  = obj.D0_micro(:);          % Pre-exponential, crystal [m^2/s]
            p_mt.EaR_m = obj.Ea_micro(:) / R;      % Ea/R, crystal            [K]  ← pre-divided

            % ---- Geometry factors ----
            % These are already [m^-2] scalars — broadcast freely vs [Nk x 1] D0.
            p_mt.GF_p = obj.GeomFactor_Pore;
            p_mt.GF_m = obj.GeomFactor_Crystal;

            % ---- Axial dispersion (used directly in Balances) ----
            p_mt.D_ax = obj.D_ax;
        end
    end

    methods (Static)
        function LDF_all = LDF(T_K, p_mt)
            % Compute LDF mass-transfer coefficients for all components and cells.
            %
            % INPUT:
            %   T_K   : [1 x Nc]   Cell temperatures [K]
            %   p_mt  : struct      Pre-built parameter struct (see getParamStruct)
            %
            % OUTPUT:
            %   LDF_all : [2*Nk x Nc]
            %       Rows  1 : Nk   → macropore (pore)    LDF coefficients [s^-1]
            %       Rows Nk+1:2Nk  → micropore (crystal) LDF coefficients [s^-1]
            %
            % SPEED NOTES:
            %   - "Constant" mode: repmat is cheap (no arithmetic on T_K).
            %   - "Activation Energy" mode: single vectorised exp() call.
            %     MATLAB's exp() is SIMD-optimised — no loop needed.
            %   - Final cat([k_p; k_m]) is a single memory copy.
            %   - Nc = number of spatial cells, Nk = number of components.
            %     Typical sizes: Nc=30, Nk=2 → LDF_all is [4 x 30].

            Nc = numel(T_K);

            % =====================================================================
            % 1. MACROPORE (pellet-scale) LDF coefficient  k_p  [Nk x Nc]
            % =====================================================================
            switch p_mt.MacroModel
                case "Constant"
                    % k_p is the same for all cells — broadcast column to matrix
                    k_p = repmat(p_mt.k_pore_const, 1, Nc);   % [Nk x Nc]

                case "Activation Energy"
                    % k_p = GF_p * D0_p * exp(-Ea_p / RT)
                    % EaR_p = Ea_p/R was pre-divided in getParamStruct, so:
                    %   k_p = GF_p .* D0_p .* exp(-EaR_p ./ T_K)
                    % Broadcasting: D0_p is [Nk x 1], T_K is [1 x Nc] → result [Nk x Nc]
                    k_p = p_mt.GF_p .* p_mt.D0_p .* exp(-p_mt.EaR_p ./ T_K);

                otherwise
                    % Undefined model — zero transfer (no flux)
                    k_p = zeros(numel(p_mt.k_pore_const), Nc);
            end

            % =====================================================================
            % 2. MICROPORE (crystal-scale) LDF coefficient  k_m  [Nk x Nc]
            % =====================================================================
            switch p_mt.MicroModel
                case "Constant"
                    k_m = repmat(p_mt.k_micro_const, 1, Nc);  % [Nk x Nc]

                case "Activation Energy"
                    % Same pattern as macropore
                    k_m = p_mt.GF_m .* p_mt.D0_m .* exp(-p_mt.EaR_m ./ T_K);

                otherwise
                    k_m = zeros(numel(p_mt.k_micro_const), Nc);
            end

            % =====================================================================
            % 3. Stack results — Balances() slices by row index
            % =====================================================================
            % Row layout: [k_pore (Nk rows); k_micro (Nk rows)]  → [2Nk x Nc]
            LDF_all = [k_p; k_m];
        end
    end
end
