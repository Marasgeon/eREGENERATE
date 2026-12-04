classdef VacuumPump_Model < handle
    % VacuumPump_Model — Physics-based dynamic rotary vacuum pump.
    %
    % =========================================================================
    % PHYSICAL MODEL OVERVIEW
    % =========================================================================
    %
    % This model represents a single-stage rotary vane (or scroll) vacuum pump
    % commonly used in VPSA / VSA carbon capture systems.
    %
    %  GEOMETRY:
    %   Each revolution displaces a fixed volume V_displacement [m³/rev].
    %   At rated speed N_rated [RPM]:
    %       Q_geometric = (N/N_rated) * V_disp_m3s   [m³/s at suction]
    %
    %  VOLUMETRIC EFFICIENCY (Clearance model):
    %   Gas trapped in clearance volume re-expands before next intake stroke.
    %   Polytropic re-expansion with index n:
    %       eta_vol = 1 - Cr * [(P_discharge / P_suction)^(1/n) - 1]
    %   where Cr = clearance volume / displacement volume (typ. 0.03–0.10).
    %   -> eta_vol → 0 at the compression limit (ultimate pressure).
    %   -> eta_vol → 1 at zero differential (discharge ≈ suction).
    %
    %  ACTUAL SUCTION FLOW:
    %       Q_actual = Q_geometric * max(0, eta_vol)   [m³/s at P_suction]
    %       Q_actual = 0  if P_suction ≤ P_ultimate
    %
    %  SHAFT POWER (polytropic compression):
    %       W = [n/(n-1)] * Q_actual * P_s * [(P_d/P_s)^((n-1)/n) - 1] / eta_mech
    %
    %  MOTOR DYNAMICS (first-order lag):
    %       tau_motor * dN/dt = N_cmd - N
    %   tau_motor ≈ 1–3 s for standard induction motor + pump inertia.
    %
    % =========================================================================
    % INTEGRATION WITH PSA MODEL
    % =========================================================================
    % The pump speed N [RPM] is added as an ODE state variable (1 extra equation).
    % At each ODE evaluation:
    %   1. getFlow(N, P_suction) returns Q_actual [m³/s]
    %   2. Q_actual is set as the boundary flow for evacuation step:
    %        p.Inlet.VolFlow_Nm3s = -Q_actual   (counter-current, negative sign)
    %      OR for blowdown from outlet:
    %        p.Outlet.VolFlow_Nm3s = Q_actual
    %   3. getDynamics(N, N_cmd) returns dN/dt from PI output N_cmd.
    %
    % =========================================================================
    % DEFAULT PARAMETERS (100 m³/h pump, suitable for 1 m³ column)
    % =========================================================================
    %   N_rated       = 1450 RPM        (50 Hz, 4-pole motor)
    %   V_disp_m3s    = 2.78e-2 m³/s   (Q_rated = 100 m³/h = 100/3600 m³/s,
    %                                    the flow at rated speed)
    %   Cr            = 0.05            (5% clearance ratio — typical vane pump)
    %   n_poly        = 1.3             (between isothermal 1.0 and adiabatic 1.4)
    %   P_discharge   = 101325 Pa       (atmospheric discharge for vacuum pump)
    %   P_ultimate    = 50 Pa           (0.5 mbar — rotary vane ultimate vacuum)
    %   tau_motor     = 2 s
    %   eta_mech      = 0.80            (mechanical efficiency)
    % =========================================================================

    properties
        % ---- Pump geometry ----
        N_rated        % Rated speed            [RPM]
        V_disp_m3s     % Displacement at N_rated [m³/s]
        Cr             % Clearance ratio         [-]   (0 < Cr < 0.2)
        n_poly         % Polytropic index        [-]   (1.0 isothermal, 1.4 adiabatic)

        % ---- Operating limits ----
        P_discharge_Pa % Discharge pressure      [Pa]   (atmospheric for vac. pump)
        P_ultimate_Pa  % Ultimate vacuum limit   [Pa]   (minimum achievable pressure)
        N_min          % Minimum speed           [RPM]  (e.g. 0 or idle speed)
        N_max          % Maximum speed           [RPM]

        % ---- Motor & efficiency ----
        tau_motor_s    % Motor first-order lag   [s]
        eta_mech       % Mechanical efficiency   [-]
    end

    methods

        function obj = VacuumPump_Model()
            % Constructor — loads physically realistic default parameters.
            % Override any property after construction to customise.
            obj.N_rated        = 1450;       % RPM
            % REV7b — UNITS FIX.  The old value 1.15e-3 m³/s is the
            % displacement PER REVOLUTION (100 m³/h ÷ 1450 rpm ÷ 60), not the
            % flow at rated speed.  Because getFlow() applies it as
            %     Q_geom = (N/N_rated) * V_disp_m3s ,
            % V_disp_m3s must be the flow at N_rated, i.e. 100 m³/h:
            %     V_disp_m3s = 100/3600 = 2.778e-2 m³/s
            % The old value therefore modelled a 4.1 m³/h pump, 24x too small
            % to evacuate the 1 m³ column to 0.2 bar in the 120 s step.
            obj.V_disp_m3s     = 100/3600;  % m³/s  = 100 m³/h at N_rated
            obj.Cr             = 0.05;       % clearance ratio
            obj.n_poly         = 1.30;       % polytropic index (N2/CO2 mix)
            obj.P_discharge_Pa = 101325;     % Pa  (atmospheric)
            obj.P_ultimate_Pa  = 50;         % Pa  (~0.5 mbar)
            obj.N_min          = 0;          % RPM
            obj.N_max          = 1800;       % RPM  (10% overspeed margin)
            obj.tau_motor_s    = 2.0;        % s
            obj.eta_mech       = 0.80;       % [-]
        end

        function [Q_suction, eta_vol] = getFlow(obj, N, P_suction_Pa)
            % getFlow — Compute actual volumetric flow at suction [m³/s].
            %
            % INPUTS:
            %   N            : current pump speed      [RPM]
            %   P_suction_Pa : suction pressure        [Pa]
            %
            % OUTPUTS:
            %   Q_suction    : actual suction flow     [m³/s]   (positive = gas removed)
            %   eta_vol      : volumetric efficiency   [-]
            %
            % NOTE: Q_suction is measured at suction conditions (P_s, not NTP).
            %   To convert to NTP for comparison with column BC:
            %     Q_Nm3s = Q_suction * (P_suction / 101325) * (273.15 / T_suction)
            %   This conversion is done in the PSA integration script.

            % ---- Guard: pressure below ultimate → no flow ----
            if P_suction_Pa <= obj.P_ultimate_Pa
                Q_suction = 0;
                eta_vol   = 0;
                return
            end

            % ---- Speed-proportional geometric displacement [m³/s] ----
            N_clamped = max(obj.N_min, min(obj.N_max, N));
            Q_geom    = (N_clamped / obj.N_rated) * obj.V_disp_m3s;

            % ---- Volumetric efficiency (clearance re-expansion model) ----
            P_s       = max(P_suction_Pa, obj.P_ultimate_Pa * 1.01);  % numerical guard
            P_d       = obj.P_discharge_Pa;
            eta_vol   = 1 - obj.Cr * ((P_d / P_s)^(1 / obj.n_poly) - 1);
            eta_vol   = max(0, eta_vol);   % cannot be negative

            % ---- Actual suction volumetric flow ----
            Q_suction = Q_geom * eta_vol;
        end

        function Q_Nm3s = getFlowNTP(obj, N, P_suction_Pa, T_suction_K)
            % getFlowNTP — Flow converted to Normal conditions (0°C, 1 atm).
            % Useful for setting p.Inlet.VolFlow_Nm3s in the column model.
            %
            % NTP conversion: Q_N = Q_actual * (P_s/P_atm) * (T_NTP/T_s)
            %   T_NTP = 273.15 K,  P_atm = 101325 Pa
            %
            % INPUTS:
            %   N            : pump speed          [RPM]
            %   P_suction_Pa : suction pressure    [Pa]
            %   T_suction_K  : suction temperature [K]

            [Q_s, ~] = obj.getFlow(N, P_suction_Pa);
            P_atm    = 101325;
            T_NTP    = 273.15;
            Q_Nm3s   = Q_s * (P_suction_Pa / P_atm) * (T_NTP / T_suction_K);
        end

        function W_shaft = getPower(obj, N, P_suction_Pa)
            % getPower — Compute shaft power [W] using polytropic compression.
            %
            % W = [n/(n-1)] * Q_s * P_s * [(P_d/P_s)^((n-1)/n) - 1] / eta_mech
            %
            % INPUTS:
            %   N            : pump speed          [RPM]
            %   P_suction_Pa : suction pressure    [Pa]
            %
            % OUTPUT:
            %   W_shaft      : shaft power         [W]

            [Q_s, ~]  = obj.getFlow(N, P_suction_Pa);
            P_s       = max(P_suction_Pa, obj.P_ultimate_Pa * 1.01);
            P_d       = obj.P_discharge_Pa;
            n         = obj.n_poly;

            if Q_s <= 0
                W_shaft = 0;
                return
            end

            if abs(n - 1) < 1e-6
                % Isothermal case (n = 1): W = Q * P_s * ln(P_d / P_s)
                W_shaft = Q_s * P_s * log(P_d / P_s) / obj.eta_mech;
            else
                % Polytropic: W = [n/(n-1)] * Q_s * P_s * [(P_d/P_s)^((n-1)/n) - 1]
                W_shaft = (n / (n - 1)) * Q_s * P_s * ...
                          ((P_d / P_s)^((n-1)/n) - 1) / obj.eta_mech;
            end
            W_shaft = max(0, W_shaft);   % no power recovery (non-reversible)
        end

        function dN = getDynamics(obj, N, N_cmd)
            % getDynamics — First-order motor speed dynamics (for ODE RHS).
            %
            % dN/dt = (N_cmd_clamped - N) / tau_motor_s
            %
            % INPUTS:
            %   N     : current pump speed [RPM]
            %   N_cmd : commanded speed from PI controller [RPM]
            %
            % OUTPUT:
            %   dN    : dN/dt [RPM/s] — add to ODE state vector

            N_cmd_sat = max(obj.N_min, min(obj.N_max, N_cmd));
            dN = (N_cmd_sat - N) / obj.tau_motor_s;
        end

        function plotCharacteristic(obj, N_values, P_range_Pa)
            % plotCharacteristic — Plot pump Q-P curves for several speeds.
            %
            % INPUTS:
            %   N_values   : vector of speeds to plot [RPM]  e.g. [400,800,1200,1450]
            %   P_range_Pa : suction pressure range   [Pa]   e.g. linspace(100,101325,200)

            if nargin < 3
                P_range_Pa = linspace(obj.P_ultimate_Pa * 2, obj.P_discharge_Pa, 300);
            end
            if nargin < 2
                N_values = [400, 800, 1100, 1450];
            end

            figure('Name', 'Vacuum Pump Characteristic', 'Color', 'w');
            hold on; grid on;
            colors = lines(numel(N_values));

            for k = 1:numel(N_values)
                Q_vec = zeros(size(P_range_Pa));
                for j = 1:numel(P_range_Pa)
                    [Q_vec(j), ~] = obj.getFlow(N_values(k), P_range_Pa(j));
                end
                plot(P_range_Pa / 1000, Q_vec * 3600, '-', ...
                    'Color', colors(k,:), 'LineWidth', 2, ...
                    'DisplayName', sprintf('N = %d RPM', N_values(k)));
            end

            xlabel('Suction Pressure  [kPa]', 'FontSize', 12);
            ylabel('Volumetric Flow (suction)  [m³/h]', 'FontSize', 12);
            title('Vacuum Pump Characteristic Curves  Q(P_{suction}, N)', 'FontSize', 13);
            legend('Location', 'northwest', 'FontSize', 11);
            xline(obj.P_ultimate_Pa / 1000, '--k', 'Ultimate P', 'LabelVerticalAlignment', 'middle');
        end

        function printSpecs(obj)
            % printSpecs — Print pump specifications to command window.
            Q_rated_m3h = obj.V_disp_m3s * 3600;
            fprintf('\n=== Vacuum Pump Specifications ===\n');
            fprintf('  Rated speed          : %d RPM\n',          obj.N_rated);
            fprintf('  Displacement (rated) : %.1f m³/h = %.4f m³/s\n', Q_rated_m3h, obj.V_disp_m3s);
            fprintf('  Clearance ratio Cr   : %.3f\n',            obj.Cr);
            fprintf('  Polytropic index n   : %.2f\n',            obj.n_poly);
            fprintf('  Discharge pressure   : %.0f Pa (%.2f atm)\n', obj.P_discharge_Pa, obj.P_discharge_Pa/101325);
            fprintf('  Ultimate pressure    : %.1f Pa (%.3f mbar)\n', obj.P_ultimate_Pa, obj.P_ultimate_Pa/100);
            fprintf('  Speed range          : %d – %d RPM\n',     obj.N_min, obj.N_max);
            fprintf('  Motor time constant  : %.1f s\n',          obj.tau_motor_s);
            fprintf('  Mechanical eff.      : %.0f%%\n',          obj.eta_mech * 100);
            % Power at rated conditions
            W0 = obj.getPower(obj.N_rated, 101325 * 0.05);  % example at 5 kPa suction
            fprintf('  Power @ rated, P_s=5kPa: %.2f kW\n',      W0 / 1000);
        end

    end  % methods
end  % classdef
