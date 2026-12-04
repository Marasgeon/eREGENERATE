classdef PIController < handle
    % PIController — Continuous-time PI controller designed for ODE integration.
    %
    % =========================================================================
    % DESIGN PHILOSOPHY
    % =========================================================================
    % In a method-of-lines ODE formulation (like AdsorptionModel_Library_HMB),
    % the controller state (integrator) is treated as an additional ODE state
    % variable rather than a discrete-time update.  This gives:
    %
    %   d(e_int)/dt = e(t)          (integrator ODE — added to state vector)
    %   u(t) = Kp*e(t) + Ki*e_int  (algebraic output — computed inside ODE RHS)
    %
    % Benefits:
    %   1. Exact integration by the ODE solver (CVODE/ode15s uses variable step
    %      sizes, so discrete updates would introduce inconsistent timing).
    %   2. Anti-windup is implemented as INTEGRAL BACK-CALCULATION
    %      (tracking anti-windup), which is CONTINUOUS:
    %          d(e_int)/dt = e + (u_clamped - u_raw)/Tt
    %      When the output is not saturated the correction term is exactly
    %      zero, so the controller is an ordinary PI.  When it saturates the
    %      integrator is backed off with time constant Tt.
    %
    %      REV7b — WHY THIS REPLACED CONDITIONAL INTEGRATION.
    %      The previous implementation froze the integrator with a hard
    %      switch: d(e_int)/dt = 0 as soon as the output saturated.  That is
    %      a DISCONTINUITY in the ODE right-hand side: at the saturation
    %      boundary d(e_int)/dt jumps from the full error (here ~7e4 Pa/s for
    %      the vacuum loop) to zero.  ode15s cannot step across such a jump;
    %      it halves the step, sees the jump again, and grinds at the minimum
    %      step.  Measured: the desorption step stalled at t = 61 s with the
    %      hard switch and integrated the full 180 s in 2 s with
    %      back-calculation.  The back-calculation form is continuous in the
    %      state, so the solver steps through it normally.
    %   3. Bumpless step transfer: reset e_int between PSA steps.
    %
    % =========================================================================
    % USAGE PATTERN
    % =========================================================================
    %   ctrl = PIController(Kp, Ki, u_min, u_max);
    %   ctrl.setpoint = P_target;
    %
    %   % In ODE function:
    %   e = ctrl.setpoint - measurement;
    %   [u, de_int] = ctrl.compute(e, e_int_state);
    %   dZ = [dY_column; dN_pump; de_int];   % append integrator derivative
    %
    % =========================================================================

    properties
        Kp          % Proportional gain   [output_unit / error_unit]
        Ki          % Integral gain       [output_unit / (error_unit * s)]
        u_min       % Output lower bound  [output_unit]
        u_max       % Output upper bound  [output_unit]
        setpoint    % Current setpoint    [error_unit] — update between steps
        anti_windup % Enable back-calculation anti-windup (default: true)
        Tt          % Anti-windup tracking time constant [s]
        name        % Optional label for diagnostics
    end

    methods

        function obj = PIController(Kp, Ki, u_min, u_max, name)
            % Constructor
            % INPUTS:
            %   Kp    — proportional gain
            %   Ki    — integral gain
            %   u_min — minimum output (clamped)
            %   u_max — maximum output (clamped)
            %   name  — optional string label

            obj.Kp          = Kp;
            obj.Ki          = Ki;
            obj.u_min       = u_min;
            obj.u_max       = u_max;
            obj.setpoint    = 0;
            obj.anti_windup = true;
            % Tracking time constant for back-calculation anti-windup.
            % Tt = Ti = Kp/Ki is the standard choice: it gives a reset that
            % is slow enough not to fight the controller but fast enough to
            % unwrap the integrator within one integral time.
            if obj.Ki > 0
                obj.Tt = obj.Kp / obj.Ki;
            else
                obj.Tt = 1.0;
            end

            if nargin < 5
                obj.name = 'PI';
            else
                obj.name = name;
            end
        end

        function [u, de_int] = compute(obj, e, e_int)
            % compute — Evaluate PI output and integrator derivative.
            %
            % INPUTS:
            %   e     : current error = setpoint - measurement  [error_unit]
            %   e_int : current integrator state                 [error_unit * s]
            %           (this is an ODE state — its derivative is returned)
            %
            % OUTPUTS:
            %   u     : control output, clamped to [u_min, u_max]
            %   de_int: d(e_int)/dt for ODE integration
            %
            % ANTI-WINDUP LOGIC (integral back-calculation):
            %   de_int = e + (u_clamped - u_raw)/Tt.
            %   The correction is exactly zero while the output is inside its
            %   limits, so the controller is an ordinary PI there.  Once the
            %   output saturates, the integrator is backed off continuously
            %   with time constant Tt.  This is deliberately NOT a hard
            %   conditional freeze: a freeze makes de_int jump at the
            %   saturation boundary, which is a discontinuity that stalls
            %   stiff solvers (this was the Rev7 desorption hang).

            % ---- Raw PI output ----
            u_raw = obj.Kp * e + obj.Ki * e_int;

            % ---- Clamp to physical limits ----
            u = max(obj.u_min, min(obj.u_max, u_raw));

            % ---- Conditional / back-calculation anti-windup ----
            % REV7b: the correction term (u - u_raw) is exactly zero while
            % the output is inside its limits and grows only once it is
            % clamped, so d(e_int)/dt is CONTINUOUS across the saturation
            % boundary.  The old hard switch (de_int = 0) was a jump in the
            % RHS and stalled ode15s in the desorption step.
            if obj.anti_windup
                Ttrack = obj.Tt;
                if ~(Ttrack > 0), Ttrack = 1.0; end
                de_int = e + (u - u_raw) / Ttrack;
            else
                de_int = e;
            end
        end

        function e_int0 = initialIntegrator(obj, u0, e0)
            % initialIntegrator — Compute starting integrator value for bumpless transfer.
            %
            % Given a desired initial output u0 and initial error e0, solve:
            %   u0 = Kp*e0 + Ki*e_int0   →   e_int0 = (u0 - Kp*e0) / Ki
            %
            % Call this at the START of each PSA step to avoid output bumps.
            %
            % INPUTS:
            %   u0 : desired initial output at step start  [output_unit]
            %   e0 : initial error at step start           [error_unit]
            %
            % OUTPUT:
            %   e_int0 : initial integrator state to use as ODE IC

            if obj.Ki == 0
                e_int0 = 0;
            else
                e_int0 = (u0 - obj.Kp * e0) / obj.Ki;
            end
        end

        function printTuning(obj)
            % printTuning — Display controller tuning parameters and estimated
            % performance metrics for documentation / commissioning.
            fprintf('\n=== PI Controller: %s ===\n', obj.name);
            fprintf('  Kp          = %g  [out/err]\n',       obj.Kp);
            fprintf('  Ki          = %g  [out/(err*s)]\n',   obj.Ki);
            fprintf('  Output min  = %g\n',                  obj.u_min);
            fprintf('  Output max  = %g\n',                  obj.u_max);
            fprintf('  Setpoint    = %g\n',                  obj.setpoint);
            if obj.Ki > 0
                fprintf('  Ti (=Kp/Ki) = %.2f s  (integral time)\n', obj.Kp/obj.Ki);
            end
            fprintf('  Anti-windup = %d\n', obj.anti_windup);
        end

    end  % methods
end  % classdef
