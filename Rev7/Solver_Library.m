classdef Solver_Library < handle
    properties
        N_cells, dz, z
        conv_strategy, disp_strategy
        inv_dz, inv_dz2 % Pre-computed inverses
    end

    methods
        function obj = Solver_Library(z, method)
            obj.z = z(:)' ./ max(z);
            obj.N_cells = length(z);
            obj.dz = 1 / obj.N_cells;
            obj.inv_dz = 1 / obj.dz;
            obj.inv_dz2 = 1 / (obj.dz^2);

            if strcmpi(method, 'TVD')
                obj.conv_strategy = @obj.calc_convection_TVD;
            else
                obj.conv_strategy = @obj.calc_convection_UDS;
            end
            obj.disp_strategy = @obj.calc_dispersion_FVM;
        end

        % Note: Called thousands of times, keep overhead minimal
        function conv_term = get_convective_term(obj, var_ext, v_int)
            conv_term = obj.conv_strategy(var_ext, v_int);
        end

        function disp_term = get_dispersive_term(obj, y_ext, ct_ext, D_ax)
            disp_term = obj.disp_strategy(y_ext, ct_ext, D_ax);
        end
    end

    methods (Access = private)
        function conv = calc_convection_TVD(obj, var_ext, v_int)
            % 1. Local Buffering
            idx_nz = obj.N_cells;
            idz = obj.inv_dz;

            % 2. Manual differences (Faster than diff)
            % dC is [N_comp x N_cells+1]
            dC = var_ext(:, 2:end) - var_ext(:, 1:end-1);

            % 3. Van Leer Limiter (Inlined for speed)
            s_left  = dC(:, 1:end-1);
            s_right = dC(:, 2:end);

            % Optimized Van Leer: (a*|b| + |a|*b) / (|a| + |b|)
            abs_a = abs(s_left);
            abs_b = abs(s_right);
            phi = (s_left .* abs_b + abs_a .* s_right) ./ (abs_a + abs_b + 1e-20);

            % 4. Reconstruct interface values
            C_L = var_ext(:, 1:end-1); % Size [N_comp x N+1]
            C_R = var_ext(:, 2:end);   % Size [N_comp x N+1]

            % Apply 2nd-order correction to INTERNAL interfaces (2 to N)
            % phi has N columns.
            % Column 1 of phi corresponds to interface 2.
            % Column N-1 of phi corresponds to interface N.

            % Correction for Left-side states (Interfaces 2 to N)
            C_L(:, 2:idx_nz) = C_L(:, 2:idx_nz) + 0.5 .* phi(:, 1:end-1);

            % Correction for Right-side states (Interfaces 1 to N-1)
            C_R(:, 1:idx_nz-1) = C_R(:, 1:idx_nz-1) - 0.5 .* phi(:, 2:end);

            % 5. Upwind Flux (Standard selection)
            % We assume v_int is usually positive in most adsorption runs
            Flux = zeros(size(C_L));
            pos_v = v_int > 0;
            Flux(:, pos_v) = v_int(pos_v) .* C_L(:, pos_v);
            Flux(:, ~pos_v) = v_int(~pos_v) .* C_R(:, ~pos_v);

            % 6. Derivative (Final flux difference)
            conv = -(Flux(:, 2:end) - Flux(:, 1:end-1)) .* idz;
        end

        function conv = calc_convection_UDS(obj, var_ext, v_int)
            idz = obj.inv_dz;
            % Basic First Order Upwind
            C_L = var_ext(:, 1:end-1);
            C_R = var_ext(:, 2:end);

            Flux = (v_int > 0) .* (v_int .* C_L) + (v_int < 0) .* (v_int .* C_R);
            conv = -(Flux(:, 2:end) - Flux(:, 1:end-1)) .* idz;
        end

        function disp = calc_dispersion_FVM(obj, y_ext, ct_ext, D_ax)
            idz = obj.inv_dz;
            % 1. dY/dZ at interfaces
            dy_dz = (y_ext(:, 2:end) - y_ext(:, 1:end-1)) .* idz;

            % 2. Molar density at interfaces (Average)
            ct_int = 0.5 * (ct_ext(1:end-1) + ct_ext(2:end));

            % 3. Flux and Final derivative
            Flux = -D_ax .* ct_int .* dy_dz;
            disp = -(Flux(:, 2:end) - Flux(:, 1:end-1)) .* idz;
        end
    end
end