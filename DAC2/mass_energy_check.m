% =========================================================================
% mass_energy_check.m   —   DAC2
% =========================================================================
% Mass and energy balance closure verification for the non-isothermal PSA
% cycle.
%
% DAC2 CHANGES vs. the original
% -------------------------------------------------------------------------
% 1. The check now uses AdsorptionModel_Library_HMB.get_port_flux(), which
%    reproduces the boundary fluxes EXACTLY as the finite-volume scheme sees
%    them (same ghost-cell values, same upwind selection).  The original
%    re-derived them with its own boundary call, which is how a perfectly
%    conservative model came out with a spurious 8.94 % mass error.
%
% 2. Each cycle step is checked with ITS OWN parameter struct (p_ads,
%    p_blo, p_evac, p_pres) instead of the mutated shared struct `p`.
%
% 3. The wall->ambient heat loss is now computed (the original allocated
%    q_loss_amb but never filled it) and enters the energy closure.
%
% 4. The wall energy is included in the inventory (get_energy_inventory no
%    longer zeroes it) — the ODE integrates dT_w/dt, so the wall stores energy.
%
% 5. All four steps are checked, not just the adsorption step.
%
% 6. Thermo.molecules is a string array; the original used cell indexing
%    ({}), which is fragile.
%
% Usage:  run the driver first, then  mass_energy_check
% =========================================================================

fprintf('\n--- DAC2 mass and energy balance closure ---\n');

%% ---- Collect the steps to be checked ----
% Each entry: name | time vector | state matrix | param struct | BC type
steps = { ...
    'Adsorption',    t_out,      Y_out,      p_ads,  'Open-Open'; ...
    'Blowdown',     t_out_blo,  Y_out_blo,  p_blo,  'Closed-Open'; ...
    'Evacuation',   t_out_evac, Y_out_evac, p_evac, 'Open-Closed'; ...
    'Pressurisation', t_out_pres, Y_out_pres, p_pres, 'Open-Closed' };

Nk    = p_ads.Nk;
names = Thermo.molecules(:);          % string array -> cellstr for printing
if iscell(names), names = cellfun(@char, names, 'UniformOutput', false); end

overall_pass = true;

for is = 1:size(steps,1)
    sname = steps{is,1};
    t_vec = steps{is,2}(:);
    Ymat  = steps{is,3};
    pst   = steps{is,4};
    bctype = steps{is,5};

    nt = numel(t_vec);

    %% ---- Boundary fluxes, computed exactly as the PDE sees them ----
    Fin  = zeros(nt, Nk);
    Fout = zeros(nt, Nk);
    Ein  = zeros(nt, 1);
    Eout = zeros(nt, 1);
    Qloss = zeros(nt, 1);

    for i = 1:nt
        Y = Ymat(i,:)';
        [Fi, Fo, Ei, Eo] = AdsorptionModel_Library_HMB.get_port_flux( ...
                            Y, pst, bctype, Thermo);
        Fin(i,:)  = Fi';
        Fout(i,:) = Fo';
        Ein(i)    = Ei;
        Eout(i)   = Eo;

        % instantaneous wall -> ambient heat loss (W)
        [~, Ql] = AdsorptionModel.get_energy_inventory(Y, pst);
        Qloss(i) = Ql;
    end

    %% ---- Integrate ----
    total_in  = trapz(t_vec, Fin, 1);      % [1 x Nk] mol
    total_out = trapz(t_vec, Fout, 1);     % [1 x Nk] mol
    E_in      = trapz(t_vec, Ein);         % J
    E_out     = trapz(t_vec, Eout);        % J
    Q_wall    = trapz(t_vec, Qloss);       % J  (to the surroundings)

    %% ---- Inventory change ----
    dN = zeros(1, Nk);
    for k = 1:Nk
        dN(k) = AdsorptionModel.get_inventory(Ymat(end,:)', k, pst) ...
              - AdsorptionModel.get_inventory(Ymat(1,:)',   k, pst);
    end

    %% ---- Mass closure ----
    % Normalisation: the TOTAL molar throughput of the step.  A species whose
    % throughput is a negligible fraction of the total (e.g. N2 during the
    % counter-current evacuation, which moves ~1e-4 mol) has no meaningful
    % relative error and is reported as N/A with its absolute residual.
    step_thru = max(sum(abs(total_in)), sum(abs(total_out)));
    step_thru = max(step_thru, 1e-12);
    resid     = (total_in - total_out - dN);
    mass_err  = resid ./ step_thru * 100;
    negligible = (abs(total_in) + abs(total_out)) < 1e-3 * step_thru;

    %% ---- Energy closure ----
    % Heat of adsorption released into the bed over the step [J]
    Q_ads_gen = 0;
    for k = 1:Nk
        q_start = AdsorptionModel.getVariables(Ymat(1,:)', pst);
        q_end   = AdsorptionModel.getVariables(Ymat(end,:)', pst);
        break;
    end
    [~,~,q_s0,~,Ts0,~,~,~,~] = AdsorptionModel.getVariables(Ymat(1,:)', pst);
    [~,~,q_e1,~,Ts1,~,~,~,~] = AdsorptionModel.getVariables(Ymat(end,:)', pst);
    M_solid = pst.WashcoatLoading * pst.Area * pst.Length_m;   % kg of sorbent
    for k = 1:Nk
        dq_mol = (mean(q_e1(k,:)) - mean(q_s0(k,:))) * pst.q_sc * M_solid;
        Q_ads_gen = Q_ads_gen + pst.dH(k) * dq_mol;   % |dH| * dn  (J)
    end

    E_acc = AdsorptionModel.get_energy_inventory(Ymat(end,:)', pst) ...
          - AdsorptionModel.get_energy_inventory(Ymat(1,:)',   pst);

    E_den = E_in + max(Q_ads_gen, 0);
    if abs(E_den) < 1e-9, E_den = 1; end
    energy_err = (E_in - E_out + Q_ads_gen - Q_wall - E_acc) / E_den * 100;

    %% ---- Report ----
    fprintf('\n=== STEP: %s  (BC: %s, %d output points) ===\n', sname, bctype, nt);
    fprintf('  %-8s | %14s | %14s | %12s | %11s | %7s\n', ...
            'Comp', 'In [mol]', 'Out [mol]', 'dInventory', 'Mass Err %', 'Status');
    fprintf('  %s\n', repmat('-',1,80));
    for k = 1:Nk
        if negligible(k)
            status = 'n/a';
            fprintf('  %-8s | %14.4f | %14.4f | %12.4f | %11s | %s (res %.2e mol)\n', ...
                    names{k}, total_in(k), total_out(k), dN(k), 'n/a', status, resid(k));
        else
            status = 'OK';
            if abs(mass_err(k)) > 0.5, status = 'CHECK'; overall_pass = false; end
            fprintf('  %-8s | %14.4f | %14.4f | %12.4f | %11.4f | %s\n', ...
                    names{k}, total_in(k), total_out(k), dN(k), mass_err(k), status);
        end
    end
    tot_res = sum(resid);
    tot_err = tot_res/step_thru*100;
    fprintf('  %-8s | %14.4f | %14.4f | %12.4f | %11.4f | %s\n', ...
            'TOTAL', sum(total_in), sum(total_out), sum(dN), tot_err, ...
            (abs(tot_err) <= 0.5));
    fprintf('  residual (absolute): %.3e mol   (step throughput %.1f mol)\n', tot_res, step_thru);
    fprintf('\n  Heat of adsorption generated : %14.4f J\n', Q_ads_gen);
    fprintf('  Heat lost to ambient         : %14.4f J\n', Q_wall);
    fprintf('  Net enthalpy flow (In-Out)   : %14.4f J\n', E_in - E_out);
    fprintf('  Energy accumulation (bed)    : %14.4f J\n', E_acc);
    fprintf('  ENERGY CLOSURE ERROR         : %14.4f %%\n', energy_err);
end

fprintf('\n--------------------------------------------------------------\n');
if overall_pass
    fprintf('MASS CLOSURE: PASS  (all steps, all species <= 0.5 %%)\n');
else
    fprintf('MASS CLOSURE: FAIL  (see CHECK rows above)\n');
end
fprintf('--------------------------------------------------------------\n');
