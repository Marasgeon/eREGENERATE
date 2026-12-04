function report = mass_energy_check(STEP)
% =========================================================================
% mass_energy_check.m   —   Rev 7
% =========================================================================
% Mass and energy balance closure for the Rev 7 VTSA cycle.
%
%   report = mass_energy_check(STEP)
%
%   STEP is the 6th output of DAC_VTSA_Integrated_update:
%       [..., STEP] = DAC_VTSA_Integrated_update();
%       mass_energy_check(STEP);
%
% REV 7 NOTE
%   Rev 6's header claimed a mass/energy balance check ("C11") that was
%   never implemented — mass_energy_check.m was not even shipped with Rev 6.
%   This file closes that gap.
%
%   The boundary fluxes come from
%   AdsorptionModel_Library_HMB.get_port_flux(), which reproduces the
%   finite-volume boundary treatment exactly (same ghost cells, same upwind
%   selection, plus the axial-dispersion face flux).  The original DAC/
%   baseline re-derived them with its own boundary call, and that single
%   mismatch produced a spurious 8.94 % "mass error" on a model whose physics
%   were in fact conservative.
% =========================================================================

if nargin < 1 || isempty(STEP)
    error('mass_energy_check needs the STEP struct from DAC_VTSA_Integrated_update.');
end

AdsorptionModel = STEP.AdsorptionModel;
Thermo          = STEP.Thermo;
N_st            = STEP.N_st;
p_base          = STEP.p_ads;

fprintf('\n--- Rev 7 mass and energy balance closure ---\n');

Nk = p_base.Nk;
names = Thermo.molecules(:);
if iscell(names), names = cellfun(@char, names, 'UniformOutput', false); end

% Step name | time vector | state matrix | param struct | BC type
steps = { ...
    'Adsorption',      STEP.t_ads_v,  STEP.Y_ads_aug,  STEP.p_ads,  'Open-Open'; ...
    'Evacuation',      STEP.t_evac_v, STEP.Y_evac_aug, STEP.p_evac, 'Closed-Open'; ...
    'Desorption',      STEP.t_des_v,  STEP.Y_des_aug,  STEP.p_des,  'Open-Closed'; ...
    'Cooling',         STEP.t_cool_v, STEP.Y_cool_out, STEP.p_cool, 'Open-Closed'; ...
    'Pressurisation',  STEP.t_pres_v, STEP.Y_pres_out, STEP.p_pres, 'Open-Closed' };

overall_pass = true;
report = struct('step',{},'mass_err_pct',{},'energy_err_pct',{});

for is = 1:size(steps,1)
    sname  = steps{is,1};
    t_vec  = steps{is,2}(:);
    Ymat   = steps{is,3};
    pst    = steps{is,4};
    bctype = steps{is,5};
    nt     = numel(t_vec);

    Fin   = zeros(nt, Nk);   Fout  = zeros(nt, Nk);
    Ein   = zeros(nt, 1);    Eout  = zeros(nt, 1);
    Qloss = zeros(nt, 1);

    for i = 1:nt
        Y = Ymat(i,1:N_st)';
        % REV7b — rebuild the algebraic boundary flow that the RHS actually
        % applied at this time point.  The stored p_* structs are base copies
        % (p_base.Inlet.VolFlow_Nm3s = 5), so using them directly reported a
        % fictitious ~5 Nm3/s inflow on every controller-driven step and made
        % the closure look like a 100 % mass leak.
        pst_i = pst;
        switch sname
            case 'Adsorption'
                % blower output, stored as the aug state N_st+2
                pst_i.Inlet.VolFlow_Nm3s = Ymat(i,N_st+2);
            case 'Evacuation'
                Np = max(0, Ymat(i,N_st+2));
                [~,~,~,~,Ts,~,~,~,Pr] = AdsorptionModel.getVariables(Y, pst);
                P_out = max(Pr(end), STEP.VacPump.P_ultimate_Pa);
                T_out = max(mean(Ts)*pst.T_sc, 250);
                pst_i.Outlet.VolFlow_Nm3s = ...
                    max(0, STEP.VacPump.getFlowNTP(Np, P_out, T_out));
            case 'Desorption'
                Np = max(0, Ymat(i,N_st+3));
                [~,~,~,~,Ts,~,~,~,Pr] = AdsorptionModel.getVariables(Y, pst);
                P_in = max(Pr(1), STEP.VacPump.P_ultimate_Pa);
                T_in = max(mean(Ts)*pst.T_sc, 250);
                pst_i.Inlet.VolFlow_Nm3s = ...
                    -STEP.VacPump.getFlowNTP(Np, P_in, T_in);
            case 'Cooling'
                pst_i.Inlet.VolFlow_Nm3s = 0;
            case 'Pressurisation'
                [~,~,~,~,~,~,~,~,Pr] = AdsorptionModel.getVariables(Y, pst);
                pst_i.Inlet.VolFlow_Nm3s = ...
                    STEP.Cv_eff * sqrt(max(0, STEP.P_atm - Pr(1)));
        end
        [Fi, Fo, Ei, Eo] = AdsorptionModel_Library_HMB.get_port_flux( ...
                            Y, pst_i, bctype, Thermo);
        Fin(i,:) = Fi';  Fout(i,:) = Fo';
        Ein(i) = Ei;     Eout(i) = Eo;
        [~, Ql] = AdsorptionModel.get_energy_inventory(Y, pst);
        Qloss(i) = Ql;
    end

    total_in  = trapz(t_vec, Fin, 1);
    total_out = trapz(t_vec, Fout, 1);
    E_in      = trapz(t_vec, Ein);
    E_out     = trapz(t_vec, Eout);
    Q_wall    = trapz(t_vec, Qloss);

    dN = zeros(1, Nk);
    for k = 1:Nk
        dN(k) = AdsorptionModel.get_inventory(Ymat(end,1:N_st)', k, pst) ...
              - AdsorptionModel.get_inventory(Ymat(1,1:N_st)',   k, pst);
    end

    thru = max(sum(abs(total_in)), sum(abs(total_out)));
    if thru < 1e-9, thru = 1; end
    resid    = (total_in - total_out - dN);
    mass_err = resid / thru * 100;
    % A step with no through-flow (e.g. Cooling, whose only port is a closed
    % inlet) has zero throughput, so a relative test divides a ~1e-15 mol
    % floating-point residual by 1 and reports a spurious 100 % failure.
    % Pass those steps on an ABSOLUTE residual of 1e-6 mol instead.
    pass_k = abs(resid) <= max(0.005 * thru, 1e-6);

    % --- energy closure ---
    [~,~,q_s0,~,~,~,~,~,~] = AdsorptionModel.getVariables(Ymat(1,1:N_st)', pst);
    [~,~,q_e1,~,~,~,~,~,~] = AdsorptionModel.getVariables(Ymat(end,1:N_st)', pst);
    M_solid = pst.WashcoatLoading * pst.Area * pst.Length_m;
    Q_ads_gen = 0;
    for k = 1:Nk
        dq_mol = (mean(q_e1(k,:)) - mean(q_s0(k,:))) * pst.q_sc * M_solid;
        Q_ads_gen = Q_ads_gen + pst.dH(k) * dq_mol;
    end
    E_acc = AdsorptionModel.get_energy_inventory(Ymat(end,1:N_st)', pst) ...
          - AdsorptionModel.get_energy_inventory(Ymat(1,1:N_st)',   pst);
    E_den = max([abs(E_in), abs(E_out), abs(Q_ads_gen), abs(Q_wall), abs(E_acc), 1e3]);
    energy_err = (E_in - E_out + Q_ads_gen - Q_wall - E_acc) / E_den * 100;

    fprintf('\n=== STEP: %s  (BC: %s, %d points) ===\n', sname, bctype, nt);
    fprintf('  %-8s | %13s | %13s | %12s | %10s\n', ...
            'Comp','In [mol]','Out [mol]','dInventory','Mass Err %');
    fprintf('  %s\n', repmat('-',1,68));
    for k = 1:Nk
        status = 'OK';
        if ~pass_k(k), status = 'CHECK'; overall_pass = false; end
        fprintf('  %-8s | %13.4f | %13.4f | %12.4f | %10.4f | %s\n', ...
                names{k}, total_in(k), total_out(k), dN(k), mass_err(k), status);
    end
    tot_err = sum(resid)/thru*100;
    tot_pass = abs(sum(resid)) <= max(0.005*thru, 1e-6);
    if ~tot_pass, overall_pass = false; end
    fprintf('  %-8s | %13.4f | %13.4f | %12.4f | %10.4f | %s\n', ...
            'TOTAL', sum(total_in), sum(total_out), sum(dN), tot_err, ...
            tot_pass);
    fprintf('  residual (absolute): %.3e mol  (throughput %.1f mol)\n', sum(resid), thru);
    fprintf('  heat of adsorption gen : %12.4f J\n', Q_ads_gen);
    fprintf('  heat lost to ambient   : %12.4f J\n', Q_wall);
    fprintf('  energy accumulation     : %12.4f J\n', E_acc);
    fprintf('  ENERGY CLOSURE ERROR   : %12.4f %%   (see CHANGELOG open item O3)\n', energy_err);

    report(end+1) = struct('step',sname,'mass_err_pct',tot_err,'energy_err_pct',energy_err);
end

fprintf('\n--------------------------------------------------------------\n');
if overall_pass
    fprintf('MASS CLOSURE: PASS  (every step within 0.5 %% of step throughput)\n');
else
    fprintf('MASS CLOSURE: FAIL  (see CHECK rows above)\n');
end
fprintf('--------------------------------------------------------------\n');
[report.overall_pass] = deal(overall_pass);
end
