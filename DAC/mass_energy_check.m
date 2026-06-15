%% --- Corrected Mass and Energy Balance Closure Check ---
fprintf('\n--- Analyzing Balance Closure (Optimized) ---\n');

% 1. Localize Parameters to avoid dot-notation overhead in the loop
Area   = p.Area;
v_sc   = p.v_sc;
Cp_g   = p.Cp_g;
Nk     = p.Nk;
Nc     = p.Nc;
R_gas  = 8.314;
t_vec  = t_out(:); 
num_t  = length(t_vec);

% Pre-allocate flux vectors
m_in_flow  = zeros(num_t, Nk);
m_out_flow = zeros(num_t, Nk);
e_in_flow  = zeros(num_t, 1);
e_out_flow = zeros(num_t, 1);

% 2. Fast Processing Loop
for i = 1:num_t
    Y_curr = Y_out(i, :)';
    
    % Extract variables using your library method
    [~, ~, ~, T_g, ~, ~, ~, mole_frac, Pres_Pa] = AdsorptionModel.getVariables(Y_curr, p);
    
    % CALL FIXED: Removed t_vec(i) from the input list
    [~, vel, p_step] = AdsorptionModel_Library_HMB.getBC('Open-Open', T_g, Pres_Pa, mole_frac, p, Thermo);
    
    % Physical velocities at boundaries
    vi = vel(1)   * v_sc;
    vo = vel(end) * v_sc;
    
    % Mass Flux (mol/s)
    m_in_flow(i,:)  = (vi * Area * p_step.Inlet.Conc)  .* p_step.Inlet.mole_frac';
    m_out_flow(i,:) = (vo * Area * p_step.Outlet.Conc) .* p_step.Outlet.mole_frac';
    
    % Energy Flux (J/s)
    e_in_flow(i)  = vi * Area * p_step.Inlet.Conc  * Cp_g * p_step.Inlet.T_K;
    e_out_flow(i) = vo * Area * p_step.Outlet.Conc * Cp_g * p_step.Outlet.T_K;
end

% 3. Vectorized Integration
total_m_in  = trapz(t_vec, m_in_flow, 1);
total_m_out = trapz(t_vec, m_out_flow, 1);
total_e_in  = trapz(t_vec, e_in_flow);
total_e_out = trapz(t_vec, e_out_flow);

% 4. Inventory Accumulation (Calculated for Start/End points)
mass_acc = zeros(1, Nk);
for k = 1:Nk
    mass_acc(k) = AdsorptionModel.get_inventory(Y_out(end,:)', k, p) - ...
                  AdsorptionModel.get_inventory(Y_out(1,:)', k, p);
end

energy_acc = AdsorptionModel.get_energy_inventory(Y_out(end,:), p) - ...
             AdsorptionModel.get_energy_inventory(Y_out(1,:), p);

% 5. Stoichiometric Residence Time Calculation
L        = p.Length_m;
W_load   = p.WashcoatLoading;
C_feed   = (p.Outlet.P_Pa / (R_gas * p.Inlet.T_K)) * p.Inlet.mole_frac;
v_feed   = p.Inlet.VolFlow_Nm3s * (p.Inlet.T_K / 273.15) / Area;
q_feed   = Isotherm_Library.getAmountAdsorbed(p.Inlet.T_K, p.Outlet.P_Pa * p.Inlet.mole_frac, p.Iso);

tau_st = (L / v_feed) .* (1 + (W_load .* q_feed) ./ C_feed);

% 6. Error Calculation (%)
mass_err   = (total_m_in - total_m_out - mass_acc) ./ (total_m_in + eps) * 100;
energy_err = (total_e_in - total_e_out - energy_acc) / (total_e_in + eps) * 100;

% 7. Final Report
fprintf('------------------------------------------------------------\n');
fprintf('%-10s | %-12s | %-12s | %-8s\n', 'Comp', 'Tau_st [s]', 'Mass Err %', 'Status');
fprintf('------------------------------------------------------------\n');
for k = 1:Nk
    status = 'OK'; if abs(mass_err(k)) > 1.0, status = 'CHECK'; end
    fprintf('%-10s | %-12.2f | %-12.4f | %-8s\n', ...
        Thermo.molecules{k}, tau_st(k), mass_err(k), status);
end

%% --- Enhanced Mass and Energy Balance Closure ---
fprintf('\n--- Analyzing HMB Closure (Adsorption Step) ---\n');

% 1. Localize Constants for Speed
Area      = p.Area;
v_sc      = p.v_sc;
Cp_g      = p.Cp_g;
Nk        = p.Nk;
Nc        = p.Nc;
R_gas     = 8.314;
t_vec     = t_out(:);
num_t     = length(t_vec);
dz        = p.Length_m / Nc;

% Energy Parameters
H_ads     = p.dH; % [J/mol] - magnitude
h_wa      = p.h_wa;       % Heat transfer coeff wall-ambient
a_w       = p.a_w;        % Specific area (m2/m3_wall)
T_amb     = p.T_amb;

% Pre-allocate
m_in_flow  = zeros(num_t, Nk);
m_out_flow = zeros(num_t, Nk);
e_in_flow  = zeros(num_t, 1);
e_out_flow = zeros(num_t, 1);
q_loss_amb = zeros(num_t, 1); % Instantaneous heat loss to ambient

% 2. Integration Loop
for i = 1:num_t
    Y_curr = Y_out(i, :)';
    [~, ~, ~, T_g, T_s, T_w, ~, mole_frac, Pres_Pa] = AdsorptionModel.getVariables(Y_curr, p);
    
    % Get Boundary Conditions
    [~, vel, p_step] = AdsorptionModel_Library_HMB.getBC('Open-Open', T_g, Pres_Pa, mole_frac, p, Thermo);
    
    vi = vel(1) * v_sc; vo = vel(end) * v_sc;
    
    % Mass Fluxes (mol/s)
    m_in_flow(i,:)  = (vi * Area * p_step.Inlet.Conc)  .* p_step.Inlet.mole_frac';
    m_out_flow(i,:) = (vo * Area * p_step.Outlet.Conc) .* p_step.Outlet.mole_frac';
    
    % Energy Fluxes (J/s)
    e_in_flow(i)  = vi * Area * p_step.Inlet.Conc  * Cp_g * p_step.Inlet.T_K;
    e_out_flow(i) = vo * Area * p_step.Outlet.Conc * Cp_g * p_step.Outlet.T_K;
end

% 3. Calculate Cumulative Quantities
total_m_in   = trapz(t_vec, m_in_flow, 1);
total_m_out  = trapz(t_vec, m_out_flow, 1);
total_e_in   = trapz(t_vec, e_in_flow);
total_e_out  = trapz(t_vec, e_out_flow);
total_Q_loss = trapz(t_vec, q_loss_amb);

% 4. Calculate Heat of Adsorption Generated (Change in Adsorbed Inventory)
% M_solid = Mass of adsorbent in total column
M_solid = p.WashcoatLoading * Area * p.Length_m;

n_ads_start = zeros(1, Nk);
n_ads_end   = zeros(1, Nk);

% Get loadings at start (i=1) and end (i=end)
[~, ~, q_start] = AdsorptionModel.getVariables(Y_out(1,:)', p);
[~, ~, q_end]   = AdsorptionModel.getVariables(Y_out(end,:)', p);

for k = 1:Nk
    % Mean loading * Total Mass
    n_ads_start(k) = mean(q_start(k,:)) * p.q_sc * M_solid;
    n_ads_end(k)   = mean(q_end(k,:))   * p.q_sc * M_solid;
end

delta_n_ads = n_ads_end - n_ads_start;
total_Q_gen = sum(H_ads(:)' .* delta_n_ads); % Total Joules released

% 5. Accumulation (Internal Energy Change of Gas + Solid + Wall)
energy_acc = AdsorptionModel.get_energy_inventory(Y_out(end,:), p) - ...
             AdsorptionModel.get_energy_inventory(Y_out(1,:), p);

% 6. Closure Calculation
% Energy Error = (In - Out + Generated - Lost - Accumulation) / (In + Generated)
energy_err = (total_e_in - total_e_out + total_Q_gen - energy_acc) / (total_e_in + total_Q_gen) * 100;

% 7. Final Report
fprintf('------------------------------------------------------------\n');
fprintf('Total Heat Generated (Ads):  %12.2f J\n', total_Q_gen);
fprintf('Total Heat Lost to Ambient:  %12.2f J\n', total_Q_loss);
fprintf('Net Energy Flow (In-Out):    %12.2f J\n', total_e_in - total_e_out);
fprintf('Energy Accumulation (Bed):   %12.2f J\n', energy_acc);
fprintf('------------------------------------------------------------\n');
fprintf('FINAL ENERGY CLOSURE ERROR:  %.4f %%\n', energy_err);
fprintf('------------------------------------------------------------\n');