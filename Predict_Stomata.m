function [output_subset] = Predict_Stomata(x)

%% Retrieve parameters
[alpha_hat_L, gamma_L, K_ox_max, a_L_0, RWC_T_L_TLP, sigma_L] = X_to_parameters(x);

%% Load other data
load_data_file_name = 'data_subset.mat';
load(load_data_file_name, 'T_L_subset', 'K_c_subset', 'K_o_subset', 'K_m_subset', ...
         'Gamma_star_subset', 'c_a_subset', 'c_i_subset', ...
         'Vcmax_subset', 'Rd_subset', 'A_n_subset', 'E_subset',  ...
         'g_w_subset', 'g_w_cut_subset', 'g_c_subset', 'lambda_subset', ...
         'psi_L_subset', 'pi_L_OSM_subset', 'VPD_L_subset', 'P_atm_subset', ...
         'k_soil_xylem_max_25', 'P50', 'Q10_k_soil_xylem')
    
%% Predict Stomatal conductance
RWC_S_L_TLP = (RWC_T_L_TLP - a_L_0)/(1 - a_L_0);

N_data = length(psi_L_subset);
c_i = nan(N_data, 1);
A_n = nan(N_data, 1);
E = nan(N_data, 1);
g_c = nan(N_data, 1);
g_w = nan(N_data, 1);
lambda = nan(N_data, 1);
chi_w = nan(N_data, 1);
RWC_S_L = nan(N_data, 1);
RWC_T_L = nan(N_data, 1);
pi_ox = nan(N_data, 1);
pi_ox_0 = nan(N_data, 1);
P_ox = nan(N_data, 1);
solve = nan(N_data, 1);


% Check if parallel processor is on
NumWorkers = 5;
p = gcp('nocreate');
if isempty(p)
    % Set up parallel processing if it is off
    local = parcluster('local');
    local.NumWorkers = NumWorkers;
    parpool('local', NumWorkers);
end


% predict stomatal conductance
parfor i = 1:N_data
    
    % check for stomatal closure
    [output_closure] = Predict_at_stomatal_closure(c_a_subset(i), Vcmax_subset(i), Gamma_star_subset(i), K_m_subset(i), Rd_subset(i), ...
                                                   T_L_subset(i), VPD_L_subset(i), P_atm_subset(i), psi_L_subset(i), pi_L_OSM_subset(i), ...
                                                   alpha_hat_L, sigma_L, a_L_0, RWC_S_L_TLP);
    RWC_S_L_max = output_closure.RWC_S_L;
    c_i_close = output_closure.c_i;
    open = output_closure.open;
    
    if open == 0

        % closed stomata: store values from 'Predict_at_stomatal_closure' in 'output_closure'
        c_i(i) = output_closure.c_i;
        A_n(i) = output_closure.A_n;
        E(i) = output_closure.E;
        g_c(i) = output_closure.g_c;
        g_w(i) = output_closure.g_w;
        lambda(i) = output_closure.lambda;
        chi_w(i) = output_closure.chi_w;
        RWC_S_L(i) = output_closure.RWC_S_L;
        RWC_T_L(i) = output_closure.RWC_T_L;
        pi_ox(i) = output_closure.pi_ox;
        pi_ox_0(i) = output_closure.pi_ox_0;
        P_ox(i) = output_closure.P_ox;
        solve(i) = 1;

    elseif open == 1
        
        % open stomata: store values from 'Predit_while_stomata_open' in 'output_open'
        [output_open] = Predit_while_stomata_open(c_i_close, c_a_subset(i), Vcmax_subset(i), Gamma_star_subset(i), K_m_subset(i), Rd_subset(i), ...
                                                  T_L_subset(i), VPD_L_subset(i), P_atm_subset(i), psi_L_subset(i), pi_L_OSM_subset(i), ...
                                                  alpha_hat_L, sigma_L, K_ox_max, a_L_0, RWC_S_L_TLP, RWC_S_L_max);
        
        solve(i) = output_open.solve;
        
        if solve(i) == 1
                                               
            % open stomata: store values from 'Predit_while_stomata_open' in 'output_open'
            c_i(i) = output_open.c_i;
            A_n(i) = output_open.A_n;
            E(i) = output_open.E;
            g_c(i) = output_open.g_c;
            g_w(i) = output_open.g_w;
            lambda(i) = output_open.lambda;
            chi_w(i) = output_open.chi_w;
            RWC_S_L(i) = output_open.RWC_S_L;
            RWC_T_L(i) = output_open.RWC_T_L;
            pi_ox(i) = output_open.pi_ox;
            pi_ox_0(i) = output_open.pi_ox_0;
            P_ox(i) = output_open.P_ox;
                                               
        else
            
            % if no solution, report values from 'Predict_at_stomatal_closure' in 'output_closure'
            c_i(i) = output_closure.c_i;
            A_n(i) = output_closure.A_n;
            E(i) = output_closure.E;
            g_c(i) = output_closure.g_c;
            g_w(i) = output_closure.g_w;
            lambda(i) = output_closure.lambda;
            chi_w(i) = output_closure.chi_w;
            RWC_S_L(i) = output_closure.RWC_S_L;
            RWC_T_L(i) = output_closure.RWC_T_L;
            pi_ox(i) = output_closure.pi_ox;
            pi_ox_0(i) = output_closure.pi_ox_0;
            P_ox(i) = output_closure.P_ox;
            
        end

    end
    
end

psi_ox = P_ox + pi_ox;

% calculate root-mean-square-error (RMSE)
g_w_error = g_w_subset - g_w;
RMSE = mean(g_w_error.^2)^0.5;

% calculate slope and intercept of regression between normalized observed and normalized predicted g_w
g_w_max_for_norm = max(g_w_subset);
warning('off') 
p = polyfit(g_w_subset/g_w_max_for_norm, g_w/g_w_max_for_norm, 1);
warning('on') 
slope = p(1);
intercept = p(2);

% osmotic potential at full hydration at 25C
pi_ox_0_25C = pi_ox_0*298.15./(T_L_subset+273.15);

% fraction solved
fraction_solve = sum(solve)/N_data;

% store final values
output_subset.alpha_hat_g = alpha_hat_L;
output_subset.gamma_L = gamma_L;
output_subset.sigma_L = sigma_L;
output_subset.K_ox_max = K_ox_max;
output_subset.a_L_0 = a_L_0;
output_subset.RWC_T_L_TLP = RWC_T_L_TLP;
output_subset.RWC_S_L_TLP = RWC_S_L_TLP;
output_subset.c_i = c_i;
output_subset.A_n = A_n;
output_subset.E = E;
output_subset.g_c = g_c;
output_subset.g_w = g_w;
output_subset.lambda = lambda;
output_subset.chi_w = chi_w;
output_subset.RWC_S_L = RWC_S_L;
output_subset.RWC_T_L = RWC_T_L;
output_subset.pi_ox = pi_ox;
output_subset.pi_ox_0 = pi_ox_0;
output_subset.pi_ox_0_25C = pi_ox_0_25C;
output_subset.P_ox = P_ox;
output_subset.psi_ox = psi_ox;
output_subset.RMSE = RMSE;
output_subset.slope = slope;
output_subset.intercept = intercept;
output_subset.fraction_solve = fraction_solve;

end
