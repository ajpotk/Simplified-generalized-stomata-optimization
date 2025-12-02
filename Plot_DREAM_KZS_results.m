clear
clc
close all

%% Plot_DREAM_KZS_results
% written by Aaron Potkay 2025
[Var] = Download_Salmon_Notching_data();
[Var] = Download_Salmon_Drought_data(Var);
[Var] = Download_Hochberg_data(Var);

% retrieve structured data
ignore_flag = Var.ignore_flag;
T_L = Var.T_L;
K_c = Var.K_c;
K_o = Var.K_o;
K_m = Var.K_m;
Gamma_star = Var.Gamma_star;
c_a = Var.c_a;
c_i = Var.c_i;
Vcmax = Var.Vcmax;
Rd = Var.Rd;
A_n = Var.A_n;
E = Var.E;
g_w = Var.g_w;
g_w_cut = Var.g_w_cut;
g_c = Var.g_c;
lambda = Var.lambda;
psi_L = Var.psi_L;
psi_soil = Var.psi_soil;
pi_L_OSM = Var.pi_L_OSM;
VPD_L = Var.VPD_L;
P_atm = Var.P_atm; 
Species = Var.Species;
Species_clust = Var.Species_clust;
Trt = Var.Trt;

%% Subset data by Species_clust
Species_clust_Trt = cellfun(@(x,y) [x, '_', y], Species_clust, Trt, 'UniformOutput', 0);
is_ignore_Species_clust = cell2mat(cellfun(@(x) strcmp(x, ignore_flag), Species_clust, 'UniformOutput', 0));
is_ignore_Trt = cell2mat(cellfun(@(x) strcmp(x, ignore_flag), Trt, 'UniformOutput', 0));
Species_clust_Trt(is_ignore_Species_clust == 1) = {ignore_flag};
Species_clust_Trt(is_ignore_Trt == 1) = {ignore_flag};
is_ignore = cell2mat(cellfun(@(x) strcmp(x, ignore_flag), Species_clust_Trt, 'UniformOutput', 0));

Species_clust_unique = unique(Species_clust(~is_ignore));
N_Species_unique = length(Species_clust_unique);

% identify nans
is_not_nan = (~isnan(g_w)) .* ...
             (~isnan(T_L)) .* ...
             (~isnan(A_n)) .* ...
             (~isnan(lambda)) .* ...
             (~isnan(psi_L)) .* ...
             (~isnan(Vcmax)) .* ...
             (~isnan(pi_L_OSM));

for i = 5 %1:N_Species_unique
    
    Species_clust_subset = Species_clust_unique{i}; %choice of species, cluster, and treatment
    disp(['Beginning DREAM KZS for species #', num2str(i), ' of ' num2str(N_Species_unique), ': ', Species_clust_subset])
    disp('    Subsetting data by species, cluster, and treatment')
    is_Species_clust = cell2mat(cellfun(@(x) strcmp(x, Species_clust_subset), Species_clust, 'UniformOutput', 0)); 
    is_Species_clust_and_not_nan = is_Species_clust .* is_not_nan; 
    M_data_Species_clust = sum(is_Species_clust_and_not_nan);
    
    % species-specific data
    T_L_subset = T_L(is_Species_clust_and_not_nan == 1);
    K_c_subset = K_c(is_Species_clust_and_not_nan == 1);
    K_o_subset = K_o(is_Species_clust_and_not_nan == 1);
    K_m_subset = K_m(is_Species_clust_and_not_nan == 1);
    Gamma_star_subset = Gamma_star(is_Species_clust_and_not_nan == 1);
    c_a_subset = c_a(is_Species_clust_and_not_nan == 1);
    c_i_subset = c_i(is_Species_clust_and_not_nan == 1);
    Vcmax_subset = Vcmax(is_Species_clust_and_not_nan == 1);
    Rd_subset = Rd(is_Species_clust_and_not_nan == 1);
    A_n_subset = A_n(is_Species_clust_and_not_nan == 1);
    E_subset = E(is_Species_clust_and_not_nan == 1);
    g_w_subset = g_w(is_Species_clust_and_not_nan == 1);
    g_w_cut_subset = g_w_cut(is_Species_clust_and_not_nan == 1);
    g_c_subset = g_c(is_Species_clust_and_not_nan == 1);
    lambda_subset = lambda(is_Species_clust_and_not_nan == 1);
    psi_L_subset = psi_L(is_Species_clust_and_not_nan == 1);
    psi_soil_subset = psi_soil(is_Species_clust_and_not_nan == 1);
    pi_L_OSM_subset = pi_L_OSM(is_Species_clust_and_not_nan == 1);
    VPD_L_subset = VPD_L(is_Species_clust_and_not_nan == 1);
    P_atm_subset = P_atm(is_Species_clust_and_not_nan == 1); 
    
    % other identifies
    Species_subset = unique(Species(is_Species_clust_and_not_nan == 1)); 
    if length(Species_subset) > 1
        error('ERROR: Should consider only one species!!!')
    end
    Species_subset = Species_subset{1};
    Trt_subset = Trt(is_Species_clust_and_not_nan == 1);
    
    % save local .mat file for subset of empirical data
    load_data_file_name = 'data_subset.mat';
    save(load_data_file_name, ...
         'T_L_subset', 'K_c_subset', 'K_o_subset', 'K_m_subset', ...
         'Gamma_star_subset', 'c_a_subset', 'c_i_subset', ...
         'Vcmax_subset', 'Rd_subset', 'A_n_subset', 'E_subset',  ...
         'g_w_subset', 'g_w_cut_subset', 'g_c_subset', 'lambda_subset', ...
         'psi_L_subset', 'psi_soil_subset', 'pi_L_OSM_subset', 'VPD_L_subset', 'P_atm_subset')

    
    %% Load past DREAM results
    % load .mat file
    DREAM_results_file = ['DREAM_KZS_results_for_', Species_clust_subset, '.mat'];
    load(DREAM_results_file)
    
    % load text file
    DREAM_Output_file = ['Output_file_for_', Species_clust_subset, '.txt'];
    fileID = fopen(DREAM_Output_file, 'r');
    formatSpec = '%f, ';
    formatSpec = repmat(formatSpec, 1, 11);
    DREAM_Output = textscan(fileID, formatSpec, 'HeaderLines', 1);
    fclose(fileID);
    
    alpha_hat_L_results = DREAM_Output{1}; %log10-transformed
    gamma_L_results = DREAM_Output{2};
    % % % sigma_L_results = DREAM_Output{3}; % should work but didn't because code didn't correctly store 'x' parameters -- see 'forwardmodel.m'
    K_ox_max_results = DREAM_Output{3}; %log10-transformed
    a_L_0_results = DREAM_Output{4};
    sigma_L_results = (a_L_0_results + gamma_L_results)./(1 - a_L_0_results);
    RWC_T_L_TLP_results = DREAM_Output{5};
    RWC_S_L_TLP_results = DREAM_Output{7};
    RMSE_results = DREAM_Output{8};
    slope_results = DREAM_Output{9};
    intercept_results = DREAM_Output{10};
    fraction_solve_results = DREAM_Output{11};
    
    % choose best results
    N_results = length(alpha_hat_L_results);
    N_best = 1e3;
    
    [ind_best, RMSE_best, slope_best, intercept_best, fraction_solve_best, N_best, ...
    alpha_hat_L_best, gamma_L_best, sigma_L_best, K_ox_max_best, ...
    a_L_0_best, RWC_T_L_TLP_best, RWC_S_L_TLP_best] = ...
    Choose_results(RMSE_results, slope_results, intercept_results, fraction_solve_results, N_best, ...
                   alpha_hat_L_results, gamma_L_results, sigma_L_results, K_ox_max_results, ...
                   a_L_0_results, RWC_T_L_TLP_results, RWC_S_L_TLP_results, Species_clust_subset);
    
    %% Make plots
% % %     Plot_hist_and_covar(alpha_hat_L_best, gamma_L_best, sigma_L_best, K_ox_max_best, ...
% % %                         a_L_0_best, RWC_T_L_TLP_best, N_Species_unique, ...
% % %                         i, N_best, xmin, xmax, Nx, Species_clust_subset)
% % %     Identifiability_Analysis(alpha_hat_L_best, gamma_L_best, K_ox_max_best, ...
% % %                              a_L_0_best, RWC_T_L_TLP_best, Species_clust_subset);
% % %     Plot_g_w(RMSE_best, alpha_hat_L_best, gamma_L_best, ...
% % %              K_ox_max_best, a_L_0_best, RWC_T_L_TLP_best, ...
% % %              N_Species_unique, i, Species_subset, g_w_subset);
% % %     Plot_Osmotic_Adjustment(alpha_hat_L_best, gamma_L_best, K_ox_max_best, ...
% % %                             a_L_0_best, RWC_T_L_TLP_best, N_Species_unique, ...
% % %                             i, Species_subset, psi_L_subset, Trt_subset, ignore_flag);
% % %     Plot_Nonstomatal_Limitations(alpha_hat_L_best, gamma_L_best, K_ox_max_best, ...
% % %                                  a_L_0_best, RWC_T_L_TLP_best, N_Species_unique, ...
% % %                                  i, Species_subset, psi_L_subset, Vcmax_subset, T_L_subset);
% % %     Plot_g_w_for_psi_L_vs_VPD(alpha_hat_L_best, gamma_L_best, K_ox_max_best, ...
% % %                               a_L_0_best, RWC_T_L_TLP_best, Species_clust_subset, ...
% % %                               psi_L_subset, Vcmax_subset, T_L_subset, g_w_subset)
% % %     Plot_g_w_for_psi_L_for_different_hypotheses(alpha_hat_L_best, gamma_L_best, K_ox_max_best, ...
% % %                                                 a_L_0_best, RWC_T_L_TLP_best, N_Species_unique, ...
% % %                                                 i, Species_subset, psi_L_subset, g_w_subset, Vcmax_subset, ...
% % %                                                 T_L_subset, VPD_L_subset, P_atm_subset, c_a_subset);
% % %     Plot_g_w_for_T_a_vs_RH_const_psi_L_v1(alpha_hat_L_best, gamma_L_best, K_ox_max_best, ...
% % %                                           a_L_0_best, RWC_T_L_TLP_best, Species_clust_subset, ...
% % %                                           psi_L_subset, Vcmax_subset, T_L_subset)
    [k_soil_xylem_max_25, P50, Q10_k_soil_xylem] = ...
    Plot_and_Fit_hydraulic_parameters(psi_L_subset, psi_soil_subset, E_subset, T_L_subset, ...
                                      N_Species_unique, i, Species_subset);
% % % 	Species_clust_subset = [Species_clust_subset, '_double_hydraulic_conductance'];
% % %     k_soil_xylem_max_25 = 2*k_soil_xylem_max_25;
%     Plot_g_w_for_T_a_vs_RH_const_psi_soil_v2(alpha_hat_L_best, gamma_L_best, K_ox_max_best, ...
%                                              a_L_0_best, RWC_T_L_TLP_best, Species_clust_subset, ...
%                                              psi_L_subset, Vcmax_subset, T_L_subset, ...
%                                              k_soil_xylem_max_25, P50, Q10_k_soil_xylem)
    Plot_Heat_Response_for_varied_sigma_L(alpha_hat_L_best, gamma_L_best, K_ox_max_best, ...
                                          a_L_0_best, RWC_T_L_TLP_best, ...
                                          psi_L_subset, Vcmax_subset, T_L_subset, ...
                                          k_soil_xylem_max_25, P50, Q10_k_soil_xylem, ...
                                          Species_clust_subset);
    
	disp(['Completed plotting DREAM KZS results for species #', num2str(i), ' of ' num2str(N_Species_unique), ': ', Species_clust_subset])
    
end
