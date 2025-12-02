function [] = Identifiability_Analysis(alpha_hat_L_best, gamma_L_best, K_ox_max_best, ...
                                       a_L_0_best, RWC_T_L_TLP_best, Species_clust_subset)

% best parameters
alpha_hat_L = alpha_hat_L_best(1);
gamma_L = gamma_L_best(1);
K_ox_max = K_ox_max_best(1);
a_L_0 = a_L_0_best(1);
RWC_T_L_TLP = RWC_T_L_TLP_best(1);

% predict stomatal conductance
x = [alpha_hat_L, gamma_L, K_ox_max, a_L_0, RWC_T_L_TLP];
[output_subset] = Predict_Stomata(x);
g_w = output_subset.g_w;
chi_w = output_subset.chi_w;
lambda = output_subset.lambda;

% remove bad predictions
chi_w_error_tol = 1e-3;
chi_w_error = chi_w - lambda;
ind_error = find(abs(chi_w_error) > chi_w_error_tol);
ind_error(chi_w(ind_error) == inf) = []; % not an error if chi_w == inf, since those values correspond to stomatal closure
g_w(ind_error) = nan;

% numerically calculate dg_w/d[parameters]
N_data = length(g_w);
N_param = length(x);
dg_wdparam = nan(N_data, N_param);
x_test = x .* (0.1*eye(N_param) + ones(N_param));
for i = 1:N_param
    
    [output_subset_i] = Predict_Stomata(x_test(i, :));
    g_w_i = output_subset_i.g_w;
    dg_wdparam_i = (g_w - g_w_i)/(x(i) - x_test(i,i));
    dg_wdparam(:,i) = dg_wdparam_i;
    
end

% base-10 power transformation of log10-scaled parameters
param = {'alpha_hat_L', ...
         'gamma_L', ...
         'K_ox_max', ...
         'a_L_0', ...
         'RWC_T_TLP'};
log10_scaled = [1, 0, 1, 0, 0];
x(log10_scaled == 1) = 10.^x(log10_scaled == 1);

% correct dg_w/d[parameters] for originally log10-scaled parameters
for i = 1:N_param
    if log10_scaled(i)
        dg_wdparam(:,i) = dg_wdparam(:,i)/x(i)/log(10);
    end
end

% relative sensitivity of parameters
s = x.*dg_wdparam;
ind_nan_row = find(any(isnan(s), 2));
s(ind_nan_row, :) = [];

% mean-square relative sensitivity of parameters
s_msqr = mean(s.^2, 1).^0.5;

% rank parameters by sensitivity
[s_msqr_rank, ind_rank] = sort(s_msqr, 'descend');
param_rank = param(ind_rank);

% create table and write it to Excel
rank = (1:N_param)';
tbl_1 = table(rank, param_rank', s_msqr_rank', 'VariableNames', {'Rank', 'Parameter', 'Sensitivity'});
filename = ['Identifiability_Analysis_for_', Species_clust_subset '.xlsx'];
writetable(tbl_1, filename, 'Sheet', 1);

% normalized sensitivity
s_norm = s./sum(s.^2, 1).^0.5;

% subset size
N_subset = (2:N_param)';
ind_combinations = cell(N_param-1, 1);
gamma = cell(N_param-1, 1);
s_total = cell(N_param-1, 1);
N_combinations = nan(N_param-1, 1);
N_gamma_small = nan(N_param-1, 1);
for i = 1:(N_param-1)
    
    N_subset_i = N_subset(i); %subset size for loop i
    ind_combinations_i = nchoosek(1:N_param, N_subset_i);
    ind_combinations{i} = ind_combinations_i;
    [N_combinations_i, ~] = size(ind_combinations_i);
    N_combinations(i) = N_combinations_i;
    gamma_i = nan(N_combinations_i, 1); %collinearity index
    s_total_i = nan(N_combinations_i, 1); %total sensitivity
    
    for j = 1:N_combinations_i
        
        % total sensitivity
        s_msqr_j = s_msqr(ind_combinations_i(j,:));
        s_total_i(j) = sum(s_msqr_j);
        
        % minimum eigenvalue of transpose(s_norm)*s_norm
        s_norm_j = s_norm(:, ind_combinations_i(j,:));
        e_min_j = min(eig(transpose(s_norm_j)*s_norm_j)); 
        gamma_j = e_min_j^-0.5; %collinearity index
        gamma_i(j) = gamma_j;
        
    end
    
    gamma{i} = gamma_i;
    s_total{i} = s_total_i;
    N_gamma_small(i) = sum(gamma_i < 15);
    
end

% create table and write it to Excel
tbl_2 = table(N_subset, N_combinations, N_gamma_small, 'VariableNames', {'Subset size', 'Total number', 'Number with gamma < 15'});
writetable(tbl_2, filename, 'Sheet', 2);

% create table and write it to Excel
N_subset = repelem(N_subset, N_combinations);
size_ind_combinations = cellfun(@(x) size(x), ind_combinations, 'UniformOutput', 0);
ind_combinations = cellfun(@(x, y) [x, nan(y(1), N_param-y(2))], ind_combinations, size_ind_combinations, 'UniformOutput', 0);
ind_combinations = cell2mat(ind_combinations);
ind_combinations(isnan(ind_combinations)) = N_param + 1;
param = [param, {'-'}];
param_subset = param(ind_combinations);
param_subset(:, 1:N_param-1) = cellfun(@(x) [x, ', '], param_subset(:, 1:N_param-1), 'UniformOutput', 0);
for i = 1:length(N_subset)
    param_subset{i,1} = horzcat(param_subset{i,:});
end
param_subset = param_subset(:,1);
gamma = cell2mat(gamma);
s_total = cell2mat(s_total);
gamma_small = (gamma < 15);
tbl_3 = table(N_subset, param_subset, gamma, gamma_small, s_total, 'VariableNames', {'Subset size', 'Parameters in subset', 'Collinearity', 'gamma < 15', 'Total sensitivity'});
writetable(tbl_3, filename, 'Sheet', 3);

% create table and write it to Excel
tbl_4 = tbl_3((gamma_small == 1), [1:3, 5]);
writetable(tbl_4, filename, 'Sheet', 4);

end

