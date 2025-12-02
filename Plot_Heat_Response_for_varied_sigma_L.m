function [] = Plot_Heat_Response_for_varied_sigma_L(alpha_hat_L_best, gamma_L_best, K_ox_max_best, ...
                                                    a_L_0_best, RWC_T_L_TLP_best, ...
                                                    psi_L_subset, Vcmax_subset, T_L_subset, ...
                                                    k_soil_xylem_max_25, P50, Q10_k_soil_xylem, ...
                                                    Species_clust_subset)


% constants
R = 8.314; %universal gas constant [J mol-1 K-1]

% best parameters
ind_best = 1;
alpha_hat_L = alpha_hat_L_best(ind_best); %log10-scaled
gamma_L = gamma_L_best(ind_best);
K_ox_max = K_ox_max_best(ind_best); %log10-scaled
a_L_0 = a_L_0_best(ind_best);
RWC_T_L_TLP = RWC_T_L_TLP_best(ind_best);
RWC_S_L_TLP = (RWC_T_L_TLP - a_L_0)/(1 - a_L_0);

sigma_L_best = (a_L_0_best + gamma_L_best)./(1 - a_L_0_best);

% predict stomatal conductance
x = [alpha_hat_L, gamma_L, K_ox_max, a_L_0, RWC_T_L_TLP];
[output_subset] = Predict_Stomata(x);
pi_ox_pred = output_subset.pi_ox;
pi_ox_0_25C_pred = output_subset.pi_ox_0_25C;

% rescale parameters, since some are log10-transformed
[alpha_hat_L, sigma_L, K_ox_max, a_L_0, RWC_T_L_TLP, sigma_L] = X_to_parameters(x);

% growth temperature for non-monotonic response of Vcmax to T_L under extreme heat
T_growth = mean(T_L_subset);
Delta_S = 668.39 - 1.07*T_growth; % Kattge & Knorr (2007)
T_L = 0:0.01:50;
T_L_K = T_L + 273.15; %[K]
Vcmax_Vcmax25_ratio = exp(65330*(T_L-25)/298.15/R./T_L_K) .* (1 + exp((298.15*Delta_S - 2e5)/R/298.15)) ./ (1 + exp((T_L_K*Delta_S - 2e5)/R./T_L_K)); %modify to include temperature optimum and response to high temperatures
[~, ind_T_L_opt] = max(Vcmax_Vcmax25_ratio);
T_L_opt = T_L(ind_T_L_opt);

% temperature correct Vcmax
T_L_K = T_L_subset + 273.15; %[K]
Vcmax_Vcmax25_ratio = exp(65330*(T_L_subset-25)/298.15/R./T_L_K);
Vcmax25 = Vcmax_subset./Vcmax_Vcmax25_ratio;

% regress Vcmax25 with pi_ox as linear function
p_Vcmax25 = polyfit(pi_ox_pred(pi_ox_pred > -inf), Vcmax25(pi_ox_pred > -inf), 1);
Vcmax25_func = @(pi_ox) max(0, p_Vcmax25(1)*pi_ox + p_Vcmax25(2));

% regress pi_ox_0_25C with psi_L (of xylem) as exponential function
p_pi_ox_0_25C = polyfit(psi_L_subset(~isnan(pi_ox_0_25C_pred)), log(-pi_ox_0_25C_pred(~isnan(pi_ox_0_25C_pred))), 1);
if p_pi_ox_0_25C(1) > 0
    p_pi_ox_0_25C(1) = 0;
    p_pi_ox_0_25C(2) = log(-mean(pi_ox_0_25C_pred(~isnan(pi_ox_0_25C_pred))));
end
pi_ox_0_25C_func = @(psi_L) -exp(p_pi_ox_0_25C(1)*psi_L + p_pi_ox_0_25C(2));

% P_atm and c_a
P_atm = 101.325; %[kPa];
c_a = 400e-6; %[mol mol-1]

% thermodynamic parameters and conditions
emiss_L = 0.97; %leaf emissivity [-]
g_H_a = 3; %boundary layer heat conductance [mol m-2 s-1]
R_abs = 300; %absorbed shortwave radiation [W m-2]

% photosynthetic parameters
o_i = 210 * 1e-3; %standard atmospheric partial pressure of oxygen [mol mol-1]
Rd25_Vcmax25_ratio = 0.015; %from Collatz et al. (1991)

% RH and soil water potential
RH = 0.5;
psi_soil = 0;

%% stomatal conductance at 25C
T_a = 25;
[output] = Predict_Stomata_from_hydraulics(T_a, RH, psi_soil, R_abs, g_H_a, emiss_L, ...
                                           pi_ox_0_25C_func, RWC_S_L_TLP, K_ox_max, alpha_hat_L, sigma_L, ...
                                           Delta_S, Vcmax25_func, Rd25_Vcmax25_ratio, c_a, o_i, P_atm, ...
                                           k_soil_xylem_max_25, P50, Q10_k_soil_xylem);

g_w_25C = output.g_w;
if isnan(g_w_25C)
    error('ERROR: ''g_w_25C'' should not be Nan!!!')
end
if g_w_25C == 0
    error('ERROR: ''g_w_25C'' should be positive!!!')
end

%% Predictions of proportionality factor for chi_w under varied sigma_L
T_a = 25;

% range in sigma_L
sigma_L_min = 0.1;
sigma_L_max = 0.8;
N_test = 1e2;
sigma_L_test = linspace(sigma_L_min, sigma_L_max, N_test);
alpha_hat_L_test = nan(1, N_test);

% solve for alpha_hat_L that maintains chi_w_25C at 25C
alpha_hat_L_test_min = 1e-2;
alpha_hat_L_test_max = 1e2;
j = 0;
continue_loop = 1;
while 1
    
    j = j + 1;
    if j > N_test
        break
    end
    
    disp(['j = ', num2str(j), ' out of ', num2str(N_test)])
    
    sigma_L = sigma_L_test(j);
    
    % bisection
    if j == 1
        M_test = 3e2;
        alpha_hat_L_test_test = logspace(log10(alpha_hat_L_test_min), log10(alpha_hat_L_test_max), M_test);
    else
        M_test = 5e1;
        alpha_hat_L_test_test = logspace(log10(alpha_hat_L_test(j-1))-0.1, log10(alpha_hat_L_test(j-1))+0.5, M_test);
    end
    k = 0;
    while 1
        
        k = k + 1;
        if k > 1e2
            continue_loop = 0;
            break
        end
        
        g_w_test = nan(1, M_test);
        for l = 1:M_test
            alpha_hat_L = alpha_hat_L_test_test(l);
            try
                [output] = Predict_Stomata_from_hydraulics(T_a, RH, psi_soil, R_abs, g_H_a, emiss_L, ...
                                                           pi_ox_0_25C_func, RWC_S_L_TLP, K_ox_max, alpha_hat_L, sigma_L, ...
                                                           Delta_S, Vcmax25_func, Rd25_Vcmax25_ratio, c_a, o_i, P_atm, ...
                                                           k_soil_xylem_max_25, P50, Q10_k_soil_xylem);
                g_w_test(l) = output.g_w;
            catch
                g_w_test(l) = nan;
            end
        end
        
        g_w_error_test = g_w_test - g_w_25C;
        if any(abs(g_w_error_test) < 1e-4)
            break
        end
        
        if (k > 20) && any(abs(g_w_error_test) < 1e-3) && (range(alpha_hat_L_test_test) < 1e-3)
            break
        end
        
        diff_sign_g_w_error = diff(sign(g_w_error_test));
        if ~any(diff_sign_g_w_error ~= 0)
            error('ERROR: Cannot solve for alpha_hat_L!!') 
        end
        ind_lb = find((diff_sign_g_w_error ~= 0).*(~isnan(diff_sign_g_w_error)), 1, 'first');
        ind_ub = ind_lb + 1;
        alpha_hat_L_test_lb = alpha_hat_L_test_test(ind_lb);
        alpha_hat_L_test_ub = alpha_hat_L_test_test(ind_ub);
        M_test = 3;
        alpha_hat_L_test_test = linspace(alpha_hat_L_test_lb, alpha_hat_L_test_ub, M_test);
        
    end
    
    if continue_loop == 0
        break
    end
    
    alpha_hat_L_local = alpha_hat_L_test_test(abs(g_w_error_test) == min(abs(g_w_error_test)));
    if length(alpha_hat_L_local) > 1
        if range(alpha_hat_L_local > 1e-2)
            error('ERROR: Cannot solve for alpha_hat_L!!') 
        else
            alpha_hat_L_local = mean(alpha_hat_L_local);
        end
    end
    alpha_hat_L_test(j) = alpha_hat_L_local;
    
end

%% Predictions under heat
psi_soil_test = [0, -0.3];
L_test = length(psi_soil_test);

T_a_test = 30:5:40;
M_test = length(T_a_test);

dT_a = 0.1;

m_test_test = cell(1, L_test);
for h = 1:L_test
    
    psi_soil = psi_soil_test(h);
    
    g_w_test = nan(M_test, N_test);
    A_n_test = nan(M_test, N_test);
    psi_L_test = nan(M_test, N_test);
    T_L_test = nan(M_test, N_test);
    VPD_L_test = nan(M_test, N_test);
    dg_wdVPD_L_test = nan(M_test, N_test);
    RWC_S_L_test = nan(M_test, N_test);
    
    for j = 1:M_test
    
        T_a = T_a_test(j);

        for k = 1:N_test

            sigma_L = sigma_L_test(k);
            alpha_hat_L = alpha_hat_L_test(k);

            try
                [output] = Predict_Stomata_from_hydraulics(T_a, RH, psi_soil, R_abs, g_H_a, emiss_L, ...
                                                           pi_ox_0_25C_func, RWC_S_L_TLP, K_ox_max, alpha_hat_L, sigma_L, ...
                                                           Delta_S, Vcmax25_func, Rd25_Vcmax25_ratio, c_a, o_i, P_atm, ...
                                                           k_soil_xylem_max_25, P50, Q10_k_soil_xylem);
                g_w_test(j,k) = output.g_w;
                A_n_test(j,k) = output.A_n;
                psi_L_test(j,k) = output.psi_L;
                T_L_test(j,k) = output.T_L;
                VPD_L_test(j,k) = output.VPD_L;
                RWC_S_L_test(j,k) = output.RWC_S_L;
            catch
                g_w_test(j,k) = nan;
                A_n_test(j,k) = nan;
                psi_L_test(j,k) = nan;
                T_L_test(j,k) = nan;
                VPD_L_test(j,k) = nan;
                RWC_S_L_test(j,k) = nan;
            end

            try
                [output] = Predict_Stomata_from_hydraulics(T_a+dT_a, RH, psi_soil, R_abs, g_H_a, emiss_L, ...
                                                           pi_ox_0_25C_func, RWC_S_L_TLP, K_ox_max, alpha_hat_L, sigma_L, ...
                                                           Delta_S, Vcmax25_func, Rd25_Vcmax25_ratio, c_a, o_i, P_atm, ...
                                                           k_soil_xylem_max_25, P50, Q10_k_soil_xylem);
                dg_wdVPD_L_test(j,k) = (g_w_test(j,k) - output.g_w)/(VPD_L_test(j,k) - output.VPD_L);
            catch
                dg_wdVPD_L_test(j,k) = nan;
            end

        end
    end
    m_test = VPD_L_test.*dg_wdVPD_L_test./(VPD_L_test.*log(VPD_L_test).*dg_wdVPD_L_test - g_w_test);
    m_test_test{h} = m_test;
    
end

%% figure
% colors
colors = [102, 102, 255;...
          124, 203, 161; ...
          240, 116, 110; ...
          253, 222, 156; ...
          002, 144, 153; ...
          220, 057, 120; ...
          006, 082, 117]/255;
colors_T_a = [colors(1,:); ...
              colors(3,:); ...
              colors(4,:); ...
              colors(2,:)];
colors_gamma = [colors(7,:); ...
                colors(5,:); ...
                colors(6,:)];
color_grey = 0.70*[1, 1, 1];

% figure
figure
tiledlayout(1, 2)

% plot
for h = 1:L_test
    
    nexttile(h)
    hold on
    plot([sigma_L_min, sigma_L_max], [0, 0], 'k', 'LineWidth', 0.5)
    plot(sigma_L_best(1)*[1, 1],[-1.5, 1.5], '--', 'color', 'k', 'LineWidth', 2)
    for j = 1:M_test
        p(j) = plot(sigma_L_test, m_test_test{h}(j, :), '-', 'Color', colors_T_a(j,:), 'LineWidth', 2, 'DisplayName', ['{\itT_a} = ', num2str(T_a_test(j)), '^\circC']);
    end
    hold off
    ylim([-1.5, 1.5])
    xlim([sigma_L_min, sigma_L_max])
    xlabel('{\it\sigma_L}')
    ylabel(['Apparent {\itm} for', newline, 'constant RH', newline, '(\Delta{\itD_L} due to \Delta{\itT_a})'])
    title(['{\it\psi_{soil}} = ', num2str(psi_soil_test(h)), ' MPa'])
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
    if h == 1
        legend(p, 'Location', 'SW')
    end

end

% add letters
rel_alphab_y = 0.98;
rel_alphab_x = 0.04;
for h = 1:2
    nexttile(h)
    LETTER = ['(', char(96+h), ')'];
    x_axis_range = range(xlim);
    y_axis_range = range(ylim);
    x_axis_min = min(xlim);
    y_axis_min = min(ylim);
    text(x_axis_min + rel_alphab_x*x_axis_range, y_axis_min + rel_alphab_y*y_axis_range, ...
         LETTER, 'fontsize', 10, 'fontweight', 'bold', 'fontsize', 7, 'VerticalAlignment', 'top')
end

% change figure dimensions
set(gcf, 'position', [1500, -60, 400, 300])

% print figure
print(gcf, '-djpeg', '-r600', [Species_clust_subset, '_Heat_Response_for_varied_sigma_L.jpg'], '-painters', '-noui' )

end

