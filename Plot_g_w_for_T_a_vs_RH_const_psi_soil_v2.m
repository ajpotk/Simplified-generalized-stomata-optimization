function [] = Plot_g_w_for_T_a_vs_RH_const_psi_soil_v2(alpha_hat_L_best, gamma_L_best, K_ox_max_best, ...
                                                       a_L_0_best, RWC_T_L_TLP_best, Species_clust_subset, ...
                                                       psi_L_subset, Vcmax_subset, T_L_subset, ...
                                                       k_soil_xylem_max_25, P50, Q10_k_soil_xylem)

% best parameters
ind_best = 1;
alpha_hat_L = alpha_hat_L_best(ind_best); %log10-scaled
gamma_L = gamma_L_best(ind_best);
K_ox_max = K_ox_max_best(ind_best); %log10-scaled
a_L_0 = a_L_0_best(ind_best);
RWC_T_L_TLP = RWC_T_L_TLP_best(ind_best);
RWC_S_L_TLP = (RWC_T_L_TLP - a_L_0)/(1 - a_L_0);

% predict stomatal conductance
x = [alpha_hat_L, gamma_L, K_ox_max, a_L_0, RWC_T_L_TLP];
[output_subset] = Predict_Stomata(x);
pi_ox_pred = output_subset.pi_ox;
pi_ox_0_25C_pred = output_subset.pi_ox_0_25C;

% rescale parameters, since some are log10-transformed
[alpha_hat_L, gamma_L, K_ox_max, a_L_0, RWC_T_L_TLP, sigma_L] = X_to_parameters(x);

% constants
w = 1e-6; %conversion factor from pascal to Megapascal [MPa Pa-1]
R = 8.314; %universal gas constant [J mol-1 K-1]
m_w = 18e-3; %molar mass of water [kg mol-1]
rho_w = 997; %density of water [kg m-3]
c_w = 4181; %specific heat capacity of water [J kg-1 K-1]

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
% % % p_pi_ox_0_25C = polyfit(psi_L_subset(~isnan(pi_ox_0_25C_pred)), log(-pi_ox_0_25C_pred(~isnan(pi_ox_0_25C_pred))), 1);
% % % if p_pi_ox_0_25C(1) > 0
% % %     p_pi_ox_0_25C(1) = 0;
% % %     p_pi_ox_0_25C(2) = log(-mean(pi_ox_0_25C_pred(~isnan(pi_ox_0_25C_pred))));
% % % end
% % % pi_ox_0_25C_func = @(psi_L) -exp(p_pi_ox_0_25C(1)*psi_L + p_pi_ox_0_25C(2));
pi_ox_0_25C_func = @(psi_L) mean(pi_ox_0_25C_pred);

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

%% Predict Generalized Stomatal Optimization Model and other models

% air temperature and RH
N_test = 1e2;
T_a_min = 0;
T_a_max = 50;
T_a_test = linspace(T_a_min, T_a_max, N_test);
RH_min = 0.05;
RH_max = 0.95;
RH_test = linspace(RH_min, RH_max, N_test);
[T_a_test, RH_test] = meshgrid(T_a_test, RH_test);
T_a_ref = 25;
RH_ref = 0.5;
psi_soil = 0;

g_w_test_GSO = nan(N_test, N_test);
VPD_L_test = nan(N_test, N_test);
T_L_test = nan(N_test, N_test);
PLC_test = nan(N_test, N_test);
c_i_test = nan(N_test, N_test);
Gamma_star_test = nan(N_test, N_test);
Vcmax25_test = nan(N_test, N_test);
A_n_test = nan(N_test, N_test);


for m = 1:N_test
    for j = 1:N_test

        disp(['GSO: m = ', num2str(m), ' out of ', num2str(N_test), '; j = ', num2str(j), ' out of ', num2str(N_test)])

        T_a = T_a_test(m,j);
        RH = RH_test(m,j);

        % Predictions from Generalized Stomatal Optimization (GSO) model
        [output] = Predict_Stomata_from_hydraulics(T_a, RH, psi_soil, R_abs, g_H_a, emiss_L, ...
                                                   pi_ox_0_25C_func, RWC_S_L_TLP, K_ox_max, alpha_hat_L, sigma_L, ...
                                                   Delta_S, Vcmax25_func, Rd25_Vcmax25_ratio, c_a, o_i, P_atm, ...
                                                   k_soil_xylem_max_25, P50, Q10_k_soil_xylem);

        g_w_test_GSO(m,j) = output.g_w;
        VPD_L_test(m,j) = output.VPD_L;
        T_L_test(m,j) = output.T_L; 
        PLC_test(m,j) = output.PLC; 
        c_i_test(m,j) = output.c_i;
        Gamma_star_test(m,j) = output.Gamma_star;
        Vcmax25_test(m,j) = output.Vcmax25;
        A_n_test(m,j) = output.A_n; 

    end

end

% reference gas exchange (at 25C T_a & 0.5 RH) to parameterize Medlyn and Prentice models
T_L_ref = interp2(T_a_test, RH_test, T_L_test, T_a_ref, RH_ref);
Vcmax25_ref = interp2(T_a_test, RH_test, Vcmax25_test, T_a_ref, RH_ref);
Vcmax25_ref_func = @(pi_ox) Vcmax25_ref*ones(size(pi_ox));
X_test = c_i_test/c_a;
g1_Med_test_GSO = X_test./(1-X_test).*VPD_L_test.^0.5;
g1_Med_ref = interp2(T_a_test, RH_test, g1_Med_test_GSO, T_a_ref, RH_ref);
Y_test = (X_test - Gamma_star_test/c_a)./(1 - Gamma_star_test/c_a);
g1_Prent_test = Y_test./(1-Y_test).*VPD_L_test.^0.5;
g1_Prent_ref = interp2(T_a_test, RH_test, g1_Prent_test, T_a_ref, RH_ref);

g_w_test_Med = nan(N_test, N_test);
g1_Med_test_Med = nan(N_test, N_test);
VPD_L_test_Med = nan(N_test, N_test);
A_n_test_Med = nan(N_test, N_test);
g_w_test_Prent = nan(N_test, N_test);
g1_Med_test_Prent = nan(N_test, N_test);
VPD_L_test_Prent = nan(N_test, N_test);
A_n_test_Prent = nan(N_test, N_test);
g_w_test_GSO_const_Vcmax25 = nan(N_test, N_test);
g1_Med_test_GSO_const_Vcmax25 = nan(N_test, N_test);
VPD_L_test_GSO_const_Vcmax25 = nan(N_test, N_test);
A_n_test_GSO_const_Vcmax25 = nan(N_test, N_test);


for m = 1:N_test
    for j = 1:N_test

        disp(['Other models: m = ', num2str(m), ' out of ', num2str(N_test), '; j = ', num2str(j), ' out of ', num2str(N_test)])

        T_a = T_a_test(m,j);
        RH = RH_test(m,j);

        % Predictions from Medlyn model
        [output_Med] = Predict_Stomata_by_Medlyn(T_a, RH, R_abs, g_H_a, emiss_L, ...
                                                 g1_Med_ref, Vcmax25_ref, T_L_ref, T_L_opt, ...
                                                 Delta_S, Rd25_Vcmax25_ratio, c_a, o_i, P_atm);

        g_w_test_Med(m,j) = output_Med.g_w;
        g1_Med_test_Med(m,j) = output_Med.g1_Med;
        VPD_L_test_Med(m,j) = output_Med.VPD_L;
        A_n_test_Med(m,j) = output_Med.A_n;

        % Predictions from Prentice model
        [output_Prent] = Predict_Stomata_by_Prentice(T_a, RH, R_abs, g_H_a, emiss_L, ...
                                                     g1_Prent_ref, Vcmax25_ref, T_L_ref, T_L_opt, ...
                                                     Delta_S, Rd25_Vcmax25_ratio, c_a, o_i, P_atm);

        g_w_test_Prent(m,j) = output_Prent.g_w;
        g1_Med_test_Prent(m,j) = output_Prent.g1_Med;
        VPD_L_test_Prent(m,j) = output_Prent.VPD_L;
        A_n_test_Prent(m,j) = output_Prent.A_n;

        % Predictions from GSO with Vcmax25 with leaf conditions, although variable among soil water availability
        [output_GSO_const_Vcmax25] = Predict_Stomata_from_hydraulics(T_a, RH, psi_soil, R_abs, g_H_a, emiss_L, ...
                                                   pi_ox_0_25C_func, RWC_S_L_TLP, K_ox_max, alpha_hat_L, sigma_L, ...
                                                   Delta_S, Vcmax25_ref_func, Rd25_Vcmax25_ratio, c_a, o_i, P_atm, ...
                                                   k_soil_xylem_max_25, P50, Q10_k_soil_xylem);

        g_w_test_GSO_const_Vcmax25(m,j) = output_GSO_const_Vcmax25.g_w;
        g1_Med_test_GSO_const_Vcmax25(m,j) = output_GSO_const_Vcmax25.g1_Med;
        VPD_L_test_GSO_const_Vcmax25(m,j) = output_GSO_const_Vcmax25.VPD_L;
        A_n_test_GSO_const_Vcmax25(m,j) = output_GSO_const_Vcmax25.A_n; 
        
    end

end

VPD_L_max = 8;

%% Colors
color_grey = 0.70*[1, 1, 1];

%% Figure 1 of stomatal conductance against air temperature at different RH

RH_plot = [0.2, 0.8];
N_RH_plot = length(RH_plot);

figure
hold on
for i = 1:N_RH_plot
   
    RH_plot_i = RH_plot(i);
    RH_sqr_err = (RH_test(:,1) - RH_plot_i).^2;
    [~, ind_i] = min(RH_sqr_err);
    
    T_a_test_i = T_a_test(ind_i, :);
    T_a_test_mid_i = T_a_test_i(1:end-1) + 0.5*diff(T_a_test_i);
    
    % GSO model
    VPD_L_test_i = VPD_L_test(ind_i, :);
    g_w_test_GSO_i = g_w_test_GSO(ind_i, :);
    g1_Med_test_GSO_i = g1_Med_test_GSO(ind_i, :);
    g1_Med_test_GSO_i(g_w_test_GSO_i == 0) = nan;
    dlng1dT_a_GSO_i = log(g1_Med_test_GSO_i(2:end)./g1_Med_test_GSO_i(1:end-1))./diff(T_a_test_i); 
    dlng1dT_a_GSO_i = smooth(dlng1dT_a_GSO_i); 
    
    plot(VPD_L_test_i, g_w_test_GSO_i, 'b')
    
    % Medlyn model
    VPD_L_test_Med_i = VPD_L_test_Med(ind_i, :);
    g_w_test_Med_i = g_w_test_Med(ind_i, :);
    g1_Med_test_Med_i = g1_Med_test_Med(ind_i, :);
    g1_Med_test_Med_i(g_w_test_Med_i == 0) = nan;
    dlng1dT_a_Med_i = log(g1_Med_test_Med_i(2:end)./g1_Med_test_Med_i(1:end-1))./diff(T_a_test_i); 
    
    plot(VPD_L_test_Med_i, g_w_test_Med_i, 'k')
    
    % Prentice model
    VPD_L_test_Prent_i = VPD_L_test_Prent(ind_i, :);
    g_w_test_Prent_i = g_w_test_Prent(ind_i, :);
    g1_Med_test_Prent_i = g1_Med_test_Prent(ind_i, :);
    g1_Med_test_Prent_i(g_w_test_Prent_i == 0) = nan;
    dlng1dT_a_Prent_i = log(g1_Med_test_Prent_i(2:end)./g1_Med_test_Prent_i(1:end-1))./diff(T_a_test_i); 
    
end
hold off

%% Figure 2 of g_w, g1, and responses of ln(g1) to both RH and T_a from GSO model
% smooth g_w
disp('Smoothing g_w for GSO')
fitOptions = fitoptions('Method', 'LowessFit', 'Span', 8/N_test^2);
X = [reshape(T_a_test, N_test^2, 1), reshape(RH_test, N_test^2, 1)];
f = fit(X, reshape(g_w_test_GSO, N_test^2, 1), 'lowess', fitOptions);
g_w_test_GSO_smooth = feval(f, T_a_test, RH_test);
g_w_test_GSO_smooth(g_w_test_GSO == 0) = nan;

% check smoothing 
max_error = max(abs(g_w_test_GSO_smooth - g_w_test_GSO), [], 'all');
if max_error > 1e-3
    error('Error!')
end

% smooth g1
disp('Smoothing g1 for GSO')
Y = reshape(g1_Med_test_GSO, N_test^2, 1);
f = fit(X(Y > 0, :), Y(Y > 0), 'lowess', fitOptions);
g1_Med_test_GSO_smooth = feval(f, T_a_test, RH_test);
g1_Med_test_GSO_smooth(g_w_test_GSO == 0) = nan; 

% check smoothing 
max_error = max(abs(g1_Med_test_GSO_smooth(g_w_test_GSO > 0) - g1_Med_test_GSO(g_w_test_GSO > 0)), [], 'all');
if max_error > 1e-1
    error('Error!')
end

% smooth VPD_L
disp('Smoothing VPD_L for GSO')
f = fit(X, reshape(VPD_L_test, N_test^2, 1), 'lowess', fitOptions);
VPD_L_test_smooth = feval(f, T_a_test, RH_test);

% check smoothing 
max_error = max(abs(VPD_L_test_smooth - VPD_L_test), [], 'all');
if max_error > 1e-3
    error('Error!')
end

% smooth A_n
disp('Smoothing A_n for GSO')
Y = reshape(A_n_test, N_test^2, 1);
f = fit(X(Y > 0, :), Y(Y > 0), 'lowess', fitOptions);
A_n_test_smooth = feval(f, T_a_test, RH_test);
A_n_test_smooth(g_w_test_GSO == 0) = nan;

% check smoothing 
max_error = max(abs(A_n_test_smooth(g_w_test_GSO > 0) - A_n_test(g_w_test_GSO > 0)), [], 'all');
if max_error > 1e-3
    error('Error!')
end

% response to temperature
T_a_test_mid = T_a_test(:,1:end-1) + 0.5*diff(T_a_test,1,2);
dlng1dT_a_GSO = diff(log(g1_Med_test_GSO_smooth),1,2)./diff(T_a_test,1,2);
dlng1dVPD_L_const_RH_GSO = diff(log(g1_Med_test_GSO_smooth),1,2)./diff(VPD_L_test_smooth,1,2);

% response to RH
RH_test_mid = RH_test(1:end-1,:) + 0.5*diff(RH_test,1,1);
dlng1dRH_GSO = diff(log(g1_Med_test_GSO_smooth),1,1)./diff(RH_test,1,1);
dlng1dVPD_L_const_T_a_GSO = -diff(log(g1_Med_test_GSO_smooth),1,1)./diff(VPD_L_test_smooth,1,1);

% contour for zero g_w
M = contourc(T_a_test(1,:), RH_test(:,1), g_w_test_GSO, 1e-4*[1, 1]);
x_M = M(1, 2:end);
y_M = M(2, 2:end);
x_M = [x_M, T_a_max];
y_M = [y_M, RH_max];

% plot
z = {g_w_test_GSO_smooth, ...
     g1_Med_test_GSO_smooth, ...
     dlng1dT_a_GSO, ...
     dlng1dRH_GSO, ...
     dlng1dVPD_L_const_RH_GSO, ...
     dlng1dVPD_L_const_T_a_GSO};
z_title = {'{\itg_w} [mol\cdotm^{-2}\cdots^{-1}]', ...
           '{\itg}_1 [kPa^{0.5}]', ...
           'Effect of {\itT_a} on ln({\itg}_1) [^{\circ}C^{-1}]', ...
           'Effect of RH on ln({\itg}_1)', ...
           'Effect of {\itT_a} on ln({\itg}_1) [kPa^{-1}]', ...
           'Effect of RH on ln({\itg}_1) [kPa^{-1}]'};
N_z = length(z);

N_col = 2;
N_row = ceil(N_z/N_col); 

figure
tiledlayout(N_row, N_col)
for i = 1:N_z
    
    z_i = z{i};
    [h_i, w_i] = size(z_i);
    if (h_i == N_test) && (w_i == N_test)
        x_i = T_a_test;
        y_i = RH_test;
    elseif (h_i == N_test) && (w_i == N_test-1)
        x_i = T_a_test_mid;
        y_i = RH_test(:,1:end-1);
    elseif (h_i == N_test-1) && (w_i == N_test)
        x_i = T_a_test(1:end-1, :);
        y_i = RH_test_mid;
    else
        error('ERROR: Unexpected result!')
    end
    
    nexttile(i)
    box on
    hold on
    area(x_M, y_M, 'LineStyle', 'none', 'FaceColor', color_grey)
    [C, h] = contour(x_i, y_i, z_i, 'LineStyle', '-', 'ShowText', 'on', 'EdgeColor', 'k', 'LineWidth', 1);
    hold off
    clabel(C, h, 'FontSize', 8, 'FontWeight', 'bold')
    
    % if contours do not extend low enough, add more
    min_h = min(h.TextList);
    frac_below_min_h = sum(z_i < min_h, 'all')/N_test^2;
    if frac_below_min_h > 0.3
       levels = min_h * 0.75 * [1, 1];
       if frac_below_min_h > 0.5
           levels = min_h * (0.25:0.25:0.5);
       end
       hold on
       [C, h] = contour(x_i, y_i, z_i, levels, 'LineStyle', '-', 'ShowText', 'on', 'EdgeColor', 'k', 'LineWidth', 1);
       hold off
       clabel(C, h, 'FontSize', 8, 'FontWeight', 'bold')
    end
    
    xlim([T_a_min, T_a_max])
    ylim([RH_min, RH_max])
    
    subtitle(z_title{i})
    xlabel('{\itT_a} [^\circC]')
    ylabel('RH')
    
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

% add letters
rel_alphab_y = 0.96;
rel_alphab_x = 0.04;
for i = 1:N_z
    nexttile(i)
    LETTER = ['(', char(96+i), ')'];
    x_axis_range = range(xlim);
    y_axis_range = range(ylim);
    x_axis_min = min(xlim);
    y_axis_min = min(ylim);
    text(x_axis_min + rel_alphab_x*x_axis_range, y_axis_min + rel_alphab_y*y_axis_range, ...
         LETTER, 'fontsize', 10, 'fontweight', 'bold', 'fontsize', 7, 'VerticalAlignment', 'top')
end

% change figure dimensions
set(gcf, 'position', [1500, -60, 600, 500])

% print figure
print(gcf, '-djpeg', '-r600', [Species_clust_subset, '_g_w_for_T_a_vs_RH_v2_for_GSO.jpg'], '-painters', '-noui' )
saveas(gcf, [Species_clust_subset, '_g_w_for_T_a_vs_RH_for_GSO.fig'])


%% Figure 3 of g_w, g1, and responses of ln(g1) to both RH and T_a from Medlyn model
% smooth g_w
disp('Smoothing g_w for Med')
f = fit(X, reshape(g_w_test_Med, N_test^2, 1), 'lowess', fitOptions);
g_w_test_Med_smooth = feval(f, T_a_test, RH_test);
g_w_test_Med_smooth(g_w_test_Med == 0) = nan;

% check smoothing 
max_error = max(abs(g_w_test_Med_smooth - g_w_test_Med), [], 'all');
if max_error > 1e-3
    error('Error!')
end

% smooth g1
disp('Smoothing g1 for Med')
Y = reshape(g1_Med_test_Med, N_test^2, 1);
f = fit(X(Y > 0, :), Y(Y > 0), 'lowess', fitOptions);
g1_Med_test_Med_smooth = feval(f, T_a_test, RH_test);
g1_Med_test_Med_smooth(g_w_test_Med == 0) = nan; 

% check smoothing 
max_error = max(abs(g1_Med_test_Med_smooth(g_w_test_Med > 0) - g1_Med_test_Med(g_w_test_Med > 0)), [], 'all');
if max_error > 1e-1
    error('Error!')
end

% smooth VPD_L
disp('Smoothing VPD_L for Med')
f = fit(X, reshape(VPD_L_test_Med, N_test^2, 1), 'lowess', fitOptions);
VPD_L_test_Med_smooth = feval(f, T_a_test, RH_test);

% check smoothing 
max_error = max(abs(VPD_L_test_Med_smooth - VPD_L_test_Med), [], 'all');
if max_error > 1e-3
    error('Error!')
end

% smooth A_n
disp('Smoothing A_n for Med')
Y = reshape(A_n_test_Med, N_test^2, 1);
f = fit(X(Y > 0, :), Y(Y > 0), 'lowess', fitOptions);
A_n_test_Med_smooth = feval(f, T_a_test, RH_test);
A_n_test_Med_smooth(g_w_test_Med == 0) = nan;

% check smoothing 
max_error = max(abs(A_n_test_Med_smooth(g_w_test_Med > 0) - A_n_test_Med(g_w_test_Med > 0)), [], 'all');
if max_error > 1e-3
    error('Error!')
end

% response to temperature
dlng1dT_a_Med = diff(log(g1_Med_test_Med_smooth),1,2)./diff(T_a_test,1,2);
dlng1dVPD_L_const_RH_Med = diff(log(g1_Med_test_Med_smooth),1,2)./diff(VPD_L_test_Med_smooth,1,2);

% response to RH
dlng1dRH_Med = diff(log(g1_Med_test_Med_smooth),1,1)./diff(RH_test,1,1);
dlng1dVPD_L_const_T_a_Med = -diff(log(g1_Med_test_Med_smooth),1,1)./diff(VPD_L_test_Med_smooth,1,1);

% contour for zero g_w
M = contourc(T_a_test(1,:), RH_test(:,1), g_w_test_Med, 1e-4*[1, 1]);
x_M = M(1, 2:end);
y_M = M(2, 2:end);
x_M = [x_M, T_a_max];
y_M = [y_M, RH_max];

% plot
z = {g_w_test_Med_smooth, ...
     g1_Med_test_Med_smooth, ...
     dlng1dT_a_Med, ...
     dlng1dRH_Med, ...
     dlng1dVPD_L_const_RH_Med, ...
     dlng1dVPD_L_const_T_a_Med};
z_title = {'{\itg_w} [mol\cdotm^{-2}\cdots^{-1}]', ...
           '{\itg}_1 [kPa^{0.5}]', ...
           'Effect of {\itT_a} on ln({\itg}_1) [^{\circ}C^{-1}]', ...
           'Effect of RH on ln({\itg}_1)', ...
           'Effect of {\itT_a} on ln({\itg}_1) [kPa^{-1}]', ...
           'Effect of RH on ln({\itg}_1) [kPa^{-1}]'};
N_z = length(z);

N_col = 2;
N_row = ceil(N_z/N_col); 

figure
tiledlayout(N_row, N_col)
for i = 1:N_z
    
    z_i = z{i};
    [h_i, w_i] = size(z_i);
    if (h_i == N_test) && (w_i == N_test)
        x_i = T_a_test;
        y_i = RH_test;
    elseif (h_i == N_test) && (w_i == N_test-1)
        x_i = T_a_test_mid;
        y_i = RH_test(:,1:end-1);
    elseif (h_i == N_test-1) && (w_i == N_test)
        x_i = T_a_test(1:end-1, :);
        y_i = RH_test_mid;
    else
        error('ERROR: Unexpected result!')
    end
    
    nexttile(i)
    box on
    hold on
    area(x_M, y_M, 'LineStyle', 'none', 'FaceColor', color_grey)
    [C, h] = contour(x_i, y_i, z_i, 'LineStyle', '-', 'ShowText', 'on', 'EdgeColor', 'k', 'LineWidth', 1);
    hold off
    clabel(C, h, 'FontSize', 8, 'FontWeight', 'bold')
    
    % if contours do not extend low enough, add more
    min_h = min(h.TextList);
    frac_below_min_h = sum(z_i < min_h, 'all')/N_test^2;
    if frac_below_min_h > 0.3
       levels = min_h * 0.75 * [1, 1];
       if frac_below_min_h > 0.5
           levels = min_h * (0.25:0.25:0.5);
       end
       hold on
       [C, h] = contour(x_i, y_i, z_i, levels, 'LineStyle', '-', 'ShowText', 'on', 'EdgeColor', 'k', 'LineWidth', 1);
       hold off
       clabel(C, h, 'FontSize', 8, 'FontWeight', 'bold')
    end
    
    if i == 4
       levels = [1e-3, 2e-3];
       hold on
       [C, h] = contour(x_i, y_i, z_i, levels, 'LineStyle', '-', 'ShowText', 'on', 'EdgeColor', 'k', 'LineWidth', 1);
       hold off
       clabel(C, h, 'FontSize', 8, 'FontWeight', 'bold')
    end
    
    if i == 6
       levels = [5e-4, 1e-3];
       hold on
       [C, h] = contour(x_i, y_i, z_i, levels, 'LineStyle', '-', 'ShowText', 'on', 'EdgeColor', 'k', 'LineWidth', 1);
       hold off
       clabel(C, h, 'FontSize', 8, 'FontWeight', 'bold')
    end
    
    xlim([T_a_min, T_a_max])
    ylim([RH_min, RH_max])
    
    subtitle(z_title{i})
    xlabel('{\itT_a} [^\circC]')
    ylabel('RH')
    
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

% add letters
rel_alphab_y = 0.96;
rel_alphab_x = 0.04;
for i = 1:N_z
    nexttile(i)
    LETTER = ['(', char(96+i), ')'];
    x_axis_range = range(xlim);
    y_axis_range = range(ylim);
    x_axis_min = min(xlim);
    y_axis_min = min(ylim);
    text(x_axis_min + rel_alphab_x*x_axis_range, y_axis_min + rel_alphab_y*y_axis_range, ...
         LETTER, 'fontsize', 10, 'fontweight', 'bold', 'fontsize', 7, 'VerticalAlignment', 'top')
end

% change figure dimensions
set(gcf, 'position', [1500, -60, 600, 500])

% print figure
print(gcf, '-djpeg', '-r600', [Species_clust_subset, '_g_w_for_T_a_vs_RH_v2_for_Med.jpg'], '-painters', '-noui' )
saveas(gcf, [Species_clust_subset, '_g_w_for_T_a_vs_RH_for_Med.fig'])

%% Figure 4 of g_w, g1, and responses of ln(g1) to both RH and T_a from Prentice model
% smooth g_w
disp('Smoothing g_w for Prent')
f = fit(X, reshape(g_w_test_Prent, N_test^2, 1), 'lowess', fitOptions);
g_w_test_Prent_smooth = feval(f, T_a_test, RH_test);
g_w_test_Prent_smooth(g_w_test_Prent == 0) = nan;

% check smoothing 
max_error = max(abs(g_w_test_Prent_smooth - g_w_test_Prent), [], 'all');
if max_error > 1e-3
    error('Error!')
end

% smooth g1
disp('Smoothing g1 for Prent')
Y = reshape(g1_Med_test_Prent, N_test^2, 1);
f = fit(X(Y > 0, :), Y(Y > 0), 'lowess', fitOptions);
g1_Med_test_Prent_smooth = feval(f, T_a_test, RH_test);
g1_Med_test_Prent_smooth(g_w_test_Prent == 0) = nan; 

% check smoothing 
max_error = max(abs(g1_Med_test_Prent_smooth(g_w_test_Prent > 0) - g1_Med_test_Prent(g_w_test_Prent > 0)), [], 'all');
if max_error > 1e-1
    error('Error!')
end

% smooth VPD_L
disp('Smoothing VPD_L for Prent')
f = fit(X, reshape(VPD_L_test_Prent, N_test^2, 1), 'lowess', fitOptions);
VPD_L_test_Prent_smooth = feval(f, T_a_test, RH_test);

% check smoothing 
max_error = max(abs(VPD_L_test_Prent_smooth - VPD_L_test_Prent), [], 'all');
if max_error > 1e-3
    error('Error!')
end

% smooth A_n
disp('Smoothing A_n for Prent')
Y = reshape(A_n_test_Prent, N_test^2, 1);
f = fit(X(Y > 0, :), Y(Y > 0), 'lowess', fitOptions);
A_n_test_Prent_smooth = feval(f, T_a_test, RH_test);
A_n_test_Prent_smooth(g_w_test_Prent == 0) = nan;

% check smoothing 
max_error = max(abs(A_n_test_Prent_smooth(g_w_test_Prent > 0) - A_n_test_Prent(g_w_test_Prent > 0)), [], 'all');
if max_error > 1e-3
    error('Error!')
end

% response to temperature
dlng1dT_a_Prent = diff(log(g1_Med_test_Prent_smooth),1,2)./diff(T_a_test,1,2);
dlng1dVPD_L_const_RH_Prent = diff(log(g1_Med_test_Prent_smooth),1,2)./diff(VPD_L_test_Prent_smooth,1,2);

% response to RH
dlng1dRH_Prent = diff(log(g1_Med_test_Prent_smooth),1,1)./diff(RH_test,1,1);
dlng1dVPD_L_const_T_a_Prent = -diff(log(g1_Med_test_Prent_smooth),1,1)./diff(VPD_L_test_Prent_smooth,1,1);

% contour for zero g_w
M = contourc(T_a_test(1,:), RH_test(:,1), g_w_test_Prent, 1e-4*[1, 1]);
x_M = M(1, 2:end);
y_M = M(2, 2:end);
x_M = [x_M, T_a_max];
y_M = [y_M, RH_max];

% plot
z = {g_w_test_Prent_smooth, ...
     g1_Med_test_Prent_smooth, ...
     dlng1dT_a_Prent, ...
     dlng1dRH_Prent, ...
     dlng1dVPD_L_const_RH_Prent, ...
     dlng1dVPD_L_const_T_a_Prent};
z_title = {'{\itg_w} [mol\cdotm^{-2}\cdots^{-1}]', ...
           '{\itg}_1 [kPa^{0.5}]', ...
           'Effect of {\itT_a} on ln({\itg}_1) [^{\circ}C^{-1}]', ...
           'Effect of RH on ln({\itg}_1)', ...
           'Effect of {\itT_a} on ln({\itg}_1) [kPa^{-1}]', ...
           'Effect of RH on ln({\itg}_1) [kPa^{-1}]'};
N_z = length(z);

N_col = 2;
N_row = ceil(N_z/N_col); 

figure
tiledlayout(N_row, N_col)
for i = 1:N_z
    
    z_i = z{i};
    [h_i, w_i] = size(z_i);
    if (h_i == N_test) && (w_i == N_test)
        x_i = T_a_test;
        y_i = RH_test;
    elseif (h_i == N_test) && (w_i == N_test-1)
        x_i = T_a_test_mid;
        y_i = RH_test(:,1:end-1);
    elseif (h_i == N_test-1) && (w_i == N_test)
        x_i = T_a_test(1:end-1, :);
        y_i = RH_test_mid;
    else
        error('ERROR: Unexpected result!')
    end
    
    nexttile(i)
    box on
    hold on
    area(x_M, y_M, 'LineStyle', 'none', 'FaceColor', color_grey)
    [C, h] = contour(x_i, y_i, z_i, 'LineStyle', '-', 'ShowText', 'on', 'EdgeColor', 'k', 'LineWidth', 1);
    hold off
    clabel(C, h, 'FontSize', 8, 'FontWeight', 'bold')
    
    % if contours do not extend low enough, add more
    min_h = min(h.TextList);
    frac_below_min_h = sum(z_i < min_h, 'all')/N_test^2;
    if frac_below_min_h > 0.3
       levels = min_h * 0.75 * [1, 1];
       if frac_below_min_h > 0.5
           levels = min_h * (0.25:0.25:0.5);
       end
       hold on
       [C, h] = contour(x_i, y_i, z_i, levels, 'LineStyle', '-', 'ShowText', 'on', 'EdgeColor', 'k', 'LineWidth', 1);
       hold off
       clabel(C, h, 'FontSize', 8, 'FontWeight', 'bold')
    end
    
    xlim([T_a_min, T_a_max])
    ylim([RH_min, RH_max])
    
    subtitle(z_title{i})
    xlabel('{\itT_a} [^\circC]')
    ylabel('RH')
    
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

% add letters
rel_alphab_y = 0.96;
rel_alphab_x = 0.04;
for i = 1:N_z
    nexttile(i)
    LETTER = ['(', char(96+i), ')'];
    x_axis_range = range(xlim);
    y_axis_range = range(ylim);
    x_axis_min = min(xlim);
    y_axis_min = min(ylim);
    text(x_axis_min + rel_alphab_x*x_axis_range, y_axis_min + rel_alphab_y*y_axis_range, ...
         LETTER, 'fontsize', 10, 'fontweight', 'bold', 'fontsize', 7, 'VerticalAlignment', 'top')
end

% change figure dimensions
set(gcf, 'position', [1500, -60, 600, 500])

% print figure
print(gcf, '-djpeg', '-r600', [Species_clust_subset, '_g_w_for_T_a_vs_RH_for_Prent.jpg'], '-painters', '-noui' )
saveas(gcf, [Species_clust_subset, '_g_w_for_T_a_vs_RH_for_Prent.fig'])

%% Figure 5 of g_w, g1, and responses of ln(g1) to both RH and T_a from GSO model without NSLs
% smooth g_w
disp('Smoothing g_w for GSO with constant Vcmax25')
f = fit(X, reshape(g_w_test_GSO_const_Vcmax25, N_test^2, 1), 'lowess', fitOptions);
g_w_test_GSO_const_Vcmax25_smooth = feval(f, T_a_test, RH_test);
g_w_test_GSO_const_Vcmax25_smooth(g_w_test_GSO_const_Vcmax25 == 0) = nan;

% check smoothing 
max_error = max(abs(g_w_test_GSO_const_Vcmax25_smooth - g_w_test_GSO_const_Vcmax25), [], 'all');
if max_error > 1e-3
    error('Error!')
end

% smooth g1
disp('Smoothing g1 for GSO with constant Vcmax25')
Y = reshape(g1_Med_test_GSO_const_Vcmax25, N_test^2, 1);
f = fit(X(Y > 0, :), Y(Y > 0), 'lowess', fitOptions);
g1_Med_test_GSO_const_Vcmax25_smooth = feval(f, T_a_test, RH_test);
g1_Med_test_GSO_const_Vcmax25_smooth(g_w_test_GSO_const_Vcmax25 == 0) = nan; 

% check smoothing 
max_error = max(abs(g1_Med_test_GSO_const_Vcmax25_smooth(g_w_test_GSO_const_Vcmax25 > 0) - g1_Med_test_GSO_const_Vcmax25(g_w_test_GSO_const_Vcmax25 > 0)), [], 'all');
if max_error > 1e-1
    error('Error!')
end

% smooth VPD_L
disp('Smoothing VPD_L for GSO with constant Vcmax25')
f = fit(X, reshape(VPD_L_test_GSO_const_Vcmax25, N_test^2, 1), 'lowess', fitOptions);
VPD_L_test_GSO_const_Vcmax25_smooth = feval(f, T_a_test, RH_test);

% check smoothing 
max_error = max(abs(VPD_L_test_GSO_const_Vcmax25_smooth - VPD_L_test_GSO_const_Vcmax25), [], 'all');
if max_error > 1e-3
    error('Error!')
end

% smooth A_n
disp('Smoothing A_n for GSO with constant Vcmax25')
Y = reshape(A_n_test_GSO_const_Vcmax25, N_test^2, 1);
f = fit(X(Y > 0, :), Y(Y > 0), 'lowess', fitOptions);
A_n_test_GSO_const_Vcmax25_smooth = feval(f, T_a_test, RH_test);
A_n_test_GSO_const_Vcmax25_smooth(g_w_test_GSO_const_Vcmax25 == 0) = nan;

% check smoothing 
max_error = max(abs(A_n_test_GSO_const_Vcmax25_smooth(g_w_test_GSO_const_Vcmax25 > 0) - A_n_test_GSO_const_Vcmax25(g_w_test_GSO_const_Vcmax25 > 0)), [], 'all');
if max_error > 1e-3
    error('Error!')
end

% response to temperature
dlng1dT_a_GSO_const_Vcmax25 = diff(log(g1_Med_test_GSO_const_Vcmax25_smooth),1,2)./diff(T_a_test,1,2);
dlng1dVPD_L_const_RH_GSO_const_Vcmax25 = diff(log(g1_Med_test_GSO_const_Vcmax25_smooth),1,2)./diff(VPD_L_test_GSO_const_Vcmax25_smooth,1,2);

% response to RH
dlng1dRH_GSO_const_Vcmax25 = diff(log(g1_Med_test_GSO_const_Vcmax25_smooth),1,1)./diff(RH_test,1,1);
dlng1dVPD_L_const_T_a_GSO_const_Vcmax25 = -diff(log(g1_Med_test_GSO_const_Vcmax25_smooth),1,1)./diff(VPD_L_test_GSO_const_Vcmax25_smooth,1,1);

% contour for zero g_w
M = contourc(T_a_test(1,:), RH_test(:,1), g_w_test_GSO_const_Vcmax25, 1e-4*[1, 1]);
x_M = M(1, 2:end);
y_M = M(2, 2:end);
x_M = [x_M, T_a_max];
y_M = [y_M, RH_max];

% plot
z = {g_w_test_GSO_const_Vcmax25_smooth, ...
     g1_Med_test_GSO_const_Vcmax25_smooth, ...
     dlng1dT_a_GSO_const_Vcmax25, ...
     dlng1dRH_GSO_const_Vcmax25, ...
     dlng1dVPD_L_const_RH_GSO_const_Vcmax25, ...
     dlng1dVPD_L_const_T_a_GSO_const_Vcmax25};
z_title = {'{\itg_w} [mol\cdotm^{-2}\cdots^{-1}]', ...
           '{\itg}_1 [kPa^{0.5}]', ...
           'Effect of {\itT_a} on ln({\itg}_1) [^{\circ}C^{-1}]', ...
           'Effect of RH on ln({\itg}_1)', ...
           'Effect of {\itT_a} on ln({\itg}_1) [kPa^{-1}]', ...
           'Effect of RH on ln({\itg}_1) [kPa^{-1}]'};
N_z = length(z);

N_col = 2;
N_row = ceil(N_z/N_col); 

figure
tiledlayout(N_row, N_col)
for i = 1:N_z
    
    z_i = z{i};
    [h_i, w_i] = size(z_i);
    if (h_i == N_test) && (w_i == N_test)
        x_i = T_a_test;
        y_i = RH_test;
    elseif (h_i == N_test) && (w_i == N_test-1)
        x_i = T_a_test_mid;
        y_i = RH_test(:,1:end-1);
    elseif (h_i == N_test-1) && (w_i == N_test)
        x_i = T_a_test(1:end-1, :);
        y_i = RH_test_mid;
    else
        error('ERROR: Unexpected result!')
    end
    
    nexttile(i)
    box on
    hold on
    area(x_M, y_M, 'LineStyle', 'none', 'FaceColor', color_grey)
    [C, h] = contour(x_i, y_i, z_i, 'LineStyle', '-', 'ShowText', 'on', 'EdgeColor', 'k', 'LineWidth', 1);
    hold off
    clabel(C, h, 'FontSize', 8, 'FontWeight', 'bold')
    
    % if contours do not extend low enough, add more
    min_h = min(h.TextList);
    frac_below_min_h = sum(z_i < min_h, 'all')/N_test^2;
    if frac_below_min_h > 0.3
       levels = min_h * 0.75 * [1, 1];
       if frac_below_min_h > 0.5
           levels = min_h * (0.25:0.25:0.5);
       end
       hold on
       [C, h] = contour(x_i, y_i, z_i, levels, 'LineStyle', '-', 'ShowText', 'on', 'EdgeColor', 'k', 'LineWidth', 1);
       hold off
       clabel(C, h, 'FontSize', 8, 'FontWeight', 'bold')
    end
    
    xlim([T_a_min, T_a_max])
    ylim([RH_min, RH_max])
    
    subtitle(z_title{i})
    xlabel('{\itT_a} [^\circC]')
    ylabel('RH')
    
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

% add letters
rel_alphab_y = 0.96;
rel_alphab_x = 0.04;
for i = 1:N_z
    nexttile(i)
    LETTER = ['(', char(96+i), ')'];
    x_axis_range = range(xlim);
    y_axis_range = range(ylim);
    x_axis_min = min(xlim);
    y_axis_min = min(ylim);
    text(x_axis_min + rel_alphab_x*x_axis_range, y_axis_min + rel_alphab_y*y_axis_range, ...
         LETTER, 'fontsize', 10, 'fontweight', 'bold', 'fontsize', 7, 'VerticalAlignment', 'top')
end

% change figure dimensions
set(gcf, 'position', [1500, -60, 600, 500])

% print figure
print(gcf, '-djpeg', '-r600', [Species_clust_subset, '_g_w_for_T_a_vs_RH_for_GSO_without_NSL.jpg'], '-painters', '-noui' )
saveas(gcf, [Species_clust_subset, '_g_w_for_T_a_vs_RH_for_GSO_without_NSL.fig'])

%% Figure 6 of Lin et al.'s (2018) apparent m metric
% Effect of temperature
Lin_m_test_const_RH_GSO = diff(log(A_n_test_smooth),1,2)./diff(log(VPD_L_test_smooth),1,2) - diff(log(g_w_test_GSO_smooth),1,2)./diff(log(VPD_L_test_smooth),1,2);
Lin_m_test_const_RH_Med = diff(log(A_n_test_Med_smooth),1,2)./diff(log(VPD_L_test_Med_smooth),1,2) - diff(log(g_w_test_Med_smooth),1,2)./diff(log(VPD_L_test_Med_smooth),1,2);
Lin_m_test_const_RH_Prent = diff(log(A_n_test_Prent_smooth),1,2)./diff(log(VPD_L_test_Prent_smooth),1,2) - diff(log(g_w_test_Prent_smooth),1,2)./diff(log(VPD_L_test_Prent_smooth),1,2);
Lin_m_test_const_RH_GSO_const_Vcmax25 = diff(log(A_n_test_GSO_const_Vcmax25_smooth),1,2)./diff(log(VPD_L_test_GSO_const_Vcmax25_smooth),1,2) - diff(log(g_w_test_GSO_const_Vcmax25_smooth),1,2)./diff(log(VPD_L_test_GSO_const_Vcmax25_smooth),1,2);

% Effect of RH
Lin_m_test_const_T_a_GSO = diff(log(A_n_test_smooth),1,1)./diff(log(VPD_L_test_smooth),1,1) - diff(log(g_w_test_GSO_smooth),1,1)./diff(log(VPD_L_test_smooth),1,1);
Lin_m_test_const_T_a_Med = diff(log(A_n_test_Med_smooth),1,1)./diff(log(VPD_L_test_Med_smooth),1,1) - diff(log(g_w_test_Med_smooth),1,1)./diff(log(VPD_L_test_Med_smooth),1,1);
Lin_m_test_const_T_a_Prent = diff(log(A_n_test_Prent_smooth),1,1)./diff(log(VPD_L_test_Prent_smooth),1,1) - diff(log(g_w_test_Prent_smooth),1,1)./diff(log(VPD_L_test_Prent_smooth),1,1);
Lin_m_test_const_T_a_GSO_const_Vcmax25 = diff(log(A_n_test_GSO_const_Vcmax25_smooth),1,1)./diff(log(VPD_L_test_GSO_const_Vcmax25_smooth),1,1) - diff(log(g_w_test_GSO_const_Vcmax25_smooth),1,1)./diff(log(VPD_L_test_GSO_const_Vcmax25_smooth),1,1);

% plot
z = {Lin_m_test_const_RH_GSO, Lin_m_test_const_T_a_GSO, ...
     Lin_m_test_const_RH_GSO_const_Vcmax25, Lin_m_test_const_T_a_GSO_const_Vcmax25, ...
     Lin_m_test_const_RH_Med, Lin_m_test_const_T_a_Med, ...
     Lin_m_test_const_RH_Prent, Lin_m_test_const_T_a_Prent};
z_title = {['Lin et al.''s (2018) VPD exponent ({\itm}) due', newline, ...
            'to {\itT_a} changes predicted by GSO model'], ...
           ['Lin et al.''s (2018) VPD exponent ({\itm}) due', newline, ...
            'to RH changes predicted by GSO model'], ...
            ['Lin et al.''s (2018) VPD exponent ({\itm}) due to', newline, ...
            '{\itT_a} changes predicted by GSO model without NSLs'], ...
           ['Lin et al.''s (2018) VPD exponent ({\itm}) due to', newline, ...
            'RH changes predicted by GSO model without NSLs'], ...
           ['Lin et al.''s (2018) VPD exponent ({\itm}) due to', newline, ...
            '{\itT_a} changes predicted by Medlyn et al. (2011) model'], ...
           ['Lin et al.''s (2018) VPD exponent ({\itm}) due to', newline, ...
            'RH changes predicted by Medlyn et al. (2011) model'], ...
           ['Lin et al.''s (2018) VPD exponent ({\itm}) due to', newline, ...
            '{\itT_a} changes predicted by Prentice et al. (2014) model'], ...
           ['Lin et al.''s (2018) VPD exponent ({\itm}) due to', newline, ...
            'RH changes predicted by Prentice et al. (2014) model']};
z_g_w = {g_w_test_GSO, g_w_test_GSO, ...
         g_w_test_GSO_const_Vcmax25, g_w_test_GSO_const_Vcmax25, ...
         g_w_test_Med, g_w_test_Med, ...
         g_w_test_Prent, g_w_test_Prent};
N_z = length(z);

N_col = 2;
N_row = ceil(N_z/N_col); 

figure
tiledlayout(N_row, N_col)
for i = 1:N_z
    
    z_i = z{i};
    [h_i, w_i] = size(z_i);
    if (h_i == N_test) && (w_i == N_test)
        x_i = T_a_test;
        y_i = RH_test;
    elseif (h_i == N_test) && (w_i == N_test-1)
        x_i = T_a_test_mid;
        y_i = RH_test(:,1:end-1);
    elseif (h_i == N_test-1) && (w_i == N_test)
        x_i = T_a_test(1:end-1, :);
        y_i = RH_test_mid;
    else
        error('ERROR: Unexpected result!')
    end
    
    % contour for zero g_w
    M = contourc(T_a_test(1,:), RH_test(:,1), z_g_w{i}, 1e-4*[1, 1]);
    x_M = M(1, 2:end);
    y_M = M(2, 2:end);
    x_M = [x_M, T_a_max];
    y_M = [y_M, RH_max];
    
    levels_min = prctile(z_i, 5, 'all');
    levels_max = prctile(z_i, 95, 'all');
    z_i_ksd = z_i;
    z_i_ksd(z_i_ksd < levels_min) = nan;
    z_i_ksd(z_i_ksd > levels_max) = nan;
    [f,levels_f] = ksdensity(reshape(z_i_ksd, [], 1), 'Function', 'cdf');
    levels = interp1(f,levels_f, 0.05:0.3:0.95);
    levels_O_M = 10.^floor(log10(abs(levels)));
    if range(levels_O_M) == 0
        levels_O_M = levels_O_M/10;
    end
    levels = levels_O_M.*round(levels./levels_O_M);
    levels = unique(levels);
    
    if (levels_min < 0) && (levels_max > 0) && ~any(levels == 0)
        [~, ind_min] = min(abs(levels));
        levels(ind_min) = 0; 
    end
    
    if (i == 1) || (i == 3)
        levels = sort([levels, -2.5]);
    end
    
    nexttile(i)
    box on
    hold on
    area(x_M, y_M, 'LineStyle', 'none', 'FaceColor', color_grey)
    [C, h] = contour(x_i, y_i, z_i, levels, 'LineStyle', '-', 'ShowText', 'on', 'EdgeColor', 'k', 'LineWidth', 1);
    clabel(C, h, 'FontSize', 8, 'FontWeight', 'bold')
    hold off
    
    xlim([T_a_min, T_a_max])
    ylim([RH_min, RH_max])
    
    subtitle(z_title{i})
    xlabel('{\itT_a} [^\circC]')
    ylabel('RH')
    
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

% add letters
rel_alphab_y = 0.96;
rel_alphab_x = 0.04;
for i = 1:N_z
    nexttile(i)
    LETTER = ['(', char(96+i), ')'];
    x_axis_range = range(xlim);
    y_axis_range = range(ylim);
    x_axis_min = min(xlim);
    y_axis_min = min(ylim);
    text(x_axis_min + rel_alphab_x*x_axis_range, y_axis_min + rel_alphab_y*y_axis_range, ...
         LETTER, 'fontsize', 10, 'fontweight', 'bold', 'fontsize', 7, 'VerticalAlignment', 'top')
end

% change figure dimensions
set(gcf, 'position', [1500, -60, 600, 700])

% print figure
print(gcf, '-djpeg', '-r600', [Species_clust_subset, '_Lin_VPD_exponent_m.jpg'], '-painters', '-noui' )
saveas(gcf, [Species_clust_subset, '_Lin_VPD_exponent_m.fig'])

%% Figure 7 of Oren et al.'s (1999) m metric for stomatal sensitivity to VPD_L
% Effect of temperature
Oren_m_test_const_RH_GSO = diff(log(g_w_test_GSO_smooth),1,2)./diff(log(VPD_L_test_smooth),1,2) ./ (diff(log(g_w_test_GSO_smooth),1,2)./diff(log(log(VPD_L_test_smooth)),1,2) - 1);
Oren_m_test_const_RH_Med = diff(log(g_w_test_Med_smooth),1,2)./diff(log(VPD_L_test_Med_smooth),1,2) ./ (diff(log(g_w_test_Med_smooth),1,2)./diff(log(log(VPD_L_test_Med_smooth)),1,2) - 1);
Oren_m_test_const_RH_Prent = diff(log(g_w_test_Prent_smooth),1,2)./diff(log(VPD_L_test_Prent_smooth),1,2) ./ (diff(log(g_w_test_Prent_smooth),1,2)./diff(log(log(VPD_L_test_Prent_smooth)),1,2) - 1);
Oren_m_test_const_RH_GSO_const_Vcmax25 = diff(log(g_w_test_GSO_const_Vcmax25_smooth),1,2)./diff(log(VPD_L_test_GSO_const_Vcmax25_smooth),1,2) ./ (diff(log(g_w_test_GSO_const_Vcmax25_smooth),1,2)./diff(log(log(VPD_L_test_GSO_const_Vcmax25_smooth)),1,2) - 1);

% Effect of RH
Oren_m_test_const_T_a_GSO = diff(log(g_w_test_GSO_smooth),1,1)./diff(log(VPD_L_test_smooth),1,1) ./ (diff(log(g_w_test_GSO_smooth),1,1)./diff(log(log(VPD_L_test_smooth)),1,1) - 1);
Oren_m_test_const_T_a_Med = diff(log(g_w_test_Med_smooth),1,1)./diff(log(VPD_L_test_Med_smooth),1,1) ./ (diff(log(g_w_test_Med_smooth),1,1)./diff(log(log(VPD_L_test_Med_smooth)),1,1) - 1);
Oren_m_test_const_T_a_Prent = diff(log(g_w_test_Prent_smooth),1,1)./diff(log(VPD_L_test_Prent_smooth),1,1) ./ (diff(log(g_w_test_Prent_smooth),1,1)./diff(log(log(VPD_L_test_Prent_smooth)),1,1) - 1);
Oren_m_test_const_T_a_GSO_const_Vcmax25 = diff(log(g_w_test_GSO_const_Vcmax25_smooth),1,1)./diff(log(VPD_L_test_GSO_const_Vcmax25_smooth),1,1) ./ (diff(log(g_w_test_GSO_const_Vcmax25_smooth),1,1)./diff(log(log(VPD_L_test_GSO_const_Vcmax25_smooth)),1,1) - 1);

% plot
z = {Oren_m_test_const_RH_GSO, Oren_m_test_const_T_a_GSO, ...
     Oren_m_test_const_RH_GSO_const_Vcmax25, Oren_m_test_const_T_a_GSO_const_Vcmax25, ...
     Oren_m_test_const_RH_Med, Oren_m_test_const_T_a_Med, ...
     Oren_m_test_const_RH_Prent, Oren_m_test_const_T_a_Prent};
z_title = {['Oren et al.''s (1999) VPD sensitivity ({\itm}) due', newline, ...
            'to {\itT_a} changes predicted by GSO model'], ...
           ['Oren et al.''s (1999) VPD sensitivity ({\itm}) due', newline, ...
            'to RH changes predicted by GSO model'], ...
            ['Oren et al.''s (1999) VPD sensitivity ({\itm}) due to', newline, ...
            '{\itT_a} changes predicted by GSO model without NSLs'], ...
           ['Oren et al.''s (1999) VPD sensitivity ({\itm}) due to', newline, ...
            'RH changes predicted by GSO model without NSLs'], ...
           ['Oren et al.''s (1999) VPD sensitivity ({\itm}) due to', newline, ...
            '{\itT_a} changes predicted by Medlyn et al. (2011) model'], ...
           ['Oren et al.''s (1999) VPD sensitivity ({\itm}) due to', newline, ...
            'RH changes predicted by Medlyn et al. (2011) model'], ...
           ['Oren et al.''s (1999) VPD sensitivity ({\itm}) due to', newline, ...
            '{\itT_a} changes predicted by Prentice et al. (2014) model'], ...
           ['Oren et al.''s (1999) VPD sensitivity ({\itm}) due to', newline, ...
            'RH changes predicted by Prentice et al. (2014) model']};
z_g_w = {g_w_test_GSO, g_w_test_GSO, ...
         g_w_test_GSO_const_Vcmax25, g_w_test_GSO_const_Vcmax25, ...
         g_w_test_Med, g_w_test_Med, ...
         g_w_test_Prent, g_w_test_Prent};
N_z = length(z);

N_col = 2;
N_row = ceil(N_z/N_col); 

figure
tiledlayout(N_row, N_col)
for i = 1:N_z
    
    z_i = real(z{i});
    [h_i, w_i] = size(z_i);
    if (h_i == N_test) && (w_i == N_test)
        x_i = T_a_test;
        y_i = RH_test;
    elseif (h_i == N_test) && (w_i == N_test-1)
        x_i = T_a_test_mid;
        y_i = RH_test(:,1:end-1);
    elseif (h_i == N_test-1) && (w_i == N_test)
        x_i = T_a_test(1:end-1, :);
        y_i = RH_test_mid;
    else
        error('ERROR: Unexpected result!')
    end
    
    % contour for zero g_w
    M = contourc(T_a_test(1,:), RH_test(:,1), z_g_w{i}, 1e-4*[1, 1]);
    x_M = M(1, 2:end);
    y_M = M(2, 2:end);
    x_M = [x_M, T_a_max];
    y_M = [y_M, RH_max];
    
    levels_min = prctile(z_i, 5, 'all');
    levels_max = prctile(z_i, 95, 'all');
    z_i_ksd = z_i;
    z_i_ksd(z_i_ksd < levels_min) = nan;
    z_i_ksd(z_i_ksd > levels_max) = nan;
    [f,levels_f] = ksdensity(reshape(z_i_ksd, [], 1), 'Function', 'cdf');
    levels = interp1(f,levels_f, 0.1:0.2:0.9);
    levels_O_M = 10.^floor(log10(abs(levels)));
    if range(levels_O_M) == 0
        levels_O_M = levels_O_M/10;
    end
    levels = levels_O_M.*round(levels./levels_O_M);
    levels = unique(levels);
    
    if (levels_min < 0) && (levels_max > 0) && ~any(levels == 0)
        [~, ind_min] = min(abs(levels));
        levels(ind_min) = 0; 
    end
    
    nexttile(i)
    box on
    hold on
    area(x_M, y_M, 'LineStyle', 'none', 'FaceColor', color_grey)
    [C, h] = contour(x_i, y_i, z_i, levels, 'LineStyle', '-', 'ShowText', 'on', 'EdgeColor', 'k', 'LineWidth', 1);
    clabel(C, h, 'FontSize', 8, 'FontWeight', 'bold')
    hold off
    
    xlim([T_a_min, T_a_max])
    ylim([RH_min, RH_max])
    
    subtitle(z_title{i})
    xlabel('{\itT_a} [^\circC]')
    ylabel('RH')
    
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

% add letters
rel_alphab_y = 0.96;
rel_alphab_x = 0.04;
for i = 1:N_z
    nexttile(i)
    LETTER = ['(', char(96+i), ')'];
    x_axis_range = range(xlim);
    y_axis_range = range(ylim);
    x_axis_min = min(xlim);
    y_axis_min = min(ylim);
    text(x_axis_min + rel_alphab_x*x_axis_range, y_axis_min + rel_alphab_y*y_axis_range, ...
         LETTER, 'fontsize', 10, 'fontweight', 'bold', 'fontsize', 7, 'VerticalAlignment', 'top')
end

% change figure dimensions
set(gcf, 'position', [1500, -60, 600, 700])

% print figure
print(gcf, '-djpeg', '-r600', [Species_clust_subset, '_Oren_VPD_sensitivity_m.jpg'], '-painters', '-noui' )
saveas(gcf, [Species_clust_subset, '_Oren_VPD_sensitivity_m.fig'])

end
