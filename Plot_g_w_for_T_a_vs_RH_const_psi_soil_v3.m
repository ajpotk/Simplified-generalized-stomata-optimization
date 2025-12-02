function [] = Plot_g_w_for_T_a_vs_RH_const_psi_soil_v3(alpha_hat_L_best, gamma_L_best, K_ox_max_best, ...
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

%% Predict Generalized Stomatal Optimization Model

T_a_min = 0;
T_a_max = 50;
RH_min = 0.05;
RH_max = 0.95;
T_a_min_diurnal = 15;
T_a_max_diurnal = 35;
RH_max_diurnal = 0.75;

N_col = 1e2;
T_a_test = [15*ones(1, N_col); ...
            25*ones(1, N_col); ...
            35*ones(1, N_col); ...
            linspace(T_a_min, T_a_max, N_col); ...
            linspace(T_a_min, T_a_max, N_col); ...
            linspace(T_a_min, T_a_max, N_col); ...
            linspace(T_a_min_diurnal, T_a_max_diurnal, N_col); ...
            linspace(T_a_min_diurnal, T_a_max_diurnal, N_col); ...
            linspace(T_a_min_diurnal, T_a_max_diurnal, N_col)]; 
RH_test = [linspace(RH_min, RH_max, N_col); ...
           linspace(RH_min, RH_max, N_col); ...
           linspace(RH_min, RH_max, N_col); ...
           0.25*ones(1, N_col); ...
           0.50*ones(1, N_col); ...
           0.75*ones(1, N_col); ...
           RH_max_diurnal - 0.01*[0.5; 1; 2] .* (T_a_test(7:9, 1:N_col) - T_a_min_diurnal)];
[N_rows, ~] = size(T_a_test);


psi_soil = 0;

g_w_test_GSO = nan(N_rows, N_col);
VPD_L_test = nan(N_rows, N_col);
T_L_test = nan(N_rows, N_col);
PLC_test = nan(N_rows, N_col);
c_i_test = nan(N_rows, N_col);
Gamma_star_test = nan(N_rows, N_col);
Vcmax25_test = nan(N_rows, N_col);
A_n_test = nan(N_rows, N_col);


for m = 1:N_rows
    for j = 1:N_col

        disp(['GSO: m = ', num2str(m), ' out of ', num2str(N_rows), '; j = ', num2str(j), ' out of ', num2str(N_col)])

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

g_w_test_GSO(g_w_test_GSO == 0) = nan;

%% Predictions of other models
T_a_ref = 25;
RH_ref = 0.5;

% GSO predictions at reference conditions
T_a = T_a_ref;
RH = RH_ref;

[output] = Predict_Stomata_from_hydraulics(T_a, RH, psi_soil, R_abs, g_H_a, emiss_L, ...
                                           pi_ox_0_25C_func, RWC_S_L_TLP, K_ox_max, alpha_hat_L, sigma_L, ...
                                           Delta_S, Vcmax25_func, Rd25_Vcmax25_ratio, c_a, o_i, P_atm, ...
                                           k_soil_xylem_max_25, P50, Q10_k_soil_xylem);

g_w_GSO_ref = output.g_w;
VPD_L_ref = output.VPD_L;
T_L_ref = output.T_L; 
PLC_ref = output.PLC; 
c_i_ref = output.c_i;
Gamma_star_ref = output.Gamma_star;
Vcmax25_ref = output.Vcmax25;
A_n_ref = output.A_n; 

X_ref = c_i_ref/c_a;
g1_Med_ref = X_ref./(1-X_ref).*VPD_L_ref.^0.5;
Y_ref = (X_ref - Gamma_star_ref/c_a)./(1 - Gamma_star_ref/c_a);
g1_Prent_ref = Y_ref./(1-Y_ref).*VPD_L_ref.^0.5;

g_w_test_Med = nan(N_rows, N_col);
g1_Med_test_Med = nan(N_rows, N_col);
VPD_L_test_Med = nan(N_rows, N_col);
T_L_test_Med = nan(N_rows, N_col);
A_n_test_Med = nan(N_rows, N_col);
g_w_test_Prent = nan(N_rows, N_col);
g1_Med_test_Prent = nan(N_rows, N_col);
VPD_L_test_Prent = nan(N_rows, N_col);
T_L_test_Prent = nan(N_rows, N_col);
A_n_test_Prent = nan(N_rows, N_col);

for m = 1:N_rows
    for j = 1:N_col

        disp(['Other models: m = ', num2str(m), ' out of ', num2str(N_rows), '; j = ', num2str(j), ' out of ', num2str(N_col)])

        T_a = T_a_test(m,j);
        RH = RH_test(m,j);

        % Predictions from Medlyn model
        [output_Med] = Predict_Stomata_by_Medlyn(T_a, RH, R_abs, g_H_a, emiss_L, ...
                                                 g1_Med_ref, Vcmax25_ref, T_L_ref, T_L_opt, ...
                                                 Delta_S, Rd25_Vcmax25_ratio, c_a, o_i, P_atm);

        g_w_test_Med(m,j) = output_Med.g_w;
        g1_Med_test_Med(m,j) = output_Med.g1_Med;
        VPD_L_test_Med(m,j) = output_Med.VPD_L;
        T_L_test_Med(m,j) = output_Med.T_L;
        A_n_test_Med(m,j) = output_Med.A_n;

        % Predictions from Prentice model
        [output_Prent] = Predict_Stomata_by_Prentice(T_a, RH, R_abs, g_H_a, emiss_L, ...
                                                     g1_Prent_ref, Vcmax25_ref, T_L_ref, T_L_opt, ...
                                                     Delta_S, Rd25_Vcmax25_ratio, c_a, o_i, P_atm);

        g_w_test_Prent(m,j) = output_Prent.g_w;
        g1_Med_test_Prent(m,j) = output_Prent.g1_Med;
        VPD_L_test_Prent(m,j) = output_Prent.VPD_L;
        T_L_test_Prent(m,j) = output_Prent.T_L;
        A_n_test_Prent(m,j) = output_Prent.A_n;
        
    end

end

%% Figure 1 of stomatal responses to VPD
% colors
colors = [[102, 102, 255;...
          124, 203, 161; ...
          240, 116, 110; ...
          253, 222, 156; ...
          002, 144, 153; ...
          220, 057, 120; ...
          006, 082, 117]/255; ...
          0.9, 0.7, 0.1; ...
          0.7, 0.7, 0.7];
colors_1 = colors(6,:); %user-specified
colors_2 = colors(1,:); %user-specified
colors_3 = colors(8,:); %user-specified
colors_4 = colors(2,:); %user-specified
colors = [colors_2; colors_1; colors_3; ...
          colors_3; colors_1; colors_2; ...
          colors_2; colors_1; colors_3];
color_grey = 0.70*[1, 1, 1];

figure
tiledlayout(1, 3, 'TileSpacing', 'tight')

nexttile(1)
hold on
for i = 1:3
    plot(VPD_L_test_Med(i, :), g_w_test_Med(i, :), 'LineWidth', 1, 'Color', [color_grey, 0.5])
    plot(VPD_L_test_Prent(i, :), g_w_test_Prent(i, :), '--', 'LineWidth', 1, 'Color', [color_grey, 0.5])
end
j = 0;
for i = 1:3
    j = j + 1;
    h(j) = plot(VPD_L_test(i, :), g_w_test_GSO(i, :), 'LineWidth', 2.5, 'Color', colors(i,:), 'DisplayName', ['{\itT_a} = ', num2str(T_a_test(i,1)), '^{\circ}C']);
end
hold off
legend(h(1:3), 'Location', 'NE', 'FontSize', 7)
title(['(a) Responses to RH changes', newline], 'FontSize', 8)

nexttile(2)
hold on
for i = 4:6
    plot(VPD_L_test_Med(i, :), g_w_test_Med(i, :), 'LineWidth', 1, 'Color', [color_grey, 0.5])
    plot(VPD_L_test_Prent(i, :), g_w_test_Prent(i, :), '--', 'LineWidth', 1, 'Color', [color_grey, 0.5])
end
j = 0;
for i = 4:6
    j = j + 1;
    h(j) = plot(VPD_L_test(i, :), g_w_test_GSO(i, :), 'LineWidth', 2.5, 'Color', colors(i,:), 'DisplayName', ['RH = ', num2str(RH_test(i,1))]);
end
hold off
legend(h(1:3), 'Location', 'NE', 'FontSize', 7)
title(['(b) Responses to air temperature changes', newline], 'FontSize', 8)

nexttile(3)
hold on
for i = 7:9
    plot(VPD_L_test_Med(i, :), g_w_test_Med(i, :), 'LineWidth', 1, 'Color', [color_grey, 0.5])
    plot(VPD_L_test_Prent(i, :), g_w_test_Prent(i, :), '--', 'LineWidth', 1, 'Color', [color_grey, 0.5])
end
j = 0;
for i = 7:9
    j = j + 1;
    h(j) = plot(VPD_L_test(i, :), g_w_test_GSO(i, :), 'LineWidth', 2.5, 'Color', colors(i,:), 'DisplayName', ['{\itd}RH/{\itdT_a} = ', num2str(mean(diff(RH_test(i,:)))/mean(diff(T_a_test(i,:)))), ' (^{\circ}C)^{-1}']);
end
hold off
legend(h(1:3), 'Location', 'NE', 'FontSize', 7)
title(['(c) Responses to simultaneous RH', newline, 'and temperature changes'], 'FontSize', 8)

for i = 1:3
    
    nexttile(i)
    ax = gca;
    ax.FontSize = 8;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 8;
    set(ax, 'Layer', 'top')
    
    xlabel('Vapor pressure deficit, {\itD_L} [kPa]')
    if i == 1
        ylabel(['Stomatal conductance, {\itg_w}', newline, '[mol\cdotm^{-2}\cdots^{-1}]'])
    end
    
    xlim([0, 8])
    ylim([0, 0.08])
     
end

% change figure dimensions
set(gcf, 'position', [1500, -60, 750, 275])

% print figure
print(gcf, '-djpeg', '-r600', [Species_clust_subset, '_g_w_vs_VPD.jpg'], '-painters', '-noui' )

%% Figure 2 A_n vs T_L

A_n_test(A_n_test == 0) = nan;
A_n_test_Med(A_n_test_Med == 0) = nan;
A_n_test_Prent(A_n_test_Prent == 0) = nan;

figure
tiledlayout(1, 3, 'TileSpacing', 'tight')

nexttile(1)
hold on
for i = 1:3
    plot(T_L_test_Med(i, :), 1e6*A_n_test_Med(i, :), 'LineWidth', 1, 'Color', [color_grey, 0.5])
    plot(T_L_test_Prent(i, :), 1e6*A_n_test_Prent(i, :), '--', 'LineWidth', 1, 'Color', [color_grey, 0.5])
end
j = 0;
for i = 1:3
    j = j + 1;
    h(j) = plot(T_L_test(i, :), 1e6*A_n_test(i, :), 'LineWidth', 2.5, 'Color', colors(i,:), 'DisplayName', ['{\itT_a} = ', num2str(T_a_test(i,1)), '^{\circ}C']);
end
hold off
legend(h(1:3), 'Location', 'NE', 'FontSize', 7)
title(['(a) Responses to RH changes', newline], 'FontSize', 8)

nexttile(2)
hold on
j = 0;
A_n_opt_Med = nan(1,3);
T_L_opt_Med = nan(1,3);
A_n_opt_Prent = nan(1,3);
T_L_opt_Prent = nan(1,3);
for i = 4:6
    j = j + 1;
    [A_n_opt_Med_j, ind_opt] = max(A_n_test_Med(i, :));
    T_L_opt_Med_j = T_L_test_Med(i, ind_opt);
    [A_n_opt_Prent_j, ind_opt] = max(A_n_test_Prent(i, :));
    T_L_opt_Prent_j = T_L_test_Prent(i, ind_opt);
    plot(T_L_test_Med(i, :), 1e6*A_n_test_Med(i, :), 'LineWidth', 1, 'Color', [color_grey, 0.5])
    plot(T_L_test_Prent(i, :), 1e6*A_n_test_Prent(i, :), '--', 'LineWidth', 1, 'Color', [color_grey, 0.5])
    A_n_opt_Med(j) = A_n_opt_Med_j;
    T_L_opt_Med(j) = T_L_opt_Med_j;
    A_n_opt_Prent(j) = A_n_opt_Prent_j;
    T_L_opt_Prent(j) = T_L_opt_Prent_j;
end
y = [0, 8];
p_Med = polyfit(1e6*A_n_opt_Med, T_L_opt_Med, 1);
x_Med = p_Med(1)*y + p_Med(2);
plot(x_Med, y, 'LineWidth', 1, 'Color', [0, 0, 0, 0.5])
p_Prent = polyfit(1e6*A_n_opt_Prent, T_L_opt_Prent, 1);
x_Prent = p_Prent(1)*y + p_Prent(2);
plot(x_Prent, y, '--', 'LineWidth', 1, 'Color', [0, 0, 0, 0.5])
scatter(T_L_opt_Med, 1e6*A_n_opt_Med, 26, 'MarkerEdgeColor', color_grey, 'MarkerFaceColor', color_grey)
scatter(T_L_opt_Prent, 1e6*A_n_opt_Prent, 20, 'MarkerEdgeColor', color_grey, 'LineWidth', 1.5)
j = 0;
A_n_opt = nan(1,3);
T_L_opt = nan(1,3);
for i = 4:6
    j = j + 1;
    [A_n_opt_j, ind_opt] = max(A_n_test(i, :));
    T_L_opt_j = T_L_test(i, ind_opt);
    h(j) = plot(T_L_test(i, :), 1e6*A_n_test(i, :), 'LineWidth', 2.5, 'Color', colors(i,:), 'DisplayName', ['RH = ', num2str(RH_test(i,1))]);
    A_n_opt(j) = A_n_opt_j;
    T_L_opt(j) = T_L_opt_j;
end
p_GSO = polyfit(1e6*A_n_opt, T_L_opt, 1);
x_GSO = p_GSO(1)*y + p_GSO(2);
plot(x_GSO, y, 'LineWidth', 1, 'Color', [0, 0 0])
j = 0;
for i = 4:6
   j = j + 1;
   scatter(T_L_opt(j), 1e6*A_n_opt(j), 26, 'MarkerEdgeColor', colors(i,:), 'MarkerFaceColor', colors(i,:)) 
end
hold off
legend(h(1:3), 'Location', 'NE', 'FontSize', 7)
title(['(b) Responses to air temperature changes', newline], 'FontSize', 8)

nexttile(3)
hold on
j = 0;
A_n_opt_Med = nan(1,3);
T_L_opt_Med = nan(1,3);
A_n_opt_Prent = nan(1,3);
T_L_opt_Prent = nan(1,3);
for i = 7:9
    j = j + 1;
    [A_n_opt_Med_j, ind_opt] = max(A_n_test_Med(i, :));
    T_L_opt_Med_j = T_L_test_Med(i, ind_opt);
    [A_n_opt_Prent_j, ind_opt] = max(A_n_test_Prent(i, :));
    T_L_opt_Prent_j = T_L_test_Prent(i, ind_opt);
    plot(T_L_test_Med(i, :), 1e6*A_n_test_Med(i, :), 'LineWidth', 1, 'Color', [color_grey, 0.5])
    plot(T_L_test_Prent(i, :), 1e6*A_n_test_Prent(i, :), '--', 'LineWidth', 1, 'Color', [color_grey, 0.5])
    A_n_opt_Med(j) = A_n_opt_Med_j;
    T_L_opt_Med(j) = T_L_opt_Med_j;
    A_n_opt_Prent(j) = A_n_opt_Prent_j;
    T_L_opt_Prent(j) = T_L_opt_Prent_j;
end
y = [0, 8];
p_Med = polyfit(1e6*A_n_opt_Med, T_L_opt_Med, 1);
x_Med = p_Med(1)*y + p_Med(2);
plot(x_Med, y, 'LineWidth', 1, 'Color', [0, 0, 0, 0.5])
p_Prent = polyfit(1e6*A_n_opt_Prent, T_L_opt_Prent, 1);
x_Prent = p_Prent(1)*y + p_Prent(2);
plot(x_Prent, y, '--', 'LineWidth', 1, 'Color', [0, 0, 0, 0.5])
scatter(T_L_opt_Med, 1e6*A_n_opt_Med, 26, 'MarkerEdgeColor', color_grey, 'MarkerFaceColor', color_grey)
scatter(T_L_opt_Prent, 1e6*A_n_opt_Prent, 20, 'MarkerEdgeColor', color_grey, 'LineWidth', 1.5)
j = 0;
A_n_opt = nan(1,3);
T_L_opt = nan(1,3);
for i = 7:9
    j = j + 1;
    [A_n_opt_j, ind_opt] = max(A_n_test(i, :));
    T_L_opt_j = T_L_test(i, ind_opt);
    h(j) = plot(T_L_test(i, :), 1e6*A_n_test(i, :), 'LineWidth', 2.5, 'Color', colors(i,:), 'DisplayName', ['{\itd}RH/{\itdT_a} = ', num2str(mean(diff(RH_test(i,:)))/mean(diff(T_a_test(i,:)))), ' (^{\circ}C)^{-1}']);
    A_n_opt(j) = A_n_opt_j;
    T_L_opt(j) = T_L_opt_j;
end
p_GSO = polyfit(1e6*A_n_opt, T_L_opt, 1);
x_GSO = p_GSO(1)*y + p_GSO(2);
plot(x_GSO, y, 'LineWidth', 1, 'Color', [0, 0 0])
j = 0;
for i = 7:9
   j = j + 1;
   scatter(T_L_opt(j), 1e6*A_n_opt(j), 26, 'MarkerEdgeColor', colors(i,:), 'MarkerFaceColor', colors(i,:)) 
end
hold off
legend(h(1:3), 'Location', 'NE', 'FontSize', 7)
title(['(c) Responses to simultaneous RH', newline, 'and temperature changes'], 'FontSize', 8)

for i = 1:3
    
    nexttile(i)
    ax = gca;
    ax.FontSize = 8;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 8;
    set(ax, 'Layer', 'top')
    
    xlabel('Leaf temperature, {\itT_L} [^{\circ}C]')
    if i == 1
        ylabel(['Net carbon assimilation, {\itA_n}', newline, '[\mumol\cdotm^{-2}\cdots^{-1}]'])
    end
    
     xlim([0, 40])
     ylim([0, 8])
     
end

% change figure dimensions
set(gcf, 'position', [1500, -60, 750, 275])

% print figure
print(gcf, '-djpeg', '-r600', [Species_clust_subset, '_A_n_vs_T_L.jpg'], '-painters', '-noui' )


%% Figure 3 Medlyn-style plots

figure
tiledlayout(1, 3, 'TileSpacing', 'tight')

nexttile(1)
hold on
for i = 1:3
    plot(A_n_test_Med(i, :)./VPD_L_test_Med(i, :).^0.5/c_a, g_w_test_Med(i, :), 'LineWidth', 1, 'Color', [color_grey, 0.5])
    plot(A_n_test_Prent(i, :)./VPD_L_test_Prent(i, :).^0.5/c_a, g_w_test_Prent(i, :), '--', 'LineWidth', 1, 'Color', [color_grey, 0.5])
end
j = 0;
for i = 1:3
    j = j + 1;
    h(j) = plot(A_n_test(i, :)./VPD_L_test(i, :).^0.5/c_a, g_w_test_GSO(i, :), 'LineWidth', 2.5, 'Color', colors(i,:), 'DisplayName', ['{\itT_a} = ', num2str(T_a_test(i,1)), '^{\circ}C']);
end
hold off
legend(h(1:3), 'Location', 'NE', 'FontSize', 7)
title(['(a) Responses to RH changes', newline], 'FontSize', 8)

nexttile(2)
hold on
for i = 4:6
    plot(A_n_test_Med(i, :)./VPD_L_test_Med(i, :).^0.5/c_a, g_w_test_Med(i, :), 'LineWidth', 1, 'Color', [color_grey, 0.5])
    plot(A_n_test_Prent(i, :)./VPD_L_test_Prent(i, :).^0.5/c_a, g_w_test_Prent(i, :), '--', 'LineWidth', 1, 'Color', [color_grey, 0.5])
end
j = 0;
for i = 4:6
    j = j + 1;
    h(j) = plot(A_n_test(i, :)./VPD_L_test(i, :).^0.5/c_a, g_w_test_GSO(i, :), 'LineWidth', 2.5, 'Color', colors(i,:), 'DisplayName', ['RH = ', num2str(RH_test(i,1))]);
end
hold off
legend(h(1:3), 'Location', 'NE', 'FontSize', 7)
title(['(b) Responses to air temperature changes', newline], 'FontSize', 8)

nexttile(3)
hold on
for i = 7:9
    plot(A_n_test_Med(i, :)./VPD_L_test_Med(i, :).^0.5/c_a, g_w_test_Med(i, :), 'LineWidth', 1, 'Color', [color_grey, 0.5])
    plot(A_n_test_Prent(i, :)./VPD_L_test_Prent(i, :).^0.5/c_a, g_w_test_Prent(i, :), '--', 'LineWidth', 1, 'Color', [color_grey, 0.5])
end
j = 0;
for i = 7:9
    j = j + 1;
    h(j) = plot(A_n_test(i, :)./VPD_L_test(i, :).^0.5/c_a, g_w_test_GSO(i, :), 'LineWidth', 2.5, 'Color', colors(i,:), 'DisplayName', ['{\itd}RH/{\itdT_a} = ', num2str(mean(diff(RH_test(i,:)))/mean(diff(T_a_test(i,:)))), ' (^{\circ}C)^{-1}']);
end
hold off
legend(h(1:3), 'Location', 'NE', 'FontSize', 7)
title(['(c) Responses to simultaneous RH', newline, 'and temperature changes'], 'FontSize', 8)

for i = 1:3
    
    nexttile(i)
    ax = gca;
    ax.FontSize = 8;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 8;
    set(ax, 'Layer', 'top')
    
    xlabel(['{\itA_n}\cdot{\itc_a}^{-1}\cdot{\itD_L}^{-0.5}', newline, '[mol\cdotm^{-2}\cdots^{-1}\cdotkPa^{-0.5}]'])
    if i == 1
        ylabel(['Stomatal conductance, {\itg_w}', newline, '[mol\cdotm^{-2}\cdots^{-1}]'])
    end
    
    xlim([0, 0.025])
    xticks(0:0.005:0.025)
    ylim([0, 0.12])
     
end

% change figure dimensions
set(gcf, 'position', [1500, -60, 750, 300])

% print figure
print(gcf, '-djpeg', '-r600', [Species_clust_subset, '_g_w_vs_A_n_divided_by_root_VPD.jpg'], '-painters', '-noui' )


end
