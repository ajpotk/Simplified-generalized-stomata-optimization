function [] = Plot_g_w_for_T_a_vs_RH_const_psi_soil_v1(alpha_hat_L_best, gamma_L_best, K_ox_max_best, ...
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

%% Predict Generalized Stomatal Optimization Model and other models

% air temperature and RH
N_test = 3e1;
T_a_min = 0;
T_a_max = 50;
T_a_test = linspace(T_a_min, T_a_max, N_test);
RH_min = 0.05;
RH_max = 0.95;
RH_test = linspace(RH_min, RH_max, N_test);
[T_a_test, RH_test] = meshgrid(T_a_test, RH_test);
T_a_ref = 25;
RH_ref = 0.5;

% soil water potential
psi_soil_test = [0, -0.5, -1];
N_tile = length(psi_soil_test);
g_w_test_GSO_all = cell(1, N_tile);
VPD_L_test_all = cell(1, N_tile);
T_L_test_all = cell(1, N_tile);
PLC_test_all = cell(1, N_tile);
c_i_test_all = cell(1, N_tile);
Gamma_star_test_all = cell(1, N_tile);
Vcmax25_test_all = cell(1, N_tile);
g1_Med_test_GSO_all = cell(1, N_tile);
g_w_test_Med_all = cell(1, N_tile);
g1_Med_test_Med_all = cell(1, N_tile);
g_w_test_Prent_all = cell(1, N_tile);
g1_Med_test_Prent_all = cell(1, N_tile);
g_w_test_Sper_all = cell(1, N_tile);
g1_Med_test_Sper_all = cell(1, N_tile);
g_w_test_GSO_const_Vcmax25_all = cell(1, N_tile);
g1_Med_test_GSO_const_Vcmax25_all = cell(1, N_tile);

for n = 1:N_tile
    
    g_w_test_GSO = nan(N_test, N_test);
    VPD_L_test = nan(N_test, N_test);
    T_L_test = nan(N_test, N_test);
    PLC_test = nan(N_test, N_test);
    c_i_test = nan(N_test, N_test);
    Gamma_star_test = nan(N_test, N_test);
    Vcmax25_test = nan(N_test, N_test);
    
    % soil water potential
    psi_soil = psi_soil_test(n); 
    
    for m = 1:N_test
        for j = 1:N_test

            disp(['GSO: n = ', num2str(n), ' out of ', num2str(N_tile), '; m = ', num2str(m), ' out of ', num2str(N_test), '; j = ', num2str(j), ' out of ', num2str(N_test)])
            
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
            
        end

    end
    
    % Predictions from Generalized Stomatal Optimization model
    g_w_test_GSO_all{n} = g_w_test_GSO;
    VPD_L_test_all{n} = VPD_L_test;
    T_L_test_all{n} = T_L_test;
    PLC_test_all{n} = PLC_test;
    c_i_test_all{n} = c_i_test;
    Gamma_star_test_all{n} = Gamma_star_test;
    Vcmax25_test_all{n} = Vcmax25_test;
    
    % reference gas exchange (at 25C T_a & 0.5 RH) to parameterize Medlyn and Prentice models
    T_L_ref = interp2(T_a_test, RH_test, T_L_test, T_a_ref, RH_ref);
    Vcmax25_ref = interp2(T_a_test, RH_test, Vcmax25_test, T_a_ref, RH_ref);
    Vcmax25_ref_func = @(pi_ox) Vcmax25_ref*ones(size(pi_ox));
    X_test = c_i_test/c_a;
    g1_Med_test_GSO = X_test./(1-X_test).*VPD_L_test.^0.5;
    g1_Med_test_GSO_all{n} = g1_Med_test_GSO;
    g1_Med_ref = interp2(T_a_test, RH_test, g1_Med_test_GSO, T_a_ref, RH_ref);
    Y_test = (X_test - Gamma_star_test/c_a)./(1 - Gamma_star_test/c_a);
    g1_Prent_test = Y_test./(1-Y_test).*VPD_L_test.^0.5;
    g1_Prent_ref = interp2(T_a_test, RH_test, g1_Prent_test, T_a_ref, RH_ref);
    
    g_w_test_Med = nan(N_test, N_test);
    g1_Med_test_Med = nan(N_test, N_test);
    g_w_test_Prent = nan(N_test, N_test);
    g1_Med_test_Prent = nan(N_test, N_test);
    g_w_test_Sper = nan(N_test, N_test);
    g1_Med_test_Sper = nan(N_test, N_test);
    g_w_test_GSO_const_Vcmax25 = nan(N_test, N_test);
    g1_Med_test_GSO_const_Vcmax25 = nan(N_test, N_test);
    
    for m = 1:N_test
        for j = 1:N_test

            disp(['Other models: n = ', num2str(n), ' out of ', num2str(N_tile), '; m = ', num2str(m), ' out of ', num2str(N_test), '; j = ', num2str(j), ' out of ', num2str(N_test)])
            
            T_a = T_a_test(m,j);
            RH = RH_test(m,j);
            
            % Predictions from Medlyn model
            [output_Med] = Predict_Stomata_by_Medlyn(T_a, RH, R_abs, g_H_a, emiss_L, ...
                                                     g1_Med_ref, Vcmax25_ref, T_L_ref, T_L_opt, ...
                                                     Delta_S, Rd25_Vcmax25_ratio, c_a, o_i, P_atm);
            
            g_w_test_Med(m,j) = output_Med.g_w;
            g1_Med_test_Med(m,j) = output_Med.g1_Med;
            
            % Predictions from Prentice model
            [output_Prent] = Predict_Stomata_by_Prentice(T_a, RH, R_abs, g_H_a, emiss_L, ...
                                                         g1_Prent_ref, Vcmax25_ref, T_L_ref, T_L_opt, ...
                                                         Delta_S, Rd25_Vcmax25_ratio, c_a, o_i, P_atm);
                                                     
            g_w_test_Prent(m,j) = output_Prent.g_w;
            g1_Med_test_Prent(m,j) = output_Prent.g1_Med;
            
            % Predictions from Sperry model
            [output_Sper] = Predict_Stomata_by_Sperry(T_a, RH, psi_soil, R_abs, g_H_a, emiss_L, ...
                                                      Delta_S, Vcmax25_ref, Rd25_Vcmax25_ratio, c_a, o_i, P_atm, ...
                                                      k_soil_xylem_max_25, P50, Q10_k_soil_xylem);
            
            g_w_test_Sper(m,j) = output_Sper.g_w;
            g1_Med_test_Sper(m,j) = output_Sper.g1_Med;
            
            % Predictions from GSO with Vcmax25 with leaf conditions, although variable among soil water availability
            [output_GSO_const_Vcmax25] = Predict_Stomata_from_hydraulics(T_a, RH, psi_soil, R_abs, g_H_a, emiss_L, ...
                                                       pi_ox_0_25C_func, RWC_S_L_TLP, K_ox_max, alpha_hat_L, sigma_L, ...
                                                       Delta_S, Vcmax25_ref_func, Rd25_Vcmax25_ratio, c_a, o_i, P_atm, ...
                                                       k_soil_xylem_max_25, P50, Q10_k_soil_xylem);
            
            g_w_test_GSO_const_Vcmax25(m,j) = output_GSO_const_Vcmax25.g_w;
            g1_Med_test_GSO_const_Vcmax25(m,j) = output_GSO_const_Vcmax25.g1_Med;
            
        end

    end
    
    % Predictions from other models
    g_w_test_Med_all{n} = g_w_test_Med;
    g1_Med_test_Med_all{n} = g1_Med_test_Med;
    g_w_test_Prent_all{n} = g_w_test_Prent;
    g1_Med_test_Prent_all{n} = g1_Med_test_Prent;
    g_w_test_Sper_all{n} = g_w_test_Sper;
    g1_Med_test_Sper_all{n} = g1_Med_test_Sper;
    g_w_test_GSO_const_Vcmax25_all{n} =  g_w_test_GSO_const_Vcmax25;
	g1_Med_test_GSO_const_Vcmax25_all{n} =  g1_Med_test_GSO_const_Vcmax25;
    
end

% % % VPD_L_max = max(cell2mat(cellfun(@(x) max(x, [], 'all'), VPD_L_test_all, 'UniformOutput', 0)));
% % % VPD_L_max = floor(VPD_L_max);
VPD_L_max = 8;

%% FIGURE 1 with partial derivatives
dg_w_contours = 0.05;
g_w_max = max(cell2mat(cellfun(@(x) max(x, [], 'all'), g_w_test_GSO_all, 'UniformOutput', 0)));
N_contours = ceil(g_w_max/dg_w_contours);
g_w_max = dg_w_contours*N_contours;
N_contours = 2*N_contours;

% colors for g_w
colors = [102, 102, 255;...
          124, 203, 161; ...
          240, 116, 110; ...
          253, 222, 156; ...
          002, 144, 153; ...
          220, 057, 120; ...
          006, 082, 117]/255;
colors_1 = colors(1,:); %user-specified
colors_2 = colors(6,:); %user-specified
colors_3 = colors(4,:); %user-specified
N_colors1 = ceil(N_contours/2); %user-specified
N_colors2 = floor(N_contours/2); %user-specified
colors_exp1 = [1, 1, 1]; %user-specified
colors_exp2 = [1, 1, 1]; %user-specified
colors_map1 = colors_1 + (colors_2 - colors_1) .* linspace(0,1,N_colors1)'.^colors_exp1;
colors_map2 = colors_2 + (colors_3 - colors_2) .* linspace(0,1,N_colors2)'.^colors_exp2;
colors_map = [colors_map1; colors_map2];

% axes for g_w
T_a_test = linspace(T_a_min, T_a_max, N_test);
RH_test = linspace(RH_min, RH_max, N_test);
[T_a_test, RH_test] = meshgrid(T_a_test, RH_test);

figure
tiledlayout(3, N_tile)
for n = 1:N_tile
    
    psi_soil = psi_soil_test(n);
    
    r1 = nexttile(n);
    hold on
    contourf(T_a_test, RH_test, g_w_test_GSO_all{n}, 0:dg_w_contours/2:g_w_max, 'LineColor', 'none')
    [C, h] = contour(T_a_test, RH_test, VPD_L_test_all{n}, [0.5, 1, 2:2:VPD_L_max], 'LineColor', 'w', 'ShowText', 'on');
    hold off
    clabel(C, h, 'FontSize', 6, 'Color', 'w')
    caxis([0, g_w_max])
    colormap(r1, colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    xlabel('{\itT_a} [^\circC]')
    ylabel('RH')
    title(['{\it\psi_{soil}} = ', num2str(psi_soil), ' MPa'])
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

c = colorbar(r1);
ylabel(c, '{\itg_w} [mol\cdotm^{-2}\cdots^{-1}]', 'fontsize', 8)

% calculations for stomatal sensitivities to VPD
dg_wdVPD_L_const_RH_all = cellfun(@(x,y) diff(x,1,2)./diff(y,1,2), g_w_test_GSO_all, VPD_L_test_all, 'UniformOutput', 0);
dg_wdVPD_L_const_T_a_all = cellfun(@(x,y) diff(x,1,1)./diff(y,1,1), g_w_test_GSO_all, VPD_L_test_all, 'UniformOutput', 0);

dg_wdVPD_L_contours = 0.04;
dg_wdVPD_L_const_RH_max = max(cell2mat(cellfun(@(x) prctile(x, 95, 'all'), dg_wdVPD_L_const_RH_all, 'UniformOutput', 0)));
dg_wdVPD_L_const_T_a_max = max(cell2mat(cellfun(@(x) prctile(x, 95, 'all'), dg_wdVPD_L_const_T_a_all, 'UniformOutput', 0)));
dg_wdVPD_L_max = max([dg_wdVPD_L_const_RH_max, dg_wdVPD_L_const_T_a_max]);
dg_wdVPD_L_max = dg_wdVPD_L_contours*ceil(dg_wdVPD_L_max/dg_wdVPD_L_contours);
dg_wdVPD_L_const_RH_min = max(cell2mat(cellfun(@(x) prctile(x, 5, 'all'), dg_wdVPD_L_const_RH_all, 'UniformOutput', 0)));
dg_wdVPD_L_const_T_a_min = max(cell2mat(cellfun(@(x) prctile(x, 5, 'all'), dg_wdVPD_L_const_T_a_all, 'UniformOutput', 0)));
dg_wdVPD_L_min = min([dg_wdVPD_L_const_RH_min, dg_wdVPD_L_const_T_a_min]);
dg_wdVPD_L_min = dg_wdVPD_L_contours*floor(dg_wdVPD_L_min/dg_wdVPD_L_contours);
N_contours = 1 + round((dg_wdVPD_L_max - dg_wdVPD_L_min)/dg_wdVPD_L_contours);

if dg_wdVPD_L_max < 0
    error('ERROR: ''dg_wdVPD_L_max'' < 0!!!')
end
if dg_wdVPD_L_min > 0
    error('ERROR: ''dg_wdVPD_L_min'' > 0!!!')
end

% colors for dg_w/dVPD_L
colors = [102, 102, 255;...
          124, 203, 161; ...
          240, 116, 110; ...
          253, 222, 156; ...
          002, 144, 153; ...
          220, 057, 120; ...
          006, 082, 117]/255;
colors_1 = colors(1,:); %user-specified -- color for negative dg_w/dVPD_L
colors_2 = colors(6,:); %user-specified -- middle color
colors_3 = colors(4,:); %user-specified -- color for positive dg_w/dVPD_L
N_colors1 = ceil(N_contours*abs(dg_wdVPD_L_min)/(dg_wdVPD_L_max - dg_wdVPD_L_min)); %user-specified
N_colors2 = floor(N_contours*dg_wdVPD_L_max/(dg_wdVPD_L_max - dg_wdVPD_L_min)); %user-specified
N_colors_max = max([N_colors1, N_colors2]);
if (N_colors1 + N_colors2) ~= N_contours
    error('ERROR: ''N_colors1'' + ''N_colors2'' ~= ''N_contours''!!!')
end
colors_exp1 = [1, 1, 1]; %user-specified
colors_exp2 = [1, 1, 1]; %user-specified
colors_1 = colors_2 + (colors_1 - colors_2) .* (N_colors1/N_colors_max).^colors_exp1;
colors_3 = colors_2 + (colors_3 - colors_2) .* (N_colors2/N_colors_max).^colors_exp1;
colors_map1 = colors_1 + (colors_2 - colors_1) .* linspace(0,1,N_colors1)'.^colors_exp1;
colors_map2 = colors_2 + (colors_3 - colors_2) .* linspace(0,1,N_colors2)'.^colors_exp2;
colors_map = [colors_map1; colors_map2];
colors_line = colors(5,:); %user-specified

% axes for stomatal sensitivities to VPD
T_a_test_v2 = linspace(T_a_min, T_a_max, N_test);
T_a_test_mid = T_a_test_v2(1:end-1) + 0.5*diff(T_a_test_v2);
RH_test_v2 = linspace(RH_min, RH_max, N_test);
RH_test_mid = RH_test_v2(1:end-1) + 0.5*diff(RH_test_v2);
[T_a_test_mid, RH_test_v2] = meshgrid(T_a_test_mid, RH_test_v2);
[T_a_test_v2, RH_test_mid] = meshgrid(T_a_test_v2, RH_test_mid);

for n = 1:N_tile
    
    dg_wdVPD_L_const_T_a_local = dg_wdVPD_L_const_T_a_all{n};
    dg_wdVPD_L_const_T_a_local(dg_wdVPD_L_const_T_a_local > dg_wdVPD_L_max) = dg_wdVPD_L_max;
    dg_wdVPD_L_const_T_a_local(dg_wdVPD_L_const_T_a_local < dg_wdVPD_L_min) = dg_wdVPD_L_min;
    
    r2 = nexttile(N_tile + n);
    hold on
    contourf(T_a_test_v2, RH_test_mid, dg_wdVPD_L_const_T_a_local, dg_wdVPD_L_min:dg_wdVPD_L_contours/2:dg_wdVPD_L_max, 'LineColor', 'none')
    [C, h] = contour(T_a_test, RH_test, VPD_L_test_all{n}, [0.5, 1, 2:2:VPD_L_max], 'LineColor', 'w', 'ShowText', 'on');
    hold off
    clabel(C, h, 'FontSize', 6, 'Color', 'w')
    
    % % % g_w_test_local = g_w_test_GSO_all{n};
    % % % is_zero = (g_w_test_local == 0);
    % % % is_zero = is_zero(1:end-1, :) - diff(is_zero,1,1); %whether vertically adjacent elements are zero
    % % % is_zero(is_zero > 0) = 1;
    % % % dg_wdVPD_L_const_T_a_local(is_zero == 1) = nan;
    
    % % % hold on
    % % % M = contour(T_a_test_v2, RH_test_mid, dg_wdVPD_L_const_T_a_local, [0, 0], 'Visible', 'off');
    % % % if ~isempty(M)
    % % %     if M(2,1) == (length(M) - 1)
    % % %         contourf(T_a_test, RH_test, T_L_test_all{n}, [T_L_opt, T_L_opt], '--', 'LineColor', 'k', 'LineWidth', 1.5, 'FaceColor', 'none')
    % % %         plot(M(1,2:end), M(2,2:end), '--', 'Color', colors_line, 'LineWidth', 2.5)
    % % %     end
    % % % end
    % % % hold off
    caxis([dg_wdVPD_L_min, dg_wdVPD_L_max])
    colormap(r2, colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    xlabel('{\itT_a} [^\circC]')
    ylabel('RH')
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

c = colorbar(r2);
ylabel(c, ['({\it\partialg_w}/{\it\partialD_L})_{\itT_a}', newline, '[mol\cdotm^{-2}\cdots^{-1}\cdotkPa^{-1}]', newline, '(\Delta{\itD_L} due to \DeltaRH)'], 'fontsize', 8)
c.Ticks = dg_wdVPD_L_min:dg_wdVPD_L_contours*2:dg_wdVPD_L_max;

for n = 1:N_tile
    
    dg_wdVPD_L_const_RH_local = dg_wdVPD_L_const_RH_all{n};
    dg_wdVPD_L_const_RH_local(dg_wdVPD_L_const_RH_local > dg_wdVPD_L_max) = dg_wdVPD_L_max;
    dg_wdVPD_L_const_RH_local(dg_wdVPD_L_const_RH_local < dg_wdVPD_L_min) = dg_wdVPD_L_min;
    
    r3 = nexttile(2*N_tile + n);
    hold on
    contourf(T_a_test_mid, RH_test_v2, dg_wdVPD_L_const_RH_local, dg_wdVPD_L_min:dg_wdVPD_L_contours/2:dg_wdVPD_L_max, 'LineColor', 'none')
    [C, h] = contour(T_a_test, RH_test, VPD_L_test_all{n}, [0.5, 1, 2:2:VPD_L_max], 'LineColor', 'w', 'ShowText', 'on');
    hold off
    clabel(C, h, 'FontSize', 6, 'Color', 'w')
    
    % % % g_w_test_local = g_w_test_GSO_all{n};
    % % % is_zero = (g_w_test_local == 0);
    % % % is_zero = is_zero(:, 1:end-1) - diff(is_zero,1,2); %whether vertically adjacent elements are zero
    % % % is_zero(is_zero > 0) = 1;
    % % % dg_wdVPD_L_const_RH_local(is_zero == 1) = nan;
    
    hold on
    % % % M = contour(T_a_test_mid, RH_test_v2, dg_wdVPD_L_const_RH_local, [0, 0], 'Visible', 'off');
    % % % if ~isempty(M)
    % % %     if M(2,1) == (length(M) - 1)
    % % %         contourf(T_a_test, RH_test, T_L_test_all{n}, [T_L_opt, T_L_opt], '--', 'LineColor', 'k', 'LineWidth', 1.5, 'FaceColor', 'none')
    % % %         plot(M(1,2:end), M(2,2:end), '--', 'Color', colors_line, 'LineWidth', 2.5)
    % % %     end
    % % % end
    contour(T_a_test, RH_test, T_L_test_all{n}, [T_L_opt, T_L_opt], '--', 'LineColor', colors_line, 'LineWidth', 2.5)
    hold off
    caxis([dg_wdVPD_L_min, dg_wdVPD_L_max])
    colormap(r3, colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    xlabel('{\itT_a} [^\circC]')
    ylabel('RH')
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

c = colorbar(r3);
ylabel(c, ['({\it\partialg_w}/{\it\partialD_L})_{RH} ', newline, '[mol\cdotm^{-2}\cdots^{-1}\cdotkPa^{-1}]', newline, '(\Delta{\itD_L} due to \Delta{\itT_a})'], 'fontsize', 8)
c.Ticks = dg_wdVPD_L_min:dg_wdVPD_L_contours*2:dg_wdVPD_L_max;

% add letters
rel_alphab_y = 0.96;
rel_alphab_x = 0.04;
for n = 1:(3*N_tile)
    nexttile(n)
    LETTER = ['(', char(96+n), ')'];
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
print(gcf, '-djpeg', '-r600', [Species_clust_subset, '_g_w_for_T_a_vs_RH_const_psi_soil_with_dg_wdVPD.jpg'], '-painters', '-noui' )

%% FIGURE 2 with 'm' sensitivity
dg_w_contours = 0.05;
g_w_max = max(cell2mat(cellfun(@(x) max(x, [], 'all'), g_w_test_GSO_all, 'UniformOutput', 0)));
N_contours = ceil(g_w_max/dg_w_contours);
g_w_max = dg_w_contours*N_contours;
N_contours = 2*N_contours;

% colors for g_w
colors = [102, 102, 255;...
          124, 203, 161; ...
          240, 116, 110; ...
          253, 222, 156; ...
          002, 144, 153; ...
          220, 057, 120; ...
          006, 082, 117]/255;
colors_1 = colors(1,:); %user-specified
colors_2 = colors(6,:); %user-specified
colors_3 = colors(4,:); %user-specified
N_colors1 = ceil(N_contours/2); %user-specified
N_colors2 = floor(N_contours/2); %user-specified
colors_exp1 = [1, 1, 1]; %user-specified
colors_exp2 = [1, 1, 1]; %user-specified
colors_map1 = colors_1 + (colors_2 - colors_1) .* linspace(0,1,N_colors1)'.^colors_exp1;
colors_map2 = colors_2 + (colors_3 - colors_2) .* linspace(0,1,N_colors2)'.^colors_exp2;
colors_map = [colors_map1; colors_map2];

% axes for g_w
T_a_test = linspace(T_a_min, T_a_max, N_test);
RH_test = linspace(RH_min, RH_max, N_test);
[T_a_test, RH_test] = meshgrid(T_a_test, RH_test);

figure
tiledlayout(3, N_tile)
for n = 1:N_tile
    
    psi_soil = psi_soil_test(n);
    
    r1 = nexttile(n);
    hold on
    contourf(T_a_test, RH_test, g_w_test_GSO_all{n}, 0:dg_w_contours/2:g_w_max, 'LineColor', 'none')
    [C, h] = contour(T_a_test, RH_test, VPD_L_test_all{n}, [0.5, 1, 2:2:VPD_L_max], 'LineColor', 'w', 'ShowText', 'on');
    hold off
    clabel(C, h, 'FontSize', 6, 'Color', 'w')
    caxis([0, g_w_max])
    colormap(r1, colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    xlabel('{\itT_a} [^\circC]')
    ylabel('RH')
    title(['{\it\psi_{soil}} = ', num2str(psi_soil), ' MPa'])
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

c = colorbar(r1);
ylabel(c, '{\itg_w} [mol\cdotm^{-2}\cdots^{-1}]', 'fontsize', 8)

% calculations for stomatal sensitivities to VPD
dg_wdVPD_L_const_RH_all = cellfun(@(x,y) diff(x,1,2)./diff(y,1,2), g_w_test_GSO_all, VPD_L_test_all, 'UniformOutput', 0);
dg_wdVPD_L_const_T_a_all = cellfun(@(x,y) diff(x,1,1)./diff(y,1,1), g_w_test_GSO_all, VPD_L_test_all, 'UniformOutput', 0);

% stomatal sensitivities to VPD in terms of ''m'' metric -- where g_w = g_w_ref*(1 - m*log(D_L))
g_w_mid_const_RH_all = cellfun(@(x) x(:,1:end-1) + 0.5*diff(x,1,2), g_w_test_GSO_all, 'UniformOutput', 0);
VPD_L_mid_const_RH_all = cellfun(@(x) x(:,1:end-1) + 0.5*diff(x,1,2), VPD_L_test_all, 'UniformOutput', 0);
m_const_RH_all = cellfun(@(x,y,z) x.*y./(x.*log(x).*y - z), VPD_L_mid_const_RH_all, dg_wdVPD_L_const_RH_all, g_w_mid_const_RH_all, 'UniformOutput', 0);
g_w_mid_const_T_a_all = cellfun(@(x) x(1:end-1,:) + 0.5*diff(x,1,1), g_w_test_GSO_all, 'UniformOutput', 0);
VPD_L_mid_const_T_a_all = cellfun(@(x) x(1:end-1,:) + 0.5*diff(x,1,1), VPD_L_test_all, 'UniformOutput', 0);
m_const_T_a_all = cellfun(@(x,y,z) x.*y./(x.*log(x).*y - z), VPD_L_mid_const_T_a_all, dg_wdVPD_L_const_T_a_all, g_w_mid_const_T_a_all, 'UniformOutput', 0);


dm_contours = 0.20;
m_const_RH_max = max(cell2mat(cellfun(@(x) prctile(x, 95, 'all'), m_const_RH_all, 'UniformOutput', 0)));
m_const_T_a_max = max(cell2mat(cellfun(@(x) prctile(x, 95, 'all'), m_const_T_a_all, 'UniformOutput', 0)));
m_max = max([m_const_RH_max, m_const_T_a_max]);
m_max = dm_contours*ceil(m_max/dm_contours);
m_const_RH_min = max(cell2mat(cellfun(@(x) prctile(x, 5, 'all'), m_const_RH_all, 'UniformOutput', 0)));
m_const_T_a_min = max(cell2mat(cellfun(@(x) prctile(x, 5, 'all'), m_const_T_a_all, 'UniformOutput', 0)));
m_min = min([m_const_RH_min, m_const_T_a_min]);
m_min = dm_contours*floor(m_min/dm_contours);
N_contours = 1 + round((m_max - m_min)/dm_contours);

% colors for m
colors = [102, 102, 255;...
          124, 203, 161; ...
          240, 116, 110; ...
          253, 222, 156; ...
          002, 144, 153; ...
          220, 057, 120; ...
          006, 082, 117]/255;
colors_1 = colors(1,:); %user-specified -- color for negative m
colors_2 = colors(6,:); %user-specified -- middle color
colors_3 = colors(4,:); %user-specified -- color for positive m
colors_line = colors(5,:); %user-specified
if (m_max > 0) && (m_min < 0)
    
    % positive and negative m
    N_colors1 = ceil(N_contours*abs(m_min)/(m_max - m_min)); % negative m range
    N_colors2 = floor(N_contours*m_max/(m_max - m_min)); % positive m range
    N_colors_max = max([N_colors1, N_colors2]);
    if (N_colors1 + N_colors2) ~= N_contours
        error('ERROR: ''N_colors1'' + ''N_colors2'' ~= ''N_contours''!!!')
    end
    colors_exp1 = [1, 1, 1]; %user-specified
    colors_exp2 = [1, 1, 1]; %user-specified
    colors_1 = colors_2 + (colors_1 - colors_2) .* (N_colors1/N_colors_max).^colors_exp1; % negative m range
    colors_3 = colors_2 + (colors_3 - colors_2) .* (N_colors2/N_colors_max).^colors_exp2; % positive m range
    colors_map1 = colors_1 + (colors_2 - colors_1) .* linspace(0,1,N_colors1)'.^colors_exp1;
    colors_map2 = colors_2 + (colors_3 - colors_2) .* linspace(0,1,N_colors2)'.^colors_exp2;
    colors_map = [colors_map1; colors_map2];
    
elseif (m_max > 0) && (m_min > 0)
    
    % only positive m
    colors_2 = colors_2 + (colors_3 - colors_2)  .* (m_min/m_max).^colors_exp2; % positive m range
    colors_map2 = colors_2 + (colors_3 - colors_2) .* linspace(0,1,N_contours)'.^colors_exp2;
    colors_map = colors_map2;
    
elseif (m_max < 0) && (m_min < 0)
    
    % only negative m
    colors_2 = colors_2 + (colors_1 - colors_2)  .* (m_max/m_min).^colors_exp1; % negative m range
    colors_map1 = colors_1 + (colors_2 - colors_1) .* linspace(0,1,N_contours)'.^colors_exp1;
    colors_map = colors_map1;
    
end

% axes for stomatal sensitivities to VPD
T_a_test_v2 = linspace(T_a_min, T_a_max, N_test);
T_a_test_mid = T_a_test_v2(1:end-1) + 0.5*diff(T_a_test_v2);
RH_test_v2 = linspace(RH_min, RH_max, N_test);
RH_test_mid = RH_test_v2(1:end-1) + 0.5*diff(RH_test_v2);
[T_a_test_mid, RH_test_v2] = meshgrid(T_a_test_mid, RH_test_v2);
[T_a_test_v2, RH_test_mid] = meshgrid(T_a_test_v2, RH_test_mid);

for n = 1:N_tile
    
    m_const_T_a_local = m_const_T_a_all{n};
    m_const_T_a_local(m_const_T_a_local > m_max) = m_max;
    m_const_T_a_local(m_const_T_a_local < m_min) = m_min;
    
    g_w_test_local = g_w_test_GSO_all{n};
    is_zero = (g_w_test_local == 0);
    is_zero = is_zero(1:end-1, :) - diff(is_zero,1,1); %whether vertically adjacent elements are zero
    is_zero(is_zero > 0) = 1;
    m_const_T_a_local(is_zero == 1) = 0;
    
    r2 = nexttile(N_tile + n);
    hold on
    contourf(T_a_test_v2, RH_test_mid, m_const_T_a_local, m_min:dm_contours:m_max, 'LineColor', 'none')
    [C, h] = contour(T_a_test, RH_test, VPD_L_test_all{n}, [0.5, 1, 2:2:VPD_L_max], 'LineColor', 'w', 'ShowText', 'on');
    hold off
    clabel(C, h, 'FontSize', 6, 'Color', 'w')
    
    % % % g_w_test_local = g_w_test_GSO_all{n};
    % % % is_zero = (g_w_test_local == 0);
    % % % is_zero = is_zero(1:end-1, :) - diff(is_zero,1,1); %whether vertically adjacent elements are zero
    % % % is_zero(is_zero > 0) = 1;
    % % % m_const_T_a_local(is_zero == 1) = nan;
    
    % % % hold on
    % % % M = contour(T_a_test_v2, RH_test_mid, m_const_T_a_local, [0, 0], 'Visible', 'off');
    % % % if ~isempty(M)
    % % %     if M(2,1) == (length(M) - 1)
    % % %         % % % contourf(T_a_test, RH_test, T_L_test_all{n}, [T_L_opt, T_L_opt], '--', 'LineColor', 'k', 'LineWidth', 1.5, 'FaceColor', 'none')
    % % %         plot(M(1,2:end), M(2,2:end), '--', 'Color', colors_line, 'LineWidth', 2.5)
    % % %     end
    % % % end
    % % % hold off
    caxis([m_min, m_max])
    colormap(r2, colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    xlabel('{\itT_a} [^\circC]')
    ylabel('RH')
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

c = colorbar(r2);
ylabel(c, ['Apparent {\itm} for', newline, 'constant {\itT_a}', newline, '(\Delta{\itD_L} due to \DeltaRH)'], 'fontsize', 8)
c.Ticks = m_min:dm_contours*2:m_max;

for n = 1:N_tile
    
    m_const_RH_local = m_const_RH_all{n};
    m_const_RH_local(m_const_RH_local > m_max) = m_max;
    m_const_RH_local(m_const_RH_local < m_min) = m_min;
    
    g_w_test_local = g_w_test_GSO_all{n};
    is_zero = (g_w_test_local == 0);
    is_zero = is_zero(:, 1:end-1) - diff(is_zero,1,2); %whether vertically adjacent elements are zero
    is_zero(is_zero > 0) = 1;
    m_const_RH_local(is_zero == 1) = 0;
    
    r3 = nexttile(2*N_tile + n);
    hold on
    contourf(T_a_test_mid, RH_test_v2, m_const_RH_local, m_min:dm_contours:m_max, 'LineColor', 'none')
    [C, h] = contour(T_a_test, RH_test, VPD_L_test_all{n}, [0.5, 1, 2:2:VPD_L_max], 'LineColor', 'w', 'ShowText', 'on');
    hold off
    clabel(C, h, 'FontSize', 6, 'Color', 'w')
    
    % % % m_const_RH_local(is_zero == 1) = nan;
    
    hold on
    % % % M = contour(T_a_test_mid, RH_test_v2, m_const_RH_local, [0, 0], 'Visible', 'off');
    % % % if ~isempty(M)
    % % %     if M(2,1) == (length(M) - 1)
    % % %         contourf(T_a_test, RH_test, T_L_test_all{n}, [T_L_opt, T_L_opt], '--', 'LineColor', 'k', 'LineWidth', 1.5, 'FaceColor', 'none')
    % % %         plot(M(1,2:end), M(2,2:end), '--', 'Color', colors_line, 'LineWidth', 2.5)
    % % %     end
    % % % end
    % % % hold off
    contour(T_a_test, RH_test, T_L_test_all{n}, [T_L_opt, T_L_opt], '--', 'LineColor', colors_line, 'LineWidth', 2.5)
    caxis([m_min, m_max])
    colormap(r3, colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    xlabel('{\itT_a} [^\circC]')
    ylabel('RH')
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

c = colorbar(r3);
ylabel(c, ['Apparent {\itm} for', newline, 'constant RH', newline, '(\Delta{\itD_L} due to \Delta{\itT_a})'], 'fontsize', 8)
c.Ticks = m_min:dm_contours*2:m_max;

% add letters
rel_alphab_y = 0.96;
rel_alphab_x = 0.04;
for n = 1:(3*N_tile)
    nexttile(n)
    LETTER = ['(', char(96+n), ')'];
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
print(gcf, '-djpeg', '-r600', [Species_clust_subset, '_g_w_for_T_a_vs_RH_const_psi_soil_with_m.jpg'], '-painters', '-noui' )

%% FIGURE 3 with comparison of g_w between models
dg_w_contours = 0.05;
g_w_max = max([cell2mat(cellfun(@(x) prctile(x, 95, 'all'), g_w_test_Med_all, 'UniformOutput', 0)), ...
               cell2mat(cellfun(@(x) prctile(x, 95, 'all'), g_w_test_Prent_all, 'UniformOutput', 0)), ...
               cell2mat(cellfun(@(x) prctile(x, 95, 'all'), g_w_test_Sper_all, 'UniformOutput', 0))]);
N_contours = ceil(g_w_max/dg_w_contours);
g_w_max = dg_w_contours*N_contours;
N_contours = 4*N_contours;

% colors for g_w
colors = [102, 102, 255;...
          124, 203, 161; ...
          240, 116, 110; ...
          253, 222, 156; ...
          002, 144, 153; ...
          220, 057, 120; ...
          006, 082, 117]/255;
colors_1 = colors(1,:); %user-specified
colors_2 = colors(6,:); %user-specified
colors_3 = colors(4,:); %user-specified
N_colors1 = ceil(N_contours/2); %user-specified
N_colors2 = floor(N_contours/2); %user-specified
colors_exp1 = [1, 1, 1]; %user-specified
colors_exp2 = [1, 1, 1]; %user-specified
colors_map1 = colors_1 + (colors_2 - colors_1) .* linspace(0,1,N_colors1)'.^colors_exp1;
colors_map2 = colors_2 + (colors_3 - colors_2) .* linspace(0,1,N_colors2)'.^colors_exp2;
colors_map = [colors_map1; colors_map2];

% axes for g_w
T_a_test = linspace(T_a_min, T_a_max, N_test);
RH_test = linspace(RH_min, RH_max, N_test);
[T_a_test, RH_test] = meshgrid(T_a_test, RH_test);

figure
tiledlayout(6, N_tile, 'TileSpacing', 'tight')
for n = 1:N_tile
    
    psi_soil = psi_soil_test(n);
    
    % Medlyn model
    r1 = nexttile(n);
    hold on
    contourf(T_a_test, RH_test, g_w_test_Med_all{n}, 0:dg_w_contours/2:g_w_max, 'LineColor', 'none')
    hold off
    caxis([0, g_w_max])
    colormap(r1, colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    % % % xlabel('{\itT_a} [^\circC]')
    if n == 1
        ylabel('RH')
    end
    title(['{\it\psi_{soil}} = ', num2str(psi_soil), ' MPa'])
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

c = colorbar(r1);
ylabel(c, ['Medlyn model', newline, '{\itg_w} [mol\cdotm^{-2}\cdots^{-1}]'], 'fontsize', 6)
c.Ticks = 0:dg_w_contours:g_w_max;

for n = 1:N_tile
    
    % Prentice model
    r3 = nexttile(2*N_tile + n);
    hold on
    contourf(T_a_test, RH_test, g_w_test_Prent_all{n}, 0:dg_w_contours/2:g_w_max, 'LineColor', 'none')
    hold off
    caxis([0, g_w_max])
    colormap(r3, colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    % % % xlabel('{\itT_a} [^\circC]')
    if n == 1
        ylabel('RH')
    end
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

c = colorbar(r3);
ylabel(c, ['Prentice model', newline, '{\itg_w} [mol\cdotm^{-2}\cdots^{-1}]'], 'fontsize', 6)
c.Ticks = 0:dg_w_contours:g_w_max;

for n = 1:N_tile
    
    % Sperry model
    r5 = nexttile(4*N_tile + n);
    hold on
    contourf(T_a_test, RH_test, g_w_test_Sper_all{n}, 0:dg_w_contours/2:g_w_max, 'LineColor', 'none')
    hold off
    caxis([0, g_w_max])
    colormap(r5, colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    % % % xlabel('{\itT_a} [^\circC]')
    if n == 1
        ylabel('RH')
    end
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

c = colorbar(r5);
ylabel(c, ['Sperry model', newline, '{\itg_w} [mol\cdotm^{-2}\cdots^{-1}]'], 'fontsize', 6)
c.Ticks = 0:dg_w_contours:g_w_max;

% relative percent difference from GSO predictions
PercDiff_Med_all = cellfun(@(x,y) 200*(x-y)./(x+y), g_w_test_Med_all, g_w_test_GSO_all, 'UniformOutput', 0);
PercDiff_Prent_all = cellfun(@(x,y) 200*(x-y)./(x+y), g_w_test_Prent_all, g_w_test_GSO_all, 'UniformOutput', 0);
PercDiff_Sper_all = cellfun(@(x,y) 200*(x-y)./(x+y), g_w_test_Sper_all, g_w_test_GSO_all, 'UniformOutput', 0);

dPercDiff = 20;
PercDiff_max = max([cell2mat(cellfun(@(x,y,z) max(x((y > 0) + (z > 0) == 2), [], 'all'), PercDiff_Med_all, g_w_test_Med_all, g_w_test_GSO_all, 'UniformOutput', 0)), ...
                    cell2mat(cellfun(@(x,y,z) max(x((y > 0) + (z > 0) == 2), [], 'all'), PercDiff_Prent_all, g_w_test_Prent_all, g_w_test_GSO_all, 'UniformOutput', 0)), ...
                    cell2mat(cellfun(@(x,y,z) max(x((y > 0) + (z > 0) == 2), [], 'all'), PercDiff_Sper_all, g_w_test_Sper_all, g_w_test_GSO_all, 'UniformOutput', 0))]);
PercDiff_min = min([cell2mat(cellfun(@(x,y,z) min(x((y > 0) + (z > 0) == 2), [], 'all'), PercDiff_Med_all, g_w_test_Med_all, g_w_test_GSO_all, 'UniformOutput', 0)), ...
                    cell2mat(cellfun(@(x,y,z) min(x((y > 0) + (z > 0) == 2), [], 'all'), PercDiff_Prent_all, g_w_test_Prent_all, g_w_test_GSO_all, 'UniformOutput', 0)), ...
                    cell2mat(cellfun(@(x,y,z) min(x((y > 0) + (z > 0) == 2), [], 'all'), PercDiff_Sper_all, g_w_test_Sper_all, g_w_test_GSO_all, 'UniformOutput', 0))]);
PercDiff_max = dPercDiff*ceil(PercDiff_max/dPercDiff);
PercDiff_min = dPercDiff*floor(PercDiff_min/dPercDiff);
N_contours = 1 + round((PercDiff_max - PercDiff_min)/dPercDiff);

if PercDiff_max < 0
    error('ERROR: ''PercDiff_max'' < 0!!!')
end
if PercDiff_min > 0
    error('ERROR: ''PercDiff_min'' > 0!!!')
end 

% colors for PercDiff
colors = [102, 102, 255; ...
          124, 203, 161; ...
          240, 116, 110; ...
          253, 222, 156; ...
          002, 144, 153; ...
          220, 057, 120; ...
          006, 082, 117]/255;
colors_1 = colors(1,:); %user-specified -- color for negative PercDiff
colors_2 = colors(6,:); %user-specified -- middle color
colors_3 = colors(4,:); %user-specified -- color for positive PercDiff
N_colors1 = ceil(N_contours*abs(PercDiff_min)/(PercDiff_max - PercDiff_min)); %user-specified
N_colors2 = floor(N_contours*PercDiff_max/(PercDiff_max - PercDiff_min)); %user-specified
N_colors_max = max([N_colors1, N_colors2]);
if (N_colors1 + N_colors2) ~= N_contours
    error('ERROR: ''N_colors1'' + ''N_colors2'' ~= ''N_contours''!!!')
end
colors_exp1 = [1, 1, 1]; %user-specified
colors_exp2 = [1, 1, 1]; %user-specified
colors_1 = colors_2 + (colors_1 - colors_2) .* (N_colors1/N_colors_max).^colors_exp1;
colors_3 = colors_2 + (colors_3 - colors_2) .* (N_colors2/N_colors_max).^colors_exp1;
colors_map1 = colors_1 + (colors_2 - colors_1) .* linspace(0,1,N_colors1)'.^colors_exp1;
colors_map2 = colors_2 + (colors_3 - colors_2) .* linspace(0,1,N_colors2)'.^colors_exp2;
colors_map = [colors_map1; colors_map2];

Q = 1/4;
PercDiff_QthTr_contours = [linspace(-abs(PercDiff_min)^Q, PercDiff_max^Q, N_contours/2), 0];
PercDiff_QthTr_contours = unique(PercDiff_QthTr_contours);
PercDiff_contours = sign(PercDiff_QthTr_contours) .* PercDiff_QthTr_contours.^(1/Q);
PercDiff_contours(abs(PercDiff_contours) < 5) = sign(PercDiff_contours(abs(PercDiff_contours) < 5)) .* 2.5.*ceil(abs(PercDiff_contours(abs(PercDiff_contours) < 5))/2.5);
PercDiff_contours((abs(PercDiff_contours) < 100) + (abs(PercDiff_contours) >= 5) == 2) = sign(PercDiff_contours((abs(PercDiff_contours) < 100) + (abs(PercDiff_contours) >= 5) == 2)) .* 5.*ceil(abs(PercDiff_contours((abs(PercDiff_contours) < 100) + (abs(PercDiff_contours) >= 5) == 2))/5);
PercDiff_contours(abs(PercDiff_contours) > 100) = sign(PercDiff_contours(abs(PercDiff_contours) > 100)) .* 10.*ceil(abs(PercDiff_contours(abs(PercDiff_contours) > 100))/10);
PercDiff_contours(PercDiff_contours > PercDiff_max) = PercDiff_max;
PercDiff_contours(PercDiff_contours < PercDiff_min) = PercDiff_min;
PercDiff_QthTr_contours = sign(PercDiff_contours) .* abs(PercDiff_contours).^Q;

for n = 1:N_tile
    
    % Medlyn model
    PercDiff_Med_local = PercDiff_Med_all{n};
    PercDiff_Med_local(isnan(PercDiff_Med_local)) = 0;
    
    % square-root scale 
    PercDiff_Med_local_QthRtTr = sign(PercDiff_Med_local) .* abs(PercDiff_Med_local).^Q;
    
    r2 = nexttile(N_tile + n);
    hold on
    contourf(T_a_test, RH_test, PercDiff_Med_local_QthRtTr, PercDiff_QthTr_contours, 'LineColor', 'none')
    [C, h] = contour(T_a_test, RH_test, VPD_L_test_all{n}, [0.5, 1, 2:2:VPD_L_max], 'LineColor', 'w', 'ShowText', 'on');
    hold off
    clabel(C, h, 'FontSize', 6, 'Color', 'w')
    caxis([-abs(PercDiff_min)^Q, PercDiff_max^Q])
    colormap(r2, colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    % % % xlabel('{\itT_a} [^\circC]')
    if n == 1
        ylabel('RH')
    end
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

c = colorbar(r2);
ylabel(c, ['Medlyn model', newline, '% Difference in', newline '{\itg_w} from GSO'], 'fontsize', 6)
abs_PercDiff_max = max([abs(PercDiff_min), PercDiff_max]);
PercDiff_QthRtTr_Ticks = [linspace(-abs_PercDiff_max^Q, abs_PercDiff_max^Q, 6), 0];
PercDiff_QthRtTr_Ticks = unique(PercDiff_QthRtTr_Ticks);
PercDiff_Ticks = sign(PercDiff_QthRtTr_Ticks) .* PercDiff_QthRtTr_Ticks.^(1/Q);
PercDiff_Ticks(abs(PercDiff_Ticks) < 5) = sign(PercDiff_Ticks(abs(PercDiff_Ticks) < 5)) .* 2.5.*ceil(abs(PercDiff_Ticks(abs(PercDiff_Ticks) < 5))/2.5);
PercDiff_Ticks((abs(PercDiff_Ticks) < 100) + (abs(PercDiff_Ticks) >= 5) == 2) = sign(PercDiff_Ticks((abs(PercDiff_Ticks) < 100) + (abs(PercDiff_Ticks) >= 5) == 2)) .* 5.*ceil(abs(PercDiff_Ticks((abs(PercDiff_Ticks) < 100) + (abs(PercDiff_Ticks) >= 5) == 2))/5);
PercDiff_Ticks(abs(PercDiff_Ticks) > 100) = sign(PercDiff_Ticks(abs(PercDiff_Ticks) > 100)) .* 10.*ceil(abs(PercDiff_Ticks(abs(PercDiff_Ticks) > 100))/10);
PercDiff_Ticks(PercDiff_Ticks > PercDiff_max) = PercDiff_max;
PercDiff_Ticks(PercDiff_Ticks < PercDiff_min) = PercDiff_min;
PercDiff_Ticks = unique(PercDiff_Ticks);
PercDiff_QthRtTr_Ticks = sign(PercDiff_Ticks) .* abs(PercDiff_Ticks).^Q;
PercDiff_Ticks = num2cell(PercDiff_Ticks);
PercDiff_Ticks = cellfun(@(x) [num2str(x), '%'], PercDiff_Ticks, 'UniformOutput', 0);
c.Ticks = PercDiff_QthRtTr_Ticks;
c.TickLabels = PercDiff_Ticks;

for n = 1:N_tile
    
    % Prentice model
    PercDiff_Prent_local = PercDiff_Prent_all{n};
    PercDiff_Prent_local(isnan(PercDiff_Prent_local)) = 0;
    
    % square-root scale 
    PercDiff_Prent_local_QthRtTr = sign(PercDiff_Prent_local) .* abs(PercDiff_Prent_local).^Q;
    
    r4 = nexttile(3*N_tile + n);
    hold on
    contourf(T_a_test, RH_test, PercDiff_Prent_local_QthRtTr, PercDiff_QthTr_contours, 'LineColor', 'none')
    [C, h] = contour(T_a_test, RH_test, VPD_L_test_all{n}, [0.5, 1, 2:2:VPD_L_max], 'LineColor', 'w', 'ShowText', 'on');
    hold off
    clabel(C, h, 'FontSize', 6, 'Color', 'w')
    caxis([-abs(PercDiff_min)^Q, PercDiff_max^Q])
    colormap(r4, colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    % % % xlabel('{\itT_a} [^\circC]')
    if n == 1
        ylabel('RH')
    end
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

c = colorbar(r4);
ylabel(c, ['Prentice model', newline, '% Difference in', newline '{\itg_w} from GSO'], 'fontsize', 6)
c.Ticks = PercDiff_QthRtTr_Ticks;
c.TickLabels = PercDiff_Ticks;

for n = 1:N_tile
    
    % Sperry model
    PercDiff_Sper_local = PercDiff_Sper_all{n};
    PercDiff_Sper_local(isnan(PercDiff_Sper_local)) = 0;
    
    % square-root scale 
    PercDiff_Sper_local_QthRtTr = sign(PercDiff_Sper_local) .* abs(PercDiff_Sper_local).^Q;
    
    r6 = nexttile(5*N_tile + n);
    hold on
    contourf(T_a_test, RH_test, PercDiff_Sper_local_QthRtTr, PercDiff_QthTr_contours, 'LineColor', 'none')
    [C, h] = contour(T_a_test, RH_test, VPD_L_test_all{n}, [0.5, 1, 2:2:VPD_L_max], 'LineColor', 'w', 'ShowText', 'on');
    hold off
    clabel(C, h, 'FontSize', 6, 'Color', 'w')
    caxis([-abs(PercDiff_min)^Q, PercDiff_max^Q])
    colormap(r6, colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    xlabel('{\itT_a} [^\circC]')
    if n == 1
        ylabel('RH')
    end
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

c = colorbar(r6);
ylabel(c, ['Sperry model', newline, '% Difference in', newline '{\itg_w} from GSO'], 'fontsize', 6)
c.Ticks = PercDiff_QthRtTr_Ticks;
c.TickLabels = PercDiff_Ticks;

% add letters
rel_alphab_y = 0.96;
rel_alphab_x = 0.04;
for n = 1:(6*N_tile)
    nexttile(n)
    LETTER = ['(', char(96+n), ')'];
    xlim(xlim)
    ylim(ylim)
    x_axis_range = range(xlim);
    y_axis_range = range(ylim);
    x_axis_min = min(xlim);
    y_axis_min = min(ylim);
    text(x_axis_min + rel_alphab_x*x_axis_range, y_axis_min + rel_alphab_y*y_axis_range, ...
         LETTER, 'fontsize', 10, 'fontweight', 'bold', 'fontsize', 7, 'VerticalAlignment', 'top')
end

% change figure dimensions
set(gcf, 'position', [1500, -60, 550, 900])

% print figure
print(gcf, '-djpeg', '-r900', [Species_clust_subset, '_g_w_model_comparison_for_T_a_vs_RH_const_psi_soil.jpg'], '-painters', '-noui' )

%% FIGURE 4 with comparison of g1 between models
dg1_Med_contours = 0.5;
% % % g1_Med_max = max([cell2mat(cellfun(@(x) prctile(x, 95, 'all'), g1_Med_test_GSO_all, 'UniformOutput', 0)), ...
% % %                   cell2mat(cellfun(@(x) prctile(x, 95, 'all'), g1_Med_test_Med_all, 'UniformOutput', 0)), ...
% % %                   cell2mat(cellfun(@(x) prctile(x, 95, 'all'), g1_Med_test_Prent_all, 'UniformOutput', 0)), ...
% % %                   cell2mat(cellfun(@(x) prctile(x, 95, 'all'), g1_Med_test_Sper_all, 'UniformOutput', 0))]);
g1_Med_max = 10;    
N_contours = ceil(g1_Med_max/dg1_Med_contours);
g1_Med_max = dg1_Med_contours*N_contours;

% colors for g_w
colors = [102, 102, 255;...
          124, 203, 161; ...
          240, 116, 110; ...
          253, 222, 156; ...
          002, 144, 153; ...
          220, 057, 120; ...
          006, 082, 117]/255;
colors_1 = colors(1,:); %user-specified
colors_2 = colors(6,:); %user-specified
colors_3 = colors(4,:); %user-specified
N_colors1 = ceil(N_contours/2); %user-specified
N_colors2 = floor(N_contours/2); %user-specified
colors_exp1 = [1, 1, 1]; %user-specified
colors_exp2 = [1, 1, 1]; %user-specified
colors_map1 = colors_1 + (colors_2 - colors_1) .* linspace(0,1,N_colors1)'.^colors_exp1;
colors_map2 = colors_2 + (colors_3 - colors_2) .* linspace(0,1,N_colors2)'.^colors_exp2;
colors_map = [colors_map1; colors_map2];

% axes for g_w
T_a_test = linspace(T_a_min, T_a_max, N_test);
RH_test = linspace(RH_min, RH_max, N_test);
[T_a_test, RH_test] = meshgrid(T_a_test, RH_test);

figure
tiledlayout(7, N_tile, 'TileSpacing', 'tight')
for n = 1:N_tile
    
    psi_soil = psi_soil_test(n);
    
    % GSO model
    r1 = nexttile(n);
    hold on
    contourf(T_a_test, RH_test, g1_Med_test_GSO_all{n}, 0:dg1_Med_contours:g1_Med_max, 'LineColor', 'none')
    hold off
    caxis([0, g1_Med_max])
    colormap(r1, colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    % % % xlabel('{\itT_a} [^\circC]')
    if n == 1
        ylabel('RH')
    end
    title(['{\it\psi_{soil}} = ', num2str(psi_soil), ' MPa'])
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

c = colorbar(r1);
ylabel(c, ['GSO model', newline, '{\itg}_1 [kPa^{0.5}]'], 'fontsize', 6)
c.Ticks = 0:dg1_Med_contours*4:g1_Med_max;

for n = 1:N_tile
    
    % Medlyn model
    r2 = nexttile(N_tile + n);
    hold on
    contourf(T_a_test, RH_test, g1_Med_test_Med_all{n}, 0:dg1_Med_contours:g1_Med_max, 'LineColor', 'none')
    hold off
    caxis([0, g1_Med_max])
    colormap(r2, colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    % % % xlabel('{\itT_a} [^\circC]')
    if n == 1
        ylabel('RH')
    end
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

c = colorbar(r2);
ylabel(c, ['Medlyn model', newline, '{\itg}_1 [kPa^{0.5}]'], 'fontsize', 6)
c.Ticks = 0:dg1_Med_contours*4:g1_Med_max;

for n = 1:N_tile
    
    % Prentice model
    r4 = nexttile(3*N_tile + n);
    hold on
    contourf(T_a_test, RH_test, g1_Med_test_Prent_all{n}, 0:dg1_Med_contours:g1_Med_max, 'LineColor', 'none')
    hold off
    caxis([0, g1_Med_max])
    colormap(r4, colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    % % % xlabel('{\itT_a} [^\circC]')
    if n == 1
        ylabel('RH')
    end
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

c = colorbar(r4);
ylabel(c, ['Prentice model', newline, '{\itg}_1 [kPa^{0.5}]'], 'fontsize', 6)
c.Ticks = 0:dg1_Med_contours*4:g1_Med_max;

for n = 1:N_tile
    
    % Sperry model
    r6 = nexttile(5*N_tile + n);
    hold on
    contourf(T_a_test, RH_test, g1_Med_test_Sper_all{n}, 0:dg1_Med_contours:g1_Med_max, 'LineColor', 'none')
    hold off
    caxis([0, g1_Med_max])
    colormap(r6, colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    % % % xlabel('{\itT_a} [^\circC]')
    if n == 1
        ylabel('RH')
    end
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

c = colorbar(r6);
ylabel(c, ['Sperry model', newline, '{\itg}_1 [kPa^{0.5}]'], 'fontsize', 6)
c.Ticks = 0:dg1_Med_contours*4:g1_Med_max;

% relative percent difference from GSO predictions
PercDiff_Med_all = cellfun(@(x,y) 200*(x-y)./(x+y), g1_Med_test_Med_all, g1_Med_test_GSO_all, 'UniformOutput', 0);
PercDiff_Prent_all = cellfun(@(x,y) 200*(x-y)./(x+y), g1_Med_test_Prent_all, g1_Med_test_GSO_all, 'UniformOutput', 0);
PercDiff_Sper_all = cellfun(@(x,y) 200*(x-y)./(x+y), g1_Med_test_Sper_all, g1_Med_test_GSO_all, 'UniformOutput', 0);

dPercDiff = 20;
PercDiff_max = max([cell2mat(cellfun(@(x,y,z) max(x((y > 0) + (z > 0) == 2), [], 'all'), PercDiff_Med_all, g_w_test_Med_all, g_w_test_GSO_all, 'UniformOutput', 0)), ...
                    cell2mat(cellfun(@(x,y,z) max(x((y > 0) + (z > 0) == 2), [], 'all'), PercDiff_Prent_all, g_w_test_Prent_all, g_w_test_GSO_all, 'UniformOutput', 0)), ...
                    cell2mat(cellfun(@(x,y,z) max(x((y > 0) + (z > 0) == 2), [], 'all'), PercDiff_Sper_all, g_w_test_Sper_all, g_w_test_GSO_all, 'UniformOutput', 0))]);
PercDiff_min = min([cell2mat(cellfun(@(x,y,z) min(x((y > 0) + (z > 0) == 2), [], 'all'), PercDiff_Med_all, g_w_test_Med_all, g_w_test_GSO_all, 'UniformOutput', 0)), ...
                    cell2mat(cellfun(@(x,y,z) min(x((y > 0) + (z > 0) == 2), [], 'all'), PercDiff_Prent_all, g_w_test_Prent_all, g_w_test_GSO_all, 'UniformOutput', 0)), ...
                    cell2mat(cellfun(@(x,y,z) min(x((y > 0) + (z > 0) == 2), [], 'all'), PercDiff_Sper_all, g_w_test_Sper_all, g_w_test_GSO_all, 'UniformOutput', 0))]);
PercDiff_max = dPercDiff*ceil(PercDiff_max/dPercDiff);
PercDiff_min = dPercDiff*floor(PercDiff_min/dPercDiff);
N_contours = 1 + round((PercDiff_max - PercDiff_min)/dPercDiff);

if PercDiff_max < 0
    error('ERROR: ''PercDiff_max'' < 0!!!')
end
if PercDiff_min > 0
    error('ERROR: ''PercDiff_min'' > 0!!!')
end 

% colors for PercDiff
colors = [102, 102, 255; ...
          124, 203, 161; ...
          240, 116, 110; ...
          253, 222, 156; ...
          002, 144, 153; ...
          220, 057, 120; ...
          006, 082, 117]/255;
colors_1 = colors(1,:); %user-specified -- color for negative PercDiff
colors_2 = colors(6,:); %user-specified -- middle color
colors_3 = colors(4,:); %user-specified -- color for positive PercDiff
N_colors1 = ceil(N_contours*abs(PercDiff_min)/(PercDiff_max - PercDiff_min)); %user-specified
N_colors2 = floor(N_contours*PercDiff_max/(PercDiff_max - PercDiff_min)); %user-specified
N_colors_max = max([N_colors1, N_colors2]);
if (N_colors1 + N_colors2) ~= N_contours
    error('ERROR: ''N_colors1'' + ''N_colors2'' ~= ''N_contours''!!!')
end
colors_exp1 = [1, 1, 1]; %user-specified
colors_exp2 = [1, 1, 1]; %user-specified
colors_1 = colors_2 + (colors_1 - colors_2) .* (N_colors1/N_colors_max).^colors_exp1;
colors_3 = colors_2 + (colors_3 - colors_2) .* (N_colors2/N_colors_max).^colors_exp1;
colors_map1 = colors_1 + (colors_2 - colors_1) .* linspace(0,1,N_colors1)'.^colors_exp1;
colors_map2 = colors_2 + (colors_3 - colors_2) .* linspace(0,1,N_colors2)'.^colors_exp2;
colors_map = [colors_map1; colors_map2];

Q = 1/4;
PercDiff_QthTr_contours = [linspace(-abs(PercDiff_min)^Q, PercDiff_max^Q, N_contours/2), 0];
PercDiff_QthTr_contours = unique(PercDiff_QthTr_contours);
PercDiff_contours = sign(PercDiff_QthTr_contours) .* PercDiff_QthTr_contours.^(1/Q);
PercDiff_contours(abs(PercDiff_contours) < 5) = sign(PercDiff_contours(abs(PercDiff_contours) < 5)) .* 2.5.*ceil(abs(PercDiff_contours(abs(PercDiff_contours) < 5))/2.5);
PercDiff_contours((abs(PercDiff_contours) < 100) + (abs(PercDiff_contours) >= 5) == 2) = sign(PercDiff_contours((abs(PercDiff_contours) < 100) + (abs(PercDiff_contours) >= 5) == 2)) .* 5.*ceil(abs(PercDiff_contours((abs(PercDiff_contours) < 100) + (abs(PercDiff_contours) >= 5) == 2))/5);
PercDiff_contours(abs(PercDiff_contours) > 100) = sign(PercDiff_contours(abs(PercDiff_contours) > 100)) .* 10.*ceil(abs(PercDiff_contours(abs(PercDiff_contours) > 100))/10);
PercDiff_contours(PercDiff_contours > PercDiff_max) = PercDiff_max;
PercDiff_contours(PercDiff_contours < PercDiff_min) = PercDiff_min;
PercDiff_QthTr_contours = sign(PercDiff_contours) .* abs(PercDiff_contours).^Q;

for n = 1:N_tile
    
    % Medlyn model
    PercDiff_Med_local = PercDiff_Med_all{n};
    PercDiff_Med_local(isnan(PercDiff_Med_local)) = 0;
    PercDiff_Med_local(PercDiff_Med_local > PercDiff_max) = PercDiff_max;
    PercDiff_Med_local(PercDiff_Med_local < PercDiff_min) = PercDiff_min;
    
    % square-root scale 
    PercDiff_Med_local_QthRtTr = sign(PercDiff_Med_local) .* abs(PercDiff_Med_local).^Q;
    
    r3 = nexttile(2*N_tile + n);
    hold on
    contourf(T_a_test, RH_test, PercDiff_Med_local_QthRtTr, PercDiff_QthTr_contours, 'LineColor', 'none')
    [C, h] = contour(T_a_test, RH_test, VPD_L_test_all{n}, [0.5, 1, 2:2:VPD_L_max], 'LineColor', 'w', 'ShowText', 'on');
    hold off
    clabel(C, h, 'FontSize', 6, 'Color', 'w')
    caxis([-abs(PercDiff_min)^Q, PercDiff_max^Q])
    colormap(r3, colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    % % % xlabel('{\itT_a} [^\circC]')
    if n == 1
        ylabel('RH')
    end
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

c = colorbar(r3);
ylabel(c, ['Medlyn model', newline, '% Difference in', newline '{\itg}_1 from GSO'], 'fontsize', 6)
abs_PercDiff_max = max([abs(PercDiff_min), PercDiff_max]);
PercDiff_QthRtTr_Ticks = [linspace(-abs_PercDiff_max^Q, abs_PercDiff_max^Q, 6), 0];
PercDiff_QthRtTr_Ticks = unique(PercDiff_QthRtTr_Ticks);
PercDiff_Ticks = sign(PercDiff_QthRtTr_Ticks) .* PercDiff_QthRtTr_Ticks.^(1/Q);
PercDiff_Ticks(abs(PercDiff_Ticks) < 5) = sign(PercDiff_Ticks(abs(PercDiff_Ticks) < 5)) .* 2.5.*ceil(abs(PercDiff_Ticks(abs(PercDiff_Ticks) < 5))/2.5);
PercDiff_Ticks((abs(PercDiff_Ticks) < 100) + (abs(PercDiff_Ticks) >= 5) == 2) = sign(PercDiff_Ticks((abs(PercDiff_Ticks) < 100) + (abs(PercDiff_Ticks) >= 5) == 2)) .* 5.*ceil(abs(PercDiff_Ticks((abs(PercDiff_Ticks) < 100) + (abs(PercDiff_Ticks) >= 5) == 2))/5);
PercDiff_Ticks(abs(PercDiff_Ticks) > 100) = sign(PercDiff_Ticks(abs(PercDiff_Ticks) > 100)) .* 10.*ceil(abs(PercDiff_Ticks(abs(PercDiff_Ticks) > 100))/10);
PercDiff_Ticks(PercDiff_Ticks > PercDiff_max) = PercDiff_max;
PercDiff_Ticks(PercDiff_Ticks < PercDiff_min) = PercDiff_min;
PercDiff_Ticks = unique(PercDiff_Ticks);
PercDiff_QthRtTr_Ticks = sign(PercDiff_Ticks) .* abs(PercDiff_Ticks).^Q;
PercDiff_Ticks = num2cell(PercDiff_Ticks);
PercDiff_Ticks = cellfun(@(x) [num2str(x), '%'], PercDiff_Ticks, 'UniformOutput', 0);
c.Ticks = PercDiff_QthRtTr_Ticks;
c.TickLabels = PercDiff_Ticks;

for n = 1:N_tile
    
    % Prentice model
    PercDiff_Prent_local = PercDiff_Prent_all{n};
    PercDiff_Prent_local(isnan(PercDiff_Prent_local)) = 0;
    PercDiff_Med_local(PercDiff_Med_local > PercDiff_max) = PercDiff_max;
    PercDiff_Med_local(PercDiff_Med_local < PercDiff_min) = PercDiff_min;
    
    % square-root scale 
    PercDiff_Prent_local_QthRtTr = sign(PercDiff_Prent_local) .* abs(PercDiff_Prent_local).^Q;
    
    r5 = nexttile(4*N_tile + n);
    hold on
    contourf(T_a_test, RH_test, PercDiff_Prent_local_QthRtTr, PercDiff_QthTr_contours, 'LineColor', 'none')
    [C, h] = contour(T_a_test, RH_test, VPD_L_test_all{n}, [0.5, 1, 2:2:VPD_L_max], 'LineColor', 'w', 'ShowText', 'on');
    hold off
    clabel(C, h, 'FontSize', 6, 'Color', 'w')
    caxis([-abs(PercDiff_min)^Q, PercDiff_max^Q])
    colormap(r5, colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    % % % xlabel('{\itT_a} [^\circC]')
    if n == 1
        ylabel('RH')
    end
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

c = colorbar(r5);
ylabel(c, ['Prentice model', newline, '% Difference in', newline '{\itg}_1 from GSO'], 'fontsize', 6)
c.Ticks = PercDiff_QthRtTr_Ticks;
c.TickLabels = PercDiff_Ticks;

for n = 1:N_tile
    
    % Sperry model
    PercDiff_Sper_local = PercDiff_Sper_all{n};
    PercDiff_Sper_local(isnan(PercDiff_Sper_local)) = 0;
    PercDiff_Med_local(PercDiff_Med_local > PercDiff_max) = PercDiff_max;
    PercDiff_Med_local(PercDiff_Med_local < PercDiff_min) = PercDiff_min;
    
    % square-root scale 
    PercDiff_Sper_local_QthRtTr = sign(PercDiff_Sper_local) .* abs(PercDiff_Sper_local).^Q;
    
    r7 = nexttile(6*N_tile + n);
    hold on
    contourf(T_a_test, RH_test, PercDiff_Sper_local_QthRtTr, PercDiff_QthTr_contours, 'LineColor', 'none')
    [C, h] = contour(T_a_test, RH_test, VPD_L_test_all{n}, [0.5, 1, 2:2:VPD_L_max], 'LineColor', 'w', 'ShowText', 'on');
    hold off
    clabel(C, h, 'FontSize', 6, 'Color', 'w')
    caxis([-abs(PercDiff_min)^Q, PercDiff_max^Q])
    colormap(r7, colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    xlabel('{\itT_a} [^\circC]')
    if n == 1
        ylabel('RH')
    end
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

c = colorbar(r7);
ylabel(c, ['Sperry model', newline, '% Difference in', newline '{\itg}_1 from GSO'], 'fontsize', 6)
c.Ticks = PercDiff_QthRtTr_Ticks;
c.TickLabels = PercDiff_Ticks;

% add letters
rel_alphab_y = 0.96;
rel_alphab_x = 0.04;
for n = 1:(7*N_tile)
    nexttile(n)
    LETTER = ['(', char(96+n), ')'];
    xlim(xlim)
    ylim(ylim)
    x_axis_range = range(xlim);
    y_axis_range = range(ylim);
    x_axis_min = min(xlim);
    y_axis_min = min(ylim);
    text(x_axis_min + rel_alphab_x*x_axis_range, y_axis_min + rel_alphab_y*y_axis_range, ...
         LETTER, 'fontsize', 10, 'fontweight', 'bold', 'fontsize', 7, 'VerticalAlignment', 'top')
end

% change figure dimensions
set(gcf, 'position', [1500, -160, 500, 1100])

% print figure
print(gcf, '-djpeg', '-r900', [Species_clust_subset, '_g1_model_comparison_for_T_a_vs_RH_const_psi_soil.jpg'], '-painters', '-noui' )

%% FIGURE 5 with g1 of GSO without changes in Vcmax25 due to changes in leaf hydraulics
dg1_Med_contours = 0.5;
g1_Med_max = 10;    
N_contours = ceil(g1_Med_max/dg1_Med_contours);
g1_Med_max = dg1_Med_contours*N_contours;

% colors for g_w
colors = [102, 102, 255;...
          124, 203, 161; ...
          240, 116, 110; ...
          253, 222, 156; ...
          002, 144, 153; ...
          220, 057, 120; ...
          006, 082, 117]/255;
colors_1 = colors(1,:); %user-specified
colors_2 = colors(6,:); %user-specified
colors_3 = colors(4,:); %user-specified
N_colors1 = ceil(N_contours/2); %user-specified
N_colors2 = floor(N_contours/2); %user-specified
colors_exp1 = [1, 1, 1]; %user-specified
colors_exp2 = [1, 1, 1]; %user-specified
colors_map1 = colors_1 + (colors_2 - colors_1) .* linspace(0,1,N_colors1)'.^colors_exp1;
colors_map2 = colors_2 + (colors_3 - colors_2) .* linspace(0,1,N_colors2)'.^colors_exp2;
colors_map = [colors_map1; colors_map2];

% axes for g_w
T_a_test = linspace(T_a_min, T_a_max, N_test);
RH_test = linspace(RH_min, RH_max, N_test);
[T_a_test, RH_test] = meshgrid(T_a_test, RH_test);

figure
tiledlayout(1, N_tile, 'TileSpacing', 'tight')
for n = 1:N_tile
    
    psi_soil = psi_soil_test(n);
    
    % GSO model without changes in Vcmax25 due to changes in leaf hydraulics
    r1 = nexttile(n);
    hold on
    contourf(T_a_test, RH_test, g1_Med_test_GSO_const_Vcmax25_all{n}, 0:dg1_Med_contours:g1_Med_max, 'LineColor', 'none')
    hold off
    caxis([0, g1_Med_max])
    colormap(r1, colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    % % % xlabel('{\itT_a} [^\circC]')
    if n == 1
        ylabel('RH')
    end
    title(['{\it\psi_{soil}} = ', num2str(psi_soil), ' MPa'])
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

c = colorbar(r1);
ylabel(c, ['GSO model with {\itV_{c,max}}_{,25^\circC}', newline, 'varying only with {\it\psi_{soil}}', newline, '{\itg}_1 [kPa^{0.5}]'], 'fontsize', 8)
c.Ticks = 0:dg1_Med_contours*4:g1_Med_max;

% add letters
rel_alphab_y = 0.96;
rel_alphab_x = 0.04;
for n = 1:N_tile
    nexttile(n)
    LETTER = ['(', char(96+n), ')'];
    xlim(xlim)
    ylim(ylim)
    x_axis_range = range(xlim);
    y_axis_range = range(ylim);
    x_axis_min = min(xlim);
    y_axis_min = min(ylim);
    text(x_axis_min + rel_alphab_x*x_axis_range, y_axis_min + rel_alphab_y*y_axis_range, ...
         LETTER, 'fontsize', 10, 'fontweight', 'bold', 'fontsize', 7, 'VerticalAlignment', 'top')
end

% change figure dimensions
set(gcf, 'position', [1500, -60, 600, 150])

% print figure
print(gcf, '-djpeg', '-r600', [Species_clust_subset, '_g1_Med_of_GSO_with_const_Vcmax25_for_T_a_vs_RH_const_psi_soil.jpg'], '-painters', '-noui' )

%% FIGURE 6 with PLC
N_contours = 11;

% colors for PLC
colors = [102, 102, 255;...
          124, 203, 161; ...
          240, 116, 110; ...
          253, 222, 156; ...
          002, 144, 153; ...
          220, 057, 120; ...
          006, 082, 117]/255;
colors_1 = colors(1,:); %user-specified
colors_2 = colors(6,:); %user-specified
colors_3 = colors(4,:); %user-specified
N_colors1 = ceil(N_contours/2); %user-specified
N_colors2 = floor(N_contours/2); %user-specified
colors_exp1 = [1, 1, 1]; %user-specified
colors_exp2 = [1, 1, 1]; %user-specified
colors_map1 = colors_1 + (colors_2 - colors_1) .* linspace(0,1,N_colors1)'.^colors_exp1;
colors_map2 = colors_2 + (colors_3 - colors_2) .* linspace(0,1,N_colors2)'.^colors_exp2;
colors_map = [colors_map1; colors_map2];

% axes for g_w
T_a_test = linspace(T_a_min, T_a_max, N_test);
RH_test = linspace(RH_min, RH_max, N_test);
[T_a_test, RH_test] = meshgrid(T_a_test, RH_test);

figure
tiledlayout(1, N_tile, 'TileSpacing', 'tight')
for n = 1:N_tile
    
    psi_soil = psi_soil_test(n);
    
    % PLC
    r1 = nexttile(n);
    hold on
    contourf(T_a_test, RH_test, PLC_test_all{n}, linspace(0, 100, N_contours), 'LineColor', 'none')
    hold off
    caxis([0, 100])
    colormap(r1, colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    xlabel('{\itT_a} [^\circC]')
    if n == 1
        ylabel('RH')
    end
    title(['{\it\psi_{soil}} = ', num2str(psi_soil), ' MPa'])
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    set(ax, 'Layer', 'top')
    
end

c = colorbar(r1);
ylabel(c, 'PLC [%]', 'fontsize', 8)
c.Ticks = linspace(0, 100, 6);

% add letters
rel_alphab_y = 0.96;
rel_alphab_x = 0.04;
for n = 1:N_tile
    nexttile(n)
    LETTER = ['(', char(96+n), ')'];
    xlim(xlim)
    ylim(ylim)
    x_axis_range = range(xlim);
    y_axis_range = range(ylim);
    x_axis_min = min(xlim);
    y_axis_min = min(ylim);
    text(x_axis_min + rel_alphab_x*x_axis_range, y_axis_min + rel_alphab_y*y_axis_range, ...
         LETTER, 'fontsize', 10, 'fontweight', 'bold', 'fontsize', 7, 'VerticalAlignment', 'top')
end

% change figure dimensions
set(gcf, 'position', [1500, -60, 600, 200])

% print figure
print(gcf, '-djpeg', '-r600', [Species_clust_subset, '_PLC_for_T_a_vs_RH_const_psi_soil.jpg'], '-painters', '-noui' )


end
