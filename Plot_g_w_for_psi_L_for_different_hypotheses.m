function [] = Plot_g_w_for_psi_L_for_different_hypotheses(alpha_hat_L_best, gamma_L_best, K_ox_max_best, ...
                                                          a_L_0_best, RWC_T_L_TLP_best, N_Species_unique, ...
                                                          i, Species_subset, psi_L_subset, g_w_subset, Vcmax_subset, ...
                                                          T_L_subset, VPD_L_subset, P_atm_subset, c_a_subset)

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

% median leaf temperature, VPD, P_atm, and c_a
T_L = median(T_L_subset);
VPD_L = median(VPD_L_subset);
P_atm = median(P_atm_subset);
c_a = median(c_a_subset);

% photosynthetic parameters
o_i = 210 * 1e-3; %standard atmospheric partial pressure of oxygen [mol mol-1]
Rd25_Vcmax25_ratio = 0.015; %from Collatz et al. (1991)
T_L_K = T_L + 273.15; %[K]
Vcmax_Vcmax25_ratio = exp(65330*(T_L-25)/298.15/R./T_L_K);
Gamma_star = 1e-6 * 42.75*exp(37830*(T_L-25)/298.15/R./T_L_K); %[mol mol-1]
K_c = 1e-6 * 404.9*exp(79430*(T_L-25)/298.15/R./T_L_K); %[mol mol-1]
K_o = 1e-3 * 278.4*exp(36380*(T_L-25)/298.15/R./T_L_K); %[mol mol-1]
K_m = K_c.*(1 + o_i./K_o); %[mol mol-1]
Rd_Rd25_ratio = exp(46390*(T_L-25)/298.15/R./T_L_K);

% latent heat of vaporization
lambda_E_0C = 2.5e6; %latent heat of vaporization at reference temperature of 0C [J kg-1]
dlambda_E_dT_L = -2365; %slope between latent heat of vaporization, lambda_E, and leaf temperature in degrees Celcius, T_L [K kg-1 C-1]
lambda_E = lambda_E_0C + dlambda_E_dT_L*T_L;

%% Predict stomatal conductance for psi_L (of xylem)
N_test = 3e2;
psi_L_min = min(psi_L_subset);
psi_L_min = 0.5*floor(psi_L_min/0.5);
psi_L_test = linspace(0, psi_L_min, N_test);
g_w_test = nan(3, N_test); %three rows -- 1st row for FULL MODEL, 2nd row for WITHOUT NSLs, and 3rd row for NO EFFEECT OF OA on dA_n/dE
for m = 1:3 % 1st iteration for FULL MODEL, 2nd iteration for WITHOUT NSLs, and 3rd iteration for NO EFFEECT OF OA on dA_n/dE

    j = 0;
    while 1

        j = j + 1;
        psi_L = psi_L_test(j);

        % predict pi_ox_0_25C from regression
        pi_ox_0_25C = pi_ox_0_25C_func(psi_L);
        pi_ox_0 = pi_ox_0_25C*(T_L+273.15)/298.15;
        
        % bisection for RWC_S_L at stomatal closure, given that psi_ox = psi_L at stomatal closure (E = 0)
        RWC_S_L_norm_fun = @(RWC_S_L) (RWC_S_L - RWC_S_L_TLP)/(1 - RWC_S_L_TLP);
        pi_ox_fun = @(RWC_S_L) pi_ox_0./RWC_S_L;
        P_ox_fun = @(RWC_S_L) -pi_ox_0 * max(0, RWC_S_L_norm_fun(RWC_S_L));
        psi_ox_fun = @(RWC_S_L) pi_ox_fun(RWC_S_L) + P_ox_fun(RWC_S_L);

        M_test = 1e2;
        RWC_S_L_at_clsr_test = linspace(0, 1, M_test);
        l = 0;
        while 1

            l = l + 1;
            if l > 1e2
                error('ERROR: Cannot solve for ''RWC_S_L'' at stomatal closure!!!')
            end

            psi_ox_test = psi_ox_fun(RWC_S_L_at_clsr_test);
            psi_ox_error_test = psi_ox_test - psi_L;

            if any(abs(psi_ox_error_test) < 1e-4)
                break
            end

            diff_sign_psi_ox_error_test = diff(sign(psi_ox_error_test));
            ind_lb = find((diff_sign_psi_ox_error_test ~= 0), 1, 'last'); %if multiple solutions for RWC_S_L, choose the largest value
            ind_ub = ind_lb + 1;
            RWC_S_L_at_clsr_lb = RWC_S_L_at_clsr_test(ind_lb);
            RWC_S_L_at_clsr_ub = RWC_S_L_at_clsr_test(ind_ub);

            M_test = 3;
            RWC_S_L_at_clsr_test = linspace(RWC_S_L_at_clsr_lb, RWC_S_L_at_clsr_ub, M_test);

        end
        RWC_S_L_at_clsr = RWC_S_L_at_clsr_test(abs(psi_ox_error_test) == min(abs(psi_ox_error_test)));

        if RWC_S_L_at_clsr <= RWC_S_L_TLP
            stomata_open = 0;
        else
            
            % gas exchange at stomatal closure
            pi_ox_at_clsr = pi_ox_0/RWC_S_L_at_clsr;
            Vcmax25_at_clsr = Vcmax25_func(pi_ox_at_clsr);
            Vcmax_at_clsr = Vcmax_Vcmax25_ratio * Vcmax25_at_clsr;
            Rd25_at_clsr = Rd25_Vcmax25_ratio * Vcmax25_at_clsr;
            Rd_at_clsr = Rd_Rd25_ratio * Rd25_at_clsr;
            c_i_at_clsr = (Vcmax_at_clsr*Gamma_star + Rd_at_clsr*K_m)/(Vcmax_at_clsr - Rd_at_clsr);
            lambda_at_clsr = (c_a - c_i_at_clsr)/1.6/VPD_L*P_atm;
            chi_w_at_clsr = alpha_hat_L*m_w/rho_w/w/R/T_L_K.*abs(pi_ox_0).*(lambda_E/c_w/T_L_K./(RWC_S_L_at_clsr + sigma_L) - 1./RWC_S_L_at_clsr);
            
            if chi_w_at_clsr >= lambda_at_clsr
                stomata_open = 0;
            else
            	% bisection
                M_test = 1e3;
                RWC_S_L_norm_at_clsr = (RWC_S_L_at_clsr - RWC_S_L_TLP)/(1 - RWC_S_L_TLP);
                RWC_S_L_norm = linspace(0, RWC_S_L_norm_at_clsr, M_test); % initial guess
                l = 0;
                stomata_open = 1;
                while 1

                    l = l + 1;
                    if l > 1e2
                       error('ERROR: Cannot solve for g_s!!') 
                    end

                    RWC_S_L = RWC_S_L_TLP + RWC_S_L_norm*(1 - RWC_S_L_TLP);
                    pi_ox = pi_ox_0./RWC_S_L;
                    P_ox = -pi_ox_0*RWC_S_L_norm;
                    psi_ox = pi_ox + P_ox;
                    E = K_ox_max*max(0, RWC_S_L_norm).*(psi_L - psi_ox);
                    E(E < 0) = nan;
                    E(RWC_S_L_norm == RWC_S_L_norm_at_clsr) = 0;
                    if m == 2
                        % on 2nd m loop, ignore NSLs
                        if j == 1
                            fixed_pi_ox_0 = pi_ox_0_25C_func(0);
                            fixed_RWC_S_L = RWC_S_L;
                            fixed_pi_ox = fixed_pi_ox_0./fixed_RWC_S_L;
                            fixed_Vcmax25 = Vcmax25_func(fixed_pi_ox);
                        end
                        Vcmax25 = fixed_Vcmax25;
                    else
                        Vcmax25 = Vcmax25_func(pi_ox);
                    end
                    Vcmax = Vcmax_Vcmax25_ratio * Vcmax25;
                    Rd25 = Rd25_Vcmax25_ratio * Vcmax25;
                    Rd = Rd_Rd25_ratio * Rd25;
                    g_w = E*P_atm/VPD_L;
                    g_c = g_w/1.6;
                    B = K_m - c_a + (Vcmax - Rd)./g_c;
                    C = -(c_a + Rd./g_c)*K_m - Gamma_star*Vcmax./g_c;
                    c_i = -(B/2) + ((B/2).^2 - C).^0.5;
                    c_i(RWC_S_L_norm == RWC_S_L_norm_at_clsr) = c_i_at_clsr;
                    A_n = Vcmax.*(c_i - Gamma_star)./(c_i + K_m) - Rd;
                    A_n(RWC_S_L_norm == RWC_S_L_norm_at_clsr) = 0;
                    k = Vcmax*(K_m + Gamma_star)./(c_i + K_m).^2;
                    lambda = k./(k+g_c).*A_n./E;
                    lambda(RWC_S_L_norm == RWC_S_L_norm_at_clsr) = lambda_at_clsr;
                    if m == 3
                        % on 3rd m loop, ignore effect of OA on dA_n/dE
                        fixed_pi_ox_0 = pi_ox_0_25C_func(0);
                        chi_w = alpha_hat_L*m_w/rho_w/w/R/T_L_K.*abs(fixed_pi_ox_0).*(lambda_E/c_w/T_L_K./(RWC_S_L + sigma_L) - 1./RWC_S_L);
                    else
                        chi_w = alpha_hat_L*m_w/rho_w/w/R/T_L_K.*abs(pi_ox_0).*(lambda_E/c_w/T_L_K./(RWC_S_L + sigma_L) - 1./RWC_S_L);
                    end
                    chi_w_error = chi_w - lambda;

                    % remove nan's
                    ind_not_nan = find(~isnan(chi_w_error));
                    RWC_S_L_norm = RWC_S_L_norm(ind_not_nan);
                    chi_w_error = chi_w_error(ind_not_nan);
                    if (m == 2) && (j == 1)
                        fixed_Vcmax25 = fixed_Vcmax25(ind_not_nan);
                    end

                    if all(chi_w_error > 0)
                        % stomatal closure
                        stomata_open = 0;
                        break
                    end

                    if all(chi_w_error < 0)
                        % nan
                        stomata_open = 0; %nan;
                        break
                    end

                    if ((l > 2) && (min(abs(chi_w_error)) < 1e-6)) || ((l > 10) && (range(RWC_S_L_norm) < 1e-4))
                        break
                    end

                    diff_sign_chi_w_error = diff(sign(chi_w_error));
                    if ~any(diff_sign_chi_w_error ~= 0)
                        error('ERROR: Cannot solve for g_s!!') 
                    end
                    ind_lb = find((diff_sign_chi_w_error ~= 0), 1, 'last');
                    ind_ub = ind_lb + 1;
                    RWC_S_L_norm_lb = RWC_S_L_norm(ind_lb);
                    RWC_S_L_norm_ub = RWC_S_L_norm(ind_ub);
                    M_test = 3;
                    RWC_S_L_norm = linspace(RWC_S_L_norm_lb, RWC_S_L_norm_ub, M_test);

                end
            end
            
        end
        
        if stomata_open == 1
            g_w_test(m,j) = g_w(abs(chi_w_error) == min(abs(chi_w_error)));
            if (m == 2) && (j == 1)
                fixed_Vcmax25 = fixed_Vcmax25(abs(chi_w_error) == min(abs(chi_w_error)));
            end
        elseif stomata_open == 0
            g_w_test(m,j) = 0;
            if (m == 2) && (j == 1)
                error('ERROR: No code establising ''fixed_Vcmax25''!!!')
            end
        elseif isnan(stomata_open)
            g_w_test(m,j) = 0; %nan
            if (m == 2) && (j == 1)
                error('ERROR: No code establising ''fixed_Vcmax25''!!!')
            end
        else
            error('ERROR: ''stomata_open'' should be 0 or 1!!!')
        end
                
        if (j == N_test) || (g_w_test(m,j) == 0)
            % stop solving for g_w_test for loop m if either stomatal closure or finished loop
            break
        end

    end

end

% colors
color_1 = [102, 102, 255]/255;
color_2 = [220, 057, 120]/255;
color_3 = [002, 144, 153]/255;

% figure
N_tile = 2*ceil(N_Species_unique/2);

fig_name = 'g_w_VS_psi_L_X_for_different_hypotheses';
if i == 1
    % create figure
    figure
    tiledlayout(N_tile/2, 2)
else
    % open figure
    openfig(fig_name);
end

% limits and ticks of axes
x_max = -psi_L_min;
if x_max > 2
    x_ticks = 0:1:floor(x_max);
else
    x_ticks = 0:0.5:x_max;
end

% plot
nexttile(i)
hold on
plot(-psi_L_subset, g_w_subset, 'o', 'Color', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', 2, 'DisplayName', 'Obs.')
plot(-psi_L_test, g_w_test(1,:), 'Color', color_1, 'LineWidth', 1, 'DisplayName', 'Full model')
plot(-psi_L_test, g_w_test(2,:), '--', 'Color', color_2, 'LineWidth', 1.5, 'DisplayName', 'Without NSLs')
plot(-psi_L_test, g_w_test(3,:), '--', 'Color', color_3, 'LineWidth', 1.5, 'DisplayName', ['Without effect', newline, 'of OA on {\itdA_n}/{\itdE}'])
xlim([0, x_max])
xticks(x_ticks)
xlabel('Obs. -{\it\psi_L} [MPa]')
ylabel(['Obs. and Pred. {\itg_w}', newline, '[mol\cdotm^{-2}\cdots^{-1}]'])
ax = gca;
ax.FontSize = 6;
ax.XLabel.FontSize = 8;
ax.YLabel.FontSize = 8;
ax.Title.FontSize = 7;

% title
TITLE = Species_subset; 
title(TITLE)

% save figure
savefig(fig_name)

if i < N_Species_unique
    % close figure
    close(gcf)
elseif i == N_Species_unique
    
    % add letters
    rel_alphab_y = 0.94;
    rel_alphab_x = 0.04;
    for j = 1:N_Species_unique
        nexttile(j)
        LETTER = ['(', char(96+j), ')'];
        xlim(xlim)
        ylim(ylim)
        x_axis_max = max(xlim);
        y_axis_max = max(ylim);
        text(0 + rel_alphab_x*(x_axis_max - 0), 0 + rel_alphab_y*(y_axis_max - 0), ...
             LETTER, 'fontsize', 10, 'fontweight', 'bold', 'BackgroundColor', 'w', 'fontsize', 7, 'VerticalAlignment', 'top')
    end
    
    % add legend
    if 2*floor(N_Species_unique/2) ~= N_Species_unique
        
        nexttile(N_Species_unique + 1);
        hold on
        plot(nan, nan, 'o', 'Color', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', 2, 'DisplayName', 'Obs.')
        plot(nan, nan, 'Color', color_1, 'LineWidth', 1, 'DisplayName', 'Full model')
        plot(nan, nan, '--', 'Color', color_2, 'LineWidth', 1, 'DisplayName', 'Without NSLs')
        plot(nan, nan, '--', 'Color', color_3, 'LineWidth', 1, 'DisplayName', ['Without effect', newline, 'of OA on {\itdA_n}/{\itdE}'])
        hold off
        set(gca,'XColor', 'none','YColor','none')
        legend
        
    end
    
    % change figure dimensions
    set(gcf, 'position', [1500, -60, 400, 900])
    
    % print figure
    print(gcf, '-djpeg', '-r600', [fig_name, '.jpg'], '-painters', '-noui' )
end


end

