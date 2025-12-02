function [] = Plot_g_w_for_psi_L_vs_VPD(alpha_hat_L_best, gamma_L_best, K_ox_max_best, ...
                                        a_L_0_best, RWC_T_L_TLP_best, Species_clust_subset, ...
                                        psi_L_subset, Vcmax_subset, T_L_subset, g_w_subset)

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

% temperature correct Vcmax
T_L_K = T_L_subset + 273.15; %[K]
Vcmax_Vcmax25_ratio = exp(65330*(T_L_subset-25)/298.15/R./T_L_K);
Vcmax25 = Vcmax_subset./Vcmax_Vcmax25_ratio;

% regress Vcmax25 with pi_ox as linear function
p_Vcmax25 = polyfit(pi_ox_pred(pi_ox_pred > -inf), Vcmax25(pi_ox_pred > -inf), 1);
Vcmax25_func = @(pi_ox) max(0, p_Vcmax25(1)*pi_ox + p_Vcmax25(2));

% regress pi_ox_0 with psi_L (of xylem) as exponential function
p_pi_ox_0_25C = polyfit(psi_L_subset(~isnan(pi_ox_0_25C_pred)), log(-pi_ox_0_25C_pred(~isnan(pi_ox_0_25C_pred))), 1);
if p_pi_ox_0_25C(1) > 0
    p_pi_ox_0_25C(1) = 0;
    p_pi_ox_0_25C(2) = log(-mean(pi_ox_0_25C_pred(~isnan(pi_ox_0_25C_pred))));
end
pi_ox_0_25C_func = @(psi_L) -exp(p_pi_ox_0_25C(1)*psi_L + p_pi_ox_0_25C(2));

% P_atm and c_a
P_atm = 101.325; %[kPa];
c_a = 400e-6; %[mol mol-1]

% leaf temperature
T_L_test = [25, 40];
N_tile = length(T_L_test);
N_contours = nan(1, N_tile);
g_w_test_all = cell(1, N_tile);

for n = 1:N_tile

    T_L = T_L_test(n);

    % photosynthetic parameters
    o_i = 210 * 1e-3; %standard atmospheric partial pressure of oxygen [mol mol-1]
    Rd25_Vcmax25_ratio = 0.015; %from Collatz et al. (1991)
    T_L_K = T_L + 273.15; %[K]
    Vcmax_Vcmax25_ratio = exp(65330*(T_L-25)/298.15/R./T_L_K) * (1 + exp((298.15*Delta_S - 2e5)/R/298.15)) / (1 + exp((T_L_K*Delta_S - 2e5)/R/T_L_K)); %modify to include temperature optimum and response to high temperatures
    Gamma_star = 1e-6 * 42.75*exp(37830*(T_L-25)/298.15/R./T_L_K); %[mol mol-1]
    K_c = 1e-6 * 404.9*exp(79430*(T_L-25)/298.15/R./T_L_K); %[mol mol-1]
    K_o = 1e-3 * 278.4*exp(36380*(T_L-25)/298.15/R./T_L_K); %[mol mol-1]
    K_m = K_c.*(1 + o_i./K_o); %[mol mol-1]
    Rd_Rd25_ratio = exp(46390*(T_L-25)/298.15/R./T_L_K);

    % latent heat of vaporization
    lambda_E_0C = 2.5e6; %latent heat of vaporization at reference temperature of 0C [J kg-1]
    dlambda_E_dT_L = -2365; %slope between latent heat of vaporization, lambda_E, and leaf temperature in degrees Celcius, T_L [K kg-1 C-1]
    lambda_E = lambda_E_0C + dlambda_E_dT_L*T_L;

    %% Predict stomatal conductance for psi_L (of xylem) and VPD
    N_test = 1e2;
    psi_L_min = min(psi_L_subset(g_w_subset > (min(g_w_subset) + 0.05*range(g_w_subset)))); 
    psi_L_min = 0.5*floor(psi_L_min/0.5);
    psi_L_test = linspace(0, psi_L_min, N_test);
    VPD_L_min = 0.5;
    VPD_L_max = 5;
    VPD_L_test = linspace(VPD_L_min, VPD_L_max, N_test);
    [psi_L_test, VPD_L_test] = meshgrid(psi_L_test, VPD_L_test);
    g_w_test = nan(N_test, N_test);
    for m = 1:N_test
        for j = 1:N_test

            psi_L = psi_L_test(m,j);
            VPD_L = VPD_L_test(m,j);

            % predict pi_ox_0_25C from regression
            pi_ox_0_25C = pi_ox_0_25C_func(psi_L);
            pi_ox_0 = pi_ox_0_25C*T_L_K/298.15; 
            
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
                        Vcmax25 = Vcmax25_func(pi_ox);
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
                        chi_w = alpha_hat_L*m_w/rho_w/w/R/T_L_K.*abs(pi_ox_0).*(lambda_E/c_w/T_L_K./(RWC_S_L + sigma_L) - 1./RWC_S_L);
                        chi_w_error = chi_w - lambda;

                        % remove nan's
                        ind_not_nan = find(~isnan(chi_w_error));
                        RWC_S_L_norm = RWC_S_L_norm(ind_not_nan);
                        chi_w_error = chi_w_error(ind_not_nan);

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
            elseif stomata_open == 0
                g_w_test(m,j) = 0;
            elseif isnan(stomata_open)
                g_w_test(m,j) = nan;
            else
                error('ERROR: ''stomata_open'' should be 0 or 1!!!')
            end
            
        end
    end
    
    g_w_test_all{n} = g_w_test;
    
end

% % % dg_w_contours = 0.02;
g_w_max = max(cell2mat(cellfun(@(x) max(x, [], 'all'), g_w_test_all, 'UniformOutput', 0)));
dg_w_contours = g_w_max/10;
dg_w_contours = 0.01 * floor(dg_w_contours/0.01);
N_contours = ceil(g_w_max/dg_w_contours);
g_w_max = dg_w_contours*N_contours;

% colors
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
colors_map1 = zeros(N_colors1, 3);
colors_map2 = zeros(N_colors2, 3);
for i = 1:3
    colors_map1(:,i) = colors_1(i) + (colors_2(i) - colors_1(i)) * linspace(0,1,N_colors1)'.^colors_exp1(i);
    colors_map2(:,i) = colors_2(i) + (colors_3(i) - colors_2(i)) * linspace(0,1,N_colors2)'.^colors_exp2(i);
end
colors_map = [colors_map1; colors_map2];


figure
tiledlayout(1, N_tile)
for n = 1:N_tile
    
    T_L = T_L_test(n);
    
    nexttile(n)
    contourf(-psi_L_test, VPD_L_test, g_w_test_all{n}, 0:dg_w_contours:g_w_max, 'LineColor', 'none')
    caxis([0, g_w_max])
    colormap(colors_map)
    
    xlabel('-{\it\psi_L} [MPa]')
    ylabel('{\itD_L} [kPa]')
    title(['{\itT_L} = ', num2str(T_L), '^\circC'])
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    
end

c = colorbar;
ylabel(c, '{\itg_w} [mol\cdotm^{-2}\cdots^{-1}]', 'fontsize', 8)

% add letters
rel_alphab_y = 0.96;
rel_alphab_x = 0.04;
for n = 1:N_tile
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
set(gcf, 'position', [1500, -60, 400, 200])

% print figure
print(gcf, '-djpeg', '-r600', [Species_clust_subset, '_g_w_for_psi_L_vs_VPD.jpg'], '-painters', '-noui' )

end

