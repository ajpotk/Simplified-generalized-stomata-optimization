function [] = Plot_g_w_for_T_a_vs_RH_const_psi_L_v1(alpha_hat_L_best, gamma_L_best, K_ox_max_best, ...
                                                    a_L_0_best, RWC_T_L_TLP_best, Species_clust_subset, ...
                                                    psi_L_subset, Vcmax_subset, T_L_subset)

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
c_p = 29.3; %specific heat capacity of iar [J mol-1 K-1]
sigma = 5.67e-8; %Stefan–Boltzman constant [W m-2 K-4]
emiss_L = 0.97; %leaf emissivity [-]
g_H_a = 3; %boundary layer heat conductance [mol m-2 s-1]
R_abs = 300; %absorbed shortwave radiation [W m-2]
lambda_E_0C = 2.5e6; %latent heat of vaporization at reference temperature of 0C [J kg-1]
dlambda_E_dT_L = -2365; %slope between latent heat of vaporization, lambda_E, and leaf temperature in degrees Celcius, T_L [K kg-1 C-1]

% photosynthetic parameters
o_i = 210 * 1e-3; %standard atmospheric partial pressure of oxygen [mol mol-1]
Rd25_Vcmax25_ratio = 0.015; %from Collatz et al. (1991)

% air temperature and RH
N_test = 3e1;
T_a_min = 0;
T_a_max = 50;
T_a_test = linspace(T_a_min, T_a_max, N_test);
RH_min = 0.05;
RH_max = 0.95;
RH_test = linspace(RH_min, RH_max, N_test);
[T_a_test, RH_test] = meshgrid(T_a_test, RH_test);

% leaf water potential (of xylem)
psi_L_test = [0, -1, -2];
N_tile = length(psi_L_test);
g_w_test_all = cell(1, N_tile);
VPD_L_test_all = cell(1, N_tile);
T_L_test_all = cell(1, N_tile);

for n = 1:N_tile
    
    g_w_test = nan(N_test, N_test);
    VPD_L_test = nan(N_test, N_test);
    T_L_test = nan(N_test, N_test);
    
    % leaf water potential (of xylem)
    psi_L = psi_L_test(n);
    
    % predict pi_ox_0_25C from regression
    pi_ox_0_25C = pi_ox_0_25C_func(psi_L);
    
    for m = 1:N_test
        for j = 1:N_test
            
            disp(['n = ', num2str(n), ', m = ', num2str(m), ', j = ', num2str(j)])
            
            T_a = T_a_test(m,j);
            RH = RH_test(m,j);
            
            T_a_K = T_a + 273.15;
            e_a = RH*0.61078*exp(17.27*T_a/(T_a + 237.3)); %air vapor pressure in [kPa] -- Teten's equation
            
            % calculate leaf temperature at stomatal closure
            T_L_at_clsr = T_a; %initial guess
            l = 0;
            while 1

                l = l + 1;
                if l > 1e2
                    error('ERROR: Cannot solve for T_L!!') 
                end

                T_L_K_at_clsr = T_L_at_clsr + 273.15;
                R_l = 2*sigma*(emiss_L*T_L_K_at_clsr^4 - T_a_K^4);
                dT_L_at_clsr = T_a + (R_abs - R_l)/2/c_p/g_H_a - T_L_at_clsr;

                if abs(dT_L_at_clsr) < 1e-4
                    break
                end

                T_L_at_clsr = T_L_at_clsr + dT_L_at_clsr;
                
            end
            T_L_K_at_clsr = T_L_at_clsr + 273.15;
            pi_ox_0_clsr = pi_ox_0_25C*T_L_K_at_clsr/298.15; 
            e_L_at_clsr = 0.61078 * exp(17.27*T_L_at_clsr./(T_L_at_clsr + 237.3)); % saturated leaf vapor pressure in [kPa] -- Teten's equation
            VPD_L_at_clsr = e_L_at_clsr - e_a; %vapor pressure deficit in [kPa]
            lambda_E_at_clsr = lambda_E_0C + dlambda_E_dT_L*T_L_at_clsr;
            
            % calculate RWC_S_L at stomatal closure, given that psi_ox = psi_L at stomatal closure (E = 0)
            RWC_S_L_norm_fun = @(RWC_S_L) (RWC_S_L - RWC_S_L_TLP)/(1 - RWC_S_L_TLP);
            pi_ox_fun = @(RWC_S_L) pi_ox_0_clsr./RWC_S_L;
            P_ox_fun = @(RWC_S_L) -pi_ox_0_clsr * max(0, RWC_S_L_norm_fun(RWC_S_L));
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
                pi_ox_at_clsr = pi_ox_0_clsr/RWC_S_L_at_clsr;
                Vcmax25_at_clsr = Vcmax25_func(pi_ox_at_clsr);
                Vcmax_Vcmax25_ratio_at_clsr = exp(65330*(T_L_at_clsr-25)/298.15/R./T_L_K_at_clsr) * (1 + exp((298.15*Delta_S - 2e5)/R/298.15)) / (1 + exp((T_L_K_at_clsr*Delta_S - 2e5)/R/T_L_K_at_clsr)); %modify to include temperature optimum and response to high temperatures
                Vcmax_at_clsr = Vcmax_Vcmax25_ratio_at_clsr * Vcmax25_at_clsr;
                Rd25_at_clsr = Rd25_Vcmax25_ratio * Vcmax25_at_clsr;
                Rd_Rd25_ratio_at_clsr = exp(46390*(T_L_at_clsr-25)/298.15/R./T_L_K_at_clsr);
                Rd_at_clsr = Rd_Rd25_ratio_at_clsr * Rd25_at_clsr;
                Gamma_star_at_clsr = 1e-6 * 42.75*exp(37830*(T_L_at_clsr-25)/298.15/R./T_L_K_at_clsr); %[mol mol-1]
                K_c_at_clsr = 1e-6 * 404.9*exp(79430*(T_L_at_clsr-25)/298.15/R./T_L_K_at_clsr); %[mol mol-1]
                K_o_at_clsr = 1e-3 * 278.4*exp(36380*(T_L_at_clsr-25)/298.15/R./T_L_K_at_clsr); %[mol mol-1]
                K_m_at_clsr = K_c_at_clsr.*(1 + o_i./K_o_at_clsr); %[mol mol-1]
                c_i_at_clsr = (Vcmax_at_clsr*Gamma_star_at_clsr + Rd_at_clsr*K_m_at_clsr)/(Vcmax_at_clsr - Rd_at_clsr);
                lambda_at_clsr = (c_a - c_i_at_clsr)/1.6/VPD_L_at_clsr*P_atm;
                chi_w_at_clsr = alpha_hat_L*m_w/rho_w/w/R/T_L_K_at_clsr.*abs(pi_ox_0_clsr).*(lambda_E_at_clsr/c_w/T_L_K_at_clsr./(RWC_S_L_at_clsr + sigma_L) - 1./RWC_S_L_at_clsr);
                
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

                        % calculate leaf temperature from transpiration
                        RWC_S_L = RWC_S_L_TLP + RWC_S_L_norm*(1 - RWC_S_L_TLP);
                        T_L = nan(1, M_test);
                        pi_ox_0 = nan(1, M_test);
                        pi_ox = nan(1, M_test);
                        P_ox = nan(1, M_test);
                        psi_ox = nan(1, M_test);
                        E = nan(1, M_test);
                        for r = 1:M_test

                            T_L_r = T_a; %initial guess

                            o = 0;
                            while 1

                                o = o + 1;
                                if o > 1e2
                                    error('ERROR: Cannot solve for T_L!!') 
                                end

                                T_L_K_r = T_L_r + 273.15;
                                R_l = 2*sigma*(emiss_L*T_L_K_r^4 - T_a_K^4);
                                lambda_E_n = lambda_E_0C + dlambda_E_dT_L*T_L_r;
                                pi_ox_0_r = pi_ox_0_25C.*(T_L_r+273.15)./298.15;
                                pi_ox_r = pi_ox_0_r./RWC_S_L(r);
                                P_ox_r = -pi_ox_0_r.*RWC_S_L_norm(r);
                                psi_ox_r = pi_ox_r + P_ox_r;
                                E_r = K_ox_max*max(0, RWC_S_L_norm(r)).*(psi_L - psi_ox_r);
                                L = m_w*lambda_E_n*E_r;
                                dT_L_r = T_a + (R_abs - R_l - L)/2/c_p/g_H_a - T_L_r;

                                if (abs(dT_L_r) < 1e-4) || ((o > 10) && (abs(dT_L_r) < 1e-2) && (E_r < 0))
                                    break
                                end

                                T_L_r = T_L_r + dT_L_r;
                            end

                            T_L(r) = T_L_r; 
                            pi_ox_0(r) = pi_ox_0_r;
                            pi_ox(r) = pi_ox_r;
                            P_ox(r) = P_ox_r;
                            psi_ox(r) = psi_ox_r;
                            E(r) = E_r;

                        end
                        T_L(RWC_S_L_norm == RWC_S_L_norm_at_clsr) = T_L_at_clsr;
                        lambda_E = lambda_E_0C + dlambda_E_dT_L*T_L;
                        T_L_K = T_L + 273.15; 
                        E(E < 0) = nan;
                        E(RWC_S_L_norm == RWC_S_L_norm_at_clsr) = 0;

                        % photosynthetic parameters
                        Vcmax_Vcmax25_ratio = exp(65330*(T_L-25)/298.15/R./T_L_K) .* (1 + exp((298.15*Delta_S - 2e5)/R/298.15)) ./ (1 + exp((T_L_K*Delta_S - 2e5)/R./T_L_K)); %modify to include temperature optimum and response to high temperatures
                        Gamma_star = 1e-6 * 42.75*exp(37830*(T_L-25)/298.15/R./T_L_K); %[mol mol-1]
                        K_c = 1e-6 * 404.9*exp(79430*(T_L-25)/298.15/R./T_L_K); %[mol mol-1]
                        K_o = 1e-3 * 278.4*exp(36380*(T_L-25)/298.15/R./T_L_K); %[mol mol-1]
                        K_m = K_c.*(1 + o_i./K_o); %[mol mol-1]
                        Rd_Rd25_ratio = exp(46390*(T_L-25)/298.15/R./T_L_K);
                        Vcmax25 = Vcmax25_func(pi_ox);
                        Vcmax = Vcmax_Vcmax25_ratio .* Vcmax25;
                        Rd25 = Rd25_Vcmax25_ratio * Vcmax25;
                        Rd = Rd_Rd25_ratio .* Rd25;

                        % VPD
                        e_L = 0.61078 * exp(17.27*T_L./(T_L + 237.3)); % saturated leaf vapor pressure in [kPa] -- Teten's equation
                        VPD_L = e_L - e_a; %vapor pressure deficit in [kPa]
                        VPD_L(VPD_L < 0) = nan;

                        % gas exchange and marginal carbon cost and profit of water 
                        g_w = E*P_atm./VPD_L;
                        g_c = g_w/1.6;
                        B = K_m - c_a + (Vcmax - Rd)./g_c;
                        C = -(c_a + Rd./g_c).*K_m - Gamma_star.*Vcmax./g_c;
                        c_i = -(B/2) + ((B/2).^2 - C).^0.5;
                        c_i(RWC_S_L_norm == RWC_S_L_norm_at_clsr) = c_i_at_clsr;
                        A_n = Vcmax.*(c_i - Gamma_star)./(c_i + K_m) - Rd;
                        A_n(RWC_S_L_norm == RWC_S_L_norm_at_clsr) = 0;
                        k = Vcmax.*(K_m + Gamma_star)./(c_i + K_m).^2;
                        lambda = k./(k+g_c).*A_n./E;
                        lambda(RWC_S_L_norm == RWC_S_L_norm_at_clsr) = lambda_at_clsr;
                        chi_w = alpha_hat_L*m_w/rho_w/w/R./T_L_K.*abs(pi_ox_0).*(lambda_E/c_w./T_L_K./(RWC_S_L + sigma_L) - 1./RWC_S_L);
                        chi_w_error = chi_w - lambda;

                        % remove nan's and -infs
                        ind_not_nan = find(~isnan(chi_w_error));
                        RWC_S_L_norm = RWC_S_L_norm(ind_not_nan);
                        chi_w_error = chi_w_error(ind_not_nan);
                        T_L = T_L(ind_not_nan);
                        VPD_L = VPD_L(ind_not_nan);
                        
                        if isempty(RWC_S_L_norm)
                            % stomatal closure
                            stomata_open = 0;
                            break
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
                VPD_L_test(m,j) = VPD_L(abs(chi_w_error) == min(abs(chi_w_error)));
                T_L_test(m,j) = T_L(abs(chi_w_error) == min(abs(chi_w_error)));
            elseif stomata_open == 0
                g_w_test(m,j) = 0;
                VPD_L_test(m,j) = VPD_L_at_clsr;
                T_L_test(m,j) = T_L_at_clsr;
            elseif isnan(stomata_open)
                g_w_test(m,j) = 0; %nan;
                VPD_L_test(m,j) = VPD_L_at_clsr; %nan;
                T_L_test(m,j) = T_L_at_clsr; %nan;
            else
                error('ERROR: ''stomata_open'' should be 0 or 1!!!')
            end

        end

    end
    
    g_w_test_all{n} = g_w_test;
    VPD_L_test_all{n} = VPD_L_test;
    T_L_test_all{n} = T_L_test;
    
end

% % % VPD_L_max = max(cell2mat(cellfun(@(x) max(x, [], 'all'), VPD_L_test_all, 'UniformOutput', 0)));
% % % VPD_L_max = floor(VPD_L_max);
VPD_L_max = 8;

%% FIGURE 1 with partial derivatives
dg_w_contours = 0.02;
g_w_max = max(cell2mat(cellfun(@(x) max(x, [], 'all'), g_w_test_all, 'UniformOutput', 0)));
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

% axes for g_w
T_a_test = linspace(T_a_min, T_a_max, N_test);
RH_test = linspace(RH_min, RH_max, N_test);
[T_a_test, RH_test] = meshgrid(T_a_test, RH_test);

figure
tiledlayout(3, N_tile)
for n = 1:N_tile
    
    psi_L = psi_L_test(n);
    
    nexttile(n)
    hold on
    contourf(T_a_test, RH_test, g_w_test_all{n}, 0:dg_w_contours:g_w_max, 'LineColor', 'none')
    [C, h] = contour(T_a_test, RH_test, VPD_L_test_all{n}, [0.5, 1, 2:2:VPD_L_max], 'LineColor', 'w', 'ShowText', 'on');
    hold off
    clabel(C, h, 'FontSize', 6, 'Color', 'w')
    caxis([0, g_w_max])
    colormap(colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    xlabel('{\itT_a} [^\circC]')
    ylabel('RH')
    title(['{\it\psi_{L,}}_X = ', num2str(psi_L), ' MPa'])
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    
end

c = colorbar;
ylabel(c, '{\itg_w} [mol\cdotm^{-2}\cdots^{-1}]', 'fontsize', 8)

% calculations for stomatal sensitivities to VPD
dg_wdVPD_L_const_RH_all = cellfun(@(x,y) diff(x,1,2)./diff(y,1,2), g_w_test_all, VPD_L_test_all, 'UniformOutput', 0);
dg_wdVPD_L_const_T_a_all = cellfun(@(x,y) diff(x,1,1)./diff(y,1,1), g_w_test_all, VPD_L_test_all, 'UniformOutput', 0);

dg_wdVPD_L_contours = 0.04;
dg_wdVPD_L_const_RH_max = max(cell2mat(cellfun(@(x) prctile(x, 95, 'all'), dg_wdVPD_L_const_RH_all, 'UniformOutput', 0)));
dg_wdVPD_L_const_T_a_max = max(cell2mat(cellfun(@(x) prctile(x, 95, 'all'), dg_wdVPD_L_const_T_a_all, 'UniformOutput', 0)));
dg_wdVPD_L_max = max([dg_wdVPD_L_const_RH_max, dg_wdVPD_L_const_T_a_max]);
dg_wdVPD_L_max = dg_wdVPD_L_contours*ceil(dg_wdVPD_L_max/dg_wdVPD_L_contours);
dg_wdVPD_L_const_RH_min = max(cell2mat(cellfun(@(x) prctile(x, 5, 'all'), dg_wdVPD_L_const_RH_all, 'UniformOutput', 0)));
dg_wdVPD_L_const_T_a_min = max(cell2mat(cellfun(@(x) prctile(x, 5, 'all'), dg_wdVPD_L_const_T_a_all, 'UniformOutput', 0)));
dg_wdVPD_L_min = min([dg_wdVPD_L_const_RH_min, dg_wdVPD_L_const_T_a_min]);
dg_wdVPD_L_min = dg_wdVPD_L_contours*floor(dg_wdVPD_L_min/dg_wdVPD_L_contours);
N_contours = 1 + (dg_wdVPD_L_max - dg_wdVPD_L_min)/dg_wdVPD_L_contours;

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
    
    nexttile(N_tile + n)
    hold on
    contourf(T_a_test_v2, RH_test_mid, dg_wdVPD_L_const_T_a_local, dg_wdVPD_L_min:dg_w_contours:dg_wdVPD_L_max, 'LineColor', 'none')
    [C, h] = contour(T_a_test, RH_test, VPD_L_test_all{n}, [0.5, 1, 2:2:VPD_L_max], 'LineColor', 'w', 'ShowText', 'on');
    hold off
    clabel(C, h, 'FontSize', 6, 'Color', 'w')
    
    g_w_test_local = g_w_test_all{n};
    is_zero = (g_w_test_local == 0);
    is_zero = is_zero(1:end-1, :) - diff(is_zero,1,1); %whether vertically adjacent elements are zero
    is_zero(is_zero > 0) = 1;
    dg_wdVPD_L_const_T_a_local(is_zero == 1) = nan;
    
    hold on
    M = contour(T_a_test_v2, RH_test_mid, dg_wdVPD_L_const_T_a_local, [0, 0], 'Visible', 'off');
    if ~isempty(M)
        if M(2,1) == (length(M) - 1)
            % % % contourf(T_a_test, RH_test, T_L_test_all{n}, [T_L_opt, T_L_opt], '--', 'LineColor', 'k', 'LineWidth', 1.5, 'FaceColor', 'none')
            plot(M(1,2:end), M(2,2:end), '--', 'Color', colors_line, 'LineWidth', 2.5)
        end
    end
    hold off
    caxis([dg_wdVPD_L_min, dg_wdVPD_L_max])
    colormap(colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    xlabel('{\itT_a} [^\circC]')
    ylabel('RH')
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    
end

c = colorbar;
ylabel(c, ['({\it\partialg_w}/{\it\partialD_L})_{\itT_a}', newline, '[mol\cdotm^{-2}\cdots^{-1}\cdotkPa^{-1}]', newline, '(\Delta{\itD_L} due to \DeltaRH)'], 'fontsize', 8)


for n = 1:N_tile
    
    dg_wdVPD_L_const_RH_local = dg_wdVPD_L_const_RH_all{n};
    dg_wdVPD_L_const_RH_local(dg_wdVPD_L_const_RH_local > dg_wdVPD_L_max) = dg_wdVPD_L_max;
    dg_wdVPD_L_const_RH_local(dg_wdVPD_L_const_RH_local < dg_wdVPD_L_min) = dg_wdVPD_L_min;
    
    nexttile(2*N_tile + n)
    hold on
    contourf(T_a_test_mid, RH_test_v2, dg_wdVPD_L_const_RH_local, dg_wdVPD_L_min:dg_w_contours:dg_wdVPD_L_max, 'LineColor', 'none')
    [C, h] = contour(T_a_test, RH_test, VPD_L_test_all{n}, [0.5, 1, 2:2:VPD_L_max], 'LineColor', 'w', 'ShowText', 'on');
    hold off
    clabel(C, h, 'FontSize', 6, 'Color', 'w')
    
    g_w_test_local = g_w_test_all{n};
    is_zero = (g_w_test_local == 0);
    is_zero = is_zero(:, 1:end-1) - diff(is_zero,1,2); %whether vertically adjacent elements are zero
    is_zero(is_zero > 0) = 1;
    dg_wdVPD_L_const_RH_local(is_zero == 1) = nan;
    
    hold on
    M = contour(T_a_test_mid, RH_test_v2, dg_wdVPD_L_const_RH_local, [0, 0], 'Visible', 'off');
    if ~isempty(M)
        if M(2,1) == (length(M) - 1)
            contourf(T_a_test, RH_test, T_L_test_all{n}, [T_L_opt, T_L_opt], '--', 'LineColor', 'k', 'LineWidth', 1.5, 'FaceColor', 'none')
            plot(M(1,2:end), M(2,2:end), '--', 'Color', colors_line, 'LineWidth', 2.5)
        end
    end
    hold off
    caxis([dg_wdVPD_L_min, dg_wdVPD_L_max])
    colormap(colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    xlabel('{\itT_a} [^\circC]')
    ylabel('RH')
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    
end

c = colorbar;
ylabel(c, ['({\it\partialg_w}/{\it\partialD_L})_{RH} ', newline, '[mol\cdotm^{-2}\cdots^{-1}\cdotkPa^{-1}]', newline, '(\Delta{\itD_L} due to \Delta{\itT_a})'], 'fontsize', 8)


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
print(gcf, '-djpeg', '-r600', [Species_clust_subset, '_g_w_for_T_a_vs_RH_const_psi_L_with_dg_wdVPD.jpg'], '-painters', '-noui' )

%% FIGURE 2 with 'm' sensitivity
dg_w_contours = 0.02;
g_w_max = max(cell2mat(cellfun(@(x) max(x, [], 'all'), g_w_test_all, 'UniformOutput', 0)));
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

% axes for g_w
T_a_test = linspace(T_a_min, T_a_max, N_test);
RH_test = linspace(RH_min, RH_max, N_test);
[T_a_test, RH_test] = meshgrid(T_a_test, RH_test);

figure
tiledlayout(3, N_tile)
for n = 1:N_tile
    
    psi_L = psi_L_test(n);
    
    nexttile(n)
    hold on
    contourf(T_a_test, RH_test, g_w_test_all{n}, 0:dg_w_contours:g_w_max, 'LineColor', 'none')
    [C, h] = contour(T_a_test, RH_test, VPD_L_test_all{n}, [0.5, 1, 2:2:VPD_L_max], 'LineColor', 'w', 'ShowText', 'on');
    hold off
    clabel(C, h, 'FontSize', 6, 'Color', 'w')
    caxis([0, g_w_max])
    colormap(colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    xlabel('{\itT_a} [^\circC]')
    ylabel('RH')
    title(['{\it\psi_{L,}}_X = ', num2str(psi_L), ' MPa'])
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    
end

c = colorbar;
ylabel(c, '{\itg_w} [mol\cdotm^{-2}\cdots^{-1}]', 'fontsize', 8)

% calculations for stomatal sensitivities to VPD
dg_wdVPD_L_const_RH_all = cellfun(@(x,y) diff(x,1,2)./diff(y,1,2), g_w_test_all, VPD_L_test_all, 'UniformOutput', 0);
dg_wdVPD_L_const_T_a_all = cellfun(@(x,y) diff(x,1,1)./diff(y,1,1), g_w_test_all, VPD_L_test_all, 'UniformOutput', 0);

% stomatal sensitivities to VPD in terms of ''m'' metric -- where g_w = g_w_ref*(1 - m*log(D_L))
g_w_mid_const_RH_all = cellfun(@(x) x(:,1:end-1) + 0.5*diff(x,1,2), g_w_test_all, 'UniformOutput', 0);
VPD_L_mid_const_RH_all = cellfun(@(x) x(:,1:end-1) + 0.5*diff(x,1,2), VPD_L_test_all, 'UniformOutput', 0);
m_const_RH_all = cellfun(@(x,y,z) x.*y./(x.*log(x).*y - z), VPD_L_mid_const_RH_all, dg_wdVPD_L_const_RH_all, g_w_mid_const_RH_all, 'UniformOutput', 0);
g_w_mid_const_T_a_all = cellfun(@(x) x(1:end-1,:) + 0.5*diff(x,1,1), g_w_test_all, 'UniformOutput', 0);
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
N_contours = 1 + (m_max - m_min)/dm_contours;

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
colors_line = colors(5,:); %user-specified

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
    
    g_w_test_local = g_w_test_all{n};
    is_zero = (g_w_test_local == 0);
    is_zero = is_zero(1:end-1, :) - diff(is_zero,1,1); %whether vertically adjacent elements are zero
    is_zero(is_zero > 0) = 1;
    m_const_T_a_local(is_zero == 1) = 0;
    
    nexttile(N_tile + n)
    hold on
    contourf(T_a_test_v2, RH_test_mid, m_const_T_a_local, m_min:dm_contours:m_max, 'LineColor', 'none')
    [C, h] = contour(T_a_test, RH_test, VPD_L_test_all{n}, [0.5, 1, 2:2:VPD_L_max], 'LineColor', 'w', 'ShowText', 'on');
    hold off
    clabel(C, h, 'FontSize', 6, 'Color', 'w')
    
    g_w_test_local = g_w_test_all{n};
    is_zero = (g_w_test_local == 0);
    is_zero = is_zero(1:end-1, :) - diff(is_zero,1,1); %whether vertically adjacent elements are zero
    is_zero(is_zero > 0) = 1;
    m_const_T_a_local(is_zero == 1) = nan;
    
    hold on
    M = contour(T_a_test_v2, RH_test_mid, m_const_T_a_local, [0, 0], 'Visible', 'off');
    if ~isempty(M)
        if M(2,1) == (length(M) - 1)
            % % % contourf(T_a_test, RH_test, T_L_test_all{n}, [T_L_opt, T_L_opt], '--', 'LineColor', 'k', 'LineWidth', 1.5, 'FaceColor', 'none')
            plot(M(1,2:end), M(2,2:end), '--', 'Color', colors_line, 'LineWidth', 2.5)
        end
    end
    hold off
    caxis([m_min, m_max])
    colormap(colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    xlabel('{\itT_a} [^\circC]')
    ylabel('RH')
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    
end

c = colorbar;
ylabel(c, ['Apparent {\itm} for', newline, 'constant {\itT_a}', newline, '(\Delta{\itD_L} due to \DeltaRH)'], 'fontsize', 8)


for n = 1:N_tile
    
    m_const_RH_local = m_const_RH_all{n};
    m_const_RH_local(m_const_RH_local > m_max) = m_max;
    m_const_RH_local(m_const_RH_local < m_min) = m_min;
    
    g_w_test_local = g_w_test_all{n};
    is_zero = (g_w_test_local == 0);
    is_zero = is_zero(:, 1:end-1) - diff(is_zero,1,2); %whether vertically adjacent elements are zero
    is_zero(is_zero > 0) = 1;
    m_const_RH_local(is_zero == 1) = 0;
    
    nexttile(2*N_tile + n)
    hold on
    contourf(T_a_test_mid, RH_test_v2, m_const_RH_local, m_min:dm_contours:m_max, 'LineColor', 'none')
    [C, h] = contour(T_a_test, RH_test, VPD_L_test_all{n}, [0.5, 1, 2:2:VPD_L_max], 'LineColor', 'w', 'ShowText', 'on');
    hold off
    clabel(C, h, 'FontSize', 6, 'Color', 'w')
    
    m_const_RH_local(is_zero == 1) = nan;
    
    hold on
    M = contour(T_a_test_mid, RH_test_v2, m_const_RH_local, [0, 0], 'Visible', 'off');
    if ~isempty(M)
        if M(2,1) == (length(M) - 1)
            contourf(T_a_test, RH_test, T_L_test_all{n}, [T_L_opt, T_L_opt], '--', 'LineColor', 'k', 'LineWidth', 1.5, 'FaceColor', 'none')
            plot(M(1,2:end), M(2,2:end), '--', 'Color', colors_line, 'LineWidth', 2.5)
        end
    end
    hold off
    caxis([m_min, m_max])
    colormap(colors_map)
    
    xticks(T_a_min:10:T_a_max)
    yticks(0:0.2:1)
    
    xlabel('{\itT_a} [^\circC]')
    ylabel('RH')
    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;
    
end

c = colorbar;
ylabel(c, ['Apparent {\itm} for', newline, 'constant RH', newline, '(\Delta{\itD_L} due to \Delta{\itT_a})'], 'fontsize', 8)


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
print(gcf, '-djpeg', '-r600', [Species_clust_subset, '_g_w_for_T_a_vs_RH_const_psi_L_with_m.jpg'], '-painters', '-noui' )

end




