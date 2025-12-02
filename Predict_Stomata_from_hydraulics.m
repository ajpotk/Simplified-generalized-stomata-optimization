function [output] = Predict_Stomata_from_hydraulics(T_a, RH, psi_soil, R_abs, g_H_a, emiss_L, ...
                                                    pi_ox_0_25C_func, RWC_S_L_TLP, K_ox_max, alpha_hat_L, sigma_L, ...
                                                    Delta_S, Vcmax25_func, Rd25_Vcmax25_ratio, c_a, o_i, P_atm, ...
                                                    k_soil_xylem_max_25, P50, Q10_k_soil_xylem)


% constants
w = 1e-6; %conversion factor from pascal to Megapascal [MPa Pa-1]
R = 8.314; %universal gas constant [J mol-1 K-1]
m_w = 18e-3; %molar mass of water [kg mol-1]
rho_w = 997; %density of water [kg m-3]
c_w = 4181; %specific heat capacity of water [J kg-1 K-1]
c_p = 29.3; %specific heat capacity of iar [J mol-1 K-1]
lambda_E_0C = 2.5e6; %latent heat of vaporization at reference temperature of 0C [J kg-1]
dlambda_E_dT_L = -2365; %slope between latent heat of vaporization, lambda_E, and leaf temperature in degrees Celcius, T_L [K kg-1 C-1]
sigma = 5.67e-8; %Stefan–Boltzman constant [W m-2 K-4]

T_a_K = T_a + 273.15;
e_a = RH*0.61078*exp(17.27*T_a/(T_a + 237.3)); %air vapor pressure in [kPa] -- Teten's equation
k_soil_xylem_max = k_soil_xylem_max_25 * Q10_k_soil_xylem^((T_a-25)/10);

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
psi_L_at_clsr = psi_soil; 
pi_ox_0_25C_at_clsr = pi_ox_0_25C_func(psi_L_at_clsr);
pi_ox_0_at_clsr = pi_ox_0_25C_at_clsr*T_L_K_at_clsr/298.15; 
e_L_at_clsr = 0.61078 * exp(17.27*T_L_at_clsr./(T_L_at_clsr + 237.3)); % saturated leaf vapor pressure in [kPa] -- Teten's equation
VPD_L_at_clsr = e_L_at_clsr - e_a; %vapor pressure deficit in [kPa]
lambda_E_at_clsr = lambda_E_0C + dlambda_E_dT_L*T_L_at_clsr;

% calculate RWC_S_L at stomatal closure, given that psi_ox = psi_L at stomatal closure (E = 0)
RWC_S_L_norm_fun = @(RWC_S_L) (RWC_S_L - RWC_S_L_TLP)/(1 - RWC_S_L_TLP);
pi_ox_fun = @(RWC_S_L) pi_ox_0_at_clsr./RWC_S_L;
P_ox_fun = @(RWC_S_L) -pi_ox_0_at_clsr * max(0, RWC_S_L_norm_fun(RWC_S_L));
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
    psi_ox_error_test = psi_ox_test - psi_L_at_clsr;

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
    pi_ox_at_clsr = pi_ox_0_at_clsr/RWC_S_L_at_clsr;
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
    chi_w_at_clsr = alpha_hat_L*m_w/rho_w/w/R/T_L_K_at_clsr.*abs(pi_ox_0_at_clsr).*(lambda_E_at_clsr/c_w/T_L_K_at_clsr./(RWC_S_L_at_clsr + sigma_L) - 1./RWC_S_L_at_clsr);
    
    if chi_w_at_clsr >= lambda_at_clsr
        stomata_open = 0;
    else
        
        % solve for psi_L_TLP
        M_test = 1e1;
        psi_L_TLP = linspace(-10, psi_L_at_clsr, M_test); % initial guess
        l = 0;
        while 1

            l = l + 1;
            if l > 1e2
               error('ERROR: Cannot solve for psi_L_TLP!!') 
            end
            
            pi_ox_0_25C_TLP = pi_ox_0_25C_func(psi_L_TLP);
            pi_ox_0_TLP = pi_ox_0_25C_TLP*T_L_K_at_clsr/298.15;
            psi_L_TLP_calc = pi_ox_0_TLP/RWC_S_L_TLP; 
            
            psi_L_TLP_error = psi_L_TLP - psi_L_TLP_calc;
            
            if (l == 1) && all(psi_L_TLP_error > 0)
                % enough OA that never approach TLP
                psi_L_TLP = -10;
                break
            end
            
            if (l > 1) && any(abs(psi_L_TLP_error) < 1e-3)
                psi_L_TLP = psi_L_TLP(abs(psi_L_TLP_error) == min(abs(psi_L_TLP_error)));
                break
            end
            
            diff_sign_psi_L_TLP_error = diff(sign(psi_L_TLP_error));
            if ~any(diff_sign_psi_L_TLP_error ~= 0)
                error('ERROR: Cannot solve for psi_L_TLP!!') 
            end
            ind_lb = find((diff_sign_psi_L_TLP_error ~= 0), 1, 'first');
            ind_ub = ind_lb + 1;
            psi_L_TLP_lb = psi_L_TLP(ind_lb);
            psi_L_TLP_ub = psi_L_TLP(ind_ub);
            M_test = 3;
            psi_L_TLP = linspace(psi_L_TLP_lb, psi_L_TLP_ub, M_test);
            
        end
        
        % bisection
        M_test = 1e2;
        psi_L = linspace(psi_L_at_clsr, psi_L_TLP, M_test); % initial guess
        l = 0;
        stomata_open = 1;
        while 1

            l = l + 1;
            if l > 1e2
               error('ERROR: Cannot solve for g_s!!') 
            end

            % predict E from psi_L and psi_soil
            E = k_soil_xylem_max*P50/log(0.5)*((0.5).^(psi_soil/P50) - (0.5).^(psi_L/P50));

            % calculate leaf temperature from transpiration
            T_L = nan(1, M_test);
            for r = find(~isnan(E))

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
                    L = m_w*lambda_E_n*E(r);
                    dT_L_r = T_a + (R_abs - R_l - L)/2/c_p/g_H_a - T_L_r;

                    if abs(dT_L_r) < 1e-4
                        break
                    end

                    T_L_r = T_L_r + dT_L_r;

                end

                T_L(r) = T_L_r; 

            end
            T_L(psi_L == psi_L_at_clsr) = T_L_at_clsr; 
            lambda_E = lambda_E_0C + dlambda_E_dT_L*T_L;
            T_L_K = T_L + 273.15;

            % predict pi_ox_0_25C from regression
            pi_ox_0_25C = pi_ox_0_25C_func(psi_L);
            pi_ox_0 = pi_ox_0_25C.*T_L_K/298.15;

            % solve for RWC_S_L from psi_L and E
            RWC_S_L = nan(1, M_test);
            for r = 1:M_test

                L_test = 1e3;
                RWC_S_L_r = linspace(RWC_S_L_TLP, RWC_S_L_at_clsr, L_test);
                turgid = 1;
                o = 0;
                while 1

                    o = o + 1;
                    if o > 1e2
                        error('ERROR: Cannot solve for RWC_S_L!!') 
                    end

                    RWC_S_L_norm_r = (RWC_S_L_r - RWC_S_L_TLP)/(1 - RWC_S_L_TLP);
                    pi_ox_r = pi_ox_0(r)./RWC_S_L_r;
                    P_ox_r = -pi_ox_0(r).*RWC_S_L_norm_r;
                    psi_ox_r = pi_ox_r + P_ox_r;
                    E_r = K_ox_max*max(0, RWC_S_L_norm_r).*(psi_L(r) - psi_ox_r);
                    E_r_error = E_r - E(r);

                    if all(E_r_error > 0) || all(E_r_error < 0)
                        turgid = 0;
                        break
                    end

                    if ((o > 1) && any(abs(E_r_error) < 1e-6)) || ((o > 10) && any(range(RWC_S_L_norm_r) < 1e-4))
                        break
                    end

                    diff_sign_E_r_error = diff(sign(E_r_error));
                    if ~any(diff_sign_E_r_error ~= 0)
                        error('ERROR: Cannot solve for RWC_S_L!!') 
                    end
                    ind_r_lb = find((diff_sign_E_r_error ~= 0), 1, 'last');
                    ind_r_ub = ind_r_lb + 1;
                    RWC_S_L_r_lb = RWC_S_L_r(ind_r_lb);
                    RWC_S_L_r_ub = RWC_S_L_r(ind_r_ub);
                    L_test = 3;
                    RWC_S_L_r = linspace(RWC_S_L_r_lb, RWC_S_L_r_ub, L_test);

                end

                if turgid == 1
                    RWC_S_L(r) = RWC_S_L_r(abs(E_r_error) == min(abs(E_r_error)));
                elseif turgid == 0
                    RWC_S_L(r) = RWC_S_L_TLP;
                else
                    error('ERROR: ''turgid'' should be 0 or 1!!!')
                end

            end
            RWC_S_L(psi_L == psi_L_at_clsr) = RWC_S_L_at_clsr; 
            pi_ox = pi_ox_0./RWC_S_L;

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
            c_i(RWC_S_L == RWC_S_L_at_clsr) = c_i_at_clsr;
            X = c_i/c_a;
            g1_Med = X./(1-X).*VPD_L.^0.5;
            A_n = Vcmax.*(c_i - Gamma_star)./(c_i + K_m) - Rd;
            A_n(RWC_S_L == RWC_S_L_at_clsr) = 0;
            k = Vcmax.*(K_m + Gamma_star)./(c_i + K_m).^2;
            lambda = k./(k+g_c).*A_n./E;
            lambda(RWC_S_L == RWC_S_L_at_clsr) = lambda_at_clsr;
            chi_w = alpha_hat_L*m_w/rho_w/w/R./T_L_K.*abs(pi_ox_0).*(lambda_E/c_w./T_L_K./(RWC_S_L + sigma_L) - 1./RWC_S_L);
            chi_w_error = chi_w - lambda;
            
            % remove nan's and -infs
            ind_not_nan = find(~isnan(chi_w_error));
            RWC_S_L = RWC_S_L(ind_not_nan);
            chi_w_error = chi_w_error(ind_not_nan);
            T_L = T_L(ind_not_nan);
            VPD_L = VPD_L(ind_not_nan);
            g_w = g_w(ind_not_nan);
            A_n = A_n(ind_not_nan);
            E = E(ind_not_nan);
            psi_L = psi_L(ind_not_nan);
            c_i = c_i(ind_not_nan);
            Gamma_star = Gamma_star(ind_not_nan);
            Vcmax25 = Vcmax25(ind_not_nan);
            g1_Med = g1_Med(ind_not_nan);
                        
            if isempty(RWC_S_L)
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

            if ((l > 2) && (min(abs(chi_w_error)) < 1e-6)) || ((l > 10) && (range(psi_L) < 1e-2))
                break
            end

            diff_sign_chi_w_error = diff(sign(chi_w_error));
            if ~any(diff_sign_chi_w_error ~= 0)
                error('ERROR: Cannot solve for g_s!!') 
            end
            ind_lb = find((diff_sign_chi_w_error ~= 0), 1, 'first');
            ind_ub = ind_lb + 1;
            psi_L_lb = psi_L(ind_lb);
            psi_L_ub = psi_L(ind_ub);
            M_test = 3;
            psi_L = linspace(psi_L_lb, psi_L_ub, M_test);

        end
        
    end
    
end

if stomata_open == 1
    
    g_w = g_w(abs(chi_w_error) == min(abs(chi_w_error)));
    chi_w = chi_w(abs(chi_w_error) == min(abs(chi_w_error)));
    A_n = A_n(abs(chi_w_error) == min(abs(chi_w_error)));
    E = E(abs(chi_w_error) == min(abs(chi_w_error)));
    psi_L = psi_L(abs(chi_w_error) == min(abs(chi_w_error)));
    T_L = T_L(abs(chi_w_error) == min(abs(chi_w_error)));
    VPD_L = VPD_L(abs(chi_w_error) == min(abs(chi_w_error)));
    RWC_S_L = RWC_S_L(abs(chi_w_error) == min(abs(chi_w_error)));
    c_i = c_i(abs(chi_w_error) == min(abs(chi_w_error)));
    Gamma_star = Gamma_star(abs(chi_w_error) == min(abs(chi_w_error)));
    Vcmax25 = Vcmax25(abs(chi_w_error) == min(abs(chi_w_error)));
    g1_Med = g1_Med(abs(chi_w_error) == min(abs(chi_w_error)));
    
elseif stomata_open == 0
    
    g_w = 0;
    chi_w = chi_w_at_clsr;
    A_n = 0;
    E = 0;
    psi_L = psi_L_at_clsr;
    T_L = T_L_at_clsr;
    VPD_L = VPD_L_at_clsr;
    RWC_S_L = RWC_S_L_at_clsr;
    c_i = c_i_at_clsr;
    Gamma_star = Gamma_star_at_clsr;
    Vcmax25 = Vcmax25_at_clsr;
    X = c_i/c_a;
    g1_Med = X./(1-X).*VPD_L.^0.5;
    
elseif isnan(stomata_open)
    
    g_w = nan;
    chi_w = nan;
    A_n = nan;
    E = nan;
    psi_L = nan;
    T_L = nan;
    VPD_L = nan;
    RWC_S_L = nan;
    c_i = nan;
    Gamma_star = nan;
    Vcmax25 = nan;
    g1_Med = nan;
    
else
    error('ERROR: ''stomata_open'' should be 0 or 1!!!')
end

% calculate PLC
if psi_L < psi_soil
    k_soil_xylem = E/(psi_soil - psi_L);
elseif psi_L == psi_soil
    k_soil_xylem = k_soil_xylem_max*(0.5)^(psi_soil/P50); 
end
PLC = 100*(1 - k_soil_xylem/k_soil_xylem_max); %express in percent (%)

% store final values
output.g_w = g_w;
output.chi_w = chi_w;
output.A_n = A_n;
output.E = E;
output.psi_L = psi_L;
output.T_L = T_L;
output.VPD_L = VPD_L;
output.RWC_S_L = RWC_S_L;
output.c_i = c_i;
output.Gamma_star = Gamma_star;
output.Vcmax25 = Vcmax25;
output.g1_Med = g1_Med;
output.PLC = PLC;

end

