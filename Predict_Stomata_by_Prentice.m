function [output_Prent] = Predict_Stomata_by_Prentice(T_a, RH, R_abs, g_H_a, emiss_L, ...
                                                    g1_Prent_ref, Vcmax25_ref, T_L_ref, T_L_opt, ...
                                                    Delta_S, Rd25_Vcmax25_ratio, c_a, o_i, P_atm)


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

% temperature correction for g1_Prent
K_c_func = @(T_L) 1e-6 * 404.9*exp(79430*(T_L-25)/298.15/R./(T_L+273.15)); %[mol mol-1]
K_o_func = @(T_L) 1e-3 * 278.4*exp(36380*(T_L-25)/298.15/R./(T_L+273.15)); %[mol mol-1]
K_m_func = @(T_L) K_c_func(T_L).*(1 + o_i./K_o_func(T_L)); %[mol mol-1]
Gamma_star_func = @(T_L) 1e-6 * 42.75*exp(37830*(T_L-25)/298.15/R./(T_L+273.15)); %[mol mol-1]
Q10_viscosity = 1.25;
normalized_viscosity_func = @(T_L) Q10_viscosity.^((T_L-25)/10);
g1_Prent_func = @(T_L) g1_Prent_ref * ((K_m_func(T_L)+Gamma_star_func(T_L))/(K_m_func(T_L_ref)+Gamma_star_func(T_L_ref))*normalized_viscosity_func(T_L_ref)./normalized_viscosity_func(T_L)).^0.5;

% maximum possible transpiration -- not true maximum, but used below for bisection
T_L_K_opt = T_L_opt + 273.15;
Vcmax_Vcmax25_ratio_opt = exp(65330*(T_L_opt-25)/298.15/R./T_L_K_opt) .* (1 + exp((298.15*Delta_S - 2e5)/R/298.15)) ./ (1 + exp((T_L_K_opt*Delta_S - 2e5)/R./T_L_K_opt)); %modify to include temperature optimum and response to high temperatures
Vcmax_opt = Vcmax_Vcmax25_ratio_opt*Vcmax25_ref;
g1_Prent_opt = g1_Prent_func(T_L_opt);
Gamma_star_opt = Gamma_star_func(T_L_opt);
e_L_opt = 0.61078 * exp(17.27*T_L_opt./(T_L_opt + 237.3)); % saturated leaf vapor pressure in [kPa] -- Teten's equation
RH_opt = 0.1; %guess
VPD_L_opt = e_L_opt*(1-RH_opt); 
E_max = VPD_L_opt/P_atm*1.6*(1 + g1_Prent_opt/VPD_L_opt^0.5)*Vcmax_opt/(c_a - Gamma_star_opt);

% bisection
M_test = 1e3;
E = linspace(0, E_max, M_test); % initial guess
l = 0;
stomata_open = 1;
while 1

    l = l + 1;
    if l > 1e2
       error('ERROR: Cannot solve for g_s!!') 
    end

    % calculate leaf temperature from transpiration
    T_L = nan(1, M_test);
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
            L = m_w*lambda_E_n*E(r);
            dT_L_r = T_a + (R_abs - R_l - L)/2/c_p/g_H_a - T_L_r;

            if abs(dT_L_r) < 1e-4
                break
            end

            T_L_r = T_L_r + dT_L_r;

        end

        T_L(r) = T_L_r; 

    end
    T_L_K = T_L + 273.15;

    % VPD
    e_L = 0.61078 * exp(17.27*T_L./(T_L + 237.3)); % saturated leaf vapor pressure in [kPa] -- Teten's equation
    VPD_L = e_L - e_a; %vapor pressure deficit in [kPa]
    VPD_L(VPD_L < 0) = nan;
    
    % photosynthetic parameters
    Vcmax_Vcmax25_ratio = exp(65330*(T_L-25)/298.15/R./T_L_K) .* (1 + exp((298.15*Delta_S - 2e5)/R/298.15)) ./ (1 + exp((T_L_K*Delta_S - 2e5)/R./T_L_K)); %modify to include temperature optimum and response to high temperatures
    Gamma_star = 1e-6 * 42.75*exp(37830*(T_L-25)/298.15/R./T_L_K); %[mol mol-1]
    K_c = 1e-6 * 404.9*exp(79430*(T_L-25)/298.15/R./T_L_K); %[mol mol-1]
    K_o = 1e-3 * 278.4*exp(36380*(T_L-25)/298.15/R./T_L_K); %[mol mol-1]
    K_m = K_c.*(1 + o_i./K_o); %[mol mol-1]
    Rd_Rd25_ratio = exp(46390*(T_L-25)/298.15/R./T_L_K);
    Vcmax = Vcmax_Vcmax25_ratio .* Vcmax25_ref;
    Rd25 = Rd25_Vcmax25_ratio .* Vcmax25_ref;
    Rd = Rd_Rd25_ratio .* Rd25;
    
    % g_1 and c_i
    g1_Prent = g1_Prent_func(T_L);
    c_i = Gamma_star + (c_a - Gamma_star) .* g1_Prent./(g1_Prent + VPD_L.^0.5);
    c_i(c_i < 0) = nan;
    c_i(c_i > c_a) = nan;
    X = c_i/c_a;
    g1_Med = X./(1-X).*VPD_L.^0.5;

    % gas exchange 
    A_n = Vcmax.*(c_i - Gamma_star)./(c_i + K_m) - Rd;
    g_c = A_n./(c_a - c_i);
    g_w = 1.6*g_c;
    E_calc = g_w.*VPD_L/P_atm;
    E_error = E - E_calc;

    % remove nan's
    c_i = c_i(~isnan(E_error));
    g_w = g_w(~isnan(E_error));
    E = E(~isnan(E_error));
    A_n = A_n(~isnan(E_error));
    T_L = T_L(~isnan(E_error));
    VPD_L = VPD_L(~isnan(E_error));
    Gamma_star = Gamma_star(~isnan(E_error));
    g1_Med = g1_Med(~isnan(E_error));
    E_error = E_error(~isnan(E_error));
    
    if isempty(E)
        % stomatal closure
        stomata_open = 0;
        break
    end
    
    if all(E_error > 0)
        % stomatal closure
        stomata_open = 0;
        break
    end

    if all(E_error < 0)
        % nan
        stomata_open = nan;
        break
    end

    if ((l > 2) && (min(abs(E_error)) < 1e-6)) || ((l > 10) && (range(c_i)/c_a < 1e-6))
        break
    end

    diff_sign_E_error = diff(sign(E_error));
    if ~any(diff_sign_E_error ~= 0)
        error('ERROR: Cannot solve for g_s!!') 
    end
    ind_lb = find((diff_sign_E_error ~= 0), 1, 'first');
    ind_ub = ind_lb + 1;
    E_lb = E(ind_lb);
    E_ub = E(ind_ub);
    M_test = 3;
    E = linspace(E_lb, E_ub, M_test);

end

if stomata_open == 1
    
    g_w = g_w(abs(E_error) == min(abs(E_error)));
    A_n = A_n(abs(E_error) == min(abs(E_error)));
    T_L = T_L(abs(E_error) == min(abs(E_error)));
    VPD_L = VPD_L(abs(E_error) == min(abs(E_error)));
    c_i = c_i(abs(E_error) == min(abs(E_error)));
    Gamma_star = Gamma_star(abs(E_error) == min(abs(E_error)));
    g1_Med = g1_Med(abs(E_error) == min(abs(E_error)));
    
elseif stomata_open == 0
    
    g_w = 0;
    A_n = 0;
    c_i = nan;
    
    % calculate leaf temperature for zero transpiration
    T_L = T_a; %initial guess
    o = 0;
    while 1

        o = o + 1;
        if o > 1e2
            error('ERROR: Cannot solve for T_L!!') 
        end

        T_L_K = T_L + 273.15;
        R_l = 2*sigma*(emiss_L*T_L_K^4 - T_a_K^4);
        dT_L = T_a + (R_abs - R_l)/2/c_p/g_H_a - T_L;

        if abs(dT_L) < 1e-4
            break
        end

        T_L = T_L + dT_L;

    end

    % VPD for zero transpiration
    e_L = 0.61078 * exp(17.27*T_L./(T_L + 237.3)); % saturated leaf vapor pressure in [kPa] -- Teten's equation
    VPD_L = e_L - e_a; %vapor pressure deficit in [kPa]
    VPD_L(VPD_L < 0) = nan;
    
    Vcmax_Vcmax25_ratio = exp(65330*(T_L-25)/298.15/R./T_L_K) .* (1 + exp((298.15*Delta_S - 2e5)/R/298.15)) ./ (1 + exp((T_L_K*Delta_S - 2e5)/R./T_L_K)); %modify to include temperature optimum and response to high temperatures
    Gamma_star = 1e-6 * 42.75*exp(37830*(T_L-25)/298.15/R./T_L_K); %[mol mol-1]
    K_c = 1e-6 * 404.9*exp(79430*(T_L-25)/298.15/R./T_L_K); %[mol mol-1]
    K_o = 1e-3 * 278.4*exp(36380*(T_L-25)/298.15/R./T_L_K); %[mol mol-1]
    K_m = K_c.*(1 + o_i./K_o); %[mol mol-1]
    Rd_Rd25_ratio = exp(46390*(T_L-25)/298.15/R./T_L_K);
    Vcmax = Vcmax_Vcmax25_ratio .* Vcmax25_ref;
    Rd25 = Rd25_Vcmax25_ratio .* Vcmax25_ref;
    Rd = Rd_Rd25_ratio .* Rd25;
    
    c_i = (Gamma_star + Rd/Vcmax*K_m)/(1 - Rd/Vcmax);
    X = c_i/c_a;
    g1_Med = X*VPD_L^0.5/(1-X);
    
elseif isnan(stomata_open)
    
    g_w = nan;
    A_n = nan;
    T_L = nan;
    VPD_L = nan;
    c_i = nan;
    Gamma_star = nan;
    g1_Med = nan;
    
else
    error('ERROR: ''stomata_open'' should be 0 or 1!!!')
end

% store final values
output_Prent.g_w = g_w;
output_Prent.A_n = A_n;
output_Prent.T_L = T_L;
output_Prent.VPD_L = VPD_L;
output_Prent.c_i = c_i;
output_Prent.Gamma_star = Gamma_star;
output_Prent.g1_Med = g1_Med;

end

