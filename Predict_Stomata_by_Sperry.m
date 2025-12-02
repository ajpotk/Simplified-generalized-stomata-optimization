function [output_Sper] = Predict_Stomata_by_Sperry(T_a, RH, psi_soil, R_abs, g_H_a, emiss_L, ...
                                                   Delta_S, Vcmax25_ref, Rd25_Vcmax25_ratio, c_a, o_i, P_atm, ...
                                                   k_soil_xylem_max_25, P50, Q10_k_soil_xylem)


% constants
R = 8.314; %universal gas constant [J mol-1 K-1]
m_w = 18e-3; %molar mass of water [kg mol-1]
c_p = 29.3; %specific heat capacity of iar [J mol-1 K-1]
lambda_E_0C = 2.5e6; %latent heat of vaporization at reference temperature of 0C [J kg-1]
dlambda_E_dT_L = -2365; %slope between latent heat of vaporization, lambda_E, and leaf temperature in degrees Celcius, T_L [K kg-1 C-1]
sigma = 5.67e-8; %Stefan–Boltzman constant [W m-2 K-4]

T_a_K = T_a + 273.15;
e_a = RH*0.61078*exp(17.27*T_a/(T_a + 237.3)); %air vapor pressure in [kPa] -- Teten's equation
k_soil_xylem_max = k_soil_xylem_max_25 * Q10_k_soil_xylem^((T_a-25)/10);
k_c_max = k_soil_xylem_max*(0.5).^(psi_soil/P50);

% bisection
M_test = 1e3;
psi_L_min = -10; %[MPa] -- most negative value of psi_L considered below
psi_L = linspace(psi_soil, psi_L_min, M_test); % initial guess
l = 0;
stomata_open = 1;
while 1

    l = l + 1;
    if l > 1e2
       error('ERROR: Cannot solve for g_s!!') 
    end

    % predict E from psi_L and psi_soil
    E = k_soil_xylem_max*P50/log(0.5)*((0.5).^(psi_soil/P50) - (0.5).^(psi_L/P50));
    k_c = k_soil_xylem_max*(0.5).^(psi_L/P50);
    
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
    T_L_K = T_L + 273.15;

    % photosynthetic parameters
    Vcmax_Vcmax25_ratio = exp(65330*(T_L-25)/298.15/R./T_L_K) .* (1 + exp((298.15*Delta_S - 2e5)/R/298.15)) ./ (1 + exp((T_L_K*Delta_S - 2e5)/R./T_L_K)); %modify to include temperature optimum and response to high temperatures
    Gamma_star = 1e-6 * 42.75*exp(37830*(T_L-25)/298.15/R./T_L_K); %[mol mol-1]
    K_c = 1e-6 * 404.9*exp(79430*(T_L-25)/298.15/R./T_L_K); %[mol mol-1]
    K_o = 1e-3 * 278.4*exp(36380*(T_L-25)/298.15/R./T_L_K); %[mol mol-1]
    K_m = K_c.*(1 + o_i./K_o); %[mol mol-1]
    Rd_Rd25_ratio = exp(46390*(T_L-25)/298.15/R./T_L_K);
    Vcmax = Vcmax_Vcmax25_ratio .* Vcmax25_ref;
    Rd25 = Rd25_Vcmax25_ratio * Vcmax25_ref;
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
    A_n = Vcmax.*(c_i - Gamma_star)./(c_i + K_m) - Rd;
    if l == 1
        A_max = max(A_n);
    end
    Obj = A_n/A_max - (k_c_max-k_c)/k_c_max;
    X = c_i/c_a;
    g1_Med = X./(1-X).*VPD_L.^0.5;
    
    dObjdE = nan(1, M_test);
    dObjdE(1:M_test-1) = diff(Obj)./diff(E);
    
    if ((l > 2) && (min(abs(dObjdE)) < 1e-6)) || ((l > 5) && (range(psi_L) < 1e-4))
        break
    end

    diff_sign_dObjdE = diff(sign(dObjdE));
    if ~any(diff_sign_dObjdE ~= 0)
        error('ERROR: Cannot solve for g_s!!') 
    end
    [~, ind_max] = max(Obj);
    if ind_max > 1
        ind_lb = ind_max - 1;
        psi_L_lb = psi_L(ind_lb);
        if ind_max < M_test
            ind_ub = ind_max + 1;
            psi_L_ub = psi_L(ind_ub);
        elseif ind_max == M_test
            psi_L_ub = psi_L(ind_max) - 2;
        end
    elseif ind_max == 1
        error('ERROR: Unexpected result!!!')
    end
    M_test = 7;
    psi_L = linspace(psi_L_lb, psi_L_ub, M_test);

end

if stomata_open == 1
    
    ind_best = find(abs(dObjdE) == min(abs(dObjdE)), 1, 'first');
    g_w = g_w(ind_best);
    A_n = A_n(ind_best);
    psi_L = psi_L(ind_best);
    T_L = T_L(ind_best);
    VPD_L = VPD_L(ind_best);
    c_i = c_i(ind_best);
    Gamma_star = Gamma_star(ind_best);
    g1_Med = g1_Med(ind_best);

elseif stomata_open == 0
    
    g_w = g_w(psi_L == psi_soil);
    A_n = A_n(psi_L == psi_soil);
    psi_L = psi_soil;
    T_L = T_L(psi_L == psi_soil);
    VPD_L = VPD_L(psi_L == psi_soil);
    c_i = c_i(psi_L == psi_soil);
    Gamma_star = Gamma_star(psi_L == psi_soil);
    g1_Med = g1_Med(psi_L == psi_soil);
    
end

% store final values
output_Sper.g_w = g_w;
output_Sper.A_n = A_n;
output_Sper.psi_L = psi_L;
output_Sper.T_L = T_L;
output_Sper.VPD_L = VPD_L;
output_Sper.c_i = c_i;
output_Sper.Gamma_star = Gamma_star;
output_Sper.g1_Med = g1_Med;

end

