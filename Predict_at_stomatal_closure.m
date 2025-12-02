function [output_closure] = Predict_at_stomatal_closure(c_a, Vcmax, Gamma_star, K_m, Rd, ...
                                                        T_L, VPD_L, P_atm, psi_L, pi_L_OSM, ...
                                                        alpha_hat_L, sigma_L, a_L_0, RWC_S_L_TLP)

% c_i and lambda at stomatal closure (g_c = 0)
A_n = 0;
g_c = 0;
g_w = 0;
E = 0;
c_i = (Vcmax*Gamma_star + Rd*K_m)/(Vcmax - Rd);
lambda = (c_a - c_i)/1.6/VPD_L*P_atm; % this expression holds even when considering the steady-state effects of evaporative cooling or NSLs on lambda -- their contributions disappear when g_c = 0

% bisection for RWC_S_L, given that psi_ox = psi_L at stomatal closure (E = 0)
RWC_T_L_fun = @(RWC_S_L) (1 - a_L_0)*RWC_S_L + a_L_0;
RWC_S_L_norm_fun = @(RWC_S_L) (RWC_S_L - RWC_S_L_TLP)/(1 - RWC_S_L_TLP);
pi_ox_fun = @(RWC_S_L) pi_L_OSM./(1 - a_L_0./RWC_T_L_fun(RWC_S_L));
pi_ox_0_fun = @(RWC_S_L) RWC_S_L .* pi_ox_fun(RWC_S_L);
P_ox_fun = @(RWC_S_L) max(0, -pi_ox_0_fun(RWC_S_L) .* RWC_S_L_norm_fun(RWC_S_L));
psi_ox_fun = @(RWC_S_L) pi_ox_fun(RWC_S_L) + P_ox_fun(RWC_S_L);

N_test = 1e2;
RWC_S_L_test = linspace(0, 1, N_test);
i = 0;
while 1
    
    i = i + 1;
    if i > 1e2
        error('ERROR: Cannot solve for ''RWC_S_L'' at stomatal closure!!!')
    end
    
    psi_ox_test = psi_ox_fun(RWC_S_L_test);
    psi_ox_error_test = psi_ox_test - psi_L;
    
    if any(abs(psi_ox_error_test) < 1e-4)
        break
    end
    
    diff_sign_psi_ox_error_test = diff(sign(psi_ox_error_test));
    ind_lb = find((diff_sign_psi_ox_error_test ~= 0), 1, 'last'); %if multiple solutions for RWC_S_L, choose the largest value
    ind_ub = ind_lb + 1;
    RWC_S_L_lb = RWC_S_L_test(ind_lb);
    RWC_S_L_ub = RWC_S_L_test(ind_ub);
    
    N_test = 3;
    RWC_S_L_test = linspace(RWC_S_L_lb, RWC_S_L_ub, N_test);
    
end
RWC_S_L = RWC_S_L_test(abs(psi_ox_error_test) == min(abs(psi_ox_error_test)));
RWC_T_L = RWC_T_L_fun(RWC_S_L);
RWC_S_L_norm = RWC_S_L_norm_fun(RWC_S_L);
pi_ox = pi_ox_fun(RWC_S_L);
pi_ox_0 = pi_ox_0_fun(RWC_S_L);
P_ox = P_ox_fun(RWC_S_L);

% constants
w = 1e-6; %conversion factor from pascal to Megapascal [MPa Pa-1]
R = 8.314; %universal gas constant [J mol-1 K-1]
m_w = 18e-3; %molar mass of water [kg mol-1]
rho_w = 997; %density of water [kg m-3]
lambda_E_0C = 2.5e6; %latent heat of vaporization at reference temperature of 0C [J kg-1]
dlambda_E_dT_L = -2365; %slope between latent heat of vaporization, lambda_E, and leaf temperature in degrees Celcius, T_L [K kg-1 C-1]
c_w = 4181; %specific heat capacity of water [J kg-1 K-1]

% marginal C cost of water
lambda_E = lambda_E_0C + dlambda_E_dT_L*T_L;
T_L_K = T_L + 273.15;
if RWC_S_L > RWC_S_L_TLP
    chi_w = alpha_hat_L*m_w/rho_w/w/R/T_L_K*abs(pi_ox_0)*(lambda_E/c_w/T_L_K/(RWC_S_L + sigma_L) - 1/RWC_S_L);
else
    chi_w = inf; 
end

% are stomata open or close
if lambda > chi_w
    open = 1;
else
    open = 0;
end

% store outputs
output_closure.open = open;
output_closure.chi_w = chi_w;
output_closure.lambda = lambda;
output_closure.c_i = c_i;
output_closure.A_n = A_n;
output_closure.g_c = g_c;
output_closure.g_w = g_w;
output_closure.E = E;
output_closure.RWC_S_L = RWC_S_L;
output_closure.RWC_T_L = RWC_T_L;
output_closure.RWC_S_L_norm = RWC_S_L_norm;
output_closure.pi_ox = pi_ox;
output_closure.pi_ox_0 = pi_ox_0;
output_closure.P_ox = P_ox;


end

