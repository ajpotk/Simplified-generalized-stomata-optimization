function [output_c_i] = Predict_chi_w_from_c_i(c_i, c_a, Vcmax, Gamma_star, K_m, Rd, ...
                                               T_L, VPD_L, P_atm, psi_L, pi_L_OSM, ...
                                               alpha_hat_L, sigma_L, K_ox_max, a_L_0, RWC_S_L_TLP, RWC_S_L_max, ...
                                               varargin)
                            
% default settings
RWC_S_L_root = 1; %0 for smaller root, 1 for larger root
NSL = 0; %0 for excluding the effects of steady-state NSLs on lambda, 1 for including them
k_soil_xylem_max_25 = [];
P50 = [];
Q10_k_soil_xylem = [];
p_NSL = [];
p_OA = [];
Vcmax25 = [];

% check ''varargin''
n_varargin = length(varargin);
n_varargin_name_and_value = floor(n_varargin/2);
if 2*n_varargin_name_and_value ~= n_varargin
    error('ERROR: varargin inputs should have an even total number of inputs: each name must has a value!')
end

for i = 1:n_varargin_name_and_value
   
    switch varargin{1+2*(i-1)}
        case 'RWC_S_L_root'
            RWC_S_L_root = varargin{2*i};
            if isnumeric(RWC_S_L_root)
                if (RWC_S_L_root ~=0) && (RWC_S_L_root ~= 1)
                    error('ERROR: ''RWC_S_L_root'' must be a numeric value set to either 0 or 1!')
                end
            else
                error('ERROR: ''RWC_S_L_root'' must be a numeric value set to either 0 or 1!')
            end
        case 'NSL'
            NSL = varargin{2*i};
            if isnumeric(NSL)
                if (NSL ~=0) && (NSL ~= 1)
                    error('ERROR: ''NSL'' must be a numeric value set to either 0 or 1!')
                end
            else
                error('ERROR: ''NSL'' must be a numeric value set to either 0 or 1!')
            end
        case 'k_soil_xylem_max_25'
            k_soil_xylem_max_25 = varargin{2*i};
            if ~isnumeric(k_soil_xylem_max_25)
                error('ERROR: ''k_soil_xylem_max_25'' must be a numeric value!')
            end
        case 'P50'
            P50 = varargin{2*i};
            if ~isnumeric(P50)
                error('ERROR: ''P50'' must be a numeric value!')
            end
        case 'Q10_k_soil_xylem'
            Q10_k_soil_xylem = varargin{2*i};
            if ~isnumeric(Q10_k_soil_xylem)
                error('ERROR: ''Q10_k_soil_xylem'' must be a numeric value!')
            end
        case 'p_NSL'
            p_NSL = varargin{2*i};
            if isnumeric(p_NSL)
                if (~isempty(p_NSL)) && (numel(p_NSL) ~= 2)
                    error('ERROR: ''p_NSL'' must be a numeric value with a total size of 2!')
                end
            else
                error('ERROR: ''p_NSL'' must be a numeric value with a total size of 2!')
            end
        case 'p_OA'
            p_OA = varargin{2*i};
            if isnumeric(p_OA)
                if (~isempty(p_OA)) && (numel(p_OA) ~= 2)
                    error('ERROR: ''p_OA'' must be a numeric value with a total size of 2!')
                end
            else
                error('ERROR: ''p_OA'' must be a numeric value with a total size of 2!')
            end
        case 'Vcmax25'
            Vcmax25 = varargin{2*i};
            if isnumeric(Vcmax25)
                if (~isempty(Vcmax25)) && (numel(Vcmax25) ~= numel(Vcmax))
                    error('ERROR: ''Vcmax25'' must be a numeric value with a total size of ''Vcmax''!')
                end
            else
                error('ERROR: ''Vcmax25'' must be a numeric value with a total size of ''Vcmax''!')
            end
        otherwise
            if isstring(varargin{1+2*(i-1)}) || ischar(varargin{1+2*(i-1)})
                error(['ERROR: unsupported varargin name: ''', varargin{1+2*(i-1)}, '''', newline, 'Acceptable varargin names include ''RWC_S_L_root'' and ''NSLs''.'])
            else
                error('ERROR: odd-numbered varargin inputs must be strings or characters!')
            end
    end
    
end

% if NSLs are considered, check for existence of additional parameters 
if NSL == 1
    is_empty_k_soil_xylem_max_25 = isempty(k_soil_xylem_max_25);
    is_empty_P50 = isempty(P50);
    is_empty_Q10_k_soil_xylem = isempty(Q10_k_soil_xylem);
    is_empty_p_NSL = isempty(p_NSL);
    is_empty_p_OA = isempty(p_OA);
    is_empty_Vcmax25 = isempty(Vcmax25);
    NSL_vars = {'k_soil_xylem_max_25', 'P50', 'Q10_k_soil_xylem', 'p_NSLs', 'p_OA', 'Vcmax25'};
    is_empty_NSL_vars = [is_empty_k_soil_xylem_max_25, is_empty_P50, is_empty_Q10_k_soil_xylem, is_empty_p_NSL, is_empty_p_OA, is_empty_Vcmax25];
    if any(is_empty_NSL_vars)
        NSL_vars_empty = NSL_vars(is_empty_NSL_vars == 1);
        NSL_vars_empty(1:end-1) = cellfun(@(x) [x, ', '], NSL_vars_empty(1:end-1), 'UniformOutput', 0);
        NSL_vars_empty{end} = ['and ', NSL_vars_empty{end}];
        error(['ERROR: Setting ''NSLs'' to 1 requires also defining: ', cell2mat(NSL_vars_empty), '!!!'])
    end
end

% constants
w = 1e-6; %conversion factor from pascal to Megapascal [MPa Pa-1]
R = 8.314; %universal gas constant [J mol-1 K-1]
m_w = 18e-3; %molar mass of water [kg mol-1]
rho_w = 997; %density of water [kg m-3]
lambda_E_0C = 2.5e6; %latent heat of vaporization at reference temperature of 0C [J kg-1]
dlambda_E_dT_L = -2365; %slope between latent heat of vaporization, lambda_E, and leaf temperature in degrees Celcius, T_L [K kg-1 C-1]
c_w = 4181; %specific heat capacity of water [J kg-1 K-1]

% leaf gas exchange
c_i_close = (Vcmax*Gamma_star + Rd*K_m)/(Vcmax - Rd);
if ((c_i - c_i_close)/c_a > -1e-3) && ((c_i - c_i_close)/c_a < 1e-6) % a tolerance for c_i == c_i_close is included because of errors in numerical precision
    A_n = 0;
    g_c = 0;
    g_w = 0;
    E = 0;
    k = Vcmax*(K_m + Gamma_star) / (c_i_close + K_m)^2;
    lambda = (c_a - c_i_close)/1.6/VPD_L*P_atm;
else
    A_n = Vcmax*(c_i - Gamma_star)/(c_i + K_m) - Rd;
    g_c = A_n/(c_a - c_i);
    g_w = 1.6*g_c;
    E = g_w*VPD_L/P_atm;
    k = Vcmax*(K_m + Gamma_star) / (c_i + K_m)^2;
    lambda = k/(k + g_c)*A_n/E; %modified below to account for steady-state NSLs if requested
end


% outside-xylem RWC and components of water potential
RWC_S_L_norm_fun = @(RWC_S_L) (RWC_S_L - RWC_S_L_TLP)/(1 - RWC_S_L_TLP);
K_ox_fun = @(RWC_S_L) K_ox_max * max(0, RWC_S_L_norm_fun(RWC_S_L));

if E > 0
    psi_ox_fun_1 = @(RWC_S_L) psi_L -  E/K_ox_fun(RWC_S_L);
elseif E == 0
    psi_ox_fun_1 = @(RWC_S_L) psi_L; 
else
    error('ERROR: Cannot have ''E'' < 0!!!')
end

RWC_T_L_fun = @(RWC_S_L) (1 - a_L_0)*RWC_S_L + a_L_0;
pi_ox_fun = @(RWC_S_L) pi_L_OSM/(1 - a_L_0/RWC_T_L_fun(RWC_S_L));
pi_ox_0_fun = @(RWC_S_L) RWC_S_L * pi_ox_fun(RWC_S_L);
P_ox_fun = @(RWC_S_L) max(0, -pi_ox_0_fun(RWC_S_L) * RWC_S_L_norm_fun(RWC_S_L));
psi_ox_fun_2 = @(RWC_S_L) pi_ox_fun(RWC_S_L) + P_ox_fun(RWC_S_L);
psi_ox_error_fun = @(RWC_S_L) psi_ox_fun_1(RWC_S_L) - psi_ox_fun_2(RWC_S_L);

% bisection for RWC_S_L
N_test = 1e2;
RWC_S_L_lb = (1+1e-8) * RWC_S_L_TLP;
RWC_S_L_ub = (1+1e-2) * RWC_S_L_max;
RWC_S_L_test = linspace(RWC_S_L_lb, RWC_S_L_ub, N_test);
i = 0;
while 1

    i = i + 1;
    if i > 1e2
        error('ERROR: Cannot solve for ''RWC_S_L'' assuming that ''RWC_S_L'' > ''RWC_S_L_TLP''!!!')
    end

    psi_ox_error_test = nan(1, N_test);
    for j = 1:N_test
        psi_ox_error_test(j) = psi_ox_error_fun(RWC_S_L_test(j));
    end
    
    if (i > 1) && any(abs(psi_ox_error_test) < 1e-2)
        break
    end

    if all(psi_ox_error_test > 0)
        if (i == 1) && any(abs(psi_ox_error_test([1, N_test])) < 1e-2)
            break
        else
            error('ERROR: Cannot solve for ''RWC_S_L'' assuming that ''RWC_S_L'' > ''RWC_S_L_TLP''!!!')
        end
    end

    if all(psi_ox_error_test < 0)
        if (i == 1) && any(abs(psi_ox_error_test([1, N_test])) < 1e-2)
            break
        else
            error('ERROR: Cannot solve for ''RWC_S_L'' assuming that ''RWC_S_L'' > ''RWC_S_L_TLP''!!!')
        end
    end

    diff_sign_psi_ox_error_test = diff(sign(psi_ox_error_test));
    ind_diff_sign = find((diff_sign_psi_ox_error_test ~= 0));
    N_diff_sign = length(ind_diff_sign);
    if N_diff_sign == 0
        error('ERROR: No solution for ''RWC_S_L''!!!')
    elseif N_diff_sign == 1
        ind_lb = ind_diff_sign;
        ind_ub = ind_lb + 1;
    elseif N_diff_sign == 2
        if RWC_S_L_root == 0
            % smaller root
            ind_lb = min(ind_diff_sign);
            ind_ub = ind_lb + 1;
        elseif RWC_S_L_root == 1
            % larger root
            ind_lb = max(ind_diff_sign);
            ind_ub = ind_lb + 1;
        else
            error('ERROR: ''RWC_S_L_root'' must be a numeric value set to either 0 or 1!')
        end
    elseif N_diff_sign > 2
        error('ERROR: Solution not prepared for unexpected situation!!!')
    end

    RWC_S_L_lb = RWC_S_L_test(ind_lb);
    RWC_S_L_ub = RWC_S_L_test(ind_ub);
    N_test = 3;
    RWC_S_L_test = linspace(RWC_S_L_lb, RWC_S_L_ub, N_test);

end
RWC_S_L = RWC_S_L_test(abs(psi_ox_error_test) == min(abs(psi_ox_error_test)));
RWC_T_L = RWC_T_L_fun(RWC_S_L);

if isnan(RWC_S_L)
    error('ERROR: ''RWC_S_L'' should not be nan!!!') 
end

if RWC_S_L > 1
   error('ERROR: Cannot have ''RWC_S_L'' > 1!!!') 
end

if RWC_S_L < 0
   error('ERROR: Cannot have ''RWC_S_L'' < 0!!!') 
end

psi_ox = psi_ox_fun_2(RWC_S_L);
P_ox = P_ox_fun(RWC_S_L);
pi_ox = pi_ox_fun(RWC_S_L);
pi_ox_0 = pi_ox_0_fun(RWC_S_L);
if pi_ox == inf
   pi_ox_0 = -inf; 
end

% temperature-dependent terms
lambda_E = lambda_E_0C + dlambda_E_dT_L*T_L;
T_L_K = T_L + 273.15;

% modify marginal C profit of water to account for effects of steady-state NSLs
if (NSL == 1) && (g_c > 0)
    S_NSL = p_NSL(1);
    pi_ox_0_25C = pi_ox_0*298.15/T_L_K;
    S_OA = p_OA(1)*pi_ox_0_25C;
    k_soil_xylem_max = k_soil_xylem_max_25 * Q10_k_soil_xylem^((T_L-25)/10); %using leaf temperature as air temperature for temperature-dependence of hydraulic conductance
    dpsi_LdE = -1/k_soil_xylem_max*(1/2)^(psi_L/P50);
    K_ox = K_ox_fun(RWC_S_L);
    dpi_oxdE = ((1 + T_L_K/298.15*S_OA*(RWC_S_L*(2 - (psi_L - psi_ox)/P_ox) - RWC_S_L_TLP)/(1 - RWC_S_L_TLP))*dpsi_LdE - 1/K_ox)/(1 + RWC_S_L^2/(1 - RWC_S_L_TLP)*(1 - (psi_L - psi_ox)/P_ox));
    lambda = lambda + g_c/(k + g_c)*A_n*S_NSL/Vcmax25*dpi_oxdE; %dpi_ox/dE is negative, so including NSLs causes lambda to become smaller
end

% marginal C cost of water
chi_w = alpha_hat_L*m_w/rho_w/w/R/T_L_K*abs(pi_ox_0)*(lambda_E/c_w/T_L_K/(RWC_S_L + sigma_L) - 1/RWC_S_L);
chi_w_error = chi_w - lambda;
if isnan(chi_w_error)
    error('ERROR: ''chi_w_error'' should not be nan!!!') 
end

% store outputs
output_c_i.A_n = A_n;
output_c_i.g_c = g_c;
output_c_i.g_w = g_w;
output_c_i.E = E;
output_c_i.lambda = lambda;
output_c_i.RWC_S_L = RWC_S_L;
output_c_i.RWC_T_L = RWC_T_L;
output_c_i.psi_ox = psi_ox;
output_c_i.pi_ox = pi_ox;
output_c_i.pi_ox_0 = pi_ox_0;
output_c_i.P_ox = P_ox;
output_c_i.chi_w = chi_w;
output_c_i.chi_w_error = chi_w_error;


end

