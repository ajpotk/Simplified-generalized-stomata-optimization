function [output_open] = Predit_while_stomata_open(c_i_close, c_a, Vcmax, Gamma_star, K_m, Rd, ...
                                                   T_L, VPD_L, P_atm, psi_L, pi_L_OSM, ...
                                                   alpha_hat_L, sigma_L, K_ox_max, a_L_0, RWC_S_L_TLP, RWC_S_L_max, ...
                                                   varargin)

% default settings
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

% solves for c_i by Halley's method or Newton's method if the 2nd derivative cannot be calculated
warning('off') %warning turned back on at end of code

N_iter_max = 1e2; %must exceed N_diter
N_diter = 6; %initial number of values takes on first iteration -- changes below
c_i_max = 0.95*c_a;
c_i = linspace(c_i_close, c_i_max, N_diter); %upper bound should be large enough to generate an error

c_i_test = nan(1, N_iter_max);
chi_w_error_test = nan(1, N_iter_max);
solve_test = nan(1, N_iter_max);

i = 0;
% while loop exists test potential values of c_i to find the value that gives chi_w_error = 0
while 1
    
    % add new point(s) to search
    for j = 1:N_diter
        
        % iterate while loop
        i = i + 1;
        if (i > N_iter_max) && all(chi_w_error_test(1:(i-1)) < 0)
            % good evidence for no solution
            open = 1;
            solve = 0;
            solve_class = 0;
            break %breaks the for-loop
        elseif i > N_iter_max
            % real code problem
            error('ERROR: Cannot solve for open stomata (i > N_iter_max)!!!')
        end
        
        try
            
            [output_c_i] = Predict_chi_w_from_c_i(c_i(j), c_a, Vcmax, Gamma_star, K_m, Rd, ...
                                                  T_L, VPD_L, P_atm, psi_L, pi_L_OSM, ...
                                                  alpha_hat_L, sigma_L, K_ox_max, a_L_0, RWC_S_L_TLP, RWC_S_L_max, ...
                                                  'RWC_S_L_root', 1, ...
                                                  'NSL', NSL, 'k_soil_xylem_max_25', k_soil_xylem_max_25, 'P50', P50, 'Q10_k_soil_xylem', Q10_k_soil_xylem, ...
                                                  'p_NSL', p_NSL, 'p_OA', p_OA, 'Vcmax25', Vcmax25);
            % store values
            c_i_test(i) = c_i(j);
            chi_w_error_test(i) = output_c_i.chi_w_error;
            solve_test(i) = 1;
            
        catch ME
            
            if strcmp(ME.message, 'ERROR: Cannot solve for ''RWC_S_L'' assuming that ''RWC_S_L'' > ''RWC_S_L_TLP''!!!')
                
                % store values
                c_i_test(i) = c_i(j);
                chi_w_error_test(i) = nan;
                solve_test(i) = 0;
                
            else
                % code problem
                error(ME.message)
            end

        end
        
    end
    
    if (i > N_iter_max) && all(chi_w_error_test(1:(i-1)) < 0) && (solve == 0)
        % good evidence for no solution
        break %breaks the while-loop
    end
    
    % reorder first ith storage values from low to high c_i
    [~, ind_sort] = sort(c_i_test(1:i));
    c_i_test(1:i) = c_i_test(ind_sort);
    chi_w_error_test(1:i) = chi_w_error_test(ind_sort);
    solve_test(1:i) = solve_test(ind_sort);
    
    %% predict value of c_i at which no solution occurs
    % index of last c_i with a solution
    ind_last_solve = find(solve_test(1:i), 1, 'last');
    
    if all(chi_w_error_test(1:ind_last_solve) > 0)
        % chi_w > lambda, including at stomatal closure point, suggesting that stomata should be closed
        open = 0;
        solve = 1;
        solve_class = 1;
        break
    end
    
    % do so if there is no solution at large c_i
    if ind_last_solve < i
        
        % bounds for bisection
        chi_w_error_not_solve_lb = chi_w_error_test(ind_last_solve);
        c_i_not_solve_lb = c_i_test(ind_last_solve);
        c_i_not_solve_ub = c_i_test(ind_last_solve + 1);
        c_i_not_solve_next = (c_i_not_solve_lb + c_i_not_solve_ub)/2;

        % while loop if the value of c_i at which no solution occurs is found and if chi_w_error at that c_i is negative
        if ((c_i_not_solve_ub - c_i_not_solve_lb) < (1e-4*c_a)) && (chi_w_error_not_solve_lb < 0)
            % no solution
            open = 1;
            solve = 0;
            solve_class = 0;
            break
        end
    
    end
    
    %% check if can break while loop
    if ind_last_solve >= 2
        
        % absolute error for chi_w
        abs_chi_w_error_solve = abs(chi_w_error_test(1:ind_last_solve));

        % slope of points, since a positive slope is needed for a solution
        if ind_last_solve >= 3
            p = polyfit(c_i_test(1:ind_last_solve), chi_w_error_test(1:ind_last_solve), 2);
            fd = 2*p(1)*c_i_test(1:ind_last_solve) + p(2); % 1st derivative
        elseif ind_last_solve == 2
            p = polyfit(c_i_test(1:ind_last_solve), chi_w_error_test(1:ind_last_solve), 1);
            fd = p(1)*ones(1, ind_last_solve); % 1st derivative
        else
            error('ERROR: Cannot calculate slope!!!')
        end
        sign_fd = sign(fd);
        for j = 2:(ind_last_solve - 1)
            if (chi_w_error_test(j) > chi_w_error_test(j-1)) && (chi_w_error_test(j) <= chi_w_error_test(j+1))
                sign_fd(j) = 1;
            end
        end

        % if error is very small, and if the slope is positive, then break the while loop
        qual_1 = ((abs_chi_w_error_solve < 1e-6) + (sign_fd > 0) == 2); 
        diff_c_i_solve = [diff(c_i_test(1:ind_last_solve)), nan];
        % or if error is less small, if the slope is positive, and if the difference in c_i is small, then break the while loop
        qual_2 = ((abs_chi_w_error_solve < 1e-5) + (sign_fd > 0) + (diff_c_i_solve/c_a < 1e-3) == 3);
        qual = ((qual_1 + qual_2) >= 1); % either qual_1 or qual_2 is satisifed
        if any(qual)
            % solution found
            open = 1;
            solve = 1;
            solve_class = 1;
            break
        end
    
    end
    
    %% predict value of c_i for next iteration by Halley's or Newton's method
    % choose value for c_i to predict next  value of c_i, considering only values of c_i with negative chi_w_error due to the common occurence of negative curvature
    ind_pred = find((chi_w_error_test(1:ind_last_solve) > 0), 1, 'first') - 1;
    if isempty(ind_pred)
        ind_pred = find((chi_w_error_test(1:ind_last_solve) < 0), 1, 'last');
    end
    c_i_pred = c_i_test(ind_pred);
    chi_w_error_pred = chi_w_error_test(ind_pred); 
    
    % if range in c_i is very small, then break the while loop
    if (ind_pred < ind_last_solve)
        if abs((c_i_pred - c_i_test(ind_pred + 1))/c_a) < 1e-6
            % solution found
            open = 1;
            solve = 1;
            solve_class = 2;
            break
        end
    end
    
    if ind_last_solve >= 3
        
        % Halley's method
        p = polyfit(c_i_test(1:ind_last_solve), chi_w_error_test(1:ind_last_solve), 2);
        fd = 2*p(1)*c_i_pred + p(2); % 1st derivative
        sd = 2*p(1); % 2nd derivative
        % alternative estimation of 1st and 2nd derivatives
        if (ind_pred > 1) && (ind_pred < ind_last_solve)
            % check if adjacent values of 'c_i_test' are close
            if (abs((c_i_pred - c_i_test(ind_pred - 1))/c_a) < 1e-2) && (abs((c_i_pred - c_i_test(ind_pred + 1))/c_a) < 1e-2)
                % localized estimation of 1st and 2nd derivatives
                fd = (chi_w_error_test(ind_pred + 1) - chi_w_error_pred)/(c_i_test(ind_pred + 1) - c_i_pred); % 1st derivative
                fd_alt = (chi_w_error_pred - chi_w_error_test(ind_pred - 1))/(c_i_pred - c_i_test(ind_pred - 1));
                sd = 2*(fd - fd_alt)/(c_i_test(ind_pred + 1) - c_i_test(ind_pred - 1)); % 2nd derivative
            end
        end
        c_i_solve_next = c_i_pred - chi_w_error_pred*fd/(fd^2 - chi_w_error_pred*sd/2);
        
        if (c_i_solve_next < c_i_close) || (c_i_solve_next > c_a)
            % Newton's method
            p = polyfit(c_i_test(1:ind_last_solve), chi_w_error_test(1:ind_last_solve), 1);
            fd = p(1); % 1st derivative
            % alternative estimation of 1st derivative
            if ind_pred < ind_last_solve
                % check if adjacent value of 'c_i_test' is close
                if abs((c_i_pred - c_i_test(ind_pred + 1))/c_a) < 1e-2
                    % localized estimation of 1st 2nd derivative
                    fd = (chi_w_error_test(ind_pred + 1) - chi_w_error_pred)/(c_i_test(ind_pred + 1) - c_i_pred); % 1st derivative
                end
            end
            c_i_solve_next = c_i_pred - chi_w_error_pred/fd;
        end
        
    elseif ind_last_solve == 2
        
        % Newton's method
        p = polyfit(c_i_test(1:ind_last_solve), chi_w_error_test(1:ind_last_solve), 1);
        fd = p(1); % 1st derivative
        c_i_solve_next = c_i_pred - chi_w_error_pred/fd;
        
    elseif ind_last_solve == 1
        
        c_i_solve_next = (c_i_test(1) + c_i_test(2))/2; % bisection approach -- bisecting with larger, albeit not-solved value of c_i
        
    else
        error('ERROR: Cannot predict next ''c_i'' iteration!!!')
    end
    
    %% predict value of c_i for next iteration by bisection method
    if any(chi_w_error_test(1:ind_last_solve) > 0)
        ind_pred_2 = find((chi_w_error_test(1:ind_last_solve) > 0), 1, 'first');
        c_i_pred_2 = c_i_test(ind_pred_2);
        c_i_solve_next_2 = (c_i_pred + c_i_pred_2)/2;
    end
    
    %% combine values of c_i to be tested next iteration
    % after first iteration, reduce N_diter
    c_i = c_i_solve_next;
    if ind_last_solve < i
        c_i = [c_i, c_i_not_solve_next];
    end
    if any(chi_w_error_test(1:ind_last_solve) > 0)
        c_i = [c_i, c_i_solve_next_2]; 
    end
    
    % randomly add another c_i value to test between c_i_pred and the next prediction
    F = normrnd(0.5, 0.1);
    c_i_rand_next = F*c_i_pred + (1-F)*c_i_solve_next;
    c_i = [c_i, c_i_rand_next];
    
    c_i = max(c_i, c_i_close);
    c_i(c_i == c_i_close) = [];
    c_i = min(c_i, c_i_max);
    c_i(c_i == c_i_max) = [];
    c_i = unique(c_i);
    N_diter = length(c_i);
    
    if N_diter == 0
        % no solution
        open = 1;
        solve = 0;
        solve_class = 0;
        break
    end
    
end

% store whether solution was found
output_open.solve = solve; 

if solve == 1
    
    % final gas exchange and PV predictions for the best value of c_i
	if solve_class == 1
        if open == 1
            ind_qual = find(qual);
            c_i_solve_best = c_i_test(ind_qual);
            abs_chi_w_error_solve_best = abs_chi_w_error_solve(ind_qual);
            [~, ind_best] = min(abs_chi_w_error_solve_best);
            c_i = c_i_solve_best(ind_best);
        elseif open == 0
            c_i = c_i_close;
        end
	elseif solve_class == 2
        c_i = c_i_pred; 
	end
    
    [output_c_i] = Predict_chi_w_from_c_i(c_i, c_a, Vcmax, Gamma_star, K_m, Rd, ...
                                          T_L, VPD_L, P_atm, psi_L, pi_L_OSM, ...
                                          alpha_hat_L, sigma_L, K_ox_max, a_L_0, RWC_S_L_TLP, RWC_S_L_max, ...
                                          'RWC_S_L_root', 1, ...
                                          'NSL', NSL, 'k_soil_xylem_max_25', k_soil_xylem_max_25, 'P50', P50, 'Q10_k_soil_xylem', Q10_k_soil_xylem, ...
                                          'p_NSL', p_NSL, 'p_OA', p_OA, 'Vcmax25', Vcmax25);
    % store outputs
    output_open.c_i = c_i;
    output_open.A_n = output_c_i.A_n;
    output_open.g_c = output_c_i.g_c;
    output_open.g_w = output_c_i.g_w;
    output_open.E = output_c_i.E;
    output_open.lambda = output_c_i.lambda;
    output_open.RWC_S_L = output_c_i.RWC_S_L;
    output_open.RWC_T_L = output_c_i.RWC_T_L;
    output_open.psi_ox = output_c_i.psi_ox;
    output_open.pi_ox = output_c_i.pi_ox;
    output_open.pi_ox_0 = output_c_i.pi_ox_0;
    output_open.P_ox = output_c_i.P_ox;
    output_open.chi_w = output_c_i.chi_w;
    output_open.chi_w_error = output_c_i.chi_w_error;
    
end

warning('on')

end

