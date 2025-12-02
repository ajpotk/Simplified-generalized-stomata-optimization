function [ind_best, RMSE_best, slope_best, intercept_best, fraction_solve_best, N_best, ...
          alpha_hat_L_best, gamma_L_best, sigma_L_best, K_ox_max_best, ...
          a_L_0_best, RWC_T_L_TLP_best, RWC_S_L_TLP_best] = ...
          Choose_results(RMSE_results, slope_results, intercept_results, fraction_solve_results, N_best, ...
                         alpha_hat_L_results, gamma_L_results, sigma_L_results, K_ox_max_results, ...
                         a_L_0_results, RWC_T_L_TLP_results, RWC_S_L_TLP_results, Species_clust_subset)


Mat_data_save_file = ['Best_data_for_', Species_clust_subset, '.mat'];

files = struct2cell(dir);
files = files(1,:);
is_Mat_data_save_file = cell2mat(cellfun(@(x) strcmp(x, Mat_data_save_file), files, 'UniformOutput', 0));

if any(is_Mat_data_save_file)
    
    load(Mat_data_save_file, ...
         'ind_best', 'RMSE_best', 'slope_best', 'intercept_best', 'fraction_solve_best', 'N_best', ...
         'alpha_hat_L_best', 'gamma_L_best', 'sigma_L_best', 'K_ox_max_best', ...
         'a_L_0_best', 'RWC_T_L_TLP_best', 'RWC_S_L_TLP_best')
    
else
    
    disp(['        Choosing best results for ', Species_clust_subset])
    
    Opt = 3; %see options below

    fraction_solve_min = 0.5; %0.5 as threshold
    ind_solve = (fraction_solve_results > fraction_solve_min);
    N_solve = length(ind_solve); 
    N_best = min(N_best, N_solve);

    RMSE_results = RMSE_results(ind_solve);
    slope_results = slope_results(ind_solve);
    intercept_results = intercept_results(ind_solve);
    fraction_solve_results = fraction_solve_results(ind_solve);
    alpha_hat_L_results = alpha_hat_L_results(ind_solve);
    gamma_L_results = gamma_L_results(ind_solve);
    sigma_L_results = sigma_L_results(ind_solve);
    K_ox_max_results = K_ox_max_results(ind_solve);
    a_L_0_results = a_L_0_results(ind_solve);
    RWC_T_L_TLP_results = RWC_T_L_TLP_results(ind_solve);
    RWC_S_L_TLP_results = RWC_S_L_TLP_results(ind_solve);

    if Opt == 1

        % constrain results to the ''N_best'' resutls with the lowest RMSE
        [RMSE_best, ind_best] = sort(RMSE_results);
        RMSE_best = RMSE_best(1:N_best);
        ind_best = ind_best(1:N_best);

    elseif Opt == 2

         % best results chosen as those with smallest sum-square-error (slope 
        % and intercept), where each error term is transformed to have a
        % standard distribution and then further transformed to so that the 
        % minimum of all error terms are zero

        % constrain results to the ''N_best'' resutls with the lowest error for slope and intercept
        slope_error = (slope_results - 1);
        intercept_error = (slope_results + intercept_results - 1); % actually checking that y = 1 at x = 1 (i.e., y = 1 = slope + intercept at x = 1)

        % transform ''slope_error'' so that it has a standard normal distribution
        [CDF_slope_error, ~] = ksdensity(slope_error, slope_error, 'Function', 'cdf'); %empirical cdf
        trnsfrm_slope_error = icdf('Normal', CDF_slope_error, 0, 1); %standard normal distribution
        if any(slope_error > 0) && any(slope_error < 0)
            [slope_error_unique, ind_unique] = unique(slope_error);
            trnsfrm_slope_error_unique = trnsfrm_slope_error(ind_unique);
            trnsfrm_slope_error_trgt = interp1(slope_error_unique, trnsfrm_slope_error_unique, 0, 'spline');
        elseif all(slope_error > 0)
            trnsfrm_slope_error_trgt = min(trnsfrm_slope_error);
        elseif all(slope_error < 0)
            trnsfrm_slope_error_trgt = max(trnsfrm_slope_error);
        end

        % transform ''intercept_error'' so that it has a standard normal distribution
        [CDF_intercept_error, ~] = ksdensity(intercept_error, intercept_error, 'Function', 'cdf'); %empirical cdf
        trnsfrm_intercept_error = icdf('Normal', CDF_intercept_error, 0, 1); %standard normal distributiom
        if any(intercept_error > 0) && any(intercept_error < 0)
            [intercept_error_unique, ind_unique] = unique(intercept_error);
            trnsfrm_intercept_error_unique = trnsfrm_intercept_error(ind_unique);
            trnsfrm_intercept_error_trgt = interp1(intercept_error_unique, trnsfrm_intercept_error_unique, 0, 'spline');
        elseif all(intercept_error > 0)
            trnsfrm_intercept_error_trgt = min(trnsfrm_intercept_error);
        elseif all(intercept_error < 0)
            trnsfrm_intercept_error_trgt = max(trnsfrm_intercept_error);
        end

        % total error
        sum_sqr_error_results = (trnsfrm_slope_error - trnsfrm_slope_error_trgt).^2 + (trnsfrm_intercept_error - trnsfrm_intercept_error_trgt).^2;
        [~, ind_best] = sort(sum_sqr_error_results);
        RMSE_best = RMSE_results(ind_best);
        RMSE_best = RMSE_best(1:N_best);
        ind_best = ind_best(1:N_best);

    elseif Opt == 3

        % best results chosen as those with smallest sum-square-error (RMSE, 
        % slope, and intercept), where each error term is transformed to have a
        % standard distribution and then further transformed to so that the 
        % minimum of all error terms are zero

        % constrain results to the ''N_best'' resutls with the lowest error for RSME, slope, and intercept
        slope_error = (slope_results - 1);
        intercept_error = (slope_results + intercept_results - 1); % actually checking that y = 1 at x = 1 (i.e., y = 1 = slope + intercept at x = 1) 

        % transform RMSE
        [CDF_RMSE, ~] = ksdensity(RMSE_results, RMSE_results, 'Function', 'cdf'); %empirical cdf
        trnsfrm_RMSE_results = icdf('Normal', CDF_RMSE, 0, 1); %standard normal distribution
        trnsfrm_RMSE_trgt = min(trnsfrm_RMSE_results);

        % transform ''slope_error'' so that it has a standard normal distribution
        [CDF_slope_error, ~] = ksdensity(slope_error, slope_error, 'Function', 'cdf'); %empirical cdf
        trnsfrm_slope_error = icdf('Normal', CDF_slope_error, 0, 1); %standard normal distribution
        if any(slope_error > 0) && any(slope_error < 0)
            [slope_error_unique, ind_unique] = unique(slope_error);
            trnsfrm_slope_error_unique = trnsfrm_slope_error(ind_unique);
            trnsfrm_slope_error_trgt = interp1(slope_error_unique, trnsfrm_slope_error_unique, 0, 'spline');
        elseif all(slope_error > 0)
            trnsfrm_slope_error_trgt = min(trnsfrm_slope_error);
        elseif all(slope_error < 0)
            trnsfrm_slope_error_trgt = max(trnsfrm_slope_error);
        end

        % transform ''intercept_error'' so that it has a standard normal distribution
        [CDF_intercept_error, ~] = ksdensity(intercept_error, intercept_error, 'Function', 'cdf'); %empirical cdf
        trnsfrm_intercept_error = icdf('Normal', CDF_intercept_error, 0, 1); %standard normal distributiom
        if any(intercept_error > 0) && any(intercept_error < 0)
            [intercept_error_unique, ind_unique] = unique(intercept_error);
            trnsfrm_intercept_error_unique = trnsfrm_intercept_error(ind_unique);
            trnsfrm_intercept_error_trgt = interp1(intercept_error_unique, trnsfrm_intercept_error_unique, 0, 'spline');
        elseif all(intercept_error > 0)
            trnsfrm_intercept_error_trgt = min(trnsfrm_intercept_error);
        elseif all(intercept_error < 0)
            trnsfrm_intercept_error_trgt = max(trnsfrm_intercept_error);
        end

        % total error
        sum_sqr_error_results = (trnsfrm_RMSE_results - trnsfrm_RMSE_trgt).^2 + (trnsfrm_slope_error - trnsfrm_slope_error_trgt).^2 + (trnsfrm_intercept_error - trnsfrm_intercept_error_trgt).^2;
        [~, ind_best] = sort(sum_sqr_error_results);
        RMSE_best = RMSE_results(ind_best);
        RMSE_best = RMSE_best(1:N_best);
        ind_best = ind_best(1:N_best);

    elseif Opt == 4

        % best results chosen as those with smallest sum-square-error (RMSE and 
        % slope), where each error term is transformed to have a standard 
        % distribution and then further transformed to so that the minimum of 
        % all error terms are zero

        % constrain results to the ''N_best'' resutls with the lowest error for RSME and slope
        slope_error = (slope_results - 1);

        % transform RMSE
        [CDF_RMSE, ~] = ksdensity(RMSE_results, RMSE_results, 'Function', 'cdf'); %empirical cdf
        trnsfrm_RMSE_results = icdf('Normal', CDF_RMSE, 0, 1); %standard normal distribution
        trnsfrm_RMSE_trgt = min(trnsfrm_RMSE_results);

        % transform ''slope_error'' so that it has a standard normal distribution
        [CDF_slope_error, ~] = ksdensity(slope_error, slope_error, 'Function', 'cdf'); %empirical cdf
        trnsfrm_slope_error = icdf('Normal', CDF_slope_error, 0, 1); %standard normal distribution
        if any(slope_error > 0) && any(slope_error < 0)
            [slope_error_unique, ind_unique] = unique(slope_error);
            trnsfrm_slope_error_unique = trnsfrm_slope_error(ind_unique);
            trnsfrm_slope_error_trgt = interp1(slope_error_unique, trnsfrm_slope_error_unique, 0, 'spline');
        elseif all(slope_error > 0)
            trnsfrm_slope_error_trgt = min(trnsfrm_slope_error);
        elseif all(slope_error < 0)
            trnsfrm_slope_error_trgt = max(trnsfrm_slope_error);
        end

        % total error
        sum_sqr_error_results = (trnsfrm_RMSE_results - trnsfrm_RMSE_trgt).^2 + (trnsfrm_slope_error - trnsfrm_slope_error_trgt).^2;
        [~, ind_best] = sort(sum_sqr_error_results);
        RMSE_best = RMSE_results(ind_best);
        RMSE_best = RMSE_best(1:N_best);
        ind_best = ind_best(1:N_best);

    else 
        error('ERROR: ''Opt'' must be defined as an acceptable value!!!')
    end

    slope_best = slope_results(ind_best);
    intercept_best = intercept_results(ind_best);
    fraction_solve_best = fraction_solve_results(ind_best);
    alpha_hat_L_best = alpha_hat_L_results(ind_best);
    gamma_L_best = gamma_L_results(ind_best);
    sigma_L_best = sigma_L_results(ind_best);
    K_ox_max_best = K_ox_max_results(ind_best);
    a_L_0_best = a_L_0_results(ind_best);
    RWC_T_L_TLP_best = RWC_T_L_TLP_results(ind_best);
    RWC_S_L_TLP_best = RWC_S_L_TLP_results(ind_best);
    
    save(Mat_data_save_file, ...
         'ind_best', 'RMSE_best', 'slope_best', 'intercept_best', 'fraction_solve_best', 'N_best', ...
         'alpha_hat_L_best', 'gamma_L_best', 'sigma_L_best', 'K_ox_max_best', ...
         'a_L_0_best', 'RWC_T_L_TLP_best', 'RWC_S_L_TLP_best')

end

end

