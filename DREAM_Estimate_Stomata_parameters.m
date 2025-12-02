clear
clc
close all

%% DREAM_Estimate_Stomata_parameters
% written by Aaron Potkay 2025
[Var] = Download_Salmon_Notching_data();
[Var] = Download_Salmon_Drought_data(Var);
[Var] = Download_Hochberg_data(Var);

% retrieve structured data
ignore_flag = Var.ignore_flag;
T_L = Var.T_L;
K_c = Var.K_c;
K_o = Var.K_o;
K_m = Var.K_m;
Gamma_star = Var.Gamma_star;
c_a = Var.c_a;
c_i = Var.c_i;
Vcmax = Var.Vcmax;
Rd = Var.Rd;
A_n = Var.A_n;
E = Var.E;
g_w = Var.g_w;
g_w_cut = Var.g_w_cut;
g_c = Var.g_c;
lambda = Var.lambda;
psi_L = Var.psi_L;
psi_soil = Var.psi_soil;
pi_L_OSM = Var.pi_L_OSM;
VPD_L = Var.VPD_L;
P_atm = Var.P_atm; 
Species = Var.Species;
Species_clust = Var.Species_clust;
Trt = Var.Trt;

%% Subset data by Species_clust
Species_clust_Trt = cellfun(@(x,y) [x, '_', y], Species_clust, Trt, 'UniformOutput', 0);
is_ignore_Species_clust = cell2mat(cellfun(@(x) strcmp(x, ignore_flag), Species_clust, 'UniformOutput', 0));
is_ignore_Trt = cell2mat(cellfun(@(x) strcmp(x, ignore_flag), Trt, 'UniformOutput', 0));
Species_clust_Trt(is_ignore_Species_clust == 1) = {ignore_flag};
Species_clust_Trt(is_ignore_Trt == 1) = {ignore_flag};
is_ignore = cell2mat(cellfun(@(x) strcmp(x, ignore_flag), Species_clust_Trt, 'UniformOutput', 0));

Species_clust_unique = unique(Species_clust(~is_ignore));
N_Species_unique = length(Species_clust_unique);

% identify nans
is_not_nan = (~isnan(g_w)) .* ...
             (~isnan(T_L)) .* ...
             (~isnan(A_n)) .* ...
             (~isnan(lambda)) .* ...
             (~isnan(psi_L)) .* ...
             (~isnan(Vcmax)) .* ...
             (~isnan(pi_L_OSM));

for i = 1:N_Species_unique
    
    Species_clust_subset = Species_clust_unique{i}; %choice of species, cluster, and treatment
    disp(['Beginning DREAM KZS for species #', num2str(i), ' of ' num2str(N_Species_unique), ': ', Species_clust_subset])
    disp('    Subsetting data by species, cluster, and treatment')
    is_Species_clust = cell2mat(cellfun(@(x) strcmp(x, Species_clust_subset), Species_clust, 'UniformOutput', 0)); 
    is_Species_clust_and_not_nan = is_Species_clust .* is_not_nan; 
    M_data_Species_clust = sum(is_Species_clust_and_not_nan);
    
    % species-specific data
    Species_subset = Species(is_Species_clust_and_not_nan == 1);
    Species_subset = Species_subset{1};
    T_L_subset = T_L(is_Species_clust_and_not_nan == 1);
    K_c_subset = K_c(is_Species_clust_and_not_nan == 1);
    K_o_subset = K_o(is_Species_clust_and_not_nan == 1);
    K_m_subset = K_m(is_Species_clust_and_not_nan == 1);
    Gamma_star_subset = Gamma_star(is_Species_clust_and_not_nan == 1);
    c_a_subset = c_a(is_Species_clust_and_not_nan == 1);
    c_i_subset = c_i(is_Species_clust_and_not_nan == 1);
    Vcmax_subset = Vcmax(is_Species_clust_and_not_nan == 1);
    Rd_subset = Rd(is_Species_clust_and_not_nan == 1);
    A_n_subset = A_n(is_Species_clust_and_not_nan == 1);
    E_subset = E(is_Species_clust_and_not_nan == 1);
    g_w_subset = g_w(is_Species_clust_and_not_nan == 1);
    g_w_cut_subset = g_w_cut(is_Species_clust_and_not_nan == 1);
    g_c_subset = g_c(is_Species_clust_and_not_nan == 1);
    lambda_subset = lambda(is_Species_clust_and_not_nan == 1);
    psi_L_subset = psi_L(is_Species_clust_and_not_nan == 1);
    psi_soil_subset = psi_soil(is_Species_clust_and_not_nan == 1);
    pi_L_OSM_subset = pi_L_OSM(is_Species_clust_and_not_nan == 1);
    VPD_L_subset = VPD_L(is_Species_clust_and_not_nan == 1);
    P_atm_subset = P_atm(is_Species_clust_and_not_nan == 1); 
    
    % hydraulic parameters
    [k_soil_xylem_max_25, P50, Q10_k_soil_xylem] = ...
    Plot_and_Fit_hydraulic_parameters(psi_L_subset, psi_soil_subset, E_subset, T_L_subset, ...
                                      N_Species_unique, i, Species_subset, ...
                                      'Create_Plot', 0);
    
    % save local .mat file for subset of empirical data
    load_data_file_name = 'data_subset.mat';
    save(load_data_file_name, ...
         'T_L_subset', 'K_c_subset', 'K_o_subset', 'K_m_subset', ...
         'Gamma_star_subset', 'c_a_subset', 'c_i_subset', ...
         'Vcmax_subset', 'Rd_subset', 'A_n_subset', 'E_subset',  ...
         'g_w_subset', 'g_w_cut_subset', 'g_c_subset', 'lambda_subset', ...
         'psi_L_subset', 'psi_soil_subset', 'pi_L_OSM_subset', 'VPD_L_subset', 'P_atm_subset', ...
         'k_soil_xylem_max_25', 'P50', 'Q10_k_soil_xylem')
    
    %% Delete past Output file (if any; see "forwardmodel.m")
    Output_file = 'Output_text.txt';
    files = struct2cell(dir);
    files = files(1,:);
    is_output_file = cell2mat(cellfun(@(x) strcmp(x, Output_file), files, 'UniformOutput', 0));
    if any(is_output_file)
       delete(Output_file)
    end
    
    %% Run DREAM KZS
    
    DREAM_results_file = ['DREAM_KZS_results_for_', Species_clust_subset, '.mat'];
    files = struct2cell(dir);
    files = files(1,:);
    is_DREAM_results_file = cell2mat(cellfun(@(x) strcmp(x, DREAM_results_file), files, 'UniformOutput', 0));
    
    if any(is_DREAM_results_file)
        
        disp('    Loading previously-saved species-specific data')
        load(DREAM_results_file)
        
    else
    
        disp('    Running DREAM KZS for species-specific and treatment-specific data')
        % Parameters:
        %   x(1) = log10(alpha_hat_L)
        %   x(2) = gamma_L
        %   x(3) = log10(K_ox_max)
        %   x(4) = a_L_0
        %   x(5) = RWC_T_L_TLP

        N = 20;                         % Number of parallel chains in MCMC (default 4 or 20)
        T = 5e3;                        % Number of iterations (default 2000 or 5000)
        Nx = 5;                         % Dimension of model parameters (number of model parameters)
        Ny = M_data_Species_clust;      % Dimension of model responses (number of model outputs and number of observations)
        t1 = 100;                       % After which iteration the Kalman proposal is used (default 80 or 100)
        t2 = ceil(0.3*T);               % After which iteration the Kalman proposal is not used (default ceil(0.3*T))
        Ne = 200;                       % Number of archive samples for the Kalman proposal (default 100 or 300)
        p_k = 0.3;                      % The probability of using the Kalman proposal distribution (default 0.3)

        xmin = [-3, 0.05, -4, 0,   0.75];	% Lower bounds of the parameters
        xmax = [1,  1.30, 0,  0.5, 0.95];	% Upper bounds of the parameters
        range = [xmin' xmax'];              % Range of the parameters

        Obs = g_w_subset;       % The measurements
        sd = 0.35*g_w_subset;	% The standard deviation of measurement errors (set to [] if unknown)

        Z  = dream_kzs(N,T,Nx,Ny,Obs,sd,range,p_k,t1,t2,Ne);
        fid_x = fopen('x.bin'); x_kzs = fread(fid_x,[Nx inf],'double'); fclose(fid_x); delete x.bin y.bin p.bin

        delete DREAM_KZS.mat  % The intermediate results saved when running dream_kzs

        chain_kzs = x_kzs';
        x_kzs =  permute(reshape(chain_kzs',[Nx,N,T]),[3,1,2]);

        save(DREAM_results_file)
        
        %% Rename Output file (see "forwardmodel.m")
        DREAM_Output_file = ['Output_file_for_', Species_clust_subset, '.txt'];
        movefile(Output_file, DREAM_Output_file)
        
    end
    
    disp(['Completed DREAM KZS for species #', num2str(i), ' of ' num2str(N_Species_unique), ': ', Species_clust_subset])
    
end
