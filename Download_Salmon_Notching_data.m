function [Var] = Download_Salmon_Notching_data(varargin)

%% Check varargin
[Var] = Check_varargin_for_download(varargin);

%% Check for past data .mat file
Mat_data_save_file = 'Saved_Salmon_Notching_data.mat';

files = struct2cell(dir);
files = files(1,:);
is_Mat_data_save_file = cell2mat(cellfun(@(x) strcmp(x, Mat_data_save_file), files, 'UniformOutput', 0));

if any(is_Mat_data_save_file)
    
    load(Mat_data_save_file)
    
else
    
    home = pwd;
    
    folder = 'C:\Users\potka002\Desktop\Research\Growth Optimizing Stomata\Test_GOH\Salmon 2020\';

    cd(folder)

    % opts
    opts = spreadsheetImportOptions("NumVariables", 15);

    % Specify sheet and range
    opts.Sheet = "Notching Experiment";
    opts.DataRange = "A2:O149";

    % Specify column names and types
    opts.VariableNames = ["Exp", "Species", "Time", "Time_min", "A", "P", "E", "P_Ci", "Ci", "gs", "osmo", "WP", "Tleaf", "VPD", "Note"];
    opts.VariableTypes = ["categorical", "categorical", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "string"];

    % Specify variable properties
    opts = setvaropts(opts, "Note", "WhitespaceRule", "preserve");
    opts = setvaropts(opts, ["Exp", "Species", "Note"], "EmptyFieldRule", "auto");

    % Import the data
    Exp_data = readtable([folder, 'Zenodo.xlsx'], opts, "UseExcel", false);
    clear opts

    cd(home)

    % Data arrays
    Exp_data = table2cell(Exp_data);
    Exp = Exp_data(:,1);
    Exp = cellfun(@(x) char(x), Exp, 'UniformOutput', 0);
    Species = Exp_data(:,2);
    Species = cellfun(@(x) char(x), Species, 'UniformOutput', 0);
    A_n = 1e-6 * cell2mat(Exp_data(:,5));
    E = 1e-3 * cell2mat(Exp_data(:,7));
    c_i = 1e-6 * cell2mat(Exp_data(:,9));
    g_s = 1e-3 * cell2mat(Exp_data(:,10));
    Osmol = cell2mat(Exp_data(:,11)); %[mmol kg-1]
    psi_L = 1e-1 * cell2mat(Exp_data(:,12)); %[MPa]
    T_L = cell2mat(Exp_data(:,13)); 
    VPD_L = 1e-1 * cell2mat(Exp_data(:,13)); %[kPa]
    N_data = length(Species);
    psi_soil = zeros(N_data, 1); %assumed for Notching experiment in Salmon et al. (2020)
    
    % Change species names
    Species_names = {'AS', 'Aspen'; ...
                     'BI', 'Birch'; ...
                     'PI', 'Pine'};
    [N_species, ~] = size(Species_names);
    for i = 1:N_species
        is_Species_i = cell2mat(cellfun(@(x) strcmp(x, Species_names{i,1}), Species, 'UniformOutput', 0));
        Species(is_Species_i == 1) = Species_names(i,2);
    end
    Species_clust = Species; %edited below

    % cuticular conductance -- based on Manzoni et al. (2011; Functional Ecology)
    Species_unique = unique(Species);
    g_w_cut = nan(N_data, 1);
    for i = 1:N_species
        is_Species_i = cell2mat(cellfun(@(x) strcmp(x, Species_unique{i}), Species, 'UniformOutput', 0));
        g_w_cut(is_Species_i == 1) = 0.9 * min(g_s(is_Species_i == 1));
    end

    %% Analysis
    % physical constants
    w = 1e-6; %conversion factor from pascal to Megapascal [MPa Pa-1]
    R = 8.314; %universal gas constant [J mol-1 K-1]
    rho_w = 997; %density of water [kg m-3]
    P_atm = 101.325; %[KPa]

    % photosynthetic parameters
    c_a = 400e-6; %[mol mol-1]
    o_i = 210 * 1e-3; %standard atmospheric partial pressure of oxygen [mol mol-1]
    R25_Vcmax25_ratio = 0.015; %from Collatz et al. (1991)

    % correct for cuticular conductance, ''g_w_cut''
    g_w = g_s - g_w_cut;
    g_c = g_w/1.6;
    E = E .* g_w./g_s;
    if any(g_w_cut > 0)
        c_i = c_a - A_n./g_c;
        c_i(c_i < 0) = nan;
    end

    % Marginal carbon profit of water (MCP)
    T_L_K = T_L + 273.15; %[K]
    Gamma_star = 1e-6 * 42.75*exp(37830*(T_L-25)/298.15/R./T_L_K); %[mol mol-1]
    K_c = 1e-6 * 404.9*exp(79430*(T_L-25)/298.15/R./T_L_K); %[mol mol-1]
    K_o = 1e-3 * 278.4*exp(36380*(T_L-25)/298.15/R./T_L_K); %[mol mol-1]
    K_m = K_c.*(1 + o_i./K_o); %[mol mol-1]
    Vcmax_Vcmax25_ratio = exp(65330*(T_L-25)/298.15/R./T_L_K);
    Rd_Rd25_ratio = exp(46390*(T_L-25)/298.15/R./T_L_K);
    Vcmax = A_n./((c_i - Gamma_star)./(c_i + K_m) - Rd_Rd25_ratio.*R25_Vcmax25_ratio./Vcmax_Vcmax25_ratio);
    Rd = Rd_Rd25_ratio.*R25_Vcmax25_ratio./Vcmax_Vcmax25_ratio.*Vcmax;
    Vcmax25 = Vcmax./Vcmax_Vcmax25_ratio;
    check_Vcmax25 = ones(N_data, 1);
    check_Vcmax25(Vcmax25 < 1e-6) = 0;
    check_Vcmax25(Vcmax25 > 200e-6) = 0;
    Vcmax(check_Vcmax25 == 0) = nan;
    k = Vcmax.*(Gamma_star + K_m)./(c_i + K_m).^2;
    k(check_Vcmax25 == 0) = nan;
    WUE = A_n./E;
    lambda = 1.6*g_c./g_w.*WUE.*k./(k + g_c);

    % osmotic potential from osmometer
    pi_L_OSM = -w*rho_w.*Osmol*R.*T_L_K;
    
    % treatment
    Trt = cell(N_data, 1);
    Trt(:) = {'Notch'};
    
    % c_a and P_atm
    c_a = c_a*ones(N_data, 1);
    P_atm = P_atm*ones(N_data, 1);
    
    % I previously tried to cluster data, but it was inneffective, so now all cluster identifiers are 1
    Species_clust = cellfun(@(x) [x, '_1'], Species_clust, 'UniformOutput', 0);
    
    % remove nan's and inf's
    ignore_flag = 'IGNORE';
    pi_L_OSM_25C = pi_L_OSM*298.15./T_L_K;
    is_not_inf_nor_nan = (abs(psi_L) < inf) .* (abs(pi_L_OSM_25C) < inf) .* ~isnan(psi_L) .* ~isnan(pi_L_OSM_25C);
    Species_clust(is_not_inf_nor_nan == 0) = {ignore_flag};
    
    %% Save data as .mat
    save(Mat_data_save_file, 'T_L', 'A_n', 'c_i', 'c_a', 'g_w', 'g_w_cut', 'g_c', 'E', ...
         'VPD_L', 'P_atm', 'Gamma_star', 'K_c', 'K_o', 'K_m', 'Vcmax', ...
         'Rd', 'lambda', 'psi_L', 'psi_soil', 'pi_L_OSM', 'Species', 'Species_clust', 'Trt', 'ignore_flag');

end

%% Store Outputs
if isempty(Var)
    Var.T_L = T_L;
    Var.A_n = A_n;
    Var.c_i = c_i;
    Var.c_a = c_a; 
    Var.g_w = g_w;
    Var.g_w_cut = g_w_cut;
    Var.g_c = g_c;
    Var.E = E;
    Var.VPD_L = VPD_L; 
    Var.P_atm = P_atm; 
    Var.Gamma_star = Gamma_star;
    Var.K_c = K_c;
    Var.K_o = K_o;
    Var.K_m = K_m;
    Var.Vcmax = Vcmax;
    Var.Rd = Rd;
    Var.lambda = lambda;
    Var.psi_L = psi_L;
    Var.psi_soil = psi_soil;
    Var.pi_L_OSM = pi_L_OSM;
    Var.Species = Species; 
    Var.Species_clust = Species_clust;
    Var.Trt = Trt;
else
    Var.T_L = [Var.T_L; T_L];
    Var.A_n = [Var.A_n; A_n];
    Var.c_i = [Var.c_i; c_i];
    Var.c_a = [Var.c_a; c_a]; 
    Var.g_w = [Var.g_w; g_w];
    Var.g_w_cut = [Var.g_w_cut; g_w_cut];
    Var.g_c = [Var.g_c; g_c];
    Var.E = [Var.E; E];
    Var.VPD_L = [Var.VPD_L; VPD_L]; 
    Var.P_atm = [Var.P_atm; P_atm]; 
    Var.Gamma_star = [Var.Gamma_star; Gamma_star];
    Var.K_c = [Var.K_c; K_c];
    Var.K_o = [Var.K_o; K_o];
    Var.K_m = [Var.K_m; K_m];
    Var.Vcmax = [Var.Vcmax; Vcmax];
    Var.Rd = [Var.Rd; Rd];
    Var.lambda = [Var.lambda; lambda];
    Var.psi_L = [Var.psi_L; psi_L];
    Var.psi_soil = [Var.psi_soil; psi_soil];
    Var.pi_L_OSM = [Var.pi_L_OSM; pi_L_OSM];
    Var.Species = [Var.Species; Species]; 
    Var.Species_clust = [Var.Species_clust; Species_clust];
    Var.Trt = [Var.Trt; Trt];
end
Var.ignore_flag = ignore_flag;

end

