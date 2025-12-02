function [Var] = Download_Hochberg_data(varargin)

%% Check varargin
[Var] = Check_varargin_for_download(varargin);

%% Check for past data .mat file
Mat_data_save_file = 'Saved_Hochberg_data.mat';

files = struct2cell(dir);
files = files(1,:);
is_Mat_data_save_file = cell2mat(cellfun(@(x) strcmp(x, Mat_data_save_file), files, 'UniformOutput', 0));

if any(is_Mat_data_save_file)
    
    load(Mat_data_save_file)
    
else
    
    % ignore flag 
    ignore_flag = 'IGNORE';
    
    % home
    home = pwd;
    
    folder = 'C:\Users\potka002\Desktop\Research\Growth Optimizing Stomata\Test_GOH\Hochberg data\';
    primary_file = '2020.2021.dataset.csv';
    gas_ex_files = {'ciras data 2020.csv'; ...
                    'ciras.data.2021.csv'};

    cd(folder)
    
    %% Data from physiological measurements
    % opts
    opts = delimitedTextImportOptions("NumVariables", 16);

    % Specify range and delimiter
    opts.DataLines = [3, Inf];
    opts.Delimiter = ",";

    % Specify column names and types
    opts.VariableNames = ["season", "lys", "Timestamp", "A", "gs", "Date", "Time", "mass_mg", "disc", "change", "osmolytes", "LWP", "label", "treat", "SC", "Starch"];
    opts.VariableTypes = ["double", "double", "datetime", "double", "double", "datetime", "categorical", "string", "string", "string", "string", "double", "categorical", "categorical", "double", "double"];

    % Specify file level properties
    opts.ExtraColumnsRule = "ignore";
    opts.EmptyLineRule = "read";

    % Specify variable properties
    opts = setvaropts(opts, ["mass_mg", "disc", "change", "osmolytes"], "WhitespaceRule", "preserve");
    opts = setvaropts(opts, ["Time", "mass_mg", "disc", "change", "osmolytes", "label", "treat"], "EmptyFieldRule", "auto");
    opts = setvaropts(opts, "Timestamp", "InputFormat", "yyyy-MM-dd HH:mm");

    % Import the data
    Exp_data = readtable([folder, primary_file], opts);
    clear opts

    % remove nan's
    Exp_data = table2cell(Exp_data);
    is_not_nan = cell2mat(cellfun(@(x) ~isnan(x), Exp_data(:,1), 'UniformOutput', 0));
    [N_rows, ~] = size(Exp_data);
    rows_not_nan = is_not_nan .* (1:N_rows)';
    rows_not_nan(rows_not_nan == 0) = [];
    Exp_data = Exp_data(rows_not_nan, :);

    % Data arrays
    Year = cell2mat(Exp_data(:,1));
    lys = cell2mat(Exp_data(:,2));
    A_n_orig = cell2mat(Exp_data(:,4)) * 1e-6; %[mol m-2 s-1]
    g_s_orig = cell2mat(Exp_data(:,5)) * 1e-3; %[mol m-2 s-1]
    Date = Exp_data(:,6);
    Date = cat(1, Date{:});
    Day = day(Date);
    Month = month(Date);
    Time = Exp_data(:,7);
    Time = cellstr(cat(1, Time{:}));
    is_Time_4_char = cell2mat(cellfun(@(x) (length(x) == 4), Time, 'UniformOutput', 0));
    Time(is_Time_4_char == 1) = cellfun(@(x) ['0', x], Time(is_Time_4_char == 1), 'UniformOutput', 0);
    Hour = cell2mat(cellfun(@(x) str2double(x(1:2)), Time, 'UniformOutput', 0));
    Min = cell2mat(cellfun(@(x) str2double(x(end-1:end)), Time, 'UniformOutput', 0));
    Osmol = Exp_data(:,11); %[mmol kg-1]
    is_no_text = cell2mat(cellfun(@(x) strcmp(x, ''), Osmol, 'UniformOutput', 0));
    Osmol(is_no_text == 1) = {'0'};
    Osmol = cell2mat(cellfun(@(x) str2double(x), Osmol, 'UniformOutput', 0)) * 1e-3; %[mol kg-1]
    Osmol(Osmol == 0) = nan;
    psi_L = cell2mat(Exp_data(:,12)) * 1e-1; %[MPa]
    Night_or_Day = Exp_data(:,13);
    Night_or_Day = cellstr(cat(1, Night_or_Day{:}));
    Nighttime = cell2mat(cellfun(@(x) strcmp(x, 'Night'), Night_or_Day, 'UniformOutput', 0));
    Daytime = ~Nighttime;
    Trt = Exp_data(:,14);
    Trt = cellstr(cat(1, Trt{:}));
    Cntrl = cell2mat(cellfun(@(x) strcmp(x, 'Control'), Trt, 'UniformOutput', 0));
    Drght = cell2mat(cellfun(@(x) strcmp(x, 'Drought'), Trt, 'UniformOutput', 0));
    Trt(Cntrl + Drght == 0) = {ignore_flag};
    SC = cell2mat(Exp_data(:,15)); %soluble sugars [mg (g DW)-1]
    Starch = cell2mat(Exp_data(:,16)); %[mg (g DW)-1]

    N_data_phys = length(Year);
    Species = repmat({'Grape'}, N_data_phys, 1);
    Species_clust = Species; %edited below
    
    % soil water potential estimated as predawn water potential
    psi_soil = nan(N_data_phys, 1);
    is_Nighttime = (1 == Nighttime);
    for i = 1:N_data_phys
        
        is_Year = (Year(i) == Year);
        is_Month = (Month(i) == Month);
        is_Day = (Day(i) == Day);
        is_Date = is_Year .* is_Month .* is_Day;
        is_lys = (lys(i) == lys);
        is_Cntrl = (Cntrl(i) == Cntrl);
        is_Drght = (Drght(i) == Drght);
        is_Trt = is_Cntrl .* is_Drght;
        is_all = is_Date .* is_Trt .* is_lys .*is_Nighttime;
        
        if any(is_all)
            psi_soil(i) = mean(psi_L(is_all == 1));
        end
        
    end
    
    % missing data
    PARi = cell(N_data_phys, 1);
    T_a = cell(N_data_phys, 1);
    T_L = cell(N_data_phys, 1);
    P_atm = cell(N_data_phys, 1);
    g_s = cell(N_data_phys, 1);
    VPD = cell(N_data_phys, 1);
    A_n = cell(N_data_phys, 1);
    E = cell(N_data_phys, 1);
    r_bl = cell(N_data_phys, 1);
    g_w = cell(N_data_phys, 1);
    VPD_L = cell(N_data_phys, 1);
    N_reps = nan(N_data_phys, 1);


    %% Data from gas exchange files
    % opts
    opts = delimitedTextImportOptions("NumVariables", 39);

    % Specify range and delimiter
    opts.DataLines = [3, Inf];
    opts.Delimiter = ",";

    % Specify column names and types
    opts.VariableNames = ["RecType", "ExcelTime", "Comment", "CO2r", "CO2a", "CO2d", "H2Or", "H2Oa", "H2Od", "PARi", "PARe", "Red", "Green", "Blue", "White", "Tamb", "Tcuv", "Tleaf", "Aleaf", "Flow", "Patm", "RH", "Ci", "gs", "VPD", "A", "E", "WUE", "rb", "StomataR", "Tsensor", "Tcontrol", "Lcontrol", "PLC", "Status", "lys", "Time", "Date", "Treatment"];
    opts.VariableTypes = ["categorical", "datetime", "categorical", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "categorical", "categorical", "categorical", "categorical", "categorical", "double", "categorical", "datetime", "categorical"];

    % Specify file level properties
    opts.ExtraColumnsRule = "ignore";
    opts.EmptyLineRule = "read";

    % Specify variable properties
    opts = setvaropts(opts, ["RecType", "Comment", "Tsensor", "Tcontrol", "Lcontrol", "PLC", "Status", "Time", "Treatment"], "EmptyFieldRule", "auto");
    opts = setvaropts(opts, "ExcelTime", "InputFormat", "dd/MM/yyyy HH:mm");
    %opts = setvaropts(opts, "Date", "InputFormat", "dd/MM/yyyy");
    opts = setvaropts(opts, "lys", "TrimNonNumeric", true);
    opts = setvaropts(opts, "lys", "ThousandsSeparator", ",");

    % Import the data
    for i = 1:length(gas_ex_files)

        gas_ex_data = readtable([folder, gas_ex_files{i}], opts);
        gas_ex_data = table2cell(gas_ex_data);
        is_not_nan = cell2mat(cellfun(@(x) ~isnan(x), gas_ex_data(:,4), 'UniformOutput', 0));
        [N_rows, ~] = size(gas_ex_data);
        rows_not_nan = is_not_nan .* (1:N_rows)';
        rows_not_nan(rows_not_nan == 0) = [];
        gas_ex_data = gas_ex_data(rows_not_nan, :);

        % gas exchange-specific data
        PARi_GE = cell2mat(gas_ex_data(:,10));
        T_a_GE = cell2mat(gas_ex_data(:,16));
        T_L_GE = cell2mat(gas_ex_data(:,18));
        P_atm_GE = cell2mat(gas_ex_data(:,21)) * 1e-1; %[kPa]
        g_s_GE = cell2mat(gas_ex_data(:,24)) * 1e-3; %[mol m-2 s-1]
        VPD_GE = cell2mat(gas_ex_data(:,25)); %[kPa]
        A_n_GE = cell2mat(gas_ex_data(:,26)) * 1e-6; %[mol m-2 s-1]
        E_GE = cell2mat(gas_ex_data(:,27)) * 1e-3; %[mol m-2 s-1]
        r_bl_GE = cell2mat(gas_ex_data(:,29)); %[m2 s mol-1]
        g_w_GE = (g_s_GE.^-1 + r_bl_GE).^-1; % total vapor conductance [mol m-2 s-1]
        VPD_L_GE = E_GE./g_s_GE.*P_atm_GE; %[kPa]
        lys_GE = cell2mat(gas_ex_data(:,36));
        Time_GE = gas_ex_data(:,37);
        Time_GE = cellstr(cat(1, Time_GE{:}));
        is_Time_GE_4_char = cell2mat(cellfun(@(x) (length(x) == 4), Time_GE, 'UniformOutput', 0));
        Time_GE(is_Time_GE_4_char == 1) = cellfun(@(x) ['0', x], Time_GE(is_Time_GE_4_char == 1), 'UniformOutput', 0);
        Hour_GE = cell2mat(cellfun(@(x) str2double(x(1:2)), Time_GE, 'UniformOutput', 0));
        Min_GE = cell2mat(cellfun(@(x) str2double(x(end-1:end)), Time_GE, 'UniformOutput', 0));
        Date_GE = gas_ex_data(:,38);
        Date_GE = cat(1, Date_GE{:});
        Year_GE = year(Date_GE);
        Month_GE = month(Date_GE);
        Day_GE = day(Date_GE);
        Treat_GE = gas_ex_data(:,39);
        Treat_GE = cellstr(cat(1, Treat_GE{:}));
        Cntrl_GE = cell2mat(cellfun(@(x) strcmp(x, 'Control'), Treat_GE, 'UniformOutput', 0));
        Drght_GE = cell2mat(cellfun(@(x) strcmp(x, 'Deficit irrigation'), Treat_GE, 'UniformOutput', 0));

        % Fill in missing data
        for j = 1:N_data_phys

            is_Year = (Year(j) == Year_GE);
            is_Month = (Month(j) == Month_GE);
            is_Day = (Day(j) == Day_GE);
            is_Date = is_Year .* is_Month .* is_Day;
            is_Min = (Min(j) == Min_GE);
            is_Hour = (Hour(j) == Hour_GE);
            is_Time = is_Hour .* is_Min;
            is_lys = (lys(j) == lys_GE);
            if any(Cntrl_GE) && any(Drght_GE)
                is_Cntrl = (Cntrl(j) == Cntrl_GE);
                is_Drght = (Drght(j) == Drght_GE);
                is_Trt = is_Cntrl .* is_Drght;
            else
                is_Trt = 1;
            end
            is_all = is_Date .* is_Time .* is_Trt .* is_lys;

            if any(is_all)

                ind = find(is_all);

                N_reps(j) = sum(is_all);
                PARi{j} = PARi_GE(ind);
                T_a{j} = T_a_GE(ind);
                T_L{j} = T_L_GE(ind);
                P_atm{j} = P_atm_GE(ind);
                g_s{j} = g_s_GE(ind);
                VPD{j} = VPD_GE(ind);
                A_n{j} = A_n_GE(ind);
                E{j} = E_GE(ind);
                r_bl{j} = r_bl_GE(ind);
                g_w{j} = g_w_GE(ind);
                VPD_L{j} = VPD_L_GE(ind);

            end

        end


    end
    clear opts

    cd(home)
    
    % number of data points within each cell
    N_per_cell = cellfun(@(x) length(x), PARi, 'UniformOutput', 0);
    
    % convert cell to matrix for cells from physiological measurements -- unused matrices were not converted 
    Species = cellfun(@(x, y) repmat({x}, y, 1), Species, N_per_cell, 'UniformOutput', 0);
    Species = vertcat(Species{:});
    Nighttime = cellfun(@(x, y) repmat(x, y, 1), num2cell(Nighttime), N_per_cell, 'UniformOutput', 0);
    Nighttime = cell2mat(Nighttime);
    Daytime = cellfun(@(x, y) repmat(x, y, 1), num2cell(Daytime), N_per_cell, 'UniformOutput', 0);
    Daytime = cell2mat(Daytime);
    Trt = cellfun(@(x, y) repmat({x}, y, 1), Trt, N_per_cell, 'UniformOutput', 0);
    Trt = vertcat(Trt{:});
    Osmol = cellfun(@(x, y) repmat(x, y, 1), num2cell(Osmol), N_per_cell, 'UniformOutput', 0);
    Osmol = cell2mat(Osmol);
    psi_L = cellfun(@(x, y) repmat(x, y, 1), num2cell(psi_L), N_per_cell, 'UniformOutput', 0);
    psi_L = cell2mat(psi_L);
    psi_soil = cellfun(@(x, y) repmat(x, y, 1), num2cell(psi_soil), N_per_cell, 'UniformOutput', 0);
    psi_soil = cell2mat(psi_soil);
    
    Species_clust = Species; %edited below
    
    % convert cell to matrix from gas exchange measurements
    PARi = cell2mat(PARi);
    T_a = cell2mat(T_a);
    T_L = cell2mat(T_L);
    P_atm = cell2mat(P_atm);
    g_s = cell2mat(g_s);
    VPD = cell2mat(VPD);
    A_n = cell2mat(A_n);
    E = cell2mat(E);
    r_bl = cell2mat(r_bl);
    g_w = cell2mat(g_w);
    VPD_L = cell2mat(VPD_L);

    %% Analysis
    % cuticular conductance to water
    Species_unique = unique(Species);
    N_species = length(Species_unique);
    N_data_GE = length(PARi);
    g_w_cut = nan(N_data_GE, 1);
    for i = 1:N_species
        
        is_Species_i = cell2mat(cellfun(@(x) strcmp(x, Species_unique{i}), Species, 'UniformOutput', 0));
        g_s_i = g_s(is_Species_i == 1);
        g_w_cut_i = 0.9 * min(g_s_i);
        g_w_cut(is_Species_i == 1) = g_w_cut_i;
        
    end
    
    % correct for cuticular conductance, ''g_w_cut''
    g_w = g_s - g_w_cut;
    g_c = g_w/1.6;
    E = max(0, E.*g_w./g_s);
    
    % physical constants
    w = 1e-6; %conversion factor from pascal to Megapascal [MPa Pa-1]
    R = 8.314; %universal gas constant [J mol-1 K-1]
    rho_w = 997; %density of water [kg m-3]
    P_atm = 101.325; %[KPa]

    % photosynthetic parameters
    c_a = 400e-6; %[mol mol-1]
    o_i = 210 * 1e-3; %standard atmospheric partial pressure of oxygen [mol mol-1]
    R25_Vcmax25_ratio = 0.015; %from Collatz et al. (1991)
    
    % internal leaf CO2 concentration
    c_i = c_a - A_n./g_c;
    c_i(c_i < 0) = nan;
    c_i(c_i/c_a > 1) = nan;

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
    check_Vcmax25 = ones(N_data_GE, 1);
    check_Vcmax25(Vcmax25 < 1e-6) = 0;
    check_Vcmax25(Vcmax25 > 200e-6) = 0;
    Vcmax(check_Vcmax25 == 0) = nan;
    k = Vcmax.*(Gamma_star + K_m)./(c_i + K_m).^2;
    k(check_Vcmax25 == 0) = nan;
    WUE = A_n./E;
    lambda = 1.6*g_c./g_w.*WUE.*k./(k + g_c);
    
    % criteria for considering data
    PARi_min = 900; %[mumol m-2 s-1]
    
    % consider only daytime values with PARi > PARi_min
    is_cnsdr = (PARi > PARi_min) .* Daytime;
    g_w(~is_cnsdr) = nan;
    A_n(~is_cnsdr) = nan;
    lambda(~is_cnsdr) = nan;
    
    % osmotic potential from osmometer
    pi_L_OSM = -w*rho_w.*Osmol*R.*T_L_K;
    
    % c_a and P_atm
    c_a = c_a*ones(N_data_GE, 1);
    P_atm = P_atm*ones(N_data_GE, 1);
    
    % I previously tried to cluster data, but it was inneffective, so now all cluster identifiers are 1
    Species_clust = cellfun(@(x) [x, '_1'], Species_clust, 'UniformOutput', 0);
    
    % remove nan's and inf's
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

