function [k_soil_xylem_max_25, P50, Q10_k_soil_xylem] = ...
         Plot_and_Fit_hydraulic_parameters(psi_L_subset, psi_soil_subset, E_subset, T_L_subset, ...
                                           N_Species_unique, i, Species_subset, ...
                                           varargin)

%% Algorithm to fit 'k_soil_xylem_max_25' and 'P50'
% (1) E is corrected to 25C (i.e., E25C) by the temperature-depedence of hydraulic conductivity using a Q10 formulation
% that is, E25C is the E predicted for psi_L and psi_soil if the temperature were 25C
% (2) Curve fitting is performed using Matlab's 'fit' function using weighted non-lineat least-squares method to match within-bin mean E25C and predicted E25C using the within-bin mean psi_L and psi_soil as dependent variables
% where starting points for 'k_soil_xylem_max_25' and 'P50' were estimated by weighted least-squares estimates from a linear regression between psi_L and log-transformed point estimates of hydraulic conductance
% where weights were inversely related to 1 plus the number of similar points
% where similarity is was determined by sharing a bivariate psi_L and psi_soil bin
% where bivariate psi_L and psi_soil binning was determined by Matlab's 'histcounts2' function using Freedman-Diaconis rule as the binning method

%% Default settings
Create_Plot = 1;

%% Check ''varargin''
n_varargin = length(varargin);
n_varargin_name_and_value = floor(n_varargin/2);
if 2*n_varargin_name_and_value ~= n_varargin
    error('ERROR: varargin inputs should have an even total number of inputs: each name must has a value!')
end

for j = 1:n_varargin_name_and_value
   
    switch varargin{1+2*(j-1)}
        case 'Create_Plot'
            Create_Plot = varargin{2*j};
            if isnumeric(Create_Plot)
                if (Create_Plot ~=0) && (Create_Plot ~= 1)
                    error('ERROR: ''Create_Plot'' must be a numeric value set to either 0 or 1!')
                end
            else
                error('ERROR: ''Create_Plot'' must be a numeric value set to either 0 or 1!')
            end
        otherwise
            if isstring(varargin{1+2*(j-1)}) || ischar(varargin{1+2*(j-1)})
                error(['ERROR: unsupported varargin name: ''', varargin{1+2*(j-1)}, '''', newline, 'Acceptable varargin names include ''Create_Plot''.'])
            else
                error('ERROR: odd-numbered varargin inputs must be strings or characters!')
            end
    end
    
end

% correct transpiration by temperature-dependence of hydraulic condcutance
Q10_k_soil_xylem = 1.5;
k_soil_xylem_T_effect = Q10_k_soil_xylem.^((T_L_subset-25)/10);
E_T_corrected = E_subset./k_soil_xylem_T_effect;

% remove nan's
is_not_nan = (~isnan(E_T_corrected)) .* (~isnan(psi_L_subset)) .* (~isnan(psi_soil_subset));
E_T_corrected = E_T_corrected(is_not_nan == 1);
psi_L_subset = psi_L_subset(is_not_nan == 1);
psi_soil_subset = psi_soil_subset(is_not_nan == 1);
N_data = sum(is_not_nan);

% bin data by psi_L and psi_soil -- first determine bins
[N_bin, ~, ~, ind_bin_psi_L, ind_bin_psi_soil] = histcounts2(psi_L_subset, psi_soil_subset, 'BinMethod', 'fd'); % Freedman-Diaconis rule for binning is less sensitive to outliers in the data, and might be more suitable for data with heavy-tailed distributions.

% weights
W = nan(N_data, 1);
for j = 1:N_data
   W(j) = 1/N_bin(ind_bin_psi_L(j), ind_bin_psi_soil(j));
end

% point-estimates of hydraulic conductance
k_PE = E_T_corrected./(psi_soil_subset - psi_L_subset);

% initial guess for parameters
lin_mdl = fitlm(psi_L_subset, log(k_PE), 'Weights', W);
k_max_PE = exp(lin_mdl.Coefficients.Estimate(1));
P50_PE = log(0.5)/lin_mdl.Coefficients.Estimate(2);

% fit parameters
x0 = [k_max_PE, P50_PE];
mdl = fittype('a*b/log(0.5)*(0.5.^(x1/b) - 0.5.^(x2/b))', 'independent', {'x1', 'x2'});
fitobject = fit([psi_soil_subset, psi_L_subset], E_T_corrected, mdl, 'Start', x0, 'Weights', W);
p = coeffvalues(fitobject);
k_soil_xylem_max_25 = p(1);
P50 = p(2);

if Create_Plot == 1

    % figure
    N_tile = 2*ceil(N_Species_unique/2);

    fig_name = 'Hydraulic_Parameters';
    if i == 1
        % create figure
        figure
        tiledlayout(N_tile/2, 2)
    else
        % open figure
        openfig(fig_name);
    end

    dpsi_soil = 0.5;
    psi_soil_min = min(psi_soil_subset);
    psi_soil_min = dpsi_soil*floor(psi_soil_min/dpsi_soil);

    % colors
    N_colors_orig = 24;
    colors = [102, 102, 255;...
              124, 203, 161; ...
              240, 116, 110; ...
              253, 222, 156; ...
              002, 144, 153; ...
              220, 057, 120; ...
              006, 082, 117]/255;
    colors_1 = colors(1,:); %user-specified
    colors_2 = colors(6,:); %user-specified
    colors_3 = colors(4,:); %user-specified
    N_colors1 = ceil(N_colors_orig/2); %user-specified
    N_colors2 = floor(N_colors_orig/2); %user-specified
    colors_exp1 = [1, 1, 1]; %user-specified
    colors_exp2 = [1, 1, 1]; %user-specified
    colors_map1 = zeros(N_colors1, 3);
    colors_map2 = zeros(N_colors2, 3);
    for j = 1:3
        colors_map1(:,j) = colors_1(j) + (colors_2(j) - colors_1(j)) * linspace(0,1,N_colors1)'.^colors_exp1(j);
        colors_map2(:,j) = colors_2(j) + (colors_3(j) - colors_2(j)) * linspace(0,1,N_colors2)'.^colors_exp2(j);
    end
    colors_map = [colors_map1; colors_map2];
    color_grey = 0.70*[1, 1, 1];
    psi_soil_colors = linspace(0, -4, N_colors_orig);

    % plot
    nexttile(i)
    hold on
    psi_L = linspace(0, -4, 1e3);
    psi_soil_test = [0, -0.25, -0.5, -1, -2, -3];
    psi_soil_test = psi_soil_test(psi_soil_test > min(psi_soil_subset));
    for psi_soil = psi_soil_test
        [~, ind_colors] = min((psi_soil_colors - psi_soil).^2);
        E = k_soil_xylem_max_25*P50/log(0.5)*(0.5^(psi_soil/P50) - 0.5.^(psi_L(psi_L <= psi_soil)/P50));
        plot(-psi_L(psi_L <= psi_soil), 1e3*E, 'linewidth', 3, 'color', colors_map(ind_colors, :))
    end
    scatter(-psi_L_subset, 1e3*E_T_corrected, 14, -psi_soil_subset, 'filled')
    hold off
    caxis([0, 4])
    colormap(colors_map)
    xlim([0, 4.5])
    xticks(0:1:4)

    xlabel('-{\it\psi_{L,}}_X [MPa]')
    ylabel('{\itE}_{25^\circC} [mmol\cdotm^{-2}\cdots^{-1}]')

    ax = gca;
    ax.FontSize = 6;
    ax.XLabel.FontSize = 8;
    ax.YLabel.FontSize = 8;
    ax.Title.FontSize = 7;

    % title and subtitle
    TITLE = Species_subset; 
    SUBTITLE = ['{\itk_{soil-xylem,max}}_{25^\circC} = ', num2str(1e3*k_soil_xylem_max_25, '%.1f'), ' mmol\cdotm^{-2}\cdots^{-2}\cdotMPa^{-1}', newline, ...
                'P_{50} = ', num2str(P50, '%.2f'), ' MPa'];
    title(TITLE)
    subtitle(SUBTITLE)

    % save figure
    savefig(fig_name)

    if i < N_Species_unique
        % close figure
        close(gcf)
    elseif i == N_Species_unique
        % change figure dimensions
        set(gcf, 'position', [1500, -60, 400, 900])

        % add letters
        rel_alphab_y = 0.96;
        rel_alphab_x = 0.04;
        for j = 1:N_Species_unique
            nexttile(j)
            xlim(xlim)
            ylim(ylim)
            LETTER = ['(', char(96+j), ')'];
            x_axis_range = range(xlim);
            x_axis_min = min(xlim);
            y_axis_range = range(ylim);
            y_axis_min = min(ylim);
            text(rel_alphab_x*x_axis_range + x_axis_min, rel_alphab_y*y_axis_range + y_axis_min, ...
                 LETTER, 'fontsize', 10, 'fontweight', 'bold', 'BackgroundColor', 'w', 'fontsize', 7, 'VerticalAlignment', 'top')
        end

        % add colorbar
        if (N_Species_unique/2) ~= floor(N_Species_unique/2)
            nexttile(N_Species_unique+1)
            set(gca, 'XColor',  'none', 'YColor', 'none', 'Color', 'none')
            c = colorbar('location', 'layout');
            ylabel(c, '-{\it\psi_{soil}} [MPa]', 'fontsize', 8)
            caxis([0, 4])
            colormap(colors_map)
            ax = gca;
            ax.FontSize = 6;
            ax.XLabel.FontSize = 8;
            ax.YLabel.FontSize = 8;
            ax.Title.FontSize = 7;
        end

        % print figure
        print(gcf, '-djpeg', '-r600', [fig_name, '.jpg'], '-painters', '-noui' )
    end

end

end

