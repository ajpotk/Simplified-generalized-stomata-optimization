function [] = Plot_hist_and_covar(alpha_hat_L_best, gamma_L_best, sigma_L_best, K_ox_max_best, ...
                                  a_L_0_best, RWC_T_L_TLP_best, N_Species_unique, ...
                                  i, N_best, xmin, xmax, Nx, Species_clust_subset)

%% Density plots of ''N_best'' best parameters and determine most frequently found parameters
N_bins = 20;
color = [102, 102, 255]/255;
axis_label = {'$$ \mathrm{log_{10}} ( \hat{\alpha}_L ) $$'; ...
              '$$ \gamma_L $$';
              '$$ \mathrm{log_{10}} ( K_{ \mathrm{OX} ,max} ) $$'; ...
              '$$ a_{L,0} $$'; ...
              '$$ \mathrm{RWC}^T_{L, \mathrm{TLP}} $$'};

results = [alpha_hat_L_best, gamma_L_best, K_ox_max_best, a_L_0_best, RWC_T_L_TLP_best];

%% First plot of covariation and correlation among best parameters
figure
tiledlayout(Nx, Nx, 'TileSpacing', 'tight')
% plot histograms on-diagonal
for j = 1:Nx

   xbins = xmin(j) + (xmax(j) - xmin(j))*(0:N_bins)/N_bins;

   nexttile(j+(j-1)*Nx)
   hold on
   h = histogram(results(:,j), 'BinEdges', xbins, 'EdgeColor', 'w', 'FaceColor', color, 'FaceAlpha', 1, 'LineWidth', 1);
   hold off
   ylim([0, max(h.Values)])
   xlim([xmin(j), xmax(j)])
   set(gca, 'layer', 'top')
   
end

% plot covariation of best parameter estimates off-diagonal
for j = 1:Nx
   for k = 1:Nx
       if j < k
           
           % significance and correlation for best data -- weighted by CDF of values
           % % % [ksd_j, ~] = ksdensity(results(:,j), results(:,j));
           % % % [ksd_k, ~] = ksdensity(results(:,k), results(:,k));
           % % % W = ksd_j.*ksd_k;
           W = ksdensity([results(:,j), results(:,k)], [results(:,j), results(:,k)]); %empirical estimate of bivariate CDF
           mdl = fitlm(results(:,j), results(:,k), 'Weights', W);
           p = coefTest(mdl);
           if p < 1e-3
               stars = '***';
           elseif p < 1e-2
               stars = '**';
           elseif p < 5e-2
               stars = '*';
           else
               stars = '';
           end
           r = corrcoef(results(:,j), results(:,k));

           nexttile(j+(k-1)*Nx)
           Plot_density(results(:,j), results(:,k), 10, 10, 'xlim', [xmin(j), xmax(j)], 'ylim', [xmin(k), xmax(k)], 'color', color, 'linewidth', 0.5)
           
           title(['{\color[rgb]{', num2str(color), '}{ {\itr} = ', num2str(r(1,2), 2), stars, '}}'], 'FontSize', 8)

           ylim([xmin(k), xmax(k)])
           xlim([xmin(j), xmax(j)])

       end
   end
end

% edit axes and ticks
for j = 1:Nx
   for k = 1:Nx
       if j <= k
           
           xtick_mod = 1;
           while 1
               if all([xmin(j), xmax(j)] >= 0)
                   dxtick = xtick_mod * 10^floor(log10(xmax(j)));
                   xtick = unique([xmin(j), fliplr(xmax(j):-dxtick:xmin(j))]);
                   xtick(xtick < xmin(j)) = [];
               elseif all([xmin(j), xmax(j)] <= 0)
                   dxtick = xtick_mod * 10^floor(log10(-xmin(j)));
                   xtick = unique([xmin(j):dxtick:xmax(j), xmax(j)]);
                   xtick(xtick > xmax(j)) = [];
               else 
                   dxtick = xtick_mod * 10^floor(log10(max([xmax(j), -xmin(j)])));
                   xtick = unique([xmin(j):dxtick:xmax(j), xmax(j)]);
                   xtick(xtick > xmax(j)) = [];
               end
               if length(xtick) <= 5
                  break 
               end
               xtick_mod = 2*xtick_mod;
           end
           
           ytick_mod = 1;
           while 1
               if all([xmin(k), xmax(k)] >= 0)
                   dytick = ytick_mod * 10^floor(log10(xmax(k)));
                   ytick = unique([xmin(k), fliplr(xmax(k):-dytick:xmin(k))]);
                   ytick(ytick < xmin(k)) = [];
               elseif all([xmin(k), xmax(k)] <= 0)
                   dytick = ytick_mod * 10^floor(log10(-xmin(k)));
                   ytick = unique([xmin(k):dytick:xmax(k), xmax(k)]);
                   ytick(ytick > xmax(k)) = [];
               else
                   ytick = ytick_mod * 10^floor(log10(max([xmax(k), -xmin(k)])));
                   ytick = unique([xmin(k):ytick:xmax(k), xmax(k)]);
                   ytick(ytick > xmax(k)) = [];
               end
               if length(ytick) <= 5
                   break
               end
               ytick_mod = 2*ytick_mod;
           end
           
           nexttile(j+(k-1)*Nx)
           box off

           if (j == 1) && (k > 1)
               ylabel(axis_label{k}, 'Interpreter', 'Latex', 'Fontsize', 8)
           end

           if k == Nx
               xlabel(axis_label{j}, 'Interpreter', 'Latex', 'Fontsize', 8)
           end

           if j == k
               % remove 'tick' for histograms
              set(gca, 'ytick', '') 
           elseif (j < k) && (j > 1)
               % remove 'yticklabels' for covariation plots 
               set(gca, 'yticklabel', '')
           else
               set(gca, 'ytick', ytick)
           end
           
           set(gca, 'xtick', xtick)
           
           if k < Nx
               % remove 'xticklabels'
               set(gca, 'xticklabel', '')
           end

       end
   end
end

set(gcf, 'Position', [1300, -60, 1000, 600])

% % % print(gcf, '-djpeg', '-r900', [Species_clust_subset, '_Fig_Hist_Covar_for_', num2str(N_best), '_best.jpg'], '-painters', '-noui' )
close(gcf)

%% Secondary plot of RWC_S_L_TLP among the best parameters
RWC_S_L_TLP_best = (RWC_T_L_TLP_best - a_L_0_best)./(1 - a_L_0_best);

RWC_S_L_TLP_best_min = min(RWC_S_L_TLP_best);
RWC_S_L_TLP_best_min = 0.05*floor(RWC_S_L_TLP_best_min/0.05);
RWC_S_L_TLP_best_max = max(RWC_S_L_TLP_best);
RWC_S_L_TLP_best_max = 0.05*ceil(RWC_S_L_TLP_best_max/0.05);
xbins = RWC_S_L_TLP_best_min + (RWC_S_L_TLP_best_max - RWC_S_L_TLP_best_min)*(0:N_bins)/N_bins;

% figure
N_tile = 2*ceil(N_Species_unique/2);

fig_name = 'Fig_RWC_S_L_TLP';
if i == 1
    % create figure
    figure
    tiledlayout(N_tile/2, 2)
else
    % open figure
    openfig(fig_name);
end

nexttile(i)
hold on
h = histogram(RWC_S_L_TLP_best, 'BinEdges', xbins, 'EdgeColor', 'w', 'FaceColor', color, 'FaceAlpha', 1, 'LineWidth', 1);
hold off
xlim([RWC_S_L_TLP_best_min RWC_S_L_TLP_best_max])
ylim([0, max(h.Values)])
set(gca, 'layer', 'top')
set(gca, 'ytick', '') 
xlabel('$$ \mathrm{RWC}^S_{L, \mathrm{TLP}} $$', 'Interpreter', 'Latex', 'Fontsize', 12)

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
        LETTER = ['(', char(96+j), ')'];
        x_axis_range = range(xlim);
        x_axis_min = min(xlim);
        y_axis_range = range(ylim);
        y_axis_min = min(ylim);
        text(0 + rel_alphab_x*x_axis_range + x_axis_min, 0 + rel_alphab_y*y_axis_range + y_axis_min, ...
             LETTER, 'fontsize', 10, 'fontweight', 'bold', 'BackgroundColor', 'w', 'fontsize', 7, 'VerticalAlignment', 'top')
    end
    
    % print figure
    % % % print(gcf, '-djpeg', '-r600', [fig_name, '.jpg'], '-painters', '-noui' )
    
end


%% Tertiary plot of sigma_L among the best parameters
sigma_L_best_min = min(sigma_L_best);
sigma_L_best_min = 0.05*floor(sigma_L_best_min/0.05);
sigma_L_best_max = max(sigma_L_best);
sigma_L_best_max = 0.05*ceil(sigma_L_best_max/0.05);
xbins = sigma_L_best_min + (sigma_L_best_max - sigma_L_best_min)*(0:N_bins)/N_bins;

% figure
N_tile = 2*ceil(N_Species_unique/2);

fig_name = 'Fig_sigma_L';
if i == 1
    % create figure
    figure
    tiledlayout(N_tile/2, 2)
else
    % open figure
    openfig(fig_name);
end

nexttile(i)
hold on
h = histogram(sigma_L_best, 'BinEdges', xbins, 'EdgeColor', 'w', 'FaceColor', color, 'FaceAlpha', 1, 'LineWidth', 1);
hold off
xlim([sigma_L_best_min sigma_L_best_max])
ylim([0, max(h.Values)])
set(gca, 'layer', 'top')
set(gca, 'ytick', '') 
xlabel('$$ \sigma_L $$', 'Interpreter', 'Latex', 'Fontsize', 12)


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
        LETTER = ['(', char(96+j), ')'];
        x_axis_range = range(xlim);
        x_axis_min = min(xlim);
        y_axis_range = range(ylim);
        y_axis_min = min(ylim);
        text(0 + rel_alphab_x*x_axis_range + x_axis_min, 0 + rel_alphab_y*y_axis_range + y_axis_min, ...
             LETTER, 'fontsize', 10, 'fontweight', 'bold', 'BackgroundColor', 'w', 'fontsize', 7, 'VerticalAlignment', 'top')
    end
    
    % print figure
    % % % print(gcf, '-djpeg', '-r600', [fig_name, '.jpg'], '-painters', '-noui' )
    
end

%% Quaternary plot of Kernel smoothing function of sigma_L among the best parameters
% colors
colors = [[102, 102, 255;...
          124, 203, 161; ...
          240, 116, 110; ...
          253, 222, 156; ...
          002, 144, 153; ...
          220, 057, 120; ...
          006, 082, 117]/255; ...
          0.9, 0.7, 0.1; ...
          0.7, 0.7, 0.7];
colors = colors([6; 1; 8; 2; 5],:); %user-specified

[f, xi] = ksdensity(sigma_L_best);

Species_clust_subset_opts = {'Aspen'; 'Birch'; 'Grape'; 'Pine'; 'Spruce'};
ind_opts = find(cell2mat(cellfun(@(x) contains(Species_clust_subset, x), Species_clust_subset_opts, 'UniformOutput', 0)));
switch ind_opts
    case 1
        Species_clust_subset = '{\itPopulus tremula}';
    case 2
        Species_clust_subset = '{\itBetula pendula}';
	case 3
        Species_clust_subset = '{\itVitis vinifera}';
	case 4
        Species_clust_subset = '{\itPinus sylvestris}';
	case 5
        Species_clust_subset = '{\itPicea abies}';
end

fig_name = 'Fig_ksdensity_sigma_L';
if i == 1
    % create figure
    figure
else
    % open figure
    openfig(fig_name);
end

hold on
plot(xi, f/max(f), 'LineWidth', 2, 'color', colors(i,:), 'DisplayName', Species_clust_subset)
hold off
xlim([0, 1])
ylim([0, 1])
set(gca, 'layer', 'top')
set(gca, 'ytick', '') 
xlabel('$$ \sigma_L $$', 'Interpreter', 'Latex', 'Fontsize', 12)

% save figure
savefig(fig_name)

if i < N_Species_unique
    
    % close figure
    close(gcf)
    
else
    
    legend('Location', 'NW')
    
    % print figure
    print(gcf, '-djpeg', '-r600', [fig_name, '.jpg'], '-painters', '-noui' )
    
end

end

