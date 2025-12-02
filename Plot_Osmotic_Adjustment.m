function [] = Plot_Osmotic_Adjustment(alpha_hat_L_best, gamma_L_best, K_ox_max_best, ...
                                      a_L_0_best, RWC_T_L_TLP_best, N_Species_unique, ...
                                      i, Species_subset, psi_L_subset, Trt_subset, ignore_flag)

N_best_plot = 1e2;
ind_plot = 1:N_best_plot;

N_data = length(psi_L_subset);
pi_ox_0_25C = nan(N_data, N_best_plot);
psi_ox = nan(N_data, N_best_plot);
for j = 1:N_best_plot
    
    disp(['Plot Osmotic Adjustment: ', num2str(j), ' out of ', num2str(N_best_plot)])
    
    % parameters
    alpha_hat_L = alpha_hat_L_best(ind_plot(j)); %log10-scaled
    gamma_L = gamma_L_best(ind_plot(j));
    K_ox_max = K_ox_max_best(ind_plot(j)); %log10-scaled
    a_L_0 = a_L_0_best(ind_plot(j));
    RWC_T_L_TLP = RWC_T_L_TLP_best(ind_plot(j));
    
    % predict osmotic potential at full hydration and outside-xylem total water potential
    x = [alpha_hat_L, gamma_L, K_ox_max, a_L_0, RWC_T_L_TLP];
    [output_subset] = Predict_Stomata(x);
    pi_ox_0_25C(:,j) = output_subset.pi_ox_0_25C;
    psi_ox(:,j) = output_subset.psi_ox;
    
end
pi_ox_0_25C_median = median(pi_ox_0_25C, 2, 'omitnan');
pi_ox_0_25C_lb = prctile(pi_ox_0_25C, 5, 2);
pi_ox_0_25C_ub = prctile(pi_ox_0_25C, 95, 2);
psi_ox_median = median(psi_ox, 2, 'omitnan');
psi_ox_lb = prctile(psi_ox, 5, 2);
psi_ox_ub = prctile(psi_ox, 95, 2);

% colors
color_1 = [102, 102, 255]/255;
color_2 = [220, 057, 120]/255;

% figure
N_tile = 2*ceil(N_Species_unique/2);

fig_name = 'Osmotic_Adjustment';
if i == 1
    % create figure
    figure
    tiledlayout(N_tile/2, 2)
else
    % open figure
    openfig(fig_name);
end

% remove 'ignored' data
is_ignore_Trt = cell2mat(cellfun(@(x) strcmp(x, ignore_flag), Trt_subset, 'UniformOutput', 0));
pi_ox_0_25C_median = pi_ox_0_25C_median(is_ignore_Trt == 0);
pi_ox_0_25C_lb = pi_ox_0_25C_lb(is_ignore_Trt == 0);
pi_ox_0_25C_ub = pi_ox_0_25C_ub(is_ignore_Trt == 0);
psi_ox_median = psi_ox_median(is_ignore_Trt == 0);
psi_ox_lb = psi_ox_lb(is_ignore_Trt == 0);
psi_ox_ub = psi_ox_ub(is_ignore_Trt == 0);
Trt_subset  = Trt_subset(is_ignore_Trt == 0);
psi_L_subset = psi_L_subset(is_ignore_Trt == 0);

% limits and ticks of axes
x_min = min(min(-psi_L_subset), min(-psi_ox_ub(psi_ox_ub > -inf)));
x_min = 1*floor(x_min/1);
x_max = max(max(-psi_L_subset), max(-psi_ox_lb(psi_ox_lb > -inf)));
x_max = 1*ceil(x_max/1);
x_ticks = x_min:1:x_max;
y_min = min(-pi_ox_0_25C_ub);
y_min = 1*floor(y_min/1);
y_max = max(-pi_ox_0_25C_lb);
y_max = 1*ceil(y_max/1);
y_ticks = y_min:1:y_max;

% regression for leaf xylem water potential as exonential function
x_1 = -psi_L_subset(psi_ox_median > -inf); %excluded points with -inf psi_L_ox so that estimates of r2 and p would be comparable
FE_1 = Trt_subset(psi_ox_median > -inf);
log_y_1 = log(-pi_ox_0_25C_median(psi_ox_median > -inf));
tbl_1 = table(x_1, FE_1, log_y_1); 
mdl_1 = fitlme(tbl_1, 'log_y_1~x_1+(1|FE_1)+(x_1-1|FE_1)');
p_1 = coefTest(mdl_1);
if p_1 < 1e-3
   stars_1 = '***';
elseif p_1 < 1e-2
   stars_1 = '**';
elseif p_1 < 5e-2
   stars_1 = '*';
else
   stars_1 = '';
end
r2_1 = mdl_1.Rsquared.Adjusted;

% regression for outside-xylem leaf water potential as exonential function
x_2 = -psi_ox_median(psi_ox_median > -inf); %excluded points with -inf psi_L_ox so that estimates of r2 and p would be comparable
FE_2 = Trt_subset(psi_ox_median > -inf);
log_y_2 = log(-pi_ox_0_25C_median(psi_ox_median > -inf));
tbl_2 = table(x_2, FE_2, log_y_2); 
mdl_2 = fitlme(tbl_2, 'log_y_2~x_2+(1|FE_2)+(x_2-1|FE_2)');
p_2 = coefTest(mdl_2);
if p_2 < 1e-3
   stars_2 = '***';
elseif p_2 < 1e-2
   stars_2 = '**';
elseif p_2 < 5e-2
   stars_2 = '*';
else
   stars_2 = '';
end
r2_2 = mdl_2.Rsquared.Ordinary;

% plot
Trt_subset_unique = unique(Trt_subset);
N_Trt_subset_unique = length(Trt_subset_unique);
line = {'-', '--'};
nexttile(i)
hold on
if p_1 < 5e-2
    N_plot = 1e2;
    x_1_plot = linspace(x_min, x_max, N_plot)';
    for j = 1:N_Trt_subset_unique
        FE_1_plot = repmat(Trt_subset_unique(j), N_plot, 1);
        tbl_1_plot = table(x_1_plot, FE_1_plot, 'VariableNames', {'x_1', 'FE_1'});
        y_plot = exp(predict(mdl_1, tbl_1_plot));
        plot(x_1_plot, y_plot, line{j}, 'Color', color_1, 'LineWidth', 1)
    end
end
if p_2 < 5e-2
    N_plot = 1e2;
    x_2_plot = linspace(x_min, x_max, N_plot)';
    for j = 1:N_Trt_subset_unique
        FE_2_plot = repmat(Trt_subset_unique(j), N_plot, 1);
        tbl_2_plot = table(x_2_plot, FE_2_plot, 'VariableNames', {'x_2', 'FE_2'});
        y_plot = exp(predict(mdl_2, tbl_2_plot));
        plot(x_2_plot, y_plot, line{j}, 'Color', color_2, 'LineWidth', 1)
    end
end
errorbar(-psi_L_subset, -pi_ox_0_25C_median, (-pi_ox_0_25C_median + pi_ox_0_25C_ub), (-pi_ox_0_25C_lb + pi_ox_0_25C_median), 'LineStyle', 'none', 'Color', 'k')
errorbar(-psi_ox_median, -pi_ox_0_25C_median, (-pi_ox_0_25C_median + pi_ox_0_25C_ub), (-pi_ox_0_25C_lb + pi_ox_0_25C_median), (-psi_ox_median + psi_ox_ub), (-psi_ox_lb + psi_ox_median), 'LineStyle', 'none', 'Color', 'k')
plot(-psi_L_subset, -pi_ox_0_25C_median, 'o', 'Color', color_1, 'MarkerFaceColor', color_1, 'MarkerSize', 2)
plot(-psi_ox_median, -pi_ox_0_25C_median, 'o', 'Color', color_2, 'MarkerFaceColor', color_2, 'MarkerSize', 2)
hold off
xlim([x_min, x_max])
ylim([y_min, y_max])
xticks(x_ticks)
yticks(y_ticks)
xlabel(['{\color[rgb]{', num2str(color_1), '}{Obs. -{\it\psi_L}_{,X}}} and {\color[rgb]{', num2str(color_2), '}{Pred. -{\it\psi_L}_{,OX}}} [MPa]'])
ylabel('Pred. -{\it\pi_{L}}_{,0,25^\circC} [MPa]')
ax = gca;
ax.FontSize = 4;
ax.XLabel.FontSize = 6;
ax.YLabel.FontSize = 6;
ax.Title.FontSize = 5;

% title and subtitle
TITLE = Species_subset; 
SUBTITLE = ['{\color[rgb]{', num2str(color_1), '}{{\it\psi_L}_{,X}: Adjusted {\itr}^2 = ', num2str(r2_1, '%.2f'), ', p = ', num2str(p_1, '%.4f'), stars_1, '}}', newline, ...
            '{\color[rgb]{', num2str(color_2), '}{{\it\psi_L}_{,OX}: Adjusted {\itr}^2 = ', num2str(r2_2, '%.2f'), ', p = ', num2str(p_2, '%.4f'), stars_2, '}}'];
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
        LETTER = ['(', char(96+j), ')'];
        x_axis_range = range(xlim);
        x_axis_min = min(xlim);
        y_axis_range = range(ylim);
        y_axis_min = min(ylim);
        text(0 + rel_alphab_x*x_axis_range + x_axis_min, 0 + rel_alphab_y*y_axis_range + y_axis_min, ...
             LETTER, 'fontsize', 10, 'fontweight', 'bold', 'BackgroundColor', 'w', 'fontsize', 7, 'VerticalAlignment', 'top')
    end
    
    % print figure
    print(gcf, '-djpeg', '-r600', [fig_name, '.jpg'], '-painters', '-noui' )
    
end

end

