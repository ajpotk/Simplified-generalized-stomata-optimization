function [] = Plot_Nonstomatal_Limitations(alpha_hat_L_best, gamma_L_best, K_ox_max_best, ...
                                           a_L_0_best, RWC_T_L_TLP_best, N_Species_unique, ...
                                           i, Species_subset, psi_L_subset, Vcmax_subset, T_L_subset)

N_plot = 1e2;
ind_plot = 1:N_plot;

N_data = length(psi_L_subset);
pi_ox = nan(N_data, N_plot);
psi_ox = nan(N_data, N_plot);
for j = 1:N_plot
    
    disp(['Plot Nonstomatal Limitations: ', num2str(j), ' out of ', num2str(N_plot)])
    
    % parameters
    alpha_hat_L = alpha_hat_L_best(ind_plot(j)); %log10-scaled
    gamma_L = gamma_L_best(ind_plot(j));
    K_ox_max = K_ox_max_best(ind_plot(j)); %log10-scaled
    a_L_0 = a_L_0_best(ind_plot(j));
    RWC_T_L_TLP = RWC_T_L_TLP_best(ind_plot(j));
    
    % predict osmotic potential at full hydration and outside-xylem total water potential
    x = [alpha_hat_L, gamma_L, K_ox_max, a_L_0, RWC_T_L_TLP];
    [output_subset] = Predict_Stomata(x);
    pi_ox(:,j) = output_subset.pi_ox;
    psi_ox(:,j) = output_subset.psi_ox;
    
end
pi_ox_median = median(pi_ox, 2, 'omitnan');
pi_ox_lb = prctile(pi_ox, 5, 2);
pi_ox_ub = prctile(pi_ox, 95, 2);
psi_ox_median = median(psi_ox, 2, 'omitnan');
psi_ox_lb = prctile(psi_ox, 5, 2);
psi_ox_ub = prctile(psi_ox, 95, 2);

% temperature correct Vcmax
R = 8.314; %universal gas constant [J mol-1 K-1]
T_L_K = T_L_subset + 273.15; %[K]
Vcmax_Vcmax25_ratio = exp(65330*(T_L_subset-25)/298.15/R./T_L_K);
Vcmax25 = Vcmax_subset./Vcmax_Vcmax25_ratio;
Vcmax25 = Vcmax25*1e6; % change units from [mol m-2 s-1] to [mumol m-2 s-1]

% regression for leaf xylem water potential
tbl_1 = table(-psi_L_subset(psi_ox_median > -inf), Vcmax25(psi_ox_median > -inf)); % excluded points with -inf psi_L_ox so that estimates of r2 and p would be comparable
mdl_1 = fitlm(tbl_1);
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

% regression for outside-xylem leaf water potential
tbl_2 = table(-psi_ox_median(psi_ox_median > -inf), Vcmax25(psi_ox_median > -inf));
mdl_2 = fitlm(tbl_2);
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

% regression for leaf osmotic potential
tbl_3 = table(-pi_ox_median(psi_ox_median > -inf), Vcmax25(psi_ox_median > -inf)); % excluded points with -inf psi_L_ox so that estimates of r2 and p would be comparable
mdl_3 = fitlm(tbl_3);
p_3 = coefTest(mdl_3);
if p_3 < 1e-3
   stars_3 = '***';
elseif p_3 < 1e-2
   stars_3 = '**';
elseif p_3 < 5e-2
   stars_3 = '*';
else
   stars_3 = '';
end
r2_3 = mdl_3.Rsquared.Ordinary;

% colors
color_1 = [102, 102, 255]/255;
color_2 = [220, 057, 120]/255;
color_3 = [002, 144, 153]/255;

% figure
N_tile = 2*ceil(N_Species_unique/2);

fig_name = 'Nonstomatal_Limitations';
if i == 1
    % create figure
    figure
    tiledlayout(N_tile/2, 2)
else
    % open figure
    openfig(fig_name);
end

% limits and ticks of axes
x_min = min([min(-psi_L_subset), min(-psi_ox_ub(psi_ox_ub > -inf)), min(-pi_ox_ub(pi_ox_ub > -inf))]);
x_min = 1*floor(x_min/1);
x_max = max([max(-psi_L_subset), max(-psi_ox_lb(psi_ox_lb > -inf)), max(-pi_ox_ub(pi_ox_lb > -inf))]);
x_max = 1*ceil(x_max/1);
x_ticks = x_min:1:x_max;
% % % y_min = min(-pi_ox_0_ub);
% % % y_min = 1*floor(y_min/1);
% % % y_max = max(-pi_ox_0_lb);
% % % y_max = 1*ceil(y_max/1);
% % % y_ticks = y_min:1:y_max;

% plot
nexttile(i)
hold on
if p_1 < 5e-2
    x_plot = linspace(x_min, x_max, 1e2);
    y_plot = predict(mdl_1, x_plot');
    plot(x_plot, y_plot, '--', 'Color', color_1, 'LineWidth', 1)
end
if p_2 < 5e-2
    x_plot = linspace(x_min, x_max, 1e2);
    y_plot = predict(mdl_2, x_plot');
    plot(x_plot, y_plot, '--', 'Color', color_2, 'LineWidth', 1)
end
if p_3 < 5e-2
    x_plot = linspace(x_min, x_max, 1e2);
    y_plot = predict(mdl_3, x_plot');
    plot(x_plot, y_plot, '--', 'Color', color_3, 'LineWidth', 1)
end
errorbar(-psi_ox_median, Vcmax25, zeros(N_data, 1), zeros(N_data, 1), (-psi_ox_median + psi_ox_ub), (-psi_ox_lb + psi_ox_median), 'LineStyle', 'none', 'Color', 'k')
errorbar(-pi_ox_median, Vcmax25, zeros(N_data, 1), zeros(N_data, 1), (-pi_ox_median + pi_ox_ub), (-pi_ox_lb + pi_ox_median), 'LineStyle', 'none', 'Color', 'k')
plot(-psi_L_subset, Vcmax25, 'o', 'Color', color_1, 'MarkerFaceColor', color_1, 'MarkerSize', 2)
plot(-psi_ox_median, Vcmax25, 'o', 'Color', color_2, 'MarkerFaceColor', color_2, 'MarkerSize', 2)
plot(-pi_ox_median, Vcmax25, 'o', 'Color', color_3, 'MarkerFaceColor', color_3, 'MarkerSize', 2)
hold off
xlim([x_min, x_max])
% % % ylim([y_min, y_max])
xticks(x_ticks)
% % % yticks(y_ticks)
xlabel(['{\color[rgb]{', num2str(color_1), '}{Obs. -{\it\psi_L}_{,X}}}, {\color[rgb]{', num2str(color_2), '}{Pred. -{\it\psi_L}_{,OX}}},' newline, ...
        'and {\color[rgb]{', num2str(color_3), '}{Pred. -{\it\pi_L}_{,OX}}} [MPa]'])
ylabel(['{\itV_{c,max}}_{,25^\circC}', newline, '[\mumol\cdotm^{-2}\cdots^{-1}]'])
ax = gca;
ax.FontSize = 4;
ax.XLabel.FontSize = 6;
ax.YLabel.FontSize = 6;
ax.Title.FontSize = 5;

% title and subtitle
TITLE = Species_subset; 
SUBTITLE = ['{\color[rgb]{', num2str(color_1), '}{{\it\psi_L}_{,X}: Adjusted {\itr}^2 = ', num2str(r2_1, '%.2f'), ', p = ', num2str(p_1, '%.4f'), stars_1, '}}', newline, ...
            '{\color[rgb]{', num2str(color_2), '}{{\it\psi_L}_{,OX}: Adjusted {\itr}^2 = ', num2str(r2_2, '%.2f'), ', p = ', num2str(p_2, '%.4f'), stars_2, '}}', newline, ...
            '{\color[rgb]{', num2str(color_3), '}{{\it\pi_L}_{,OX}: Adjusted {\itr}^2 = ', num2str(r2_3, '%.2f'), ', p = ', num2str(p_3, '%.4f'), stars_3, '}}'];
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

