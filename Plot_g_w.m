function [] = Plot_g_w(RMSE_best, alpha_hat_L_best, gamma_L_best, ...
                       K_ox_max_best, a_L_0_best, RWC_T_L_TLP_best, ...
                       N_Species_unique, i, Species_subset, g_w_subset)

% best parameters
ind_best = 1;
RMSE = RMSE_best(ind_best);
alpha_hat_L = alpha_hat_L_best(ind_best); %log10-scaled
gamma_L = gamma_L_best(ind_best);
K_ox_max = K_ox_max_best(ind_best); %log10-scaled
a_L_0 = a_L_0_best(ind_best);
RWC_T_L_TLP = RWC_T_L_TLP_best(ind_best);

% predict stomatal conductance
x = [alpha_hat_L, gamma_L, K_ox_max, a_L_0, RWC_T_L_TLP];
[output_subset] = Predict_Stomata(x);
g_w_predict = output_subset.g_w;

% correlation coefficient and significance
r = corrcoef(g_w_subset, g_w_predict);
try
    mdl = fitlm(g_w_subset, g_w_predict);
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
catch
    stars = '';
end

% colors
color = [102, 102, 255]/255;

% figure
N_tile = 2*ceil(N_Species_unique/2);

fig_name = 'Observed_vs_Predicted_g_w';
if i == 1
    % create figure
    figure
    tiledlayout(N_tile/2, 2)
else
    % open figure
    openfig(fig_name);
end

% limits and ticks of axes
g_w_max = max(g_w_subset);
g_w_max = 0.1*ceil(g_w_max/0.1);
if g_w_max <= 0.5
    g_w_ticks = 0:0.1:g_w_max;
else
    g_w_ticks = 0:0.2:(0.2*floor(g_w_max/0.2));
end

% plot
nexttile(i)
hold on
plot([0, g_w_max], [0, g_w_max], 'k--', 'LineWidth', 1)
plot(g_w_subset, g_w_predict, 'o', 'Color', color, 'MarkerFaceColor', color, 'MarkerSize', 4)
hold off
xlim([0, g_w_max])
ylim([0, g_w_max])
xticks(g_w_ticks)
yticks(g_w_ticks)
xlabel('Obs. {\itg_w} [mol\cdotm^{-2}\cdots^{-1}]')
ylabel('Pred. {\itg_w}')
ax = gca;
ax.FontSize = 6;
ax.XLabel.FontSize = 8;
ax.YLabel.FontSize = 8;
ax.Title.FontSize = 7;

% title and subtitle
TITLE = Species_subset; 
SUBTITLE = ['{\itr}^2 = ', num2str(r(1,2)^2, '%.2f'), stars, ', RMSE = ', num2str(RMSE, '%.3f'), ' mol\cdotm^{-2}\cdots^{-1}'];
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
    rel_alphab_y = 0.94;
    rel_alphab_x = 0.04;
    for j = 1:N_Species_unique
        nexttile(j)
        LETTER = ['(', char(96+j), ')'];
        axis_max = max(xlim);
        text(0 + rel_alphab_x*(axis_max - 0), 0 + rel_alphab_y*(axis_max - 0), ...
             LETTER, 'fontsize', 10, 'fontweight', 'bold', 'BackgroundColor', 'w', 'fontsize', 7, 'VerticalAlignment', 'top')
    end
    
    % print figure
    print(gcf, '-djpeg', '-r600', [fig_name, '.jpg'], '-painters', '-noui' )
end

end

