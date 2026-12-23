run('cmda_fig_style.m');

% 颜色与样式
color_first = [0.85, 0.33, 0.10];   % 首圈误差：橙红
color_max   = [0.00, 0.45, 0.74];   % 全程最大误差：深蓝
lineStyles  = {'-.', '-'};
markers     = {'d', 's'};
legend_names = {'First-orbit pericentre error', 'Maximum pericentre error'};

%加载标定数据，严格按指定基准切片
load('adaptive_calibration_results.mat');
k_grid = s2_grid.k;
A_grid = s2_grid.A_apo;
err_first_mat = s2_grid.err_first;
err_max_mat = s2_grid.err_max;

% ===== 严格按要求切片 =====
idx_A_fixed = find(abs(A_grid - 0.18) < 1e-10, 1);
k_values = k_grid;
err_first_a = err_first_mat(:, idx_A_fixed);
err_max_a   = err_max_mat(:, idx_A_fixed);

idx_k_fixed = find(abs(k_grid - 3.9) < 1e-10, 1);
apo_values = A_grid;
err_first_b = err_first_mat(idx_k_fixed, :);
err_max_b   = err_max_mat(idx_k_fixed, :);

%创建画布：2×2 网格，第 4 格放共享图例，避免竖排过高
fig = figure('Units', 'centimeters', 'Position', [2, 2, 17.4, 11.0]);
t = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% 图 (a): 相对论压缩强度敏感性分析（固定 A_apo=0.18）
nexttile;
ax1_a = gca;
hold(ax1_a, 'on');
if SHOW_GRID, grid(ax1_a, 'on'); end

yyaxis left;
set(ax1_a, 'YScale', 'log');
plot(ax1_a, k_values, err_first_a, [lineStyles{1}, markers{1}], ...
    'Color', color_first, 'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', color_first);
ylabel(ax1_a, 'First-orbit error ($\%$)');
ylim(ax1_a, [5e-11, 5e-8]);
yticks(ax1_a, [1e-10, 1e-9, 1e-8, 5e-8]);
ax1_a.YColor = color_first;

yyaxis right;
set(ax1_a, 'YScale', 'log');
plot(ax1_a, k_values, err_max_a, [lineStyles{2}, markers{2}], ...
    'Color', color_max, 'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', color_max);
ylabel(ax1_a, 'Maximum error ($\%$)');
ylim(ax1_a, [1e-6, 1e-4]);
yticks(ax1_a, [1e-6, 3e-6, 1e-5, 3e-5, 1e-4]);
ax1_a.YTickLabel = {'$10^{-6}$', '$3\times10^{-6}$', '$10^{-5}$', '$3\times10^{-5}$', '$10^{-4}$'};
ax1_a.YColor = color_max;

xlabel(ax1_a, 'Compression strength coefficient $k_{\mathrm{rel}}$');
xlim(ax1_a, [3.3, 4.3]);
xticks(ax1_a, 3.4:0.2:4.2);
yLim_a = ylim(ax1_a);

k_default = 3.9;
plot(ax1_a, [k_default, k_default], yLim_a, 'k--', 'LineWidth', 1.0, 'HandleVisibility', 'off');
text(ax1_a, 0.62, 0.90, '$k_{\mathrm{rel}}=3.9$ (default)', ...
    'Units','normalized', 'HorizontalAlignment','center', ...
    'Color',[0.2,0.2,0.2], 'FontSize',8, 'BackgroundColor','w','Margin',1);
text(ax1_a, 0.02, 0.92, '(a)', 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 9);

% 图 (b): 远心点放大系数敏感性分析（固定 k=3.9）
nexttile;
ax1_b = gca;
hold(ax1_b, 'on');
if SHOW_GRID, grid(ax1_b, 'on'); end

yyaxis left;
set(ax1_b, 'YScale', 'log');
plot(ax1_b, apo_values, err_first_b, [lineStyles{1}, markers{1}], ...
    'Color', color_first, 'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', color_first);
ylabel(ax1_b, 'First-orbit error ($\%$)');
ylim(ax1_b, [5e-11, 1e-7]);
yticks(ax1_b, [1e-10, 1e-9, 1e-8, 1e-7]);
ax1_b.YColor = color_first;

yyaxis right;
set(ax1_b, 'YScale', 'log');
plot(ax1_b, apo_values, err_max_b, [lineStyles{2}, markers{2}], ...
    'Color', color_max, 'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', color_max);
ylabel(ax1_b, 'Maximum error ($\%$)');
ylim(ax1_b, [2e-6, 1e-4]);
yticks(ax1_b, [3e-6, 1e-5, 3e-5, 1e-4]);
ax1_b.YTickLabel = {'$3\times10^{-6}$', '$1\times10^{-5}$', '$3\times10^{-5}$', '$1\times10^{-4}$'};
ax1_b.YColor = color_max;

xlabel(ax1_b, 'Apocentre amplification coefficient $A_{\mathrm{apo}}$');
xlim(ax1_b, [0.135, 0.225]);
xticks(ax1_b, 0.14:0.02:0.22);
yLim_b = ylim(ax1_b);

A_default = 0.18;
plot(ax1_b, [A_default, A_default], yLim_b, 'k--', 'LineWidth', 1.0, 'HandleVisibility', 'off');
text(ax1_b, 0.95, 0.9, '$A_{\mathrm{apo}}=0.18$ (default)', ...
    'Units','normalized', ...
    'HorizontalAlignment','right', ...
    'Color',[0.2,0.2,0.2], ...
    'FontSize',8, ...
    'BackgroundColor','w', ...
    'Margin',1);
text(ax1_b, 0.02, 0.92, '(b)', 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 9);

% 图 (c): 容差扫描敏感性分析
nexttile;
ax1_c = gca;
hold(ax1_c, 'on');
if SHOW_GRID, grid(ax1_c, 'on'); end

tol_list = [1e-5, 3e-6, 1e-6, 3e-7, 1e-7];
err_first_c = [
    2.364785838e-5, ...
    1.69615513e-7, ...
    6.7421e-11, ...
    1.4449559e-8, ...
    6.350753e-9
];
err_max_c = [
    2.3603712e-3, ...
    1.674546e-4, ...
    4.3969e-6, ...
    1.50781e-5, ...
    7.0649e-6
];

yyaxis left;
set(ax1_c, 'XScale', 'log', 'YScale', 'log');
plot(ax1_c, tol_list, err_first_c, [lineStyles{1}, markers{1}], ...
    'Color', color_first, 'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', color_first);
ylabel(ax1_c, 'First-orbit error ($\%$)');
ylim(ax1_c, [1e-11, 1e-4]);
yticks(ax1_c, [1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5,1e-4]);
ax1_c.YColor = color_first;

yyaxis right;
set(ax1_c, 'XScale', 'log', 'YScale', 'log');
plot(ax1_c, tol_list, err_max_c, [lineStyles{2}, markers{2}], ...
    'Color', color_max, 'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', color_max);
ylabel(ax1_c, 'Maximum error ($\%$)');
ylim(ax1_c, [1e-6, 1e-2]);
yticks(ax1_c, [1e-6, 1e-5, 1e-4, 1e-3, 1e-2]);
ax1_c.YTickLabel = {'$10^{-6}$', '$10^{-5}$', '$10^{-4}$', '$10^{-3}$','$10^{-2}$'};
ax1_c.YColor = color_max;

xlabel(ax1_c, 'Relative tolerance $\mathrm{RelTol}$');
xlim(ax1_c, [8e-8, 1.5e-5]);
xticks(ax1_c, [1e-7, 3e-7, 1e-6, 3e-6, 1e-5]);
xticklabels(ax1_c, {'$10^{-7}$', '$3\times10^{-7}$', '$10^{-6}$', '$3\times10^{-6}$', '$10^{-5}$'});
yLim_c = ylim(ax1_c);
plot(ax1_c, [1e-6, 1e-6], yLim_c, 'k--', 'LineWidth', 1.0, 'HandleVisibility', 'off');
text(ax1_c, 0.35, 0.90, '$RelTol=10^{-6}$ (default)', ...
    'Units','normalized', 'HorizontalAlignment','center', ...
    'Color',[0.2,0.2,0.2], 'FontSize',8, 'BackgroundColor','w','Margin',1);
text(ax1_c, 0.02, 0.92, '(c)', 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 9);

%统一图例：放在空出来的第 4 格，不再占顶部高度
lg = legend(ax1_c, legend_names, 'Orientation', 'horizontal', 'Box', 'off');
lg.Layout.Tile = 4;

drawnow;
FIG_NO = 7;
exportgraphics(fig, sprintf('Fig%d.pdf', FIG_NO), 'ContentType', 'vector');
% exportgraphics(fig, sprintf('Fig%d.png', FIG_NO), 'ContentType', 'image', 'Resolution', 600);
fprintf('敏感性分析已绘制完成！(a)固定A=0.18变k，(b)固定k=3.9变A，(c)容差扫描。已导出矢量PDF。\n');