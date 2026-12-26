run('cmda_fig_style.m');

%数据定义
tol_list = [1e-5, 3e-6, 1e-6, 3e-7, 1e-7];
n_tol = length(tol_list);

% 每组数据格式：[总步数, 全程最大近心点相对误差(%)]
data_pgs = [
    424038,    0.0023603712;
    578962,    0.0001674546;
    820904,    0.0000043969;
    1226470,   0.0000150781;
    1768953,   0.0000070649
];

data_std = [
    434642,    0.0061791370;
    598685,    0.007582368;
    854573,    0.0000771603;
    1276622,   0.000044097;
    1841246,   0.000053367
];

data_ode45 = [
    841132,    0.3082185960;
    861960,    0.0528906717;
    890196,    0.0106701963;
    933312,    0.0019688131;
    987436,    0.005179381
];

data_ode113 = [
    256528,    0.6189272378;
    256912,    0.1471582545;
    263824,    0.0758221963;
    274365,    0.0339472247;
    284996,    0.0147067199
];

datasets = {data_pgs, data_std, data_ode45, data_ode113};
all_points = cell2mat(datasets);

integrator_names = {'PGS-LTE (This work)', 'Standard Hermite', 'ode45', 'ode113'};
labels = [repmat(integrator_names(1), n_tol, 1);
          repmat(integrator_names(2), n_tol, 1);
          repmat(integrator_names(3), n_tol, 1);
          repmat(integrator_names(4), n_tol, 1)];
tol_all = repmat(tol_list(:), 4, 1);

colors = {
    [0.85, 0.33, 0.10], ...   % PGS-LTE
    [0.47, 0.67, 0.19], ...   % Standard Hermite
    [0.00, 0.00, 0.00], ...   % ode45
    [0.00, 0.45, 0.74]        % ode113
};
lineStyles = {'-.', ':', '-', '--'};
markers = {'d', 's', 'o', '^'};

pareto_front = find_pareto(all_points);

fprintf('\n========== 帕累托前沿点完整详情 ==========\n');
fprintf('%-22s %-12s %-14s %-14s\n', 'Integrator', 'RelTol', 'Steps', 'Error (%)');
fprintf('--------------------------------------------------------\n');
for i = 1:size(pareto_front,1)
    pt = pareto_front(i,:);
    idx = find(abs(all_points(:,1)-pt(1)) < 1e-6 & abs(all_points(:,2)-pt(2)) < 1e-12, 1);
    if ~isempty(idx)
        fprintf('%-22s %-12.1e %14.0f %14.6e\n', ...
            labels{idx}, tol_all(idx), all_points(idx,1), all_points(idx,2));
    end
end
fprintf('========================================================\n\n');

fig = figure('Units', 'centimeters', 'Position', [5, 5, 17.4, 9.0]);
ax = axes;
hold on;
if SHOW_GRID, grid(ax, 'on'); end

hLines = gobjects(1, 4);
for j = 1:4
    hLines(j) = plot(datasets{j}(:,1), datasets{j}(:,2), ...
        [lineStyles{j}, markers{j}], ...
        'Color', colors{j}, ...
        'MarkerFaceColor', colors{j}, ...
        'MarkerSize', 6, ...
        'LineWidth', 1.2, ...
        'DisplayName', integrator_names{j});
end

hPareto = plot(pareto_front(:,1), pareto_front(:,2), ...
    'k--', 'LineWidth', 2.2, 'DisplayName', 'Pareto front');
uistack(hPareto, 'top');

default_idx = 3;
plot(data_pgs(default_idx,1), data_pgs(default_idx,2), ...
    'ko', 'MarkerSize', 11, 'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', 'k', 'LineWidth', 1.5, 'HandleVisibility', 'off');
text(data_pgs(default_idx,1)*1.12, data_pgs(default_idx,2)*1.8, ...
    'Default tolerance', 'Color', [0.3,0.3,0.3], 'FontSize', 8, ...
    'BackgroundColor','w', 'Margin',1);

text(0.03, 0.03, 'Better performance $\leftarrow$', ...
    'Units', 'normalized', 'Color', [0.2,0.2,0.2], 'FontSize', 8);

set(ax, 'XScale', 'log', 'YScale', 'log');
xlabel('Total integration steps');
ylabel('Maximum pericentre relative error ($\%$)');
xlim([2e5, 2.2e6]);
ylim([1e-6, 1]);
xticks([2e5, 5e5, 1e6, 2e6]);
yticks([1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1]);

lg = legend([hLines, hPareto], [integrator_names, {'Pareto front'}], ...
    'Orientation', 'horizontal', 'Box', 'off', ...
    'Location', 'northoutside');

drawnow;
FIG_NO = 5;
exportgraphics(fig, sprintf('Fig%d.pdf', FIG_NO), 'ContentType', 'vector');
% exportgraphics(fig, sprintf('Fig%d.png', FIG_NO), 'ContentType', 'image', 'Resolution', 600);
fprintf('容差扫描帕累托前沿图绘制完成！已导出矢量PDF。\n');

% 局部函数必须位于脚本文件末（函数体与原代码逐字一致）
function pareto = find_pareto(points)
    n = size(points,1);
    isPareto = true(n,1);
    for i = 1:n
        for j = 1:n
            if i ~= j
                if points(j,1) <= points(i,1) && points(j,2) <= points(i,2) && ...
                   (points(j,1) < points(i,1) || points(j,2) < points(i,2))
                    isPareto(i) = false;
                    break;
                end
            end
        end
    end
    pareto = sortrows(points(isPareto,:), 1);
end