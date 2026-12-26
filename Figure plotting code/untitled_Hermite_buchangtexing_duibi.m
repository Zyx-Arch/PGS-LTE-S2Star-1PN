run('cmda_fig_style.m');

colors = {
    [0.25, 0.55, 0.12], ...      % Standard Hermite: 绿
    [0.85, 0.33, 0.10], ...      % PGS-LTE: 橙红
    [0.40, 0.40, 0.40]           % Normalised radius: 灰
};
lineStyles = {':', '-.', '-'};
markers    = {'s', 'd', 'o'};
integrator_names = {'Standard Hermite', 'PGS-LTE', 'Normalised radius'};

file_imp = 's2_improve_stepdata.mat';
file_std = 's2_standard_stepdata.mat';
if exist(file_imp, 'file') && exist(file_std, 'file')
    try
        load(file_imp, 's2_data');
        t_imp = s2_data.t;
        h_imp = s2_data.h;
        r_imp = s2_data.r;
        f_imp = s2_data.f;
        load(file_std, 's2_data');
        t_std = s2_data.t;
        h_std = s2_data.h;
        r_std = s2_data.r;
        f_std = s2_data.f;
        fprintf('数据加载成功！\n');
        data_loaded = true;
    catch ME
        fprintf('数据加载失败: %s\n', ME.message);
        data_loaded = false;
    end
else
    fprintf('数据文件不存在，请检查文件名与路径！\n');
    data_loaded = false;
end
if ~data_loaded
    error('无法加载步长数据，绘图终止。');
end

%数据预处理
f_imp_step = f_imp(1:end-1);
f_std_step = f_std(1:end-1);
r_norm = r_imp / max(r_imp);
x_min = 0;
x_max = 2*pi;
decimation_factor = 50;
[~, idx_peri] = min(abs(f_imp));
[~, idx_apo]  = min(abs(f_imp - pi));
[~, idx_hmin_imp] = min(h_imp);
[~, idx_hmax_imp] = max(h_imp);
[~, idx_hmin_std] = min(h_std);
[~, idx_hmax_std] = max(h_std);

idx_imp_base = 1:decimation_factor:length(f_imp_step);
idx_imp = unique([idx_imp_base, idx_hmin_imp, idx_hmax_imp]);
idx_imp = idx_imp(idx_imp <= length(f_imp_step));
idx_std_base = 1:decimation_factor:length(f_std_step);
idx_std = unique([idx_std_base, idx_hmin_std, idx_hmax_std]);
idx_std = idx_std(idx_std <= length(f_std_step));
idx_r_base = 1:decimation_factor:length(f_imp);
idx_r = unique([idx_r_base, idx_peri, idx_apo]);
idx_r = idx_r(idx_r <= length(f_imp));
f_imp_ds = f_imp_step(idx_imp);
h_imp_ds = h_imp(idx_imp);
f_std_ds = f_std_step(idx_std);
h_std_ds = h_std(idx_std);
f_r_ds   = f_imp(idx_r);
r_norm_ds = r_norm(idx_r);
fprintf('降采样后：Standard Hermite %d 点, PGS-LTE %d 点, 半径 %d 点\n', ...
    length(h_std_ds), length(h_imp_ds), length(r_norm_ds));

%绘图
fig = figure('Units', 'centimeters', 'Position', [5, 5, 17.4, 10.0]);
% ---------- 左轴：步长（对数坐标） ----------
ax1 = axes;
hold on;
if SHOW_GRID, grid(ax1, 'on'); end
set(ax1, 'YScale', 'log');
plot(ax1, f_imp_ds, h_imp_ds, ...
    lineStyles{2}, 'Color', colors{2}, 'LineWidth', 1.5, 'HandleVisibility', 'off');
plot(ax1, f_std_ds, h_std_ds, ...
    lineStyles{1}, 'Color', colors{1}, 'LineWidth', 1.5, 'HandleVisibility', 'off');

%右轴：归一化轨道半径
ax2 = axes('Position', get(ax1, 'Position'), ...
    'YAxisLocation', 'right', 'Color', 'none');
hold on;
plot(ax2, f_r_ds, r_norm_ds, ...
    lineStyles{3}, 'Color', colors{3}, 'LineWidth', 0.8, 'HandleVisibility', 'off');
set(ax2, 'Box', 'off');
set(ax2, 'TickLength', [0, 0]);
set(ax2, 'FontSize', 9);
set(ax2, 'TickLabelInterpreter', 'latex');
ax2.YColor = [0.4, 0.4, 0.4];

hLegend = gobjects(1, 3);
for j = 1:3
    hLegend(j) = plot(ax1, NaN, NaN, lineStyles{j}, ...
        'Color', colors{j}, ...
        'Marker', markers{j}, ...
        'MarkerFaceColor', 'w', ...
        'MarkerEdgeColor', colors{j}, ...
        'MarkerSize', 6, ...
        'LineWidth', 1.5);
end
legend(hLegend, integrator_names, ...
    'Orientation', 'horizontal', 'Box', 'off', ...
    'Location', 'northoutside');

ylabel(ax1, 'Step size $h$ (yr)');
ylabel(ax2, 'Normalised orbital radius');
xlabel('True anomaly $f$ (rad)');
linkaxes([ax1, ax2], 'x');
xlim(ax1, [x_min, x_max]);
xticks(ax1, 0:pi/2:2*pi);
xticklabels(ax1, {'$0$', '$\pi/2$', '$\pi$', '$3\pi/2$', '$2\pi$'});
h_min = min([min(h_imp), min(h_std)]);
h_max = max([max(h_imp), max(h_std)]);
ylim(ax1, [h_min * 0.5, h_max * 2]);
ylim(ax2, [0, 1.1]);
yticks(ax2, 0:0.2:1);

%近心点局部放大插图（左上角，避开左轴刻度）
ax_inset = axes('Position', [0.16, 0.65, 0.22, 0.22]);
hold(ax_inset, 'on');
if SHOW_GRID, grid(ax_inset, 'on'); end
set(ax_inset, 'YScale', 'log');
set(ax_inset, 'FontSize', 8);
set(ax_inset, 'TickDir', 'in');
set(ax_inset, 'Box', 'on');
set(ax_inset, 'TickLabelInterpreter', 'latex');

inset_xlim = [0, 0.4];
f_grid = linspace(inset_xlim(1), inset_xlim(2), 200);

idx_imp_full = f_imp_step >= inset_xlim(1) & f_imp_step <= inset_xlim(2);
h_imp_interp = interp1(f_imp_step(idx_imp_full), h_imp(idx_imp_full), f_grid, 'pchip');
idx_std_full = f_std_step >= inset_xlim(1) & f_std_step <= inset_xlim(2);
h_std_interp = interp1(f_std_step(idx_std_full), h_std(idx_std_full), f_grid, 'pchip');

plot(ax_inset, f_grid, h_imp_interp, ...
    lineStyles{2}, 'Color', colors{2}, 'LineWidth', 1.2, 'HandleVisibility', 'off');
plot(ax_inset, f_grid, h_std_interp, ...
    lineStyles{1}, 'Color', colors{1}, 'LineWidth', 1.2, 'HandleVisibility', 'off');

h_inset_min = min([min(h_imp_interp), min(h_std_interp)]);
h_inset_max = max([max(h_imp_interp), max(h_std_interp)]);
ylim(ax_inset, [h_inset_min * 0.998, h_inset_max * 1.002]);
xlim(ax_inset, inset_xlim);
xticks(ax_inset, [0, 0.2, 0.4]);
yticklabels(ax_inset, {});

title(ax_inset, 'Pericentre zoom', 'FontSize', 8, 'FontWeight', 'normal');

% 子图标签
text(ax1, 0.02, 0.96, '(a)', 'Units', 'normalized', 'VerticalAlignment', 'top');
% 近心点 / 远心点标注：对数轴按比例偏移
yLim1 = ylim(ax1);
text(ax1, 0, yLim1(1)*2.8, 'Pericentre', ...
    'HorizontalAlignment', 'center', 'Color', [0.2,0.2,0.2], 'FontSize', 8);
text(ax1, pi, yLim1(1)*2.8, 'Apocentre', ...
    'HorizontalAlignment', 'center', 'Color', [0.2,0.2,0.2], 'FontSize', 8);

drawnow;
FIG_NO = 6;
exportgraphics(fig, sprintf('Fig%d.pdf', FIG_NO), 'ContentType', 'vector');
% exportgraphics(fig, sprintf('Fig%d.png', FIG_NO), 'ContentType', 'image', 'Resolution', 600);
fprintf('步长变化图绘制完成！已导出矢量PDF。\n');