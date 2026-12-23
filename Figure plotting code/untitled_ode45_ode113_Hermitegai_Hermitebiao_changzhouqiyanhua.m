run('cmda_fig_style.m');

%数据定义
T_nodes = [1, 10, 50, 100, 500, 1000];

data_prec_ode45   = [NaN, 0.131096, 0.132052, 0.135512, 0.138144, 0.127278];
data_prec_ode113  = [NaN, 0.154606, 0.121280, 0.135932, 0.267178, 0.268758];
data_prec_std     = [NaN, 0.116224, 0.116225, 0.116226, 0.116234, 0.116245];
data_prec_imp     = [NaN, 0.116184, 0.116187, 0.116189, 0.116212, 0.116239];
data_prec_ias15   = [NaN, 0.211867, 0.115435, 0.116104, 0.116339, 0.116349];

data_energy_ode45  = [NaN, 0.012509, 0.041435, 0.069182, 0.149655, 0.373964];
data_energy_ode113 = [NaN, 0.010204, 0.020486, 0.190296, 0.874978, 1.738088];
data_energy_std    = [NaN, 0.003965, 0.004040, 0.004133, 0.004879, 0.005811];
data_energy_imp    = [NaN, 0.003964, 0.004034, 0.004121, 0.004824, 0.005690];
data_energy_ias15  = [0.003948, 0.003948, 0.003948, 0.003948, 0.003948, 0.003948];

data_prec   = {data_prec_ode45, data_prec_ode113, data_prec_std, data_prec_imp, data_prec_ias15};
data_energy = {data_energy_ode45, data_energy_ode113, data_energy_std, data_energy_imp, data_energy_ias15};

colors = {
    [0.00, 0.00, 0.00], ...   % ode45: 黑
    [0.00, 0.45, 0.74], ...   % ode113: 蓝
    [0.47, 0.67, 0.19], ...   % Standard Hermite: 绿
    [0.85, 0.33, 0.10], ...   % PGS-LTE (This work): 橙红
    [0.58, 0.00, 0.83]        % IAS15: 紫色
};
lineStyles = {'-', '--', ':', '-.', '-'};
markers = {'o', '^', 's', 'd', 'v'};
integrator_names = {'ode45', 'ode113', 'Standard Hermite', 'PGS-LTE (This work)', 'IAS15'};
panel_labels = {'(a)', '(b)'};
y_labels = {
    'Pericentre precession error ($\%$)', ...
    'Energy peak-to-peak error ($\%$)'
};

fig = figure('Units', 'centimeters', 'Position', [5, 5, 17.4, 9.0]);
t = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
hLines = gobjects(1, 5);

for i = 1:2
    ax = nexttile;
    hold on;
    if SHOW_GRID, grid(ax, 'on'); end
    
    if i == 1
        curr_data = data_prec;
    else
        curr_data = data_energy;
    end
    
    for j = 1:5
        ydata = curr_data{j};
        valid_idx = ~isnan(ydata);
        plot(T_nodes(valid_idx), ydata(valid_idx), ...
            [lineStyles{j}, markers{j}], ...
            'Color', colors{j}, ...
            'MarkerFaceColor', colors{j}, ...
            'MarkerSize', 6, ...
            'LineWidth', 1.5, ...
            'DisplayName', integrator_names{j});
    end
    
    if i == 1
        hLegend = gobjects(1, 5);
        for j = 1:5
            hLegend(j) = plot(ax, NaN, NaN, ...
                lineStyles{j}, 'Color', colors{j}, ...
                'Marker', markers{j}, 'MarkerFaceColor', colors{j}, ...
                'MarkerSize', 6, 'LineWidth', 1.5);
        end
        lg = legend(hLegend, integrator_names, ...
            'Orientation', 'horizontal', 'Box', 'off');
        lg.Layout.Tile = 'north';
    end
    
    set(ax, 'XScale', 'log');
    xlabel('Orbital periods');
    ylabel(y_labels{i});
    xlim([8, 1200]);
    xticks([10, 50, 100, 500, 1000]);
    
    if i == 1
        ylim([0.1, 0.3]);
        yticks(0.1:0.05:0.3);
    else
        set(ax, 'YScale', 'log');
        ylim([1e-3, 2]);
        yticks([1e-3, 1e-2, 1e-1, 1]);
    end
    
    text(0.02, 0.96, panel_labels{i}, ...
        'Units', 'normalized', 'VerticalAlignment', 'top');
end

drawnow;
FIG_NO = 4;
exportgraphics(fig, sprintf('Fig%d.pdf', FIG_NO), 'ContentType', 'vector');
% exportgraphics(fig, sprintf('Fig%d.png', FIG_NO), 'ContentType', 'image', 'Resolution', 600);
fprintf('五积分器收敛对比图绘制完成！已导出矢量PDF。\n');