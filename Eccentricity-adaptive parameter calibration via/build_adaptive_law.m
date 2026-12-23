run('cmda_fig_style.m');

%加载标定数据与构建自适应律
load('adaptive_calibration_results.mat');
n_e = height(opt_results);

%物理常数与临界偏心率
field_thresh = 0.001;
r_s = 2*GM_sgrA/c2_AU_year;
e_thresh = 1 - r_s/(field_thresh*a_AU);

%自适应律参数
k_weak = 3.9;
A_apo_weak = 0.18;
A_apo_strong = 0.18;

%强场PCHIP插值
strong_mask = opt_results.e > e_thresh;
e_strong_nodes = opt_results.e(strong_mask);
k_strong_nodes = opt_results.k_opt(strong_mask);
k_pchip_fun = @(e) pchip(e_strong_nodes, k_strong_nodes, e);

%加密采样平滑曲线
e_dense = linspace(0.2, 0.97, 200);
k_adaptive = zeros(size(e_dense));
for i = 1:length(e_dense)
    if e_dense(i) <= e_thresh
        k_adaptive(i) = k_weak;
    else
        k_adaptive(i) = k_pchip_fun(e_dense(i));
    end
end

%自适应版本实际运行误差
err_first_adaptive = [
    6.0867e-08
    3.7709e-09
    2.1932e-08
    4.6706e-08
    3.6927e-08
    2.6969e-08
    6.7421e-11
    2.7268e-08
    4.1799e-08
    2.6396e-04
    1.1866e-05
];
err_max_adaptive = [
    6.3479e-05
    5.5161e-06
    1.4879e-05
    3.5975e-05
    3.5145e-05
    2.1823e-05
    4.3969e-06
    3.1246e-05
    4.4886e-05
    1.4539e-03
    1.4876e-03
];

%单图三子图绘制
fig = figure('Units','centimeters','Position',[2 2 17.4 11]);

%子图1：自适应压缩强度律
subplot(2,2,1);
hold on;
if SHOW_GRID, grid on; end

scatter(opt_results.e, opt_results.k_opt, 30, 'r', 'filled', ...
    'MarkerEdgeColor','k','DisplayName','Global optimum');
plot(e_dense, k_adaptive, 'b-', 'DisplayName','Adaptive law');
xline(e_thresh, 'k--', 'DisplayName','Field boundary');

xlabel('Eccentricity $e$');
ylabel('Compression strength $k_{\mathrm{rel}}$');
text(0.02, 0.96, '(a)', 'Units','normalized', 'VerticalAlignment','top');
legend('Location','northwest');

%子图2：全程近心点误差对比
ax2 = subplot(2,2,2);
hold on;
if SHOW_GRID, grid on; end

scatter(opt_results.e, opt_results.err_max, 30, 'r', 'filled', ...
    'MarkerEdgeColor','k','DisplayName','Global optimum');
plot(e_dense, interp1(opt_results.e, err_max_adaptive, e_dense, 'pchip'), ...
    'b-', 'DisplayName','Adaptive PGS-LTE');   
xline(e_thresh, 'k--', 'DisplayName','Field boundary');

ylim([0, 1.6e-3]);                              
ax2.YAxis.Exponent = 0;                            
yticks(0:0.4e-3:1.6e-3);                           
yticklabels({'0','0.4','0.8','1.2','1.6'});       

xlabel('Eccentricity $e$');
ylabel({'Maximum pericentre error', '($10^{-3}\%$)'}); 
text(0.02, 0.96, '(b)', 'Units','normalized', 'VerticalAlignment','top');
legend('Location','northwest');

%子图3：S2星参数响应面等高线
subplot(2,2,[3 4]);
hold on;

[K_grid, A_grid] = meshgrid(s2_grid.k, s2_grid.A_apo);
Z_err = s2_grid.err_max';

%对数刻度填充等高线
contourf(K_grid, A_grid, log10(Z_err), 15, 'EdgeColor','none', 'HandleVisibility','off');
colormap jet;    
cb = colorbar;
cb.Label.Interpreter = 'latex';
cb.Label.String = '$\log_{10}(\mathrm{Max\ pericentre\ error}\,[\%])$';

%标记全局最优点
plot(3.9, 0.18, 'r*', 'MarkerSize', 14, 'LineWidth', 1.5, ...
    'HandleVisibility','off');

xlabel('Compression strength $k_{\mathrm{rel}}$');
ylabel('Apocentre amplification coefficient $A_{\mathrm{apo}}$');
text(0.02, 0.96, '(c)', 'Units','normalized', 'VerticalAlignment','top');

%导出矢量图（覆盖同名 Fig2.pdf）
drawnow;
FIG_NO = 2;
exportgraphics(fig, sprintf('Fig%d.pdf', FIG_NO), 'ContentType','vector');
% exportgraphics(fig, sprintf('Fig%d.png', FIG_NO), 'ContentType','image', 'Resolution', 600);
fprintf('参数标定与自适应律结果图绘制完成！已导出矢量PDF。\n');

%保存结果
save('final_adaptive_law.mat', ...
    'e_thresh', 'k_weak', 'A_apo_weak', 'A_apo_strong', ...
    'e_strong_nodes', 'k_strong_nodes', 'k_pchip_fun', ...
    'opt_results', 'err_first_adaptive', 'err_max_adaptive');
fprintf('绘图完成，自适应律已保存至 final_adaptive_law.mat\n');