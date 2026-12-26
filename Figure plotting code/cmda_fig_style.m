%% cmda_fig_style.m —— CMDA / Springer Nature 图件统一样式
% 每个绘图脚本开头调用：run('cmda_fig_style.m');

set(0,'DefaultFigureColor','white');
set(0,'DefaultAxesColor','white');

% 字体：Springer artwork 建议 Helvetica / Arial
set(0,'DefaultAxesFontName','Arial');
set(0,'DefaultTextFontName','Arial');
set(0,'DefaultLegendFontName','Arial');

% 字号：最终印刷 8–12 pt，全图统一
set(0,'DefaultAxesFontSize',9);
set(0,'DefaultTextFontSize',9);
set(0,'DefaultLegendFontSize',9);

set(0,'DefaultLineLineWidth',1.5);
set(0,'DefaultAxesLineWidth',0.8);
set(0,'DefaultAxesTickDir','in');
set(0,'DefaultAxesTickLength',[0.015,0.015]);
set(0,'DefaultAxesBox','on');
SHOW_GRID = false;
set(0,'DefaultAxesXGrid','off');
set(0,'DefaultAxesYGrid','off');

% 解释器必须保持Latex
set(0,'DefaultTextInterpreter','latex');
set(0,'DefaultLegendInterpreter','latex');
set(0,'DefaultAxesTickLabelInterpreter','latex');
set(0,'DefaultLegendBox','off');

% Springer 大开本栏宽
CMDA_SINGLE_COLUMN_CM = [8.4, 6.0];
CMDA_FULL_WIDTH_CM = 17.4; 
CMDA_TARGET_HEIGHT_CM = 9.0;         