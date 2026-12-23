%PGS-LTE偏心率自适应参数离线标定脚本
%功能：全偏心率二维全局网格穷举，输出各轨道最优参数散点
%说明：本脚本仅完成全局寻优计算，自适应律构建与残差分析在独立脚本中执行

%启动并行池
poolobj=gcp('nocreate');
if isempty(poolobj)
    parpool(24);
end
pctRunOnAll warning off;

%加载公共参数
AU=1.495978707e11;
G=6.67430e-11;
M_sun=1.9891e30;
year=365.25*24*3600;
c=299792458;
c_AU_year=c*year/AU;
M1=4.261e6*M_sun;
M2=14*M_sun;
GM_sgrA=G*(M1+M2)*(year^2)/(AU^3);
c2_AU_year=c_AU_year^2;

i=deg2rad(134.567);
Omega=deg2rad(228.171);
omega=deg2rad(66.263);
Rx_i=[1 0 0;0 cos(i) sin(i);0 -sin(i) cos(i)];
Rz_Omega=[cos(Omega) -sin(Omega) 0;sin(Omega) cos(Omega) 0;0 0 1];
Rz_omega=[cos(omega) -sin(omega) 0;sin(omega) cos(omega) 0;0 0 1];
R_total=Rz_omega*Rx_i*Rz_Omega;

a_AU=1031;
sample_rate=5;
opts=struct();
opts.RelTol=1e-6;
opts.AbsTol_r=1e-9;
opts.AbsTol_v=1e-12;
opts.MaxStep=0;
T_nodes=[1, 10, 50, 100, 500, 1000];

params.GM_sgrA=GM_sgrA;
params.c_AU_year=c_AU_year;
params.c2_AU_year=c2_AU_year;
params.a_AU=a_AU;
params.opts=opts;
params.T_nodes=T_nodes;
params.R_total=R_total;
params.sample_rate=sample_rate;

%待标定偏心率
e_list=[0.2 0.4 0.5 0.6 0.7 0.8 0.884649 0.9 0.93 0.95 0.97];

%评价权重
w_max=0.7;
w_first=0.3;

%强弱场临界偏心率
field_thresh=0.001;
r_s=2*GM_sgrA/c2_AU_year;
e_thresh=1-r_s/(field_thresh*a_AU);

%S2基准锚点
e_ref=0.884649;
k_ref=3.0;
A_apo_ref=0.18;

%精扫参数配置
fine_half_k=0.4;
fine_step_k=0.1;
fine_half_A=0.04;
fine_step_A=0.01;
n_e=length(e_list);

% 原table改为独立数组，parfor仅按索引赋值，无切片冲突
k_opt_arr=zeros(n_e,1);
A_apo_opt_arr=zeros(n_e,1);
err_first_arr=zeros(n_e,1);
err_max_arr=zeros(n_e,1);
score_arr=zeros(n_e,1);

% S2网格用cell数组过渡，避免循环内条件赋值全局变量
s2_grid_cell=cell(n_e,1);

parfor i = 1:n_e
    e_current = e_list(i);
    fprintf('===== 正在标定偏心率 e = %.6f =====\n', e_current);
    
    %强弱场判断
    is_weak = e_current <= e_thresh;
    
    %粗扫:直接二维循环赋值
    if is_weak
        k_scan = 2.0:0.2:4.0;
        A_scan = 0.14:0.02:0.24;
    else
        k_scan = 2.5:0.2:5.0;
        A_scan = A_apo_ref;
    end
    n_k = length(k_scan);
    n_A = length(A_scan);
    err_first_mat = zeros(n_k, n_A);
    err_max_mat = zeros(n_k, n_A);
    
    %内层串行遍历参数组合
    for ki = 1:n_k
        for Ai = 1:n_A
            k_test = k_scan(ki);
            A_test = A_scan(Ai);
            res = run_one_orbit(e_current, params, 'PGS-LTE', k_test, A_test);
            err_first_mat(ki, Ai) = res.wuca_jing_first;
            err_max_mat(ki, Ai) = res.wuca_jing_max;
        end
    end
    
    %归一化与加权得分 
    E1_norm = (err_first_mat - min(err_first_mat(:))) / (max(err_first_mat(:)) - min(err_first_mat(:)));
    E2_norm = (err_max_mat - min(err_max_mat(:))) / (max(err_max_mat(:)) - min(err_max_mat(:)));
    score_mat = w_first * E1_norm + w_max * E2_norm;
    
    %粗扫最优位置
    [~, idx_c] = min(score_mat(:));
    [ki_c, Ai_c] = ind2sub(size(score_mat), idx_c);
    k_c_opt = k_scan(ki_c);
    A_c_opt = A_scan(Ai_c);
    fprintf('粗扫完成：最优k=%.2f, 最优A_apo=%.3f, 首圈误差=%.2e%%, 全程误差=%.2e%%\n', ...
    k_c_opt, A_c_opt, err_first_mat(ki_c, Ai_c), err_max_mat(ki_c, Ai_c));
    
    %精扫
    k_fine = (k_c_opt - fine_half_k) : fine_step_k : (k_c_opt + fine_half_k);
    if is_weak
        A_fine = (A_c_opt - fine_half_A) : fine_step_A : (A_c_opt + fine_half_A);
    else
        A_fine = A_apo_ref;
    end
    n_kf = length(k_fine);
    n_Af = length(A_fine);
    err_first_f = zeros(n_kf, n_Af);
    err_max_f = zeros(n_kf, n_Af);
    
    for ki = 1:n_kf
        for Ai = 1:n_Af
            k_test = k_fine(ki);
            A_test = A_fine(Ai);
            res = run_one_orbit(e_current, params, 'PGS-LTE', k_test, A_test);
            err_first_f(ki, Ai) = res.wuca_jing_first;
            err_max_f(ki, Ai) = res.wuca_jing_max;
        end
    end
    
    %精扫归一化与寻优
    E1_norm_f = (err_first_f - min(err_first_f(:))) / (max(err_first_f(:)) - min(err_first_f(:)));
    E2_norm_f = (err_max_f - min(err_max_f(:))) / (max(err_max_f(:)) - min(err_max_f(:)));
    score_f = w_first * E1_norm_f + w_max * E2_norm_f;
    
    [min_score, idx_f] = min(score_f(:));
    [ki_f, Ai_f] = ind2sub(size(score_f), idx_f);
    k_opt_val = k_fine(ki_f);
    A_opt_val = A_fine(Ai_f);
    
    %仅按索引赋值，严格符合parfor切片规则
    k_opt_arr(i) = k_opt_val;
    A_apo_opt_arr(i) = A_opt_val;
    err_first_arr(i) = err_first_f(ki_f, Ai_f);
    err_max_arr(i) = err_max_f(ki_f, Ai_f);
    score_arr(i) = min_score;
    
    %S2网格存入cell
    if abs(e_current - e_ref) < 1e-6
        s2_grid_cell{i}.k = k_fine;
        s2_grid_cell{i}.A_apo = A_fine;
        s2_grid_cell{i}.err_first = err_first_f;
        s2_grid_cell{i}.err_max = err_max_f;
        s2_grid_cell{i}.score = score_f;
    end
    
    fprintf('精扫完成：全局最优k=%.2f, A_apo=%.3f, 首圈误差=%.2e%%, 全程误差=%.2e%%\n\n', ...
    k_opt_val, A_opt_val, err_first_f(ki_f, Ai_f), err_max_f(ki_f, Ai_f));
end

%并行结束后，统一汇总为table和结构体
opt_results=table();
opt_results.e=e_list';
opt_results.k_opt=k_opt_arr;
opt_results.A_apo_opt=A_apo_opt_arr;
opt_results.err_first=err_first_arr;
opt_results.err_max=err_max_arr;
opt_results.score=score_arr;

%提取S2网格
s2_grid = struct();
for i = 1:n_e
    if abs(e_list(i) - e_ref) < 1e-6 && ~isempty(s2_grid_cell{i})
        s2_grid = s2_grid_cell{i};
        break;
    end
end
% 保存原始全局标定结果（散点+网格+物理常量）
save('adaptive_calibration_results.mat', ...
    'opt_results', 's2_grid', ...
    'e_thresh', 'e_ref', 'A_apo_ref', ...
    'GM_sgrA', 'c2_AU_year', 'a_AU');

fprintf('标定完成，结果已保存至 adaptive_calibration_results.mat\n');
