%定义物理常数（国际单位）
AU=1.495978707e11;
G=6.67430e-11;
M_sun=1.9891e30;
year=365.25*24*3600;
c=299792458;

%国际单位换算成天文单位AU-year
c_AU_year=c*year/AU;
M1=4.261e6*M_sun;
M2=14*M_sun;
GM_sgrA=G*(M1+M2)*(year^2)/(AU^3);
GM=G*(M1+M2);
GM_c2_m=GM/c^2;
GM_c2_AU=GM_c2_m/AU;
c2_AU_year=c_AU_year^2;
GM_sgrA_c2_AU_year=GM_sgrA/c2_AU_year;

%三维轨道角度的定义
i=deg2rad(134.567);
Omega=deg2rad(228.171);
omega=deg2rad(66.263);

%旋转矩阵
Rx_i=[1 0 0;0 cos(i) sin(i);0 -sin(i) cos(i)];
Rz_Omega=[cos(Omega) -sin(Omega) 0;sin(Omega) cos(Omega) 0;0 0 1];
Rz_omega=[cos(omega) -sin(omega) 0;sin(omega) cos(omega) 0;0 0 1];
R_total=Rz_omega*Rx_i*Rz_Omega;

%定义轨道常数与函数
a_AU=1031;%谐和坐标系
e_array=[0 0.2 0.4 0.5 0.6 0.7 0.8 0.884649 0.9 0.93 0.95 0.97];
sample_rate=5;
opts_base=struct();
opts_base.RelTol=1e-6;
opts_base.AbsTol_r=1e-9;
opts_base.AbsTol_v=1e-12;
opts_base.MaxStep=0;

%收敛周期节点
T_nodes=[1, 10, 50, 100, 500, 1000];%周期节点

%积分器列表
integrator_list={
    'PGS-LTE', ...
    'Standard_Hermite', ...
    'ode45', ...
    'ode113'
};

%文件名后缀
file_suffix={
    'improve', ...    % PGS-LTE
    'standard', ...   % Standard_Hermite
    'ode45', ...     % ode45
    'ode113'        % ode113
};

%图号对应
fig_list=[1,2,3,4];

%PGS-LTE 自适应参数构建
load('adaptive_calibration_results.mat');

%构建自适应参数体系
adaptive_params.use_adaptive=true;
adaptive_params.field_thresh=0.001;
adaptive_params.r_s=2*GM_sgrA/c2_AU_year;
adaptive_params.e_thresh=1-adaptive_params.r_s/(adaptive_params.field_thresh*a_AU);

%弱场统一固定参数
adaptive_params.k_weak=3.9;
adaptive_params.A_apo_weak=0.18;

%强场固定参数
adaptive_params.A_apo_strong=0.18;

%强场PCHIP插值节点
strong_mask = opt_results.e > adaptive_params.e_thresh;
adaptive_params.e_strong_nodes = opt_results.e(strong_mask);
adaptive_params.k_strong_nodes = opt_results.k_opt(strong_mask);

%圆轨道参考线
e_val=0;
r0_AU=a_AU;
v0_AU_year=sqrt(GM_sgrA/r0_AU);
r0_yuanchu=[r0_AU;0;0];
v0_yuanchu=[0;v0_AU_year;0];
r0_yuanchu3d=R_total*r0_yuanchu;
v0_yuanchu3d=R_total*v0_yuanchu;
yuanchu=[r0_yuanchu3d;v0_yuanchu3d];

%1PN准开普勒轨道周期
T_Newton=2*pi*sqrt(a_AU.^3/GM_sgrA);
PN_correction=(GM_sgrA/(c2_AU_year*a_AU))*(1.5-0.5*e_val^2); 
T_1PN=T_Newton*(1+PN_correction);
T=T_1PN;
opts_base.MaxStep=T/200;
t_span=[0,1000*T];

%计算并运行积分器
[t0,s0,step_history0,error_history0,reject_count0,total_attempts0]=hermite_improve(t_span,yuanchu,GM_sgrA,c_AU_year,opts_base,e_val);
x0=s0(1:sample_rate:end,1);
y0=s0(1:sample_rate:end,2);
z0=s0(1:sample_rate:end,3);

%基础公共参数打包
params_base.GM_sgrA=GM_sgrA;
params_base.c_AU_year=c_AU_year;
params_base.c2_AU_year=c2_AU_year;
params_base.a_AU=a_AU;
params_base.opts=opts_base;
params_base.T_nodes=T_nodes;
params_base.R_total=R_total;
params_base.sample_rate=sample_rate;

%PGS-LTE专用参数
params_pgs=params_base;
params_pgs.adaptive=adaptive_params;

%启动并行池
poolobj=gcp('nocreate');
if isempty(poolobj)
    parpool(24); 
end
pctRunOnAll warning off;

%二维结果存储：result_cell
num_int=length(integrator_list);
num_ecc=length(e_array);

%加入parfor任务段
num_task=num_int*(num_ecc-1);
result_1d=cell(num_task,1);

parfor task_id=1:num_task
    %纯算术映射索引
    int_idx=ceil(task_id/(num_ecc-1));
    ecc_idx=task_id-(int_idx-1)*(num_ecc-1)+1;

    int_type=integrator_list{int_idx};
    e_val=e_array(ecc_idx);

    % 按积分器类型匹配对应参数 
    if strcmp(int_type,'PGS-LTE')
        params_use=params_pgs;
    else
        params_use=params_base;
    end

    result_1d{task_id}=run_one_orbit(e_val,params_use,int_type);
end

%回填二维result_cell
result_cell=cell(num_int,num_ecc);
for task_id=1:num_task
    int_idx=ceil(task_id/(num_ecc-1));
    ecc_idx=task_id-(int_idx-1)*(num_ecc-1)+1;
    result_cell{int_idx,ecc_idx}=result_1d{task_id};
end

%预分配收敛数据容器
conv_all=cell(num_int,1);

%串行：按积分器分组处理与存盘
for int_idx=1:num_int
    int_type=integrator_list{int_idx};
    suffix=file_suffix{int_idx};
    fig_id=fig_list(int_idx);
    
    %提取S2星锚点数据
    target_ecc=find(abs(e_array-0.884649)<1e-4);
    res_target=result_cell{int_idx, target_ecc};    
    s2_peri_data=res_target.peri_data;
    s2_data=res_target.hermite_data;
    
    %计算解析参考轨道
    J_target_ref=sqrt(GM_sgrA*a_AU*(1-0.884649^2));
    theta=linspace(-pi/4,pi/4,1000);
    delta_phi=6*pi*GM_sgrA^2/(c2_AU_year*J_target_ref^2);
    phi_1PN=theta+(delta_phi/(2*pi))*theta;
    r_p_ref=a_AU*(1-0.884649^2)./(1+0.884649*cos(phi_1PN));
    x_ref=r_p_ref.*cos(theta);
    y_ref=r_p_ref.*sin(theta);
    kepler_3d=R_total*[x_ref;y_ref;zeros(size(x_ref))];
    
    r_ref_all=sqrt(kepler_3d(1,:).^2+kepler_3d(2,:).^2);
    [~, ref_idx]=min(r_ref_all);
    delta_r_ref=0.02*r_ref_all(ref_idx);
    dist_ref=sqrt((kepler_3d(1,:)-kepler_3d(1,ref_idx)).^2+...
                (kepler_3d(2,:)-kepler_3d(2,ref_idx)).^2);
    ref_win_idx=find(dist_ref<=delta_r_ref);
    if isempty(ref_win_idx), ref_win_idx=ref_idx; end
    
    s2_peri_data.x_ref=kepler_3d(1,ref_win_idx);
    s2_peri_data.y_ref=kepler_3d(2,ref_win_idx);
    
    %统一存盘
    save(['s2_peri_', suffix, '_data.mat'], 's2_peri_data');
    save(['s2_', suffix, '_stepdata.mat'], 's2_data');
    if isfield(s2_data,'error') && ~isempty(s2_data.error)
        save(['s2_error_history_', suffix, '.mat'], 's2_data');
    end
    
    %保存收敛数据
    conv_all{int_idx}.steps=res_target.conv_data.steps;
    conv_all{int_idx}.prec_err=res_target.conv_data.prec_err;
    conv_all{int_idx}.energy_err=res_target.conv_data.energy_err;
end

%统一打印
for int_idx=1:num_int
    int_type=integrator_list{int_idx};
    suffix=file_suffix{int_idx};
    
    %取S2星锚点数据
    target_ecc=find(abs(e_array-0.884649)<1e-4);
    res_target=result_cell{int_idx,target_ecc};
    conv_data=res_target.conv_data;
    hermite_data=res_target.hermite_data;
    
    fprintf('\n===== %s 所有偏心率完整计算结果 =====\n',int_type);
    for ecc_idx=2:num_ecc
        res=result_cell{int_idx,ecc_idx};
        fprintf('\n');
        fprintf('   [初值残差] 能量残差=%e, 角动量残差=%e\n', res.res_E, res.res_J);
        fprintf('偏心率e=%.6f\n', res.e_val);
        fprintf('远心点=%.6fAU, 近心点=%.6fAU\n', res.r_max, res.r_min);
        fprintf(['远心点相对误差=%.6f%%, 首圈单步近心点误差=%.15f%%, 全程最大近心点误差=%.10f%%,', ...
            ' 最终圈近心点误差=%.10f%%, 全程平均近心点误差=%.10f%%,近与远误差比值=%.6f\n'], ...
            res.wuca_yuan, res.wuca_jing_first, res.wuca_jing_max, res.wuca_jing_final, res.wuca_jing_mean, res.bizhi_jing_yuan);
        fprintf('周期=%.6f, 周期相对误差=%.6f%%\n', res.T_tuo, res.wuca_zhouqi);
        fprintf('机械能相对误差=%.6f%%，角动量误差=%.6f%%\n', res.wuca_E, res.wuca_J);
        fprintf('机械能偏移=%.6f%%, 角动量偏移=%.6f%%, 角动量方向偏移角度=%.6f度\n', ...
            res.pianyi_E, res.pianyi_J, res.L_jiaodong_deg);
        fprintf('近心点进动角=%.6f度, 理论值=%.6f度，近心点1000周期进动角相对误差=%.6f%%\n', ...
            res.L_jingdong, res.L_jingdong_lilun, res.wuca_jingdong);
        fprintf('计算耗时=%.6fs, 积分步数=%d, 步长拒绝率=%.4f%%\n', ...
            res.time_cost, res.step_num, res.reject_rate);
    end
    
    %收敛表
    fprintf('\n===== S2星（e=0.884649）收敛图核心数据（%s）=====\n', int_type);
    fprintf('周期节点\t累计积分步数\t近心点进动角相对误差(%%)\t机械能相对误差(%%)\n');
    for n = 1:length(T_nodes)
        fprintf('%dT\t\t%.0f\t\t\t%.6f\t\t\t\t%.6f\n', ...
            T_nodes(n), conv_data.steps(n), conv_data.prec_err(n), conv_data.energy_err(n));
    end
    
    %数据维度验证
    fprintf('\n===== 最终验证：%s积分器提取的数据维度 =====\n', int_type);
    fprintf('t维度: %s\n', mat2str(size(hermite_data.t)));
    fprintf('h维度: %s\n', mat2str(size(hermite_data.h)));
    fprintf('r维度: %s\n', mat2str(size(hermite_data.r)));
    fprintf('f维度: %s\n', mat2str(size(hermite_data.f)));
    if isfield(hermite_data, 'error') && ~isempty(hermite_data.error)
        fprintf('LTM误差估计序列已保存，长度=%d\n', length(hermite_data.error));
    else
        fprintf('LTM误差估计序列已保存，长度=0\n');
    end
end

