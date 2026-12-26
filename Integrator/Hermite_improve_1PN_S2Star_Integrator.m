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
opts=struct();
opts.RelTol=1e-6;
opts.AbsTol_r=1e-9;
opts.AbsTol_v=1e-12;
opts.MaxStep=0;

%初始化S2星数据存储变量
s2_hermite_data=struct();
s2_peri_data=struct();

%预分配误差数组
num_e=length(e_array);
wuca_yuan_array=zeros(1,num_e);    
wuca_jing_first_array=zeros(1,num_e);  
wuca_jing_max_array=zeros(1,num_e);   
wuca_jing_final_array=zeros(1,num_e);
wuca_jing_mean_array=zeros(1,num_e);   
wuca_zhouqi_array=zeros(1,num_e); 
wuca_E_array=zeros(1,num_e);     
wuca_J_array=zeros(1,num_e);   
L_jingdong_lilun_array=zeros(1,num_e); 
wuca_jingdong_array=NaN(1,num_e);
time_cost_e=zeros(1,num_e);
step_num_e=zeros(1,num_e);
pianyi_E_array=zeros(1,num_e);       
pianyi_J_array=zeros(1,num_e);    
L_jiaodong_deg_array=zeros(1,num_e); 

%初始化S2星收敛数据存储
T_nodes=[1, 10, 50, 100, 500, 1000];%周期节点
conv_steps=[];%累积积分步数
conv_prec_err=[];%近心点进动角相对误差
conv_energy_err=[];%机械能相对误差

%圆轨道的特殊处理（误差设为0）
wuca_yuan_array(1)=0;
wuca_jing_first_array(1)=0;
wuca_zhouqi_array(1)=0;
wuca_E_array(1)=0;
wuca_J_array(1)=0;

%三维圆轨道求解绘图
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
opts.MaxStep=T/200;
t_span=[0,1000*T];

%计算并运行积分器
[t0,s0,step_history0,error_history0,reject_count0,total_attempts0]=hermite_improve(t_span,yuanchu,GM_sgrA,c_AU_year,opts,e_val);
x0=s0(1:sample_rate:end,1);
y0=s0(1:sample_rate:end,2);
z0=s0(1:sample_rate:end,3);

%标定脚本运行后生成的文件，自动导入三个斜率参数
load('adaptive_calibration_results.mat');

%构建新的自适应参数体系
adaptive_params.use_adaptive=true;
adaptive_params.field_thresh=0.001;

%强弱场临界偏心率
adaptive_params.r_s=2*GM_sgrA/c2_AU_year;
adaptive_params.e_thresh=1-adaptive_params.r_s/(adaptive_params.field_thresh*a_AU);

%弱场统一固定参数
adaptive_params.k_weak=3.9;
adaptive_params.A_apo_weak=0.18;

%强场固定参数
adaptive_params.A_apo_strong=0.18;

%强场PCHIP插值节点
strong_mask=opt_results.e>adaptive_params.e_thresh;
adaptive_params.e_strong_nodes=opt_results.e(strong_mask);
adaptive_params.k_strong_nodes=opt_results.k_opt(strong_mask);

%打包所有需要传入run_one_orbit的公共参数
params.GM_sgrA=GM_sgrA;
params.c_AU_year=c_AU_year;
params.c2_AU_year=c2_AU_year;
params.a_AU=a_AU;
params.opts=opts;
params.T_nodes=T_nodes;
params.R_total=R_total;
params.sample_rate=sample_rate;
params.adaptive=adaptive_params;

%启动并行池
poolobj=gcp('nocreate');
if isempty(poolobj)
    parpool(24); %数字改成你CPU的物理核心数
end

%在所有worker进程上关闭警告输出
pctRunOnAll warning off;

%预分配并行结果存储
result_cell=cell(length(e_array),1);

%并行计算所有偏心率
parfor idx=2:length(e_array)
    e_val=e_array(idx);

    %调用封装好的单轨道计算函数
    result_cell{idx}=run_one_orbit(e_val,params,'PGS-LTE');
end

%串行：统一提取结果到原数组
for idx=2:length(e_array)
    res=result_cell{idx};

    %基础误差数组
    wuca_yuan_array(idx)=res.wuca_yuan;
    wuca_jing_first_array(idx)=res.wuca_jing_first;
    wuca_jing_max_array(idx)=res.wuca_jing_max;
    wuca_jing_final_array(idx)=res.wuca_jing_final;
    wuca_jing_mean_array(idx)=res.wuca_jing_mean;
    wuca_zhouqi_array(idx)=res.wuca_zhouqi;
    wuca_E_array(idx)=res.wuca_E;
    pianyi_E_array(idx)=res.pianyi_E;
    wuca_J_array(idx)=res.wuca_J;
    pianyi_J_array(idx)=res.pianyi_J;
    L_jiaodong_deg_array(idx)=res.L_jiaodong_deg;
    wuca_jingdong_array(idx)=res.wuca_jingdong;
    time_cost_e(idx)=res.time_cost;
    step_num_e(idx)=res.step_num;
    
    %提取e=0.884649的特殊数据
    if abs(res.e_val-0.884649)<1e-4
        s2_peri_data=res.peri_data;
        s2_hermite_data=res.hermite_data;
        conv_steps=res.conv_data.steps;
        conv_prec_err=res.conv_data.prec_err;
        conv_energy_err=res.conv_data.energy_err;
    end
end

%串行：统一绘图
figure(1)
hold on;
grid on

%画圆轨道
plot3(x0,y0,z0,'r-','LineWidth',1.5,'DisplayName','圆轨道 (e=0)');
plot3(0,0,0,'ro','MarkerSize',8,'MarkerFaceColor','r','DisplayName','Sgr A*黑洞');

%画各偏心率椭圆轨道
color_map=jet(length(e_array)-1);
for idx=2:length(e_array)
    res=result_cell{idx};
    xyz=res.plot_xyz;
    plot3(xyz(:,1),xyz(:,2),xyz(:,3), ...
        'LineWidth',1.2,'Color',color_map(idx-1,:), ...
        'DisplayName',['椭圆轨道 (e=',num2str(e_array(idx)),')']);
end

%图注设置
xlabel('x(AU)','FontSize',12);
ylabel('y(AU)','FontSize',12);
zlabel('z(AU)','FontSize',12);
title('Sgr A*黑洞-类S2恒星系统轨道模拟（1000T）', 'FontSize', 14, 'FontWeight', 'bold');
view(45,30)
rotate3d on
legend('Location','best','FontSize',10);
axis equal;
axis([-2*a_AU,2*a_AU,-2*a_AU,2*a_AU,-2*a_AU,2*a_AU]);

%串行：统一计算解析参考轨道（仅e=0.884649）
e_val_ref=0.884649;
J_target_ref=sqrt(GM_sgrA*a_AU*(1-e_val_ref^2));
theta=linspace(-pi/4,pi/4,1000);
delta_phi_1PN_rad=6*pi*GM_sgrA^2/(c2_AU_year*J_target_ref^2);
phi_1PN=theta+(delta_phi_1PN_rad/(2*pi))*theta;
r_1PNr=a_AU*(1-e_val_ref^2)./(1+e_val_ref*cos(phi_1PN));
x_1PN=r_1PNr.*cos(theta);
y_1PN=r_1PNr.*sin(theta);
z_1PN=zeros(size(x_1PN));
kepler_3d=R_total*[x_1PN;y_1PN;z_1PN];

r_ref_all=sqrt(kepler_3d(1,:).^2+kepler_3d(2,:).^2+kepler_3d(3,:).^2);
[r_ref_min, ref_idx]=min(r_ref_all);
ref_x=kepler_3d(1,ref_idx);
ref_y=kepler_3d(2,ref_idx);
ref_z=kepler_3d(3,ref_idx);
delta_r_ref=0.02*r_ref_min;
dist_ref=sqrt((kepler_3d(1,:)-ref_x).^2+(kepler_3d(2,:)-ref_y).^2+(kepler_3d(3,:)-ref_z).^2);
ref_win_idx=find(dist_ref<=delta_r_ref);
if isempty(ref_win_idx)
    ref_win_idx=ref_idx;
end
s2_peri_data.x_ref=kepler_3d(1,ref_win_idx);
s2_peri_data.y_ref=kepler_3d(2,ref_win_idx);

%串行：统一存盘
%保存S2星近心点数据
save('s2_peri_hermite_improve_data.mat','s2_peri_data');

%保存S2星Hermite数据
save('s2_hermite_stepdata_improve.mat','s2_hermite_data');

%保存误差历史
if isfield(s2_hermite_data,'error') && ~isempty(s2_hermite_data.error)
    imp_error_history=s2_hermite_data.error;
    save('s2_error_history_improve.mat','imp_error_history');
end

%串行：统一打印结果
fprintf('\n===== 所有偏心率完整计算结果 =====\n');
for idx=2:length(e_array)
    res=result_cell{idx};
    
    fprintf('\n');
    fprintf('   [初值残差] 能量残差=%e, 角动量残差=%e\n', res.res_E, res.res_J);
    fprintf('偏心率e=%.6f\n', res.e_val);
    fprintf('远心点=%.6fAU, 近心点=%.6fAU\n', res.r_max, res.r_min);
    fprintf(['远心点相对误差=%.6f%%, 首圈单步近心点误差=%.15f%%, 全程最大近心点误差=%.10f%%,' ...
        ' 最终圈近心点误差=%.10f%%, 全程平均近心点误差=%.10f%%,近与远误差比值=%.6f\n'], ...
        res.wuca_yuan, res.wuca_jing_first,res.wuca_jing_max, res.wuca_jing_final, res.wuca_jing_mean, res.bizhi_jing_yuan);
    fprintf('周期=%.6f, 周期相对误差=%.6f%%\n', res.T_tuo, res.wuca_zhouqi);
    fprintf('机械能相对误差=%.6f%%，角动量误差=%.6f%%\n', res.wuca_E, res.wuca_J);
    fprintf('机械能偏移=%.6f%%, 角动量偏移=%.6f%%, 角动量方向偏移角度=%.6f度\n', ...
        res.pianyi_E, res.pianyi_J, res.L_jiaodong_deg);
    fprintf('近心点进动角=%.6f度, 理论值=%.6f度，近心点1000周期进动角相对误差=%.6f%%\n', ...
        res.L_jingdong, res.L_jingdong_lilun, res.wuca_jingdong);
    fprintf('计算耗时=%.6fs, 积分步数=%d, 步长拒绝率=%.4f%%\n', ...
        res.time_cost, res.step_num, res.reject_rate);
end

%打印收敛表
fprintf('\n===== S2星（e=0.884649）收敛图核心数据 =====\n');
fprintf('周期节点\t累计积分步数\t近心点进动角相对误差(%%)\t机械能相对误差(%%)\n');
for n=1:length(T_nodes)
    fprintf('%dT\t\t%.0f\t\t\t%.6f\t\t\t\t%.6f\n', ...
        T_nodes(n), conv_steps(n), conv_prec_err(n), conv_energy_err(n));
end

%打印数据维度
fprintf('\n===== 最终验证：Hermite积分器提取的数据维度 =====\n');
fprintf('t维度: %s\n', mat2str(size(s2_hermite_data.t)));
fprintf('h维度: %s\n', mat2str(size(s2_hermite_data.h)));
fprintf('r维度: %s\n', mat2str(size(s2_hermite_data.r)));
fprintf('f维度: %s\n', mat2str(size(s2_hermite_data.f)));
fprintf('LTM误差估计序列已保存，长度=%d\n', length(s2_hermite_data.error));
   

   