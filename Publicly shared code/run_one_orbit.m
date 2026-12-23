function result=run_one_orbit(e_val,params,integrator_type,k_rel,A_apo_weak)
%单个偏心率的完整轨道计算（纯计算，无IO）
%输入：e_val = 偏心率；params = 公共参数字典
%输出：result = 包含所有误差、数据的结构体

%默认参数
if nargin<4
    k_rel=3.9;
end
if nargin<5
    A_apo_weak=0.18;
end
%拆解公共参数
GM_sgrA=params.GM_sgrA;
c_AU_year=params.c_AU_year;
c2_AU_year=params.c2_AU_year;
a_AU=params.a_AU;
opts=params.opts;
T_nodes=params.T_nodes;
R_total=params.R_total;
sample_rate=params.sample_rate;

%引入fsolve求解1PN自洽初值与真实极值点
E_target=-GM_sgrA/(2*a_AU);
J_target=sqrt(GM_sgrA*a_AU*(1-e_val^2));
eqs=@(x)[((x(2)^2/2-GM_sgrA/x(1)+(1/c2_AU_year)*(3*x(2)^4/8+3*GM_sgrA*x(2)^2/(2*x(1))+0.5*(GM_sgrA/x(1))^2))-E_target )/abs(E_target);
          ( x(1)*x(2)*(1+(1/c2_AU_year)*(x(2)^2/2+3*GM_sgrA/x(1)))-J_target )/J_target];
opts_fsolve=optimoptions('fsolve','Display','off','TolX',1e-12,'TolFun',1e-12);
    
%解近心点 (用于初始注入)
[x_p,~,~]=fsolve(eqs,[a_AU*(1-e_val),sqrt(GM_sgrA*(1+e_val)/(a_AU*(1-e_val)))],opts_fsolve);
r_min_exact=x_p(1); 
v_tuo_exact=x_p(2);
    
%解远心点 (用于理论基准)
[x_a,~,~]=fsolve(eqs,[a_AU*(1+e_val),sqrt(GM_sgrA*(1-e_val)/(a_AU*(1+e_val)))],opts_fsolve);
r_max_exact=x_a(1);

%初值残差计算
E_1PN_init=v_tuo_exact^2/2-GM_sgrA/r_min_exact+(1/c2_AU_year)*(3*v_tuo_exact^4/8+3*GM_sgrA*v_tuo_exact^2/(2*r_min_exact)+0.5*(GM_sgrA/r_min_exact)^2);
J_1PN_init=r_min_exact*v_tuo_exact*(1+(1/c2_AU_year)*(v_tuo_exact^2/2+3*GM_sgrA/r_min_exact));
res_E=abs((E_1PN_init-E_target)/E_target);
res_J=abs((J_1PN_init-J_target)/J_target);

%初始条件旋转到轨道平面
r_tuoyuanchu=[r_min_exact;0;0];
v_tuoyuanchu=[0;v_tuo_exact;0];
r_tuoyuanchu3d=R_total*r_tuoyuanchu;
v_tuoyuanchu3d=R_total*v_tuoyuanchu;
tuoyuanchu=[r_tuoyuanchu3d;v_tuoyuanchu3d];

%计算周期与积分时长
T_Newton=2*pi*sqrt(a_AU.^3/GM_sgrA);
PN_correction=(GM_sgrA/(c2_AU_year*a_AU))*(1.5-0.5*e_val^2); 
T_1PN=T_Newton*(1+PN_correction);
T=T_1PN;
N_orbits=1000;
t_span=[0,N_orbits*T];

%动态设置opts
opts_run=opts;
if e_val>=0.99
    opts_run.MaxStep=T/1200;
elseif e_val>=0.95
    opts_run.MaxStep=T/800;
elseif e_val>=0.9
    opts_run.MaxStep=T/500;
else
    opts_run.MaxStep=T/200;
end

%初始步长设置
if e_val>=0.99
    InitialStep=T/15000;
elseif e_val>=0.95
    InitialStep=T/10000;
elseif e_val>=0.9
    InitialStep=T/5000;
elseif e_val>=0.88
    InitialStep=T/2000;
elseif e_val>=0.8
    InitialStep=T/1000;
else
    InitialStep=T/200;
end
MinStep=max(T/20000, 1e-8);
opts_run.InitialStep = max(InitialStep, MinStep);

%弱场固定+强场PCHIP
if isfield(params, 'adaptive') && params.adaptive.use_adaptive
    ap = params.adaptive;
    if e_val <= ap.e_thresh
        %弱场平台区：统一固定值
        k_final = ap.k_weak;
        A_final = ap.A_apo_weak;
    else
        % 强场敏感区：PCHIP保形插值
        k_final = pchip(ap.e_strong_nodes, ap.k_strong_nodes, e_val);
        A_final = ap.A_apo_strong;

        % 外插边界保护
        if e_val > max(ap.e_strong_nodes)
            k_final = ap.k_strong_nodes(end);
        end
        if e_val < min(ap.e_strong_nodes)
            k_final = ap.k_strong_nodes(1);
        end
    end
    %全局硬边界保护
    k_final = max(1.0, min(k_final, 6.0));
    A_final = max(0.05, min(A_final, 0.3));
else
    %未开启自适应，使用函数入参
    k_final = k_rel;
    A_final = A_apo_weak;
end

%调用积分器
tic;

switch integrator_type
    %Hermite系列
    case 'PGS-LTE'
        [t1,s1,step_history,error_history,reject_count,total_attempts]=hermite_improve(t_span,tuoyuanchu,GM_sgrA,c_AU_year,opts_run,e_val,k_final,A_final);
    
    case 'Standard_Hermite'
        [t1,s1,step_history,error_history,reject_count,total_attempts]=hermite_standard(t_span,tuoyuanchu,GM_sgrA,c_AU_year,opts_run,e_val);
    
    %ODE 系列
    case 'ode45'
        %构造ODE右端函数
        odefun = @(t,st)rigrd(t,st,GM_sgrA,c_AU_year);
        
        %转换参数格式：自定义opts→odeset
        opts_ode = odeset(...
            'RelTol', opts_run.RelTol, ...
            'AbsTol', [opts_run.AbsTol_r; opts_run.AbsTol_r; opts_run.AbsTol_r; opts_run.AbsTol_v; opts_run.AbsTol_v; opts_run.AbsTol_v], ...
            'MaxStep', opts_run.MaxStep, ...
            'InitialStep', opts_run.InitialStep);
        
        %调用ode45
        [t1, s1]=ode45(odefun,t_span,tuoyuanchu,opts_ode);
        
        %Hermite格式的输出变量
        step_history=diff(t1); %步长序列
        error_history=[]; %ode45无内置LTE误差序列
        reject_count=NaN; %无显式拒绝步统计
        total_attempts=length(t1);
    
    case 'ode113'
        odefun = @(t, st)rigrd(t,st,GM_sgrA,c_AU_year);
        opts_ode = odeset(...
            'RelTol', opts_run.RelTol, ...
            'AbsTol', [opts_run.AbsTol_r; opts_run.AbsTol_r; opts_run.AbsTol_r; opts_run.AbsTol_v; opts_run.AbsTol_v; opts_run.AbsTol_v], ...
            'MaxStep', opts_run.MaxStep, ...
            'InitialStep', opts_run.InitialStep);
        
        [t1, s1]=ode113(odefun,t_span,tuoyuanchu,opts_ode);
        
        step_history=diff(t1);
        error_history=[];
        reject_count=NaN;
        total_attempts=length(t1);
end

time_cost=toc;
step_num=length(t1)-1;
t1=t1(:); 
x=s1(:,1);
y=s1(:,2);
z=s1(:,3);
vx1=s1(:,4);
vy1=s1(:,5); 
vz1=s1(:,6);

%采样绘图数据
sample_rate_temp=max(2, min(sample_rate, floor(length(t1)/500)));
x1=x(1:sample_rate_temp:end);
y1=y(1:sample_rate_temp:end);
z1=z(1:sample_rate_temp:end);
plot_xyz=[x1,y1,z1];

%后处理：误差计算
r_all=sqrt(x.^2+y.^2+z.^2);

%近心点/远心点检测 
if e_val>=0.95
    r_smooth=r_all;
elseif e_val>=0.88
    r_smooth=smoothdata(r_all,'movmean',3);
else
    r_smooth=smoothdata(r_all,'movmean',5);
end

%近心点粗定位
locs_jing=[];
last_t_peri=-inf;
min_dist_time=T/2;
for k=2:length(r_smooth)-1
    if r_smooth(k)<r_smooth(k-1) && r_smooth(k)<r_smooth(k+1)
        if t1(k)-last_t_peri>min_dist_time
            locs_jing(end+1)=k;
            last_t_peri=t1(k);
        end
    end
end

if e_val >= 0.95
    interp_method='pchip';
else
    interp_method='spline';
end

%径向速度连续函数与fzero精确定位
vr_cont=@(tq)interp1(t1,x.*vx1+y.*vy1+z.*vz1,tq,interp_method);
t_jing_period=zeros(length(locs_jing),1);
for k=1:length(locs_jing)
    peakIdx=locs_jing(k);
    start_idx=max(1,peakIdx-3);
    end_idx=min(length(t1),peakIdx+3);
    try
        t_jing_period(k)=fzero(vr_cont,[t1(start_idx),t1(end_idx)]);
    catch
        t_jing_period(k)=t1(peakIdx);
    end
end

%单周期精度：第一个近心点误差
r_jing_first=interp1(t1, r_all,t_jing_period(1),interp_method);
wuca_jing_first=abs(r_jing_first-r_min_exact)/r_min_exact*100;

%长期精度：所有近心点误差统计
num_peri=length(t_jing_period);
wuca_jing_all=zeros(num_peri, 1);
for k=1:num_peri
    r_p_k=interp1(t1,r_all,t_jing_period(k),interp_method);
    wuca_jing_all(k)=abs(r_p_k-r_min_exact)/r_min_exact*100;
end
wuca_jing_max=max(wuca_jing_all); %全程最大近心点误差
wuca_jing_final=wuca_jing_all(end); %最终近心点误差
wuca_jing_mean=mean(wuca_jing_all); %全程平均近心点误差

%远心点检测
is_max=islocalmax(r_smooth,'MinSeparation',min_dist_time);
locs_yuan=find(is_max);
if ~isempty(locs_yuan)
    apo_peakIdx=locs_yuan(locs_yuan>1);
    if ~isempty(apo_peakIdx)
        apo_peakIdx=apo_peakIdx(1);
    else
        apo_peakIdx=locs_yuan(1);
    end
    start_apo=max(1,apo_peakIdx-3);
    end_apo=min(length(t1),apo_peakIdx+3);
    try
        t_apo_exact=fzero(vr_cont,[t1(start_apo),t1(end_apo)]);
    catch
        t_apo_exact=t1(apo_peakIdx);
    end
    r_yuan_exact=interp1(t1,r_all,t_apo_exact,interp_method);
    wuca_yuan=abs(r_yuan_exact-r_max_exact)/r_max_exact*100;
else
    wuca_yuan=0;
end

%近远心点误差比值
if wuca_yuan>1e-6 && wuca_jing_first>1e-6
    bizhi_jing_yuan=wuca_jing_first/wuca_yuan;
else
    bizhi_jing_yuan=0;
end

%周期误差
if length(t_jing_period)>=3
    T_tuo_array=diff(t_jing_period);
    T_mean=median(T_tuo_array);
    T_std=std(T_tuo_array);
    T_tuo_array=T_tuo_array(abs(T_tuo_array-T_mean)<= 3*T_std);
    T_tuo=mean(T_tuo_array);
elseif length(t_jing_period)==2
    T_tuo=diff(t_jing_period);
else
    T_tuo=NaN;
end
wuca_zhouqi=abs(T_tuo-T)/T*100;

%机械能误差
r=sqrt(x.^2+y.^2+z.^2);
v2=vx1.^2+vy1.^2+vz1.^2;
E_newton=0.5*v2-GM_sgrA./r;
delta_1PN=(1/c2_AU_year).*((3/8)*v2.^2+(3/2)*(GM_sgrA./r).*v2+(1/2)*(GM_sgrA./r).^2);
E_1PN=E_newton+delta_1PN;
E_chu=E_1PN(1);
wuca_E=abs(max(E_1PN)-min(E_1PN))/abs(E_chu)*100;
pianyi_E=abs(E_1PN(end)-E_chu)/abs(E_chu)*100;

%角动量误差
Lx=y.*vz1-z.*vy1;
Ly=z.*vx1-x.*vz1;
Lz=x.*vy1-y.*vx1;
L_N=sqrt(Lx.^2+Ly.^2+Lz.^2);
corr_factor=1+(1/c2_AU_year).*(v2/2 + 3*GM_sgrA./r);
J_1PN=L_N.*corr_factor;
J_chu=J_1PN(1);
wuca_J=abs(max(J_1PN)-min(J_1PN))/J_chu*100;
pianyi_J=abs(J_1PN(end)-J_chu)/J_chu*100;

%角动量方向偏移
L_chu_vec=[Lx(1),Ly(1),Lz(1)];
L_end_vec=[Lx(end),Ly(end),Lz(end)];
cos_theta=dot(L_chu_vec,L_end_vec)/(norm(L_chu_vec)*norm(L_end_vec));
cos_theta=max(min(cos_theta,1-1e-12),-1+1e-12);
L_jiaodong_deg=acos(cos_theta)*180/pi;

%近心点进动角误差
if length(t_jing_period)>=3
    omega_jing_exact=zeros(length(t_jing_period), 1);
    for k=1:length(t_jing_period)
        t_peri=t_jing_period(k);
        x_peri=interp1(t1,x,t_peri,interp_method);
        y_peri=interp1(t1,y,t_peri,interp_method);
        z_peri=interp1(t1,z,t_peri,interp_method);
        vx_peri=interp1(t1,vx1,t_peri,interp_method);
        vy_peri=interp1(t1,vy1,t_peri,interp_method);
        vz_peri=interp1(t1,vz1,t_peri,interp_method);
        st_peri=[x_peri;y_peri;z_peri;vx_peri;vy_peri;vz_peri];
        [~,~,~,~,omega_rad,~]=kepler_elements(st_peri, GM_sgrA);
        if ~isnan(omega_rad)
            omega_jing_exact(k)=rad2deg(omega_rad);
        else
            omega_jing_exact(k)=0;
        end
    end
    
    %角度解缠绕
    omega_unwrap=zeros(size(omega_jing_exact));
    omega_unwrap(1)=omega_jing_exact(1);
    for k=2:length(omega_jing_exact)
        delta=omega_jing_exact(k)-omega_unwrap(k-1);
        if delta>180
            omega_unwrap(k)=omega_jing_exact(k)-360;
        elseif delta<-180
            omega_unwrap(k)=omega_jing_exact(k)+360;
        else
            omega_unwrap(k)=omega_jing_exact(k);
        end
        if omega_unwrap(k)<omega_unwrap(k-1)
            omega_unwrap(k)=omega_unwrap(k)+360;
        end
    end
    
    %线性拟合进动率
    valid_idx=2:length(omega_unwrap);
    t_valid=t_jing_period(valid_idx);
    omega_valid=omega_unwrap(valid_idx);
    p=polyfit(t_valid, omega_valid, 1);
    omega_dot=p(1);
    
    %真实平均周期
    N_real=length(t_valid)-1;
    T_real=(t_valid(end)-t_valid(1))/N_real;
    L_jingdong=abs(omega_dot*T_real*N_orbits);
    
    %理论进动角
    delta_phi_rad=6*pi*GM_sgrA^2/(c2_AU_year*J_target^2);
    L_jingdong_lilun=rad2deg(delta_phi_rad)*N_orbits;
    wuca_jingdong=abs(L_jingdong-L_jingdong_lilun)/L_jingdong_lilun*100;
    
    %各周期节点收敛数据
    node_prec=zeros(length(T_nodes),1);
    node_step=zeros(length(T_nodes),1);
    node_energy=zeros(length(T_nodes),1);
    for n=1:length(T_nodes)
        T_target=T_nodes(n)*T;
        idx_jing_target=find(t_jing_period<=T_target,1,'last');
        idx_target_global=find(t1<=T_target,1,'last');
        if ~isempty(idx_target_global)
            node_step(n)=idx_target_global;
        else
            node_step(n)=NaN;
            node_prec(n)=NaN;
            node_energy(n)=NaN;
            continue;
        end
        
        if ~isempty(idx_jing_target) && idx_jing_target>=2
            t_local=t_jing_period(1:idx_jing_target);
            omega_local=omega_unwrap(1:idx_jing_target);
            if length(t_local)>=3
                t_loc_valid=t_local(2:end);
                omega_loc_valid=omega_local(2:end);
                p_loc=polyfit(t_loc_valid, omega_loc_valid, 1);
                T_loc_real=(t_loc_valid(end)-t_loc_valid(1))/(length(t_loc_valid)-1);
                L_jing_node=abs(p_loc(1)*T_loc_real*T_nodes(n));
                L_lilun_node=rad2deg(delta_phi_rad)*T_nodes(n);
                node_prec(n)=abs(L_jing_node-L_lilun_node)/L_lilun_node*100;
            else
                node_prec(n)=NaN;
            end
            E_node=E_1PN(1:idx_target_global);
            node_energy(n)=abs(max(E_node)-min(E_node))/abs(E_node(1))*100;
        else
            node_prec(n)=NaN;
            node_energy(n)=NaN;
        end
    end
else
    wuca_jingdong=NaN;
    node_prec=NaN(length(T_nodes),1);
    node_step=NaN(length(T_nodes),1);
    node_energy=NaN(length(T_nodes),1);
end

%额外数据：近心点区域与完整轨道数据
if abs(e_val-0.884649)<1e-4

    %近心点区域数据
    [r_peri_val,peri_idx]=min(r_all);
    peri_x=x(peri_idx);
    peri_y=y(peri_idx);
    peri_z=z(peri_idx);
    delta_r=0.02 * r_peri_val;
    dist=sqrt((x-peri_x).^2+(y-peri_y).^2+(z-peri_z).^2);
    peri_win_idx=find(dist<=delta_r);
    if isempty(peri_win_idx)
        peri_win_idx=peri_idx;
    end
    
    peri_data.r_peri=r_peri_val;
    peri_data.hermite_x=x(peri_win_idx);
    peri_data.hermite_y=y(peri_win_idx);

    %步长索引截断：step_history长度为N-1，最大索引不超过length(t1)-1
    valid_step_idx=peri_win_idx(peri_win_idx<=length(step_history));
    if ~isempty(step_history) && ~isempty(valid_step_idx)
        peri_data.hermite_steps=step_history(valid_step_idx);
    else
        %防止末尾越界，最多取到length(t1)
        end_idx=min(peri_win_idx(end)+1, length(t1));
        peri_data.hermite_steps=diff(t1([peri_win_idx;end_idx]));
    end
    peri_data.hermite_sample_idx=1:5:length(peri_win_idx);
    
    %完整hermite数据与真近点角向量化计算
    hermite_data.t=t1;
    hermite_data.h=step_history;
    hermite_data.r=r_all;
    
    Lx_f=y.*vz1-z.*vy1;
    Ly_f=z.*vx1-x.*vz1;
    Lz_f=x.*vy1-y.*vx1;
    L_mag_f=sqrt(Lx_f.^2+Ly_f.^2+Lz_f.^2);
    ex_f=(vy1.*Lz_f-vz1.*Ly_f)/GM_sgrA-x./r_all;
    ey_f=(vz1.*Lx_f-vx1.*Lz_f)/GM_sgrA-y./r_all;
    ez_f=(vx1.*Ly_f-vy1.*Lx_f)/GM_sgrA-z./r_all;
    e_mag_f=sqrt(ex_f.^2+ey_f.^2+ez_f.^2);
    cx_f=ey_f.*z-ez_f.*y;
    cy_f=ez_f.*x-ex_f.*z;
    cz_f=ex_f.*y-ey_f.*x;
    sin_f=(Lx_f.*cx_f + Ly_f.*cy_f + Lz_f.*cz_f)./(L_mag_f.*e_mag_f.*r_all);
    cos_f=(ex_f.*x + ey_f.*y + ez_f.*z)./(e_mag_f.*r_all);
    valid_f=(L_mag_f>1e-12) & (e_mag_f>1e-12);
    f_series=nan(size(r_all));
    f_series(valid_f)=mod(atan2(sin_f(valid_f),cos_f(valid_f)),2*pi);
    hermite_data.f=f_series;
    hermite_data.error=error_history;
    
    conv_data.steps=node_step;
    conv_data.prec_err=node_prec;
    conv_data.energy_err=node_energy;
else
    peri_data=struct();
    hermite_data=struct();
    conv_data=struct();
end

%组装输出结果
result.e_val=e_val;
result.r_min=r_min_exact; %近心点位置
result.r_max=r_max_exact; %远心点位置
result.wuca_yuan=wuca_yuan;
result.wuca_jing_first=wuca_jing_first; %第一圈近心点误差
result.wuca_jing_max=wuca_jing_max; %最大近心点误差
result.wuca_jing_final=wuca_jing_final; %最终近心点误差
result.wuca_jing_mean=wuca_jing_mean;%全程平均近心点误差
result.bizhi_jing_yuan=bizhi_jing_yuan;
result.T_tuo=T_tuo;
result.wuca_zhouqi=wuca_zhouqi;
result.wuca_E=wuca_E;
result.pianyi_E=pianyi_E;
result.wuca_J=wuca_J;
result.pianyi_J=pianyi_J;
result.L_jiaodong_deg=L_jiaodong_deg;
result.L_jingdong=L_jingdong; %数值进动角
result.L_jingdong_lilun=L_jingdong_lilun; %理论进动角
result.wuca_jingdong=wuca_jingdong;
result.res_E=res_E; %能量初值残差
result.res_J=res_J; %角动量初值残差
result.time_cost=time_cost;
result.step_num=step_num;
result.reject_count=reject_count;
result.total_attempts=total_attempts;
result.reject_rate=reject_count/total_attempts*100; %步长拒绝率
result.plot_xyz=plot_xyz;
result.peri_data=peri_data;
result.hermite_data=hermite_data;
result.conv_data=conv_data;
end


