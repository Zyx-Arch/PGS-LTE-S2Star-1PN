%PGS-LTE耦合的自适应4阶Hermite相对论轨道积分器
function[t_out,st_out,step_history,error_history,reject_count,total_attempts]=hermite_improve(t_span,st0,GM_sgrA,c_AU_year,opts,e_val,k_rel,A_apo_weak)
t_start=t_span(1);
t_end=t_span(2);

% 默认参数兼容旧调用
if nargin<7
    k_rel=3.9;
end
if nargin<8
    A_apo_weak=0.18;
end

%参数检验
if isfield(opts,'MaxStep')
    MaxStep=opts.MaxStep;
else
    MaxStep=1e3; 
end
if isfield(opts,'RelTol')
    RelTol=opts.RelTol;
else
    RelTol=1e-6;
end

%拆分绝对容差，分别给位置和速度
if isfield(opts,'AbsTol_r')
    AbsTol_r=opts.AbsTol_r;
else
    AbsTol_r=1e-9; %位置默认容差
end
if isfield(opts,'AbsTol_v')
    AbsTol_v=opts.AbsTol_v;
else
    AbsTol_v=1e-12; %速度默认容差（通常设得比位置更小）
end

%自动估算初始步长：基于轨道周期
r0=norm(st0(1:3));
v0=norm(st0(4:6));
a=1/(2/r0-v0^2/GM_sgrA);
T=2*pi*sqrt(a^3/GM_sgrA);
if isfield(opts, 'InitialStep')
    h=opts.InitialStep;
else
    h=T/200;
end

%最小步长（避免过小）
r_s=2*GM_sgrA/(c_AU_year^2);
MinStep=T/1e7;
h=max(h,MinStep);

%安全系数和最大步长变化
safety=0.9;
max_h_change=2.0;
min_h_change=0.5;

%增加循环保护（防止无限迭代）
max_iter=2e7; 
max_attempts=3e7;
iter_count=0;
step_num=0;
reject_count=0;%被拒绝的步数
total_attempts=0;%总尝试步数（含被拒绝和接受的步数）

%初始分配容量
capacity=500000;

%初始化输出
t_out=zeros(1,capacity);
st_out=zeros(capacity,6);
error_history=zeros(1,capacity-1);
step_history=zeros(1,capacity-1);

%步长历史记录
step_idx=1;
t_out(1)=t_start; 
st_out(1,:)=st0';

%状态初始化
t=t_start;
st=st0;
[a0,j0]=calc_a_j(st,GM_sgrA,c_AU_year);

%Hermite核心循环
while t<t_end && iter_count<max_iter && step_num<max_attempts
    iter_count=iter_count +1;
    step_num=step_num +1;

    %调用动力学引导步长约束
    h0=compute_step_from_physics(st,h,GM_sgrA,r_s,T,e_val,k_rel,A_apo_weak);  

    %设置步长范围
    h0=min(h0,t_end-t);%步长不能超过剩余时间，避免超出最终时间
    h0=max(h0,MinStep);
    h0=min(h0,MaxStep);

    %提取当前状态
    r_curr=st(1:3);
    v_curr=st(4:6);

    %预测下一步状态行,泰勒展开至3阶，近似下一步状态
    r1_pred=r_curr+v_curr*h0+0.5*a0*h0^2+(1/6)*j0*h0^3;
    v1_pred=v_curr+a0*h0+0.5*j0*h0^2;
    st1_pred=[r1_pred;v1_pred];

    %计算t+h时刻的真实加速度，用于误差估计
    [a1_pred,j1_pred]=calc_a_j(st1_pred,GM_sgrA,c_AU_year);
   
    %4阶Hermite校正步公式
    v_corr=v_curr+(a0+a1_pred)*h0/2-(j1_pred-j0)*h0^2/12;
    r_corr=r_curr+(v_curr+v_corr)*h0/2+(a0-a1_pred)*h0^2/12;
    st_corr=[r_corr;v_corr];
     
    %误差估计（基于预测与校正的差异）
    err_pos=norm(r_corr-r1_pred)/(AbsTol_r+RelTol*norm(r_corr));
    err_vel=norm(v_corr-v1_pred)/(AbsTol_v+RelTol*norm(v_corr));

    %计算各自对应的缩放因子(位置O(h^4)->1/4;速度O(h^3)->1/3)
    factor_pos=(1/err_pos)^(1/4);
    factor_vel=(1/err_vel)^(1/3);

    %取最保守的因子（确保两者都不超限）
    factor=min(factor_pos,factor_vel)*safety;

    %保留误差最大值用于记录
    err_est=max(err_pos, err_vel);
    
    %步长拒绝逻辑
    if err_pos>1 || err_vel>1
        reject_count=reject_count+1;%统计被拒绝次数

        %步长过大，拒绝
        h=h0*max(min_h_change,factor);
        h=max(h,MinStep);
        total_attempts=total_attempts+1;%本次尝试（被拒绝）计入总数
        continue;
    else
        total_attempts=total_attempts+1;%本次尝试（被接受）计入总数

        % 接受步长
        t=t+h0;
        st=st_corr;
        [a0,j0]=calc_a_j(st,GM_sgrA,c_AU_year);
        error_history(step_idx)=err_est;

        %如果存储空间不足，则自动扩容
        if step_idx+1>capacity
            new_capacity=2*capacity;
            t_out(1,new_capacity)=0;
            st_out(new_capacity,6)=0;
            error_history(1,new_capacity-1)=0;
            step_history(1,new_capacity-1)=0;
            capacity=new_capacity;
        end
        
        %记录输出
        if step_idx<=max_attempts
            step_history(step_idx)=h0;
            t_out(step_idx+1)=t; 
            st_out(step_idx+1,:)=st';
            step_idx=step_idx+1;
        end
        
        %计算下一步步长（结合物理约束）
        h_next=h0*min(max_h_change,factor);
        h_next=max(MinStep,min(MaxStep,h_next));

        %物理约束限制下一步步长
        h=compute_step_from_physics(st,h_next,GM_sgrA,r_s,T,e_val,k_rel,A_apo_weak);
        h=max(h, MinStep);
    end
end

    %截断步长历史到实际长度
    t_out=t_out(1:step_idx);
    st_out=st_out(1:step_idx,:);
    step_history=step_history(1:step_idx-1);
    error_history=error_history(1:step_idx-1);

    %若total_attempts未与step_num完全同步,用step_num修正
    if total_attempts==0
        total_attempts=step_num;
    end
end