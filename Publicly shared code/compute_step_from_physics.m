%PGS层前馈物理约束构造
function h_sug=compute_step_from_physics(st,h_base,GM_sgrA,r_s,T,e_val,k_rel,A_apo_weak)

%默认参数
if nargin<7
        k_rel=3.9; %第五层相对论压缩强度弱场统一值
end
if nargin<8
    A_apo_weak=0.18; %第四层弱场远心放大系数弱场统一值
end

%第一层：瞬时根数反演
%提取位置速度
r_current=norm(st(1:3));
v_current=norm(st(4:6));

%根数感知
%计算比机械能和半长轴（物理意义：轨道能量，决定轨道类型）
energy=0.5*v_current^2-GM_sgrA/r_current;
if abs(energy)>1e-16
    a_current=-0.5*GM_sgrA/energy;%瞬时半长轴
else
    a_current=1e10;%逃逸轨道兜底
end
a_current=max(a_current,1e-6);%确保半长轴为正的

%计算角动量（物理意义：轨道角动量，守恒量，决定轨道平面）
L_vec=cross(st(1:3),st(4:6));
L2=sum(L_vec.^2);

%计算偏心率（不使用滑动平均，直接计算瞬时值）
if a_current>0 && isfinite(a_current)
    temp=L2/(GM_sgrA*a_current);%偏心率核心公式（物理意义：角动量与半长轴的比值）

    %防止数值误差导致根号内为负数
    e_squared=max(0,1-min(temp,1+1e-12));
    e_curr=sqrt(e_squared+eps);
else
    e_curr=0;
end

%第二层：近心点特征时间约束
%基于近心点特征时间设定压缩系数（物理意义：质点穿越近心点的特征时间尺度）
r_min_curr=a_current*(1-e_curr);%瞬时近心距（物理意义：轨道最近点距离）
r_min_curr=max(r_min_curr,1e-8);
v_peri=sqrt(GM_sgrA*(1+e_curr)/r_min_curr);%近心点速度（开普勒公式）
t_peri_char=r_min_curr/v_peri;%近心点特征时间（轨道穿越近心点的特征尺度）
k_theory=t_peri_char/T;%理论压缩系数（物理意义：特征时间占轨道周期的比例）
k=max(0.002,min(0.5,k_theory));%上下限（物理意义：避免过度压缩/无压缩）

%第三层：远近耦合阈控平滑过渡
%统一场强参数（全局共用）
field_strength=r_s/r_min_curr;%弱场→0，强场→0.1-1

%场强自适应近心点压缩/稳态
alpha=3.0;%压缩区扩展系数
r_compress=r_min_curr*(1.0+alpha*field_strength);

%低偏心率保护：压缩区不超过半长轴
r_compress=min(r_compress,a_current);
min_factor=max(0.03,3*k);

%场强自适应远心点放宽
%近心距比动态步长约束,分区域步长压缩（先验约束）
r_peri_region=3.0*r_min_curr;% 定义近心点区域半径
transition_width=2*r_min_curr;%;过渡宽度（放大触发范围使过渡更平缓）

%平滑因子：0 表示完全近心点模式，0.6 表示远心点模式
smooth_factor=0.3*(1+tanh((r_current-r_peri_region)/transition_width));
smooth_factor=max(0.0,min(1.0,smooth_factor));

%远心点放大逻辑
if field_strength<0.001%弱场
    
    %基础步长约束计算
    base_factor=1.0;
    peri_step=h_base*base_factor;

    %远心点放大逻辑
    apo_step=h_base*(1+A_apo_weak*smooth_factor);
    apo_step=min(apo_step,h_base*1.2);
else

    %强场
    base_factor=min(1.0,max(r_current/r_compress,min_factor));
    peri_step=h_base*base_factor;

    %场强自适应衰减
    apo_amp_base=0.3;
    decay_strength=80;%衰减速率：数值越大，强场下放大系数降得越快
    field_excess=max(0,field_strength-0.001);
    apo_amp=apo_amp_base*exp(-decay_strength*field_excess);
    apo_amp=max(0,apo_amp);%上限保护
    apo_step=h_base*(1+apo_amp*smooth_factor);
    apo_step=min(apo_step,h_base*1.2);%硬上限
end

%平滑混合
h_temp=(1-smooth_factor)*peri_step+smooth_factor*apo_step;

%第四层：局部梯度精细压缩
%基于史瓦西半径的相对论压缩因子
if r_current <1.75* r_min_curr && field_strength>1e-6%仅在近心点区域（相对论效应显著区）应用压缩
    local_strength=field_strength*(r_min_curr/r_current);
    rel_compress_factor=1+k_rel*local_strength;%相对论压缩强度
    rel_compress_factor=max(1.0,min(rel_compress_factor,3.0));%限制压缩范围

    %叠加平滑过渡
    rel_smooth=tanh((3*r_min_curr-r_current)/r_min_curr);%近心点越近，平滑因子越接近1
    h_temp=h_temp/(1+(rel_compress_factor-1)*rel_smooth);%渐进式压缩
end

%步长下限保护
h_sug=max(h_temp,1e-8);
end