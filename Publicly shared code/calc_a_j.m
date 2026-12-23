%1PN加加速度推导
function [a,j]=calc_a_j(st,GM,c_AU_year)
x=st(1);
y=st(2);
z=st(3);
vx=st(4);
vy=st(5);
vz=st(6);

%基础几何量计算
r=sqrt(x^2+y^2+z^2);
r_min=1e6/1.495978707e11;%阈值—转换单位为AU
eps_rag=1e-6;%正则化小量
r=max(max(r,r_min),eps_rag);%防止出现奇点截断的数值奇异问题
r2=r^2;  
r3=r^3;  
r5=r^5;
v2=vx^2+vy^2+vz^2;
r_dot_v=x*vx+y*vy+z*vz;
vr=r_dot_v/r;
c2=c_AU_year^2;

%牛顿加速度
ax_N=-GM*x/r3;
ay_N=-GM*y/r3;
az_N=-GM*z/r3;
a_N=[ax_N; ay_N; az_N];

%1PN修正加速度
GM_c2r=GM/(c2*r);
GM_c2r2=GM/(c2*r2);
ax_1PN=ax_N*(1-4*GM_c2r+v2/c2)+4*GM_c2r2*vr*vx;
ay_1PN=ay_N*(1-4*GM_c2r+v2/c2)+4*GM_c2r2*vr*vy;
az_1PN=az_N*(1-4*GM_c2r+v2/c2)+4*GM_c2r2*vr*vz;
a=[ax_1PN;ay_1PN;az_1PN];

%牛顿加加速度计算
adotx_N=-GM*(vx/r3-3*r_dot_v*x/r5);
adoty_N=-GM*(vy/r3-3*r_dot_v*y/r5);
adotz_N=-GM*(vz/r3-3*r_dot_v*z/r5);
adot_N=[adotx_N;adoty_N;adotz_N];

%定义矢量
r_vec=[x;y;z];
v_vec=[vx;vy;vz];

%加加速度求导中间量
a_dot_r=dot(a,r_vec);
a_dot_v=dot(a,v_vec);
dv2_dt=2*a_dot_v;
dvr_dt=(a_dot_r+v2)/r-vr^2/r;

%1PN加加速度计算
A=1-4*GM/(c2*r)+v2/c2;
dot_A=4*GM*vr/(c2*r2)+dv2_dt/c2;
d_Part1=adot_N.*A+a_N.*dot_A;

C=4*GM/c2;
subterm1=(-2*vr^2/r3)*v_vec;
subterm2=(dvr_dt/r2)*v_vec;
subterm3=(vr/r2).*a;
d_Part2=C*(subterm1+subterm2+subterm3);

%总加加速度计算
j_total=d_Part1+d_Part2;

%输出加速度和加加速度
j=[j_total(1);j_total(2);j_total(3)];
end