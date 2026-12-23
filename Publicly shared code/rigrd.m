%定义dst函数，便于后续求解微分方程
function dst=rigrd(t,st,GM,c_AU_year)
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
r3=r^3;
r2=r^2;
v2=vx^2+vy^2+vz^2;
vr=(x*vx+y*vy+z*vz)/r;

%牛顿加速度计算
ax=-GM*x/r3;
ay=-GM*y/r3;
az=-GM*z/r3;
c2=c_AU_year^2;
GM_c2r=GM/(c2*r);
GM_c2r2=GM/(c2*r2);

%1PN修正加速度计算
ax_1PN=ax*(1-4*GM_c2r+v2/c2)+4*GM_c2r2*vr*vx;
ay_1PN=ay*(1-4*GM_c2r+v2/c2)+4*GM_c2r2*vr*vy;
az_1PN=az*(1-4*GM_c2r+v2/c2)+4*GM_c2r2*vr*vz;

%微分方程输出
dxdt=vx;
dydt=vy;
dzdt=vz;
dvxdt=ax_1PN;
dvydt=ay_1PN;
dvzdt=az_1PN;
dst=[dxdt;dydt;dzdt;dvxdt;dvydt;dvzdt];
end