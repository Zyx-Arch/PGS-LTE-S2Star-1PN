%定义开普勒轨道要素计算函数（为后续近心点进动角做基础）
function[a,e,i,Omega,omega,f]=kepler_elements(st,GM)%a为半长轴,e为偏心率,i为倾角,Omega为升交点赤经,omega为近心点幅角,f为真近点角
x=st(1);
y=st(2);
z=st(3);
vx=st(4);
vy=st(5);
vz=st(6);

%位置和速度矢量与模长
r=[x;y;z];
v=[vx;vy;vz];
r_mag=norm(r);
v_mag=norm(v);
if r_mag<1e-6||v_mag<1e-6
    a=NaN;
    e=NaN;
    i=NaN;
    Omega=NaN;
    omega=NaN;
    f=NaN;
    return;
end

%角动量矢量
L=cross(r,v);
L_mag=norm(L);
if L_mag<1e-6
    a=inf;
    e=1;
    i=0;
    Omega=0;
    omega=0;
    f=0;
    return;
end

%偏心率矢量
e_vec=(cross(v,L)/GM)-(r/r_mag);
e=norm(e_vec);

%半长轴
a=1/(2/r_mag-v_mag^2/GM);

%轨道倾角:h与z轴夹角
i=acos(clamp(L(3)/L_mag,-1+1e-12,1-1e-12));%留余量防acos(±1)数值警告

%升交点赤经:升交点矢量n与偏心率矢量e_vec的夹角
K=[0;0;1]; 
n=cross(K,L);
n_mag=norm(n);
if n_mag<1e-12
   Omega=0;%赤道轨道，升交点赤经为0
else
    Omega=mod(atan2(n(2),n(1)),2*pi);
end

%圆轨道近心点方向和真近点角无定义
if e<1e-12
    omega=NaN;
    f=NaN;
    return;
end

%近心点幅角
if n_mag<1e-12

    %赤道轨道：升交点方向退化，改用参考x轴定义
    omega=atan2(e_vec(2), e_vec(1));
else
    cos_omega=dot(n,e_vec)/(n_mag*e);

    sin_omega=dot(L,cross(n,e_vec))/(L_mag*n_mag*e);

    omega=atan2(sin_omega,cos_omega);
end
omega=mod(omega,2*pi);

%真近点角:位置矢量r与偏心率矢量e_vec的夹角
cos_f=dot(e_vec,r)/(e*r_mag);
sin_f=dot(L,cross(e_vec,r))/(L_mag*e*r_mag);
f=mod(atan2(sin_f,cos_f),2*pi);
end