%%
% Nume si prenume: TODO
%

clearvars
clc

%% Magic numbers (replace with received numbers)
m = 6; 
n = 1; 

%% Process data (fixed, do not modify)
a1 = 2*(0.15+(m+n/20)/30)*(1000+n*300);
a2 = (1000+n*300);
b0 = (2.2+m+n)/5.5;

rng(m+10*n)
x0_slx = [(-1)^n*(-m/10-rand(1)*m/5); (-1)^m*(n/20+rand(1)*n/100)];

%% Experiment setup (fixed, do not modify)
Ts = 20/a1/1e4; % fundamental step size
Tfin = 36/a1*10; % simulation duration

gain = 15;
umin = -gain; umax = gain; % input saturation
ymin = -b0*gain/1.8; ymax = b0*gain/1.8; % output saturation

whtn_pow_in = 1e-9*5*(((m-1)*5+n)/5)/2; % input white noise power and sampling time
whtn_Ts_in = Ts*3;
whtn_seed_in = 23341+m+2*n;
q_in = (umax-umin)/pow2(9); % input quantizer (DAC)

whtn_pow_out = 1e-8*5*(((m-1)*8+n)/5)/2; % output white noise power and sampling time
whtn_Ts_out = Ts*5;
whtn_seed_out = 23342-m-2*n;
q_out = (ymax-ymin)/pow2(9); % output quantizer (ADC)

u_op_region = -(m+n/5)/2; % operating point

%% Input setup (can be changed/replaced/deleted)
wf=2*pi/0.0051
fmin= wf/2/pi/50;
fmax=wf/2/pi*3;
Ain=2;



%% Data acquisition (use t, u, y to perform system identification)
out = sim("circuit_electric_chirp_R2022b.slx");

t = out.tout;
u = out.u;
y = out.y;

plot(t,u,t,y)
shg

%% System identification

%Ay=(-1.79687+8.65767)/2;
%Au=2;
%K=Ay/Au
i1=160836;
i2=161251;
i3=162484;
i4=163831;
yst=mean(y(i1:i4));
ust=-(m+n/5)/2;
K=yst/ust;


wr=pi/(0.11886-0.115899)
Ayr=(-0.217803+10.1823)/2
Aur=2;
Mr=Ayr/Aur
r= roots([4*Mr^2,0,-4*Mr^2,0,K^2])
zeta= 0.3813
wn=wr/sqrt(1-2*zeta^2)

A=[0,1;-wn^2,-2*zeta*wn];
 B=[0;K*wn^2];
 C=[1,0];
 D=0;

 sys=ss(A,B,C,D);
 y_sim2=lsim(sys,u,t,[y(1),0]);
  figure
 plot(t,u,t,y,t,y_sim2)

 J=1/sqrt(length(t))*norm(y-y_sim2)
 eMPN=norm(y-y_sim2)/norm(y-mean(y))*100