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
Tfin = 36/a1; % simulation duration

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
u0 = 0;     % fixed
ust = 3;  % must be modified (saturation)
t1 = 12/a1; % recommended 

%% Data acquisition (use t, u, y to perform system identification)
out = sim("circuit_electric_R2022b.slx");

t = out.tout;
u = out.u;
y = out.y;

plot(t,u,t,y)
shg

%% System identification
i1=4385;
i2=5550;
i3=10230;
i4=11765;

u_0=mean(u(i1:i2));
u_st=mean(u(i3:i4));
y_0=mean(y(i1:i2));
y_st=mean(y(i3:i4));

K= (y_st-y_0)/(u_st-u_0)+0.02

i5=6000;
i6=12000;

t_aux=t(i5:i6);
y_aux=y(i5:i6);


figure
plot(t_aux,abs(y_aux-y_st))

i7=21;
i8=1182;
i9=2346;

t_reg=t_aux([i7,i8,i9]);
y_reg=log(abs(y_aux([i7,i8,i9])-y_st));

figure
plot(t_reg,y_reg)

theta= inv([sum(t_reg.^2),sum(t_reg);sum(t_reg),length(t_reg)])*[sum(t_reg.*y_reg);sum(y_reg)];
 Re=theta(1)

 %Imag(s)

 i10=6000;
 i11=7156;


 Tosc=2*(t(i11)-t(i10))
 Im=2*pi/Tosc

 wn=sqrt(Re^2+Im^2);
 zeta=-Re/wn;
 %%Validare

 H=tf(K*wn^2,[1,2*zeta*wn,wn^2]);

 y_sim=lsim(H,u,t);
 figure
 plot(t,u,t,y)
 hold on 
 plot(t,y_sim)

 A=[0,1;-wn^2,-2*zeta*wn];
 B=[0;K*wn^2];
 C=[1,0];
 D=0;

  sys=ss(A,B,C,D);
 y_sim2=lsim(sys,u,t,[y(1),0]);
  figure
 plot(t,u,t,y)
 hold on 
 plot(t,y_sim2)

 J=1/sqrt(length(t))*norm(y-y_sim2)
 eMPN=norm(y-y_sim2)/norm(y-mean(y))*100

