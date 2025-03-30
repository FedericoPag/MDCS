clear
close all
clc

s=tf('s');

%%
p=1; 
Kp=12.5; 
Gs=1; 
Ga=0.095; 

%Requirement (S1)
Kd=1; 
Gf=1/(Gs*Kd); 

%Requirement (S2) 
rho_r=1.5e-1; 
R0=1; 
S_star0_S2 = rho_r/(Kd*R0)

%Requirement (S3)
rho_a= 1.5e-2; 
Da0=5.5e-3; 
S_star0_S3 = (rho_a)/(Kp*Da0)

%Requirement (S4)
rho_p=5e-4; 
ap=2e-2; 
wp=0.02; 
MS_LF=rho_p/ap
MS_LF_dB=20*log10(MS_LF)

%Requirement (S5)
rho_s=5e-4; 
ws=40; 
as=1e-1;
MT_HF=(rho_s*Gs)/as
MT_HF_dB=20*log10(MT_HF)

%Requirement (S6)-(S8)
sovr=0.1;
zeta_II = abs(log(sovr))/sqrt(pi^2+(log(sovr))^2);

Tp0=1/(2*zeta_II*sqrt(1-zeta_II^2))
Tp0_dB=20*log10(Tp0)

Sp0=(2*zeta_II*sqrt(2+4*zeta_II^2+2*sqrt(1+8*zeta_II^2)))/...
    (sqrt(1+8*zeta_II^2)+4*zeta_II^2-1)
Sp0_dB=20*log10(Sp0)

%%
%Parameter Uncertainty Intervals (PUIs)
K = [9; 16];
p1=[0.55;1.05]; 
p2=[1.9;3.1]; 

%central estimates for the parameters
Kn= (K(1)+K(2))/2; 
p1n= (p1(1)+p1(2))/2; 
p2n=(p2(1)+p2(2))/2;

%Definition of the nominal model
Gpn= minreal(Kn/(s*(1+s/p1n)*(1+s/p2n)));

Ws = (1.361*s^3+0.8788*s^2+0.0008775*s)/(s^3+1.288*s^2+0.6835*s+0.00585);
Wt = 8/(s^2+3.905*s+7.629);
Wu = 1.0832*(s+2.463)*(s+0.5855)*(s+0.2128)/(s+3.285)/(s+1.329)/(s+0.2726);
Wu_inv = inv(Wu);

figure(1)
bodemag(Ws, 'r--', Wt, 'g--', Wu, 'y--', Wu_inv, 'm--');
grid on, hold on


