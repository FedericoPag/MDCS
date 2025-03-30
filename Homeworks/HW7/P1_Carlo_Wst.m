clear 
close all
clc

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

tr=3; 
ts=12; alpha=5; 

wn_tr = (pi-acos(zeta_II))/(tr*sqrt(1-zeta_II^2))
wn_ts = (-log(alpha/100))/(ts*zeta_II)
wn = max([wn_tr, wn_ts])
 
%Weighting function on S(s)
s=tf('s')
nu=0; 
S_II = (s^2+2*zeta_II*wn*s)/(s^2+2*zeta_II*wn*s+wn^2);
S_II=minreal(S_II)

S_star0=0.15; 
S0=s^(nu+p)*S_star0;

%First solution (using second order polynomials)
a=S_star0; 
w11=0.04;
w21=sqrt((Sp0*w11)/a);
WS1 = (a*s^(nu+p)*(1+s/w11)) / (1+(2*0.707/w21)*s+(s/w21)^2);
WS1 = minreal(WS1)

figure(1)
bodemag(S_II, 'b--', S0, 'r--', WS1, 'k');
hold on
yline(Sp0_dB, 'm')
xline(wp)
yline(MS_LF_dB)

z1=0.001; 
p1=8.7e-3;
w22=0.82; 
z2 = (a*w22^2*p1)/(z1*Sp0);
WS2 = (a*s^(nu+p)*(1+s/z1)*(1+s/z2) )/ ((1+s/p1)*(1+(2*0.78/w22)*s+(s/w22)^2)); 
WS2=minreal(WS2)


figure(2)
bodemag(S_II, 'b--', S0, 'r--', WS2, 'k');
hold on
yline(Sp0_dB, 'm')
xline(wp)
yline(MS_LF_dB)

 

%Weighting function on T(s)
wT=2.762
T_II = 1/(1+(2*zeta_II/wn)*s+(s/wn)^2);
T_II = minreal(T_II)
WT = Tp0/(1+(1.414/wT)*s+(s/wT)^2);
WT = minreal(WT)

figure(3)
bodemag(T_II,'b--', WT, 'k')
hold on 
xline(ws); 
yline(MT_HF_dB)

