clear
close all
clc

s = tf('s');

%% Parameters 
Gp = 100/(s^2+5.5*s+4.5);
Kp = dcgain(Gp);

Gs = 1;
Ga = 0.014;
Dao = 1.5e-3;
ap = 16e-2;
wp = 0.03;
as = 2e-1;
ws = 60;

Kd = 1;
Gf = 1/Kd/Gs;

%% Specifications
S0 = 4.5e-3/Kp/Dao;

Ms_lf = mag2db(2e-3/ap);
wn_min = 2*wp*1^(-Ms_lf/40);
Mt_hf = mag2db(8e-4*Gs/as);
wn_max = 0.5*ws*10^(Mt_hf/40);

Z = abs(log(0.12))/sqrt(log(0.12)^2+pi^2);
Tpo = 1/(2*Z*sqrt(1-Z^2));
Spo = 2*Z*sqrt(2+4*Z^2+2*sqrt(1+8*Z^2))/(sqrt(1+8*Z^2)+4*Z^2-1);

wn1 = (pi-acos(Z))*sqrt(sqrt(1+4*Z^4)-2*Z^2)/3/sqrt(1-Z^2);
wn2 = abs(log(0.05)) * sqrt(sqrt(1+4*Z^4)-2*Z^2)/12/Z;

