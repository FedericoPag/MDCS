clear
close all
clc

s = tf('s');

%% Parameters 
Gp = 40/(s^2+3*s+4.5);
Kp = dcgain(Gp);

Gs = 1;
Ga = -0.09;
Dao = 8.5e-3;
Dpo = 3e-3;

as = 1e-2;
ws = 50;

Kd = 1;
Gf = 1/Kd/Gs;

%% Specifications
S0_1 = 3.5e-1;
S0_2 = 1.75e-2/Kp/Dao;
S0_3 = 1e-3/Dpo;

Mt_hf = mag2db(2e-4*Gs/as);
wn_max = 0.5*ws*10^(Mt_hf/40);

Z = abs(log(0.08))/sqrt(log(0.08)^2+pi^2);
Tpo = 1/(2*Z*sqrt(1-Z^2));
Spo = 2*Z*sqrt(2+4*Z^2+2*sqrt(1+8*Z^2))/(sqrt(1+8*Z^2)+4*Z^2-1);

wn1 = (pi-acos(Z))/2.5/sqrt(1-Z^2);
wn2 = abs(log(0.05))/10/Z;


