clear
close all
clc

%% Parameters
s = tf('s');
Gp = 40/(s^3+3*s^2+4.5*s);
p = 1;
Kp = dcgain(s^p*Gp);

Gs = 3;
Ga = -0.27;
Dao = 8.5e-3;
Dpo = 3e-3;
as = 1e-2;
ws = 50;

%% Specifications
% S1
Kd = 3;
Gf = 1/Kd/Gs;

% S2
pr = 3.5e-1;
S0_1 = pr/Kd; 

% S3
pda = 1.75e-2;
S0_2 = pda/Kp/Dao;

% S4
pdp = 0.375;
S0_3 = pdp/2/Dpo;

% S5
pds = 3.3e-5;
Mt_hf = mag2db(pds*Gs/as);

% S6-7-8
S = 0.09;
Z = abs(log(S)/sqrt(log(S)^2+pi^2));
Tpo = 1/(2*Z*sqrt(1-Z^2));
Spo = 2*Z*sqrt(2+4*Z^2+2*sqrt(1+8*Z^2))/(sqrt(1+8*Z^2)+4*Z^2-1);

tr = 2.35;
wn1 = (pi-acos(Z))/(tr*sqrt(1-Z^2));

ts = 8;
alpha = 0.05;
wn2 = abs(log(alpha))/ts/Z;

%% Weighting functions
wn = wn1;
S0 = S0_3;
v = 1;
S2 = s*(s/wn^2+2*Z/wn)/(1+2*Z*s/wn+s^2/wn^2);
Sp = s/s*Spo;


figure(1)
bodemag(Ws,S2,Sp)
grid
