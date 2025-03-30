clear
close all
clc

s = tf('s');

%% Parameters
Gp = 25 / (s^3+3.3*s^2+2*s);

Gs = 1;
Ga = 0.095;
Gr = 1;
Dao = 5.5e-3;
ap = 2e-2;
as = 1e-1;
Kd = 1;
Ro = 1;
Gf = 1/Kd/Gs;

Kp = dcgain(s*Gp);

%% Specifications
Kc1 = abs(Kd^2*Ro/(Kp*Ga*1.5e-1));
Kc2 = abs(Dao*Kd/(Ga*1.5e-2));

Ms_lf = 5e-4/ap;
Ms_lf_dB = mag2db(Ms_lf);
wL = 0.02 * 10^(-Ms_lf_dB/40);

Mt_hf = 5e-4*Gs/as;
Mt_hf_dB = mag2db(Mt_hf);
wH = 40 * 10*(Mt_hf_dB/40);

Z = abs(log(0.1))/sqrt(pi^2+log(0.1)^2);
Tp = 1/(2*Z*sqrt(1-Z^2));
Sp = 2*Z*sqrt(2+4*Z^2+2*sqrt(1+8*Z^2)) / (4*Z^2-1+sqrt(1+8*Z^2));

wc_lim1 = (pi-acos(Z))*sqrt(sqrt(1+4*Z^4)-2*Z^2)/3/sqrt(1-Z^2);
wc_lim2 = abs(log(0.05)) * sqrt(sqrt(1+4*Z^4)-2*Z^2)/12/Z;

%% Scelta segno Kc
Kc = 6;
nu = 0;

Li = Gp*Kc/s^nu*Ga*Gs*Gf;

figure(1)
bode(Li)
grid

[num,den] = tfdata(Li, 'v');
figure(2)
nyquist1(num,den);
grid

%%  Controller Design
wc = 0.8;

% Lead Network
wn = 1;
md = 11;
zd = wc/wn;
Rd = (1+s/zd)/(1+s/(md*zd));

% Lag Network
wn = 500;
mi = 10^(18.5/20);
zi = wc/wn;
Ri = (1+s/(mi*zi))/(1+s/zi);

L = Li * Rd * Ri;

figure(3);
myngridst(Tp, Sp);
nichols(L);
nichols(L, wc, 'X');

Gc = minreal(zpk(Kc/s^nu * Rd * Ri));

%% Check specifications
S = minreal(zpk(1/(1+L)));
T = minreal(zpk(L/(1+L)));

Gry = T * Kd;
figure(4);
step(Gry);
grid;

[m1, ph1] = bode(T, 40);
m1 = mag2db(m1);

[m2, ph2] = bode(S, 0.02);
m2 = mag2db(m2);