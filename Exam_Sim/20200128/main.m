clear
close all
clc

s = tf('s');

%%

Ki = [24 56];       Kn = mean(Ki);
bi = [68 100];      bn = mean(bi);

Gs = 1;
Ga = 100;
Kd = 3;

p = 0;
Gpn = Kn/(1+1.414*s/bn+(s/bn)^2);
Kp = dcgain(Gpn);

%%
Gf = 1/Kd/Gs;
nu = 1;

Dao = 8.5e-3;
pda = 1.75e-2;

Dpo = 3e-3;
pdp = 0;

as = 0.01;
ws = 2000;
pds = 2e-4;
Mt_hf = pds*Gs/as;
Mt_hf_db = mag2db(Mt_hf);
wc_max = ws*10^(Mt_hf_db/40);

S = 0.08;
ts = 0.25;
tr = 0.0625;

Z = -log(S)/sqrt(pi^2+log(S)^2);
Tpo = 1/(2*Z*sqrt(1-Z^2));
Tpo_db = mag2db(Tpo);
Spo = 2*Z*sqrt(2+4*Z^2+2*sqrt(1+8*Z^2))/(sqrt(1+8*Z^2)+4*Z^2-1);
Spo_db = mag2db(Spo);
wn_tr = (pi-acos(Z))/(tr*sqrt(1-Z^2));
wn_ts = -log(0.05)/(ts*Z);
wn = max(wn_ts,wn_tr);

%%
omega = logspace(-2,4,1000);
% Ws
S_II = s*(s/wn^2+2*Z/wn)/(1+2*Z*s/wn+(s/wn)^2);
[magSII,~] = bode(S_II,omega);
magSII = squeeze(magSII);

a = 0.03;
S0 = a*s^(nu+p);
[magS0,~] = bode(S0,omega);
magS0 = squeeze(magS0);

wns = 35;
Zs = 0.82;
z1 = wns^2*a/Spo;
Ws = S0*(1+s/z1)/(1+2*Zs*s/wns+(s/wns)^2);
[magWs,~] = bode(Ws,omega);
magWs = squeeze(magWs);

figure(1)
semilogx(omega,mag2db(magS0),'r--');
grid on, hold on
semilogx(omega,mag2db(magSII),'b--');
semilogx(omega,mag2db(magWs),'r');
yline(Spo_db)
hold off

% Wt
wnt = ws*10^((Mt_hf_db-Tpo_db)/40);
Zt = 0.707;
Wt = Tpo/(1+2*Zt*s/wnt+(s/wnt)^2);
[magWt,~] = bode(Wt,omega);
magWt = squeeze(magWt);
figure(2)
semilogx(omega,mag2db(magWt))
grid on, hold on
yline(Tpo_db), xline(ws), yline(Mt_hf_db)
hold off

% Wu
new = false;
N = 10;

grd = [linspace(Ki(1),Ki(2),N); linspace(bi(1),bi(2),N)];

if false
    cnt = 1;
    matD = zeros(N^2,1000);
end

figure(3)
for ii=1:N
    for jj=1:N
        Gp = grd(1,ii)/(1+1.414*s/grd(2,jj)+(s/grd(2,jj))^2);
        D = Gp/Gpn-1;
        [magD,~] = bode(D,omega);
        magD = squeeze(magD);
        if new
            matD(cnt,:) = magD';
            cnt = cnt+1;
        end
        semilogx(omega,mag2db(magD));
        hold on
    end
end
grid on

if new
    figure(4)
    maxD = max(matD)';
    mod = vpck(maxD,omega);
    fit = fitmag(mod);
    [A,B,C,D] = unpck(fit); 
    [num,den] = ss2tf(A,B,C,D);
    Wu = minreal(zpk(tf(num,den)));
else
    Wu = minreal(zpk(0.98401*(s+53.2)*(s^2+95.74*s+4226)/((s+56.02)*(s^2+138.5*s+9868))));
end

[magWu,~] = bode(Wu,omega);
magWu = squeeze(magWu);
figure(3)
semilogx(omega,mag2db(magWu),'LineWidth',2,'Color','r')
hold off

%%
k = 2;
W1 = 1/Ws;
[magW1,~] = bode(1/W1,omega);
magW1 = squeeze(magW1);

figure(4)
semilogx(omega,mag2db(magW1),'r');
grid on, hold on
semilogx(omega,mag2db(magSII),'b--');
hold off


[mWt,~] = bode(1/Wt,omega);
mWt = squeeze(mWt);
figure(5)
semilogx(omega,mag2db(magWu))
grid on, hold on
semilogx(omega,mag2db(mWt))
hold off
W2 = 1/Wt;

wc =  150;
W1mod = minreal(W1*(s/(s+0.01*wc))^(nu+p));
W2mod = 1/Tpo;

[An,Bn,Cn,Dn] = linmod('generalized_plant');
M = ltisys(An,Bn,Cn,Dn);
M = sderiv(M,2,[1/wnt 0]);
M = sderiv(M,2,[1/wnt 0]);

[gopt,Gcmod] = hinflmi(M,[1 1],0,1e-2,[0 0 0]);
[Ac,Bc,Cc,Dc] = ltiss(Gcmod);
Gcmod = minreal(zpk(ss(Ac,Bc,Cc,Dc)));
Gc = minreal(zpk(Gcmod/s *(s+1.475)*(1+s/2.126e05)),1e-3);

Lnmod = Gcmod*Ga*Gpn*Gs*Gf;
Ln = Gc*Ga*Gpn*Gs*Gf;

Sn = 1/(1+Ln);
Tn = Ln/(1+Ln);

%%
figure(6)
nichols(Ln)
hold on
nichols(Lnmod)
myngridst(Tpo,Spo)

[mWu,~] = bode(1/Wu,omega);
mWu = squeeze(mWu);
[magTn,~] = bode(Tn,omega);
magTn = squeeze(magTn);
figure(7)
semilogx(omega,mag2db(magTn))
grid on, hold on
semilogx(omega,mag2db(mWu))
hold off

[magWuTn,~] = bode(Wu.*Tn,omega);
magWuTn = squeeze(magWuTn);
Hinf_RS = norm(magWuTn,inf)

[magSn,~] = bode(Sn,omega);
magSn = squeeze(magSn);
figure(8)
semilogx(omega,mag2db(magSn))
grid on, hold on
semilogx(omega,mag2db(magWs))
hold off

[magWsSn,~] = bode(1/Ws.*Sn,omega);
magWsSn = squeeze(magWsSn);
Hinf_NP_Sn = norm(magWsSn,inf)

figure(9)
semilogx(omega,mag2db(magTn))
grid on, hold on
semilogx(omega,mag2db(magWt))
hold off

[magWtTn,~] = bode(1/Wt.*Tn,omega);
magWtTn = squeeze(magWtTn);
Hinf_NP_Tn = norm(magWtTn,inf)

%%
figure(10)
step(Tn,[0 0.4])
grid on

Ro_ = 1;
Dao_ = 0;
Dpo_ = 0;
as_ = 0;
Tsim = 20;
out = sim("FCS.slx");
figure(11)
plot(out.er.Time,out.er.Data)
grid on

Ro_ = 0;
Dao_ = Dao;
Dpo_ = 0;
as_ = 0;
Tsim = 20;
out = sim("FCS.slx");
figure(12)
plot(out.yr.Time,out.yr.Data)
grid on

Ro_ = 0;
Dao_ = 0;
Dpo_ = Dpo;
as_ = 0;
Tsim = 20;
out = sim("FCS.slx");
figure(13)
plot(out.yr.Time,out.yr.Data)
grid on

Ro_ = 0;
Dao_ = 0;
Dpo_ = 0;
as_ = as;
Tsim = 0.5;
out = sim("FCS.slx");
figure(14)
plot(out.yr.Time,out.yr.Data)
grid on