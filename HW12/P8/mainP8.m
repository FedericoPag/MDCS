clear
close all
clc

s = tf('s');

%% Parameters
Ki = [-20 -10];     Kn = mean(Ki);
p1i = [0.8 1.2];    p1n = mean(p1i);
p2i = [1.6 2.4];    p2n = mean(p2i);

Gpn = Kn/(s*(1+s/p1n)*(1+s/p2n));
p = 1;

Kp = dcgain(s^p*Gpn);

Gs = 10;
Ga = 0.06;
Kd = 10;

%% Specifications
% S1
Gf = 1/Kd/Gs;

% S2
Ro = 1;
pr = 2.5e-1;
S0_star_S2 = pr/Kd/Ro;

% S3
Dao = 2.5e-3;
pda = 0.01;
S0_star_S3 = pda/Kp/Dao;

% S4
Dpo = 8.5e-3;
pdp = 0.94;
S0_star_S4 = pdp/(2*Dpo);
nu = 1;

% S5
as = 5e-2;
ws = 40;
pds = 1.6e-5;
Mt_hf = Gs*pds/as;
Mt_hf_db = mag2db(Mt_hf);

wc_max = 1/2*ws*10^(Mt_hf_db/40);

% S6-7-8
S = 0.14;
tr = 2.6;
ts = 13;
Z = -log(S)/sqrt(pi^2+log(S)^2);
Tpo = 1/(2*Z*sqrt(1-Z^2));
Tpo_db = mag2db(Tpo);
Spo = 2*Z*sqrt(2+4*Z^2+2*sqrt(1+8*Z^2))/(sqrt(1+8*Z^2)+4*Z^2-1);
Spo_db = mag2db(Spo);
wn_tr = (pi-acos(Z))/(tr*sqrt(1-Z^2));
wn_ts = -log(0.05)/ts/Z;

wn = max(wn_ts,wn_tr);

%% Weighting functions
% Ws
omega = logspace(-3,3,1000);

S_II = minreal(zpk(s*(s+2*Z)/wn/((s/wn)^2+2*Z*s/wn+1)));
[magSII,~] = bode(S_II,omega);
magSII = squeeze(magSII);

a = S0_star_S4;
S0 = s^(nu+p)*a;
[magS0,~] = bode(S0,omega);
magS0 = squeeze(magS0);

p1 = 0.02;
wns = wn;
Zs = 0.82;
z1 = a*wns^2*p1/Spo;
Ws = minreal(zpk(S0*(1+s/z1) / (1+s/p1)/(1+2*Zs*s/wns+(s/wns)^2)));
[magWs,~] = bode(Ws,omega);
magWs = squeeze(magWs);

figure(1)
semilogx(omega,mag2db(magS0),'r--');
grid on, hold on
yline(Spo_db)
semilogx(omega,mag2db(magSII),'b--');
semilogx(omega,mag2db(magWs),'r');
hold off

% Wt
Zt = 0.707;
wnt = ws*10^((Mt_hf_db-Tpo_db)/40);
Wt = minreal(zpk(Tpo/((s/wnt)^2+2*Zt*s/wnt+1)));

[magWt,~] = bode(Wt,omega);
magWt = squeeze(magWt);

figure(1)
semilogx(omega,mag2db(magWt),'r');
grid on, hold on
yline(Tpo_db)
xline(ws)
yline(Mt_hf_db)
hold off

% Wu
new = false;
N = 10;
gridD = [linspace(Ki(1),Ki(2),N);linspace(p1i(1),p1i(2),N);linspace(p2i(1),p2i(2),N)];

cnt = 1;
if new
    matD = zeros(1000);
end

figure(3)
for ii=1:N
    for jj=1:N
        for kk=1:N
            Gp = gridD(1,ii)/(s*(1+s/gridD(2,jj))*(1+s/gridD(3,kk)));
            D = Gp/Gpn-1;
            [magD,~] = bode(D,omega);
            magD = squeeze(magD);
            if new
                matD(cnt,:) = magD';
            end
            cnt = cnt+1;
            semilogx(omega,mag2db(magD));
            grid on, hold on
        end
    end
end

if new
    figure(4)
    maxD = max(matD)';
    mod = vpck(maxD,omega);
    fit = fitmag(mod);
    [A,B,C,D] = unpck(fit);
    [num,den] = ss2tf(A,B,C,D);
    Wu = minreal(zpk(tf(num,den)))
else
    Wu = 0.92063*(s+281.9)*(s+1.744)*(s+0.595) / ((s+282.2)*(s+2.394)*(s+1.196));
end

[magWu,~] = bode(Wu,omega);
magWu = squeeze(magWu);
figure(3)
semilogx(omega,mag2db(magWu),'LineWidth',2,'Color','r');
hold off

%% Hinf LMI
W1 = 1/Ws;

[mWt,~] = bode(1/Wt,omega);
mWt = squeeze(mWt);

figure(5)
semilogx(omega,mag2db(magWu));
grid on, hold on
semilogx(omega,mag2db(mWt));
hold off

W2 = 1/Wt;

wc = 1;
W1mod = minreal(W1*(s/(s+0.01*wc))^(nu+p));
W2mod = 1/Tpo;

[An,Bn,Cn,Dn] = linmod("generalized_plant");
M = ltisys(An,Bn,Cn,Dn);
M = sderiv(M,2,[1/wnt 0]);
M = sderiv(M,2,[1/wnt 0]);

[gopt,Gcmod] = hinflmi(M,[1 1],0,1e-2,[0 0 0]);
[Ac,Bc,Cc,Dc] = ltiss(Gcmod);
Gcmod = minreal(zpk(ss(Ac,Bc,Cc,Dc)));
Gc = minreal(zpk(Gcmod/s*(s^2+0.01593*s+6.54e-05)/(s+2.057e-05)),1e-2);

Lnmod = Gcmod*Ga*Gpn*Gs*Gf;
Ln = Gc*Ga*Gpn*Gs*Gf;

Sn = 1/(1+Ln);
Tn = Ln/(1+Ln);

%% w-domain
% Nominal stability
figure(6)
nichols(Lnmod);
hold on
nichols(Ln);
myngridst(Tpo,Spo)
hold off

%Robust stability
[mWu,~] = bode(1/Wu,omega);
mWu = squeeze(mWu);
[magTn,~] = bode(Tn,omega);
magTn = squeeze(magTn);

figure(7)
semilogx(omega,mag2db(mWu));
grid on, hold on
semilogx(omega,mag2db(magTn));
hold off

[magWuTn,~] = bode(Wu.*Tn,omega);
magWuTn = squeeze(magWuTn);

Hinf_RS = norm(magWuTn,inf)

% Nominal performance
[magSn,~] = bode(Sn,omega);
magSn = squeeze(magSn);
figure(8)
semilogx(omega,mag2db(magWs));
grid on, hold on
semilogx(omega,mag2db(magSn));
hold off

[magWsSn,~] = bode(1/Ws.*Sn,omega);
magWsSn = squeeze(magWsSn);

Hinf_RP_Sn = norm(magWsSn,inf)

figure(9)
semilogx(omega,mag2db(magWt));
grid on, hold on
semilogx(omega,mag2db(magTn));
hold off

[magWtTn,~] = bode(1/Wt.*Tn,omega);
magWtTn = squeeze(magWtTn);

Hinf_RP_Tn = norm(magWtTn,inf)

%% Time domain
figure(10)
step(Tn)
grid on

Ro_ = Ro;
Dao_ = 0;
Dpo_ = 0;
as_ = 0;
Tsim = 400;
out = sim("FCS.slx");
figure(11)
plot(out.er.Time,out.er.Data);
grid on

Ro_ = 0;
Dao_ = Dao;
Dpo_ = 0;
as_ = 0;
Tsim = 400;
out = sim("FCS.slx");
figure(12)
plot(out.yr.Time,out.yr.Data);
grid on

Ro_ = 0;
Dao_ = 0;
Dpo_ = Dpo;
as_ = 0;
Tsim = 500;
out = sim("FCS.slx");
figure(13)
plot(out.yr.Time,out.yr.Data);
grid on

Ro_ = 0;
Dao_ = 0;
Dpo_ = 0;
as_ = as;
Tsim = 10;
out = sim("FCS.slx");
figure(14)
plot(out.yr.Time,out.yr.Data);
grid on

%% mu-analysis
Wk = Ki(2)/Kn-1;
Wp1 = p1i(2)/p1n-1;
Wp2 = p2i(2)/p2n-1;

% Rubost performance on S5
Wt_mu = 1/Mt_hf;
omega = logspace(log10(ws),log10(100*ws),1000);

[An,Bn,Cn,Dn] = linmod('N_WT');
N = minreal(zpk(ss(An,Bn,Cn,Dn)),1e-3);
[An,Bn,Cn,Dn] = ssdata(N);
N = pck(An,Bn,Cn,Dn);
Nf = frsp(N,omega);
deltaset = [-1 0; -1 0; -1 0; 1 1];
mubnds = mu(Nf,deltaset);
figure(15)
vplot('liv,m',mubnds);

% Robust stability
Ki = [-24 -6];     Kn = mean(Ki);
p1i = [0.64 1.36];    p1n = mean(p1i);
p2i = [1.28 2.72];    p2n = mean(p2i);

Wk = Ki(2)/Kn-1;
Wp1 = p1i(2)/p1n-1;
Wp2 = p2i(2)/p2n-1;

omega = logspace(-3,3,1000);

[An,Bn,Cn,Dn] = linmod('N11');
N = minreal(zpk(ss(An,Bn,Cn,Dn)),1e-3);
[An,Bn,Cn,Dn] = ssdata(N);
N = pck(An,Bn,Cn,Dn);
Nf = frsp(N,omega);
deltaset = [-1 0; -1 0; -1 0];
mubnds = mu(Nf,deltaset);
figure(16)
vplot('liv,m',mubnds);


