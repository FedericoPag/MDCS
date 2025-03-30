clear
close all
clc


s = tf('s');

%% Parameters
Ki = [9 16];        Kn = mean(Ki);
p1i = [0.55 1.05];  p1n = mean(p1i);
p2i = [1.9 3.1];    p2n = mean(p2i);

p = 1;
Gpn = Kn/(s*(1+s/p1n)*(1+s/p2n));
Kp = dcgain(s^p*Gpn);

Gs = 2;
Ga = 0.38;

Kd = 4;

%% Specifications
% S1
Gf = 1/Kd/Gs;

% S2
Ro = 1;
pr = 1.5e-1;
S0_star_S2 = pr/Ro/Kd;

% S3
Dao = 5.5e-3;
pda = 5.8;
S0_star_S3 = pda/Dao/Kp;
nu = 1;

% S4
ap = 2e-2;  wp = 0.02;
pdp = 3.6e-4;
Ms_lf = pdp/ap;
Ms_lf_db = mag2db(Ms_lf);
wc_min = 2*wp*10^(-Ms_lf_db/40);

% S5
as = 0.1;   ws = 40;
pds = 1.25e-4;
Mt_hf = Gs*pds/as;
Mt_hf_db = mag2db(Mt_hf);
wc_max = 1/2*ws*10^(Mt_hf_db/40);

% S6-7-8
tr = 2.5;
ts = 5;
S = 0.12;

Z = abs(log(S))/sqrt(pi^2+log(S)^2);
Tpo = 1/(2*Z*sqrt(1-Z^2));
Tpo_db = mag2db(Tpo);
Spo = 2*Z*sqrt(2+4*Z^2+2*sqrt(1+8*Z^2))/(sqrt(1+8*Z^2)+4*Z^2-1);
Spo_db = mag2db(Spo);
wn1_min = (pi-acos(Z))/(tr*sqrt(1-Z^2));
wn2_min = abs(log(0.05))/ts/Z;

wn = max(wn1_min,wn2_min);

%% Weighting functions
% Ws
S_II = s*(s+2*Z)/wn/((s/wn)^2+2*Z*s/wn+1);

a = S0_star_S3;
S0 = s^(nu+p)*a;

omega = logspace(-3,3,1000);
[magSII,~] = bode(S_II,omega);
magSII = squeeze(magSII);
figure(1)
semilogx(omega,mag2db(magSII),'b--');
grid on, hold on
yline(Spo_db);
yline(Ms_lf_db);
xline(wp);
[magS0,~] = bode(S0,omega);
magS0 = squeeze(magS0);
semilogx(omega,mag2db(magS0),'r--');

p1 = 0.015;
wns = 0.9;
Zs = 0.85;
z1 = a*wns^2*p1/Spo;

Ws = S0*(1+s/z1) / (1+s/p1)/(1+2*Zs/wns*s+(s/wns)^2);
[magWs,~] = bode(Ws,omega);
magWs = squeeze(magWs);
semilogx(omega,mag2db(magWs),'r');
hold off

% Wt
Zt = 0.707;
wnt = ws*10^((Mt_hf_db-Tpo_db)/40);
Wt = Tpo/((s/wnt)^2+2*Zt/wnt*s+1);

[magWt,ph] = bode(Wt,omega);
magWt = squeeze(magWt);
figure(2)
semilogx(omega,mag2db(magWt))
grid on, hold on
yline(Mt_hf_db)
xline(ws)
hold off

% Wu
new_calc = false;
N = 10;
Kgrid = linspace(Ki(1),Ki(2),N);
p1grid = linspace(p1i(1),p1i(2),N);
p2grid = linspace(p2i(1),p2i(2),N);

cnt = 1;
if new_calc
    matD = zeros(1000);
end

figure(3)

for ii=1:N
    for jj=1:N
        for kk = 1:N
            K_ = Kgrid(ii);
            p1_ = p1grid(jj);
            p2_ = p2grid(kk);

            Gp = K_/(s*(1+s/p1_)*(1+s/p2_));
            D = Gp/Gpn-1;
            [mD,pD] = bode(D,omega);
            mD = squeeze(mD);
            if new_calc
                matD(cnt,:) = mD';
            end
            cnt = cnt+1;
            semilogx(omega,mag2db(mD));
            grid on, hold on
        end
    end
end

if new_calc
    figure(4)
    maxD = max(matD)';
    mod = vpck(maxD,omega);
    fit = fitmag(mod);
    [A,B,C,D] = unpck(fit);
    [num,den] = ss2tf(A,B,C,D);
    Wu = tf(num,den)
else
   Wu = (1.083*s^3+3.543*s^2+2.283*s+0.3379)/(s^3+4.897*s^2+5.653*s+1.208);
end

[magWu,phWu] = bode(Wu,omega);
magWu = squeeze(magWu);
figure(3)
semilogx(omega,mag2db(magWu),'LineWidth',2,'Color','r');

%% Hinf LMI
W1 = 1/Ws;

figure(5)
semilogx(omega,mag2db(magWu),'r');
grid on, hold on
[mWt,pWt] = bode(1/Wt, omega);
mWt = squeeze(mWt);
semilogx(omega,mag2db(mWt),'b');
hold off

W2 = 1/Wt;

wc = 0.9;
lambda = 0.01*wc;
W1mod = minreal(W1*(s/(s+lambda))^(nu+p));
W2mod = 1/Tpo;

[Am,Bm,Cm,Dm] = linmod('generalized_plant');
M = ltisys(Am,Bm,Cm,Dm);
M = sderiv(M,2,[1/wnt 0]);
M = sderiv(M,2,[1/wnt 0]);

[gopt,Gcmod] = hinflmi(M,[1 1],0,1e-2,[0 0 0]);
[Ac,Bc,Cc,Dc] = ltiss(Gcmod);
Gcmod = ss(Ac,Bc,Cc,Dc);
Gcmod = minreal(zpk(Gcmod));

Gc = minreal(zpk(Gcmod/s*(1+s/(1.766e05))*(s+0.008809)*(s+0.009183)/ ...
    (s+6.611e-05)),1e-3);

Lnmod = Gcmod*Ga*Gpn*Gs*Gf;
Ln = Gc*Ga*Gpn*Gs*Gf;

figure(6)
nichols(Lnmod);
hold on
nichols(Ln);
myngridst(Tpo,Spo);
hold off

Sn = 1/(1+Ln);
Tn = Ln/(1+Ln);

% Robust stability
[magTn,pTn] = bode(Tn,omega);
magTn = squeeze(magTn);
[mWu, pWu] = bode(1/Wu,omega);
mWu = squeeze(mWu);
figure(7)
semilogx(omega,mag2db(mWu));
grid on, hold on
semilogx(omega,mag2db(magTn));
hold off

Hinf_RS = norm(abs(magWu.*magTn),inf)

% Nominal performance
[magSn,pSn] = bode(Sn,omega);
magSn = squeeze(magSn);
[mWs,pWs] = bode(Ws,omega);
mWs = squeeze(mWs);
figure(8)
semilogx(omega,mag2db(magSn))
grid on, hold on
semilogx(omega,mag2db(mWs))
hold off

[magWsSn,~] = bode(minreal(1/Ws*Sn),omega);
magWsSn = squeeze(magWsSn);
Hinf_NP_Sn = norm(magWsSn,inf)

figure(9)
semilogx(omega,mag2db(magTn))
grid on, hold on
[mWt, pWt] = bode(Wt,omega);
mWt = squeeze(mWt);
semilogx(omega,mag2db(mWt));
hold off

[magWtTn,~] = bode(minreal(1/Wt*Tn),omega);
magWtTn = squeeze(magWtTn);
Hinf_NP_Tn = norm(magWtTn,inf)

% Robust performance
[m1,~] = bode(minreal(Wu*Tn),omega); m1 = squeeze(m1);
[m2,~] = bode(minreal(Ws*Sn),omega); m2 = squeeze(m2);
Hinf_RP = norm(m1+m2,inf)

%% Time domain
figure(10)
step(Tn)
grid on

R0_ = Ro;
Dao_ = 0;
ap_ = 0;
as_ = 0;
Tsim = 400;
out = sim("FCS.slx");
figure(11)
plot(out.er.Time,out.er.Data);
grid on

R0_ = 0;
Dao_ = Dao;
ap_ = 0;
as_ = 0;
Tsim = 400;
out = sim("FCS.slx");
figure(12)
plot(out.yr.Time,out.yr.Data);
grid on

R0_ = 0;
Dao_ = 0;
ap_ = ap;
as_ = 0;
Tsim = 2000;
out = sim("FCS.slx");
figure(13)
plot(out.yr.Time,out.yr.Data);
grid on

R0_ = 0;
Dao_ = 0;
ap_ = 0;
as_ = as;
Tsim = 10;
out = sim("FCS.slx");
figure(14)
plot(out.yr.Time,out.yr.Data);
grid on

%% mu-analysis
Wk = (Ki(2)-Kn)/Kn;
Wp1 = (p1i(2)-p1n)/p1n;
Wp2 = (p2i(2)-p2n)/p2n;

Ws_mu = 1/(s^(nu+p)*S0_star_S3);
[An,Bn,Cn,Dn] = linmod('N_WS');
Ns = minreal(zpk(ss(An,Bn,Cn,Dn)),1e-3);
[An,Bn,Cn,Dn] = ssdata(Ns);
N = pck(An,Bn,Cn,Dn);
omega = logspace(-8,-3,1000);
Nf = frsp(N,omega);
deltaset = [-1 0; -1 0; -1 0; 1 1];
mubnds = mu(Nf,deltaset);
figure(15)
vplot('liv,m',mubnds);

Ws_mu = 1/Ms_lf;
[An,Bn,Cn,Dn] = linmod('N_WS');
Ns = minreal(zpk(ss(An,Bn,Cn,Dn)),1e-3);
[An,Bn,Cn,Dn] = ssdata(Ns);
N = pck(An,Bn,Cn,Dn);
omega = logspace(log10(0.01*wp),log10(wp),1000);
Nf = frsp(N,omega);
deltaset = [-1 0; -1 0; -1 0; 1 1];
mubnds = mu(Nf,deltaset);
figure(16)
vplot('liv,m',mubnds);

Ki = [7 18];        Kn = mean(Ki);
p1i = [0.45 1.15];  p1n = mean(p1i);
p2i = [1.5 3.5];    p2n = mean(p2i);

Wk = (Ki(2)-Kn)/Kn;
Wp1 = (p1i(2)-p1n)/p1n;
Wp2 = (p2i(2)-p2n)/p2n;

[An,Bn,Cn,Dn] = linmod('N11');
Ns = minreal(zpk(ss(An,Bn,Cn,Dn)),1e-3);
[An,Bn,Cn,Dn] = ssdata(Ns);
N = pck(An,Bn,Cn,Dn);
omega = logspace(-3,3,1000);
Nf = frsp(N,omega);
deltaset = [-1 0; -1 0; -1 0];
mubnds = mu(Nf,deltaset);
figure(17)
vplot('liv,m',mubnds);

