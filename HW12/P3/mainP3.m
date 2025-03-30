clear 
close all
clc

s = tf('s');

%% Parameters
Ki = [80 120];      Kn = mean(Ki);
p1i = [0.8 1.2];    p1n = mean(p1i);
p2i = [2 7];        p2n = mean(p2i);

Gpn = Kn / (4.5*(1+s/p1n)*(1+s/p2n));
p = 0;
Kp = dcgain(s^p*Gpn);

Gs = 1;
Ga = 0.014;
Kd = 1;

%% Specifications
% S1
nu = 1;
Gf = 1/Gs/Kd;

% S2
Ro = 1;
pr = 0.15;
S0_star_S2 = pr;

% S3
Dao = 1.5e-3;
pda = 4.5e-3;
S0_star_S3 = pda/Kp/Dao;

% S4
ap = 0.16;
wp = 0.03;
pdp = 2e-3;
Ms_lf = pdp/ap;
Ms_lf_db = mag2db(Ms_lf);
wc_min = 2*wp*10^(-Ms_lf_db/40);

% S5
as = 0.2;
ws = 60;
pds = 8e-4;
Mt_hf = pds*Gs/as;
Mt_hf_db = mag2db(Mt_hf);
wc_max = 0.5*ws*10^(Mt_hf_db/40);

% S6-7-8
S = 0.12;
tr = 2;
ts = 8;

Z = abs(log(S))/sqrt(pi^2+log(S)^2);
Tpo = 1/(2*Z*sqrt(1-Z^2));
Tpo_db = mag2db(Tpo);
Spo = 2*Z*sqrt(2+4*Z^2+2*sqrt(1+8*Z^2))/(sqrt(1+8*Z^2)+4*Z^2-1);
Spo_db = mag2db(Spo);

wn_tr = (pi-acos(Z))/(tr*sqrt(1-Z^2));
wn_ts = abs(log(0.05))/ts/Z;

wn = max(wn_tr,wn_ts);

%% Weighting functions
% Ws
omega = logspace(-3,3,1000);

S_II = s*(s+2*Z)/wn/((s/wn)^2+2*Z*s/wn+1);
[magSII,~] = bode(S_II,omega);
magSII = squeeze(magSII);

a = S0_star_S2;
S0 = s^(nu+p)*a;
[magS0,~] = bode(S0,omega);
magS0 = squeeze(magS0);

z1 = 0.013;
p1 = 0.086;
wns = 1.1;
Zs = 0.82;
z2 = a*wns^2*p1/Spo/z1;
Ws = S0*(1+s/z1)*(1+s/z2)/(1+s/p1)/((s/wns)^2+2*Zs/wns*s+1);
[magWs,~] = bode(Ws,omega);
magWs = squeeze(magWs);

figure(1)
semilogx(omega,mag2db(magS0),'r--');
grid on, hold on
xline(wp); yline(Ms_lf_db);
yline(Spo_db)
semilogx(omega,mag2db(magSII),'b--');
semilogx(omega,mag2db(magWs),'r');
hold off

% Wt
Zt = 0.707;
wnt = ws*10^((Mt_hf_db-Tpo_db)/40);
Wt = Tpo/((s/wnt)^2+2*Zt*s/wnt+1);
[magWt,~] = bode(Wt,omega);
magWt = squeeze(magWt);

figure(2)
semilogx(omega,mag2db(magWt));
grid on, hold on
xline(ws); yline(Mt_hf_db)
yline(Tpo_db)
hold off

% Wu 
N = 10;
gridK = linspace(Ki(1),Ki(2),N);
gridp1 = linspace(p1i(1),p1i(2),N);
gridp2 = linspace(p2i(1),p2i(2),N);

new_calc = false;

cnt = 1;
if new_calc
    matD = zeros(1000);
end

figure(3)
for ii=1:N
    for jj=1:N
        for kk=1:N
            K_ = gridK(ii);
            p1_ = gridp1(jj);
            p2_ = gridp2(kk);
            Gp = K_/(4.5*(1+s/p1_)*(1+s/p2_));
            D = Gp/Gpn-1;
            [mD,~] = bode(D,omega);
            mD = squeeze(mD);
            if new_calc
                matD(cnt,:) = mD';
            end
            semilogx(omega,mag2db(mD));
            grid on, hold on
        end
    end
end

if new_calc
    maxD = max(matD)';
    figure(4)
    mod = vpck(maxD,omega);
    fit = fitmag(mod);
    [A,B,C,D] = unpck(fit);
    [num,den] = ss2tf(A,B,C,D);
    Wu = minreal(zpk(tf(num,den)));
else
    Wu = 1.2439*(s+958.6)*(s+2.84)*(s+0.4753)/((s+961.8)*(s+6.989)*(s+1.197));
end

[magWu,~] = bode(Wu,omega);
magWu = squeeze(magWu);

figure(3)
semilogx(omega,mag2db(magWu),"Color",'r','LineWidth',2);
hold off

%% Hinf LMI
W1 = 1/Ws;

[mWt,~] = bode(1/Wt,omega);
mWt = squeeze(mWt);

figure(5)
semilogx(omega,mag2db(magWu),'r')
grid on, hold on
semilogx(omega, mag2db(mWt),'b');
hold off

W2 = 1/Wt;

wc = mean([wc_max,wc_min]);
W1mod = minreal(W1*(s/(s+0.01*wc))^(nu+p));
W2mod = 1/Tpo;

[Am,Bm,Cm,Dm] = linmod("generalized_plant");
M = ltisys(Am,Bm,Cm,Dm);
M = sderiv(M,2,[1/wnt 0]);
M = sderiv(M,2,[1/wnt 0]);

[gopt, Gcmod] = hinflmi(M,[1 1],0,1e-2,[0 0 0]);
[Ac,Bc,Cc,Dc] = ltiss(Gcmod);
Gcmod = minreal(zpk(ss(Ac,Bc,Cc,Dc)));
Gc = minreal(zpk(Gcmod/s*(1+s/(2.332e04))*(s+0.01154)),1e-3);

Lnmod = Gcmod*Ga*Gpn*Gs*Gf;
Ln = Gc*Ga*Gpn*Gs*Gf;

Sn = 1/(1+Ln);
Tn = Ln/(1+Ln);

% Nominal stability
figure(6)
myngridst(Tpo,Spo)
hold on
nichols(Lnmod)
nichols(Ln)
hold off

% Robust stability
[mWu,~] = bode(1/Wu,omega);
mWu = squeeze(mWu);
[magTn,~] = bode(Tn,omega);
magTn = squeeze(magTn);
figure(7)
semilogx(omega,mag2db(mWu))
grid on, hold on
semilogx(omega,mag2db(magTn));
hold off

[magWuTn] = bode(Wu.*Tn,omega);
magWuTn = squeeze(magWuTn);

Hinf_RS = norm(magWuTn,inf)

% Nominal Performance
[magSn,~] = bode(Sn,omega);
magSn = squeeze(magSn);
figure(8)
semilogx(omega,mag2db(magWs))
grid on, hold on
semilogx(omega,mag2db(magSn));
hold off

[magWsSn] = bode(1/Ws.*Sn,omega);
magWsSn = squeeze(magWsSn);

Hinf_NP_Sn = norm(magWsSn,inf)

figure(9)
semilogx(omega,mag2db(magWt))
grid on, hold on
semilogx(omega,mag2db(magTn));
hold off

[magWtTn] = bode(1/Wt.*Tn,omega);
magWtTn = squeeze(magWtTn);

Hinf_NP_Tn = norm(magWtTn,inf)

%% Time domain
figure(10)
step(Tn)
grid on

% er
Ro_ = Ro;
Dao_ = 0;
ap_ = 0;
as_ = 0;
Tsim = 200;
out = sim("FCS.slx");
figure(11)
plot(out.er.Time,out.er.Data);
grid on

% Da
Ro_ = 0;
Dao_ = Dao;
ap_ = 0;
as_ = 0;
Tsim = 200;
out = sim("FCS.slx");
figure(12)
plot(out.yr.Time,out.yr.Data);
grid on

% Dp
Ro_ = 0;
Dao_ = 0;
ap_ = ap;
as_ = 0;
Tsim = 500;
out = sim("FCS.slx");
figure(13)
plot(out.yr.Time,out.yr.Data);
grid on

% Ds
Ro_ = 0;
Dao_ = 0;
ap_ = 0;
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

% S3
Ws_mu = 1/(s^(nu+p)*S0_star_S3);
omega = logspace(-8,-3,1000);

[An,Bn,Cn,Dn] = linmod("N_WS");
Ns = minreal(ss(An,Bn,Cn,Dn),1e-3);
[An,Bn,Cn,Dn] =ssdata(Ns);
N = pck(An,Bn,Cn,Dn);
Nf = frsp(N,omega);
deltaset = [-1 0; -1 0; -1 0; 1 1];
mubnds = mu(Nf,deltaset);
figure(15)
vplot('liv,m',mubnds);

% S4
Ws_mu = 1/Ms_lf;
omega = logspace(log10(0.01*wp),log10(wp),1000);

[An,Bn,Cn,Dn] = linmod("N_WS");
Ns = minreal(ss(An,Bn,Cn,Dn),1e-3);
[An,Bn,Cn,Dn] =ssdata(Ns);
N = pck(An,Bn,Cn,Dn);
Nf = frsp(N,omega);
deltaset = [-1 0; -1 0; -1 0; 1 1];
mubnds = mu(Nf,deltaset);
figure(16)
vplot('liv,m',mubnds);

Ki = [64 136];      Kn = mean(Ki);
p1i = [0.64 1.36];  p1n = mean(p1i);
p2i = [1.6 7.4];    p2n = mean(p2i);

Wk = Ki(2)/Kn-1;
Wp1 = p1i(2)/p1n-1;
Wp2 = p2i(2)/p2n-1;

% Robust stability
omega = logspace(-4,4,1000);

[An,Bn,Cn,Dn] = linmod("N11");
Ns = minreal(ss(An,Bn,Cn,Dn),1e-3);
[An,Bn,Cn,Dn] =ssdata(Ns);
N = pck(An,Bn,Cn,Dn);
Nf = frsp(N,omega);
deltaset = [-1 0; -1 0; -1 0];
mubnds = mu(Nf,deltaset);
figure(17)
vplot('liv,m',mubnds);

