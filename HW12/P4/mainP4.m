clear
close all
clc

s = tf('s');

%% Parameters
Ki = [-20 -10];     Kn = mean(Ki);
p1i = [0.8 1.2];    p1n = mean(p1i);
p2i = [1.6 2.4];    p2n = mean(p2i);

Gpn = minreal(zpk(Kn/(s*(1+s/p1n)*(1+s/p2n))));
p = 1;
Kp = dcgain(s^p*Gpn);

Gs = 1;
Ga = 0.006;
Kd = 1;

%% Specifications
% S1
Gf = 1/Kd/Gs;

% S2
Ro = 1;
pr = 2.5e-1;
S0_star_S2 = pr/Ro/Kd;

% S3
Dao = 2.5e-3;
pda = 0.01;
S0_star_S3 = pda/Dao/Kp;

% S4
Dpo = 8.5e-3;
pdp = 1.5e-3;
nu = 0;
S0_Star_S4 = pdp/Dpo;

% S5
as = 5e-2;
ws = 40;
pds = 5e-4;
Mt_hf = pds*Gs/as;
Mt_hf_db = mag2db(Mt_hf);

wc_max = 1/2*ws*10^(Mt_hf_db/40);

% S6-7-8
S = 0.15;
tr = 3.5;
ts = 14;
Z = -log(S)/sqrt(pi^2+log(S)^2);
Tpo = 1/(2*Z*sqrt(1-Z^2));
Tpo_db = mag2db(Tpo);
Spo = 2*Z*sqrt(2+4*Z^2+2*sqrt(1+8*Z^2))/(sqrt(1+8*Z^2)+4*Z^2-1);
Spo_db = mag2db(Spo);
wn_tr = (pi-acos(S))/(tr*sqrt(1-Z^2));
wn_ts = -log(0.05)/ts/Z;
wn = max(wn_ts,wn_tr);

%% Weighting functions
omega = logspace(-3,3,1000);

% Ws
S_II = minreal(zpk((s^2+2*Z*s)/wn/((s/wn)^2+2*Z*s/wn+1)));
[magSII,~] = bode(S_II,omega);
magSII = squeeze(magSII);

a = min([S0_Star_S4,abs(S0_star_S3),S0_star_S2]);
S0 = s^(nu+p)*a;
[magS0,~] = bode(S0,omega);
magS0 = squeeze(magS0);

z1 = 0.001;
p1 = 0.0105;
wns = wn;
Zs = 0.8;
z2 = a*wns^2*p1/(z1*Spo);
Ws = minreal(zpk(S0*(1+s/z1)*(1+s/z2)/(1+s/p1)/((s/wns)^2+2*Zs*s/wns+1)));
[magWs,~] = bode(Ws,omega);
magWs = squeeze(magWs);

figure(1)
semilogx(omega,mag2db(magSII),'b--');
grid on, hold on
semilogx(omega,mag2db(magS0),'r--');
yline(Spo_db);
semilogx(omega,mag2db(magWs),'r');
hold off

% Wt
wnt = ws*10^((Mt_hf_db-Tpo_db)/40)-0.01;
Zt = 0.707;
Wt = minreal(zpk(Tpo/((s/wnt)^2+2*Z*s/wnt+1)));
[magWt,~] = bode(Wt,omega);
magWt = squeeze(magWt);

figure(2)
semilogx(omega,mag2db(magWt));
grid on, hold on
yline(Tpo_db)
yline(Mt_hf_db)
xline(ws)
hold off

% Wu
new = false;
N = 10;
grd = [linspace(Ki(1),Ki(2),10);linspace(p1i(1),p1i(2),10); linspace(p2i(1),p2i(2),10)];

cnt = 1;
if new
    matD = zeros(1000);
end

figure(3)
for ii=1:N
    for jj=1:N
        for kk=1:N
            Gp = grd(1,ii)/(s*(1+s/grd(2,jj))*(1+s/grd(3,kk)));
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
    Wu = 0.91997*(s+1.743)*(s+0.5949)/((s+2.393)*(s+1.196));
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

wc = 1.8;
lambda = 0.01*wc;

W1mod = minreal(W1*(s/(s+lambda))^(nu+p));
W2mod = 1/Tpo;

[An,Bn,Cn,Dn] = linmod('generalized_plant');
M = ltisys(An,Bn,Cn,Dn);
M = sderiv(M,2,[1/wnt 0]);
M = sderiv(M,2,[1/wnt 0]);

[gopt,Gcmod] = hinflmi(M,[1 1],0,1e-2,[0 0 0]);
[Ac,Bc,Cc,Dc] = ltiss(Gcmod);
Gcmod = minreal(zpk((ss(Ac,Bc,Cc,Dc))));
Gc = minreal(zpk(Gcmod/s*(s+0.018)*(s+0.0009999)*(1+s/1.028e04)/(s+8.621e-05)),1e-3);

Lnmod = Gcmod*Ga*Gpn*Gs*Gf;
Ln = Gc*Ga*Gpn*Gs*Gf;

Sn = 1/(1+Ln);
Tn = Ln/(1+Ln);

%% w-domain
% Nominal stability
figure(6)
nichols(Lnmod)
hold on
nichols(Ln)
myngridst(Tpo,Spo);
hold off

% Robust stability
[mWu,~] = bode(1/Wu,omega);
mWu = squeeze(mWu);
[magTn,~] = bode(Tn,omega);
magTn = squeeze(magTn);

figure(7)
semilogx(omega,mag2db(mWu));
grid on, hold on
semilogx(omega,mag2db(magTn))
hold off

[magWuTn,~] = bode(Wu.*Tn,omega);
magWuTn = squeeze(magWuTn);
Hinf_RS = norm(magWuTn,inf)

%Nominal performance
[magSn,~] = bode(Sn,omega);
magSn = squeeze(magSn);

figure(8)
semilogx(omega,mag2db(magWs));
grid on, hold on
semilogx(omega,mag2db(magSn))
hold off

[magWsSn,~] = bode(1/Ws.*Sn,omega);
magWsSn = squeeze(magWsSn);
Hinf_NP_Sn = norm(magWsSn,inf)

figure(9)
semilogx(omega,mag2db(magWt));
grid on, hold on
semilogx(omega,mag2db(magTn))
hold off

[magWtTn,~] = bode(1/Wt.*Tn,omega);
magWtTn = squeeze(magWtTn);
Hinf_NP_Tn = norm(magWtTn,inf)

%% time domain
figure(10)
step(Tn)
grid on

Ro_ = Ro;
Dao_ = 0;
Dpo_ = 0;
as_ = 0;
Tsim = 500;
out = sim("FCS.slx");
figure(11)
plot(out.er.Time,out.er.Data)
grid on

Ro_ = 0;
Dao_ = Dao;
Dpo_ = 0;
as_ = 0;
Tsim = 500;
out = sim("FCS.slx");
figure(12)
plot(out.yr.Time,out.yr.Data)
grid on

Ro_ = 0;
Dao_ = 0;
Dpo_ = Dpo;
as_ = 0;
Tsim = 500;
out = sim("FCS.slx");
figure(13)
plot(out.yr.Time,out.yr.Data)
grid on

Ro_ = 0;
Dao_ = 0;
Dpo_ = 0;
as_ = as;
Tsim = 10;
out = sim("FCS.slx");
figure(14)
plot(out.yr.Time,out.yr.Data)
grid on

%% mu-analysis
Wk = Ki(2)/Kn-1;
Wp1 = p1i(2)/p1n-1;
Wp2 = p2i(2)/p2n-1;

% Robust performance on S5
Wt_mu = 1/Mt_hf;
omega = logspace(log10(ws),log10(100*ws),1000);

[An,Bn,Cn,Dn] = linmod("N_WT");
N = minreal(zpk(ss(An,Bn,Cn,Dn)));
[An,Bn,Cn,Dn] = ssdata(N);
N = pck(An,Bn,Cn,Dn);
Nf = frsp(N,omega);
deltaset = [-1 0;-1 0;-1 0;1 1];
mubnds = mu(Nf,deltaset);
figure(15)
vplot('liv,m',mubnds)

% Robust stability
omega = logspace(-4,4);

Ki = [-24 -6];        Kn = mean(Ki);
p1i = [0.64 1.36];    p1n = mean(p1i);
p2i = [1.28 2.72];    p2n = mean(p2i);
Wk = Ki(2)/Kn-1;
Wp1 = p1i(2)/p1n-1;
Wp2 = p2i(2)/p2n-1;

[An,Bn,Cn,Dn] = linmod("N11");
N = minreal(zpk(ss(An,Bn,Cn,Dn)));
[An,Bn,Cn,Dn] = ssdata(N);
N = pck(An,Bn,Cn,Dn);
Nf = frsp(N,omega);
deltaset = [-1 0;-1 0;-1 0];
mubnds = mu(Nf,deltaset);
figure(16)
vplot('liv,m',mubnds)

