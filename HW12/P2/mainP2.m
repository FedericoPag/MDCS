clear
close all
clc

s = tf('s');

%% Parameters
Ki = [20 60];       Kn = mean(Ki);
Zi = [0.65 0.75];   Zn = mean(Zi);
wni = [1.7 2.5];    wnn = mean(wni);

Gpn = Kn/(4.5*(1+2*Zn*s/wnn+(s/wnn)^2));
p = 0;
Kp = dcgain(s^p*Gpn);

Gs = 1;
Ga = -0.09;
Kd = 1;

%% Specifications
% S1
Gf = 1/Kd/Gs;
nu = 1;

% S2
Ro = 1;
pr = 0.35;
S0_star_S2 = pr/Kd/Ro;

% S3
Dao = 8.5e-3;
pda = 1.75e-2;
S0_star_S3 = pda/Dao/Kp;

% S4
Dpo = 3e-3;
pdp = 1e-3;
S0_star_S4 = pdp/Dpo;

% S5
as = 0.01;
ws = 50;
pds = 2e-4;
Mt_hf = Gs*pds/as;
Mt_hf_db = mag2db(Mt_hf);
wc_max = 1/2*ws*10^(Mt_hf_db/40);

% S6-7-8
tr = 2.5;
ts = 10;
S = 0.08;

Z = -log(S)/sqrt(pi^2+log(S)^2);
Tpo = 1/(2*Z*sqrt(1-Z^2));
Tpo_db = mag2db(Tpo);
Spo = 2*Z*sqrt(2+4*Z^2+2*sqrt(1+8*Z^2))/(sqrt(1+8*Z^2)+4*Z^2-1);
Spo_db = mag2db(Spo);
wn_tr = (pi-acos(Z))/(tr*sqrt(1-Z^2));
wn_ts = -log(0.05)/(ts*Z);
wn = max(wn_ts,wn_tr);

%% Weighting functions
omega = logspace(-3,3,1000);

% Ws
S_II = minreal(zpk(s*(s/wn^2+2*Z/wn)/(1+2*Z*s/wn+(s/wn)^2)));
[magSII,~] = bode(S_II,omega);
magSII = squeeze(magSII);
a = min(S0_star_S4,S0_star_S2);
S0 = a * s^(nu+p);
[magS0,~] = bode(S0,omega);
magS0 = squeeze(magS0);

z1 = 0.001;
p1 = 0.0034;
wns = 1;
Zs = 0.85;
z2 = a*wns^2*p1/Spo/z1;
Ws = minreal(zpk(S0*(1+s/z1)*(1+s/z2)/((1+s/p1)*(1+2*Zs*s/wns+(s/wns)^2))));
[magWs,~] = bode(Ws,omega);
magWs = squeeze(magWs);
figure(1);
semilogx(omega,mag2db(magS0),'r--');
grid on, hold on
semilogx(omega,mag2db(magSII),'b--');
semilogx(omega,mag2db(magWs),'r');
yline(Spo_db);
hold off

%Wt
Zt = 0.707;
wnt = ws*10^((Mt_hf_db-Tpo_db)/40);
Wt = minreal(zpk(Tpo/(1+2*Zt/wnt*s+(s/wnt)^2)));
[magWt,~] = bode(Wt,omega);
magWt = squeeze(magWt);
figure(2)
semilogx(omega,mag2db(magWt));
grid on, hold on
yline(Tpo_db)
xline(ws)
yline(Mt_hf_db)
hold off

%Wu
N = 10;
new = false;

grd = [linspace(Ki(1),Ki(2),N);linspace(Zi(1),Zi(2),N);linspace(wni(1),wni(2),N)];
if new
    cnt = 1;
    matD = zeros(1000);
end

figure(3)
for ii=1:N
    for jj=1:N
        for kk=1:N
            Gp = grd(1,ii)/(4.5*(1+2*grd(2,jj)/grd(3,kk)*s+(s/grd(3,kk))^2));
            D = Gp/Gpn-1;
            [magD,~] = bode(D,omega);
            magD = squeeze(magD);
            if new
                matD(cnt,:) = magD';
                cnt = cnt+1;
            end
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
    Wu = tf(num,den)
else
    Wu = minreal(zpk((1.126*s^3+3.238*s^2+3.822*s+0.7272)/(s^3+3.462*s^2+6.975*s+1.455)));
end

[magWu,~] = bode(Wu,omega);
magWu = squeeze(magWu);
figure(3)
semilogx(omega,mag2db(magWu),'Color','r','LineWidth',2);
hold off

%% Hinf LMI
W1 = 1/Ws;
wt = wnt*0.92;
W2 = (1+2*Zt*s/wt+(s/wt)^2)/(Tpo*0.87);

[magW2,~] = bode(W2,omega);
magW2 = squeeze(magW2);
figure(5)
semilogx(omega,mag2db(magWu));
grid on, hold on
semilogx(omega,mag2db(magW2));
hold off

wc = 2.5;
W1mod = minreal(W1*(s/(s+0.01*wc))^(nu+p));
W2mod = 1/Tpo;

[An,Bn,Cn,Dn] = linmod('generalized_plant');
M = ltisys(An,Bn,Cn,Dn);
M = sderiv(M,2,[1/wt 0]);
M = sderiv(M,2,[1/wt 0]);

[gopt,Gcmod] = hinflmi(M,[1 1],0,1e-2,[0 0 0]);
[Ac,Bc,Cc,Dc] = ltiss(Gcmod);
Gcmod = minreal(zpk(ss(Ac,Bc,Cc,Dc)));
Gc = minreal(zpk(Gcmod/s*(s+0.025)*(s+0.001)*(1+s/4582)/(s+0.003448)),1e-3);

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
myngridst(Tpo,Spo)
hold off

% Robust stability
[mWu,~] = bode(1/Wu,omega);
mWu = squeeze(mWu);
[magTn,~] = bode(Tn,omega);
magTn = squeeze(magTn);
figure(7)
semilogx(omega,mag2db(mWu))
grid on, hold on
semilogx(omega,mag2db(magTn))
hold off

[magWuTn,~] = bode(Wu.*Tn,omega);
magWuTn = squeeze(magWuTn);
Hinf_RS = norm(magWuTn,inf)

% Nominal performance
[magSn,~] = bode(Sn,omega);
magSn = squeeze(magSn);
figure(8)
semilogx(omega,mag2db(magWs))
grid on, hold on
semilogx(omega,mag2db(magSn))
hold off

[magWsSn,~] = bode(1/Ws.*Sn,omega);
magWsSn = squeeze(magWsSn);
Hinf_NP_Sn = norm(magWsSn,inf)

figure(9)
semilogx(omega,mag2db(magWt))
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

% S2
Ro_ = Ro;
Dao_ = 0;
Dpo_ = 0;
as_ = 0;
Tsim = 400;
out = sim("FCS.slx");
figure(11)
plot(out.er.Time,out.er.Data)
grid on

% S3
Ro_ = 0;
Dao_ = Dao;
Dpo_ = 0;
as_ = 0;
Tsim = 400;
out = sim("FCS.slx");
figure(12)
plot(out.yr.Time,out.yr.Data)
grid on

% S4
Ro_ = 0;
Dao_ = 0;
Dpo_ = Dpo;
as_ = 0;
Tsim = 400;
out = sim("FCS.slx");
figure(13)
plot(out.yr.Time,out.yr.Data)
grid on

% S5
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
Wz = Zi(2)/Zn-1;
Wwn = wni(2)/wnn-1;

% Robust performance on S5
omega = logspace(log10(ws),log10(100*ws),1000);
Wt_mu = 1/Mt_hf;

[An,Bn,Cn,Dn] = linmod('N_WT');
N = minreal(zpk(ss(An,Bn,Cn,Dn)));
[An,Bn,Cn,Dn] = ssdata(N);
N = pck(An,Bn,Cn,Dn);
Nf = frsp(N,omega);
deltaset = [-1 0; -4 0; -1 0; 1 1];
mubnds = mu(Nf,deltaset);
figure(15)
vplot('liv,m',mubnds)

% Robust stability
omega = logspace(-4,4,1000);

Ki = [16 64];       Kn = mean(Ki);
Zi = [0.52 0.88];   Zn = mean(Zi);
wni = [1.36 2.84];  wnn = mean(wni);
Wk = Ki(2)/Kn-1;
Wz = Zi(2)/Zn-1;
Wwn = wni(2)/wnn-1;

[An,Bn,Cn,Dn] = linmod('N11');
N = minreal(zpk(ss(An,Bn,Cn,Dn)));
[An,Bn,Cn,Dn] = ssdata(N);
N = pck(An,Bn,Cn,Dn);
Nf = frsp(N,omega);
deltaset = [-1 0; -4 0; -1 0];
mubnds = mu(Nf,deltaset);
figure(16)
vplot('liv,m',mubnds)
