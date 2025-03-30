clear
close all
clc

s = tf('s');

%%
Ki = [26 54];       Kn = mean(Ki);
bi = [102 150];     bn = mean(bi);
c = 0.707;

Gpn = minreal(zpk(Kn/(1+2*c*s/bn+(s/bn)^2)));
Kp = dcgain(Gpn);
p = 0;

Gs = 1;
Ga = 0.01;

%%
% S1
Kd = 6;
Gf = 1/Kd/Gs;
nu = 1;

% S2
Dao = 8.5e-3;
pda = 1.75e-2;
S0_star_S2 = pda/Dao/Kp;

% S3
Dpo = 3.5e-3;
pdp = 0;
S0_star_S3 = pdp/Dpo;  

% S4
as = 1e-2;
ws = 3000;
pds = 2e-4;
Mt_hf = Gs*pds/as;
Mt_hf_db = mag2db(Mt_hf);
wc_max = 1/2*ws*10^(Mt_hf_db/40);

% S5-6-7
S = 0.09;
tr = 0.012;
ts = 0.0211;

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

a = 0.006;
S0 = a*s^(nu+p);
[magS0,~] = bode(S0,omega);
magS0 = squeeze(magS0);

wns = 180;
Zs = 0.83;
z1 = wns^2*a/Spo;
Ws = S0 * (1+s/z1) / (1+2*Zs*s/wns+(s/wns)^2);
[magWs,~] = bode(Ws,omega);
magWs = squeeze(magWs);

figure(1)
semilogx(omega,mag2db(magSII),'b--');
grid on, hold on
semilogx(omega,mag2db(magS0),'r--');
semilogx(omega,mag2db(magWs),'r');
yline(Spo_db);
hold off

% Wt
wnt = ws*10^((Mt_hf_db-Tpo_db)/40);
Wt = Tpo/(1+2*0.707*s/wnt+(s/wnt)^2);
[magWt,~] = bode(Wt,omega);
magWt = squeeze(magWt);

figure(2)
semilogx(omega,mag2db(magWt));
grid on, hold on
yline(Tpo_db); yline(Mt_hf_db); xline(ws);
hold off

% Wu
new = false;
N = 10;

grd = [linspace(Ki(1),Ki(2),10); linspace(bi(1),bi(2),N)]';
if new
    cnt = 1;
    matD = zeros(100,1000);
end

figure(3)
for ii=1:N
    for jj=1:N
        Gp = grd(ii,1)/(1+2*c*s/grd(jj,2)+(s/grd(jj,2))^2);
        D = Gp/Gpn-1;
        [magD,~] = bode(D,omega);
        magD = squeeze(magD);
        if new
            matD(cnt,:) = magD';
            cnt = cnt+1;
        end
        semilogx(omega,mag2db(magD))
        hold on
    end
end
grid on

if new
    figure(4);
    maxD = max(matD)';
    mod = vpck(maxD,omega);
    fit = fitmag(mod);
    [A,B,C,D] = unpck(fit);
    [num,den] = ss2tf(A,B,C,D);
    Wu = minreal(zpk(tf(num,den)))
else
    Wu = 0.91316*(s+274)*(s^2+151.8*s+9537)/((s+283.5)*(s^2+214*s+2.403e04));
end

[magWu,~] = bode(Wu,omega);
magWu = squeeze(magWu);
figure(3)
semilogx(omega,mag2db(magWu),'LineWidth',2,'Color','r');
hold off

%%
W1 = 1/Ws;

[mWt,~] = bode(1/Wt,omega);
mWt = squeeze(mWt);

W2 = 1/Wt;

figure(5)
semilogx(omega,mag2db(magWu));
grid on, hold on
semilogx(omega,mag2db(mWt));
hold off

wc = 200;
W1mod = minreal(W1*(s/(s+0.01*wc))^(nu+p));
W2mod = 1/Tpo;

[An,Bn,Cn,Dn] = linmod("generalized_plant");
M = ltisys(An,Bn,Cn,Dn);
M = sderiv(M,2,[1/wnt 0]);
M = sderiv(M,2,[1/wnt 0]);

[gopt,Gcmod] = hinflmi(M,[1 1],0,1e-2,[0 0 0]);
[Ac,Bc,Cc,Dc] = ltiss(Gcmod);
Gcmod = minreal(zpk(ss(Ac,Bc,Cc,Dc)));
Gc = minreal(zpk(Gcmod/s*(1+s/4.477e06)*(s+1.987)));

Lnmod = Gcmod*Gs*Gpn*Gf*Ga;
Ln = Gc*Ga*Gpn*Gs*Gf;

Sn = 1/(1+Ln);
Tn = Ln/(1+Ln);

%%
% Nominal stability
figure(6)
nichols(Ln)
hold on
nichols(Lnmod)
myngridst(Tpo,Spo)
hold off

% Robust stability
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
Hinf_NP_Sn = norm(magWsSn,inf)

figure(9)
semilogx(omega,mag2db(magWt));
grid on, hold on
semilogx(omega,mag2db(magTn));
hold off

[magWtTn,~] = bode(1/Wt.*Tn,omega);
magWtTn = squeeze(magWtTn);
Hinf_NP_Tn = norm(magWtTn,inf)


%%
figure(10)
step(Tn)
grid on

r_step = 1;
Dao_ = 0;
Dpo_ = 0;
as_ = 0;
Tsim = 10;
out = sim('FCS.slx');
figure(11)
plot(out.e.Time, out.e.Data);
grid on

r_step = 0;
Dao_ = Dao;
Dpo_ = 0;
as_ = 0;
Tsim = 10;
out = sim('FCS.slx');
figure(12)
plot(out.y.Time, out.y.Data);
grid on

r_step = 0;
Dao_ = 0;
Dpo_ = Dpo;
as_ = 0;
Tsim = 10;
out = sim('FCS.slx');
figure(13)
plot(out.y.Time, out.y.Data);
grid on

r_step = 0;
Dao_ = 0;
Dpo_ = 0;
as_ = as;
Tsim = 0.8;
out = sim('FCS.slx');
figure(14)
plot(out.y.Time, out.y.Data);
grid on

%% mu-analysis
Wk = Ki(2)/Kn-1;
Wb = bi(2)/bn-1;

% Robust performance
omega = logspace(log10(ws),log10(100*ws),1000);
WT_mu = 1/Mt_hf;

[An,Bn,Cn,Dn] = linmod('NT_mu');
N = minreal(zpk(ss(An,Bn,Cn,Dn)));
[An,Bn,Cn,Dn] = ssdata(N);
N = pck(An,Bn,Cn,Dn);
Nf = frsp(N,omega);
deltaset = [-1 0; -2 0; 1 1];
mubnds = mu(Nf,deltaset);
figure(15)
vplot('liv,m',mubnds);

% Robust stability
Ki = [20 60];       Kn = mean(Ki);
bi = [90 160];      bn = mean(bi);
Wk = Ki(2)/Kn-1;
Wb = bi(2)/bn-1;

omega = logspace(-4,4,1000);

[An,Bn,Cn,Dn] = linmod('N_11');
N = minreal(zpk(ss(An,Bn,Cn,Dn)));
[An,Bn,Cn,Dn] = ssdata(N);
N = pck(An,Bn,Cn,Dn);
Nf = frsp(N,omega);
deltaset = [-1 0; -2 0];
mubnds = mu(Nf,deltaset);
figure(16)
vplot('liv,m',mubnds);

