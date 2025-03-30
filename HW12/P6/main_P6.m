% ----------------------------------------
% Federico Paglialunga - s328876
% Problem 6
% 12/01/2025

clear
close all
clc

s = tf('s');

%% Parameters
Gs = 3;
Ga = -0.27;

Ki = [20 60]';      Kn = mean(Ki);
Zi = [0.65 0.75]';  Zn = mean(Zi);
wni = [1.7 2.5]';   wnn = mean(wni);

Gpn = Kn / (4.5*s*(1+2*Zn*s/wnn+(s/wnn)^2));
p = 1;
Kp = dcgain(s^p*Gpn);

Kd = 3;

%% Specifications
% S1
Gf = 1/Gs/Kd;

% S2
R0 = 1;
pr = 3.5e-1;
S0_star_S2 = pr/Kd/R0;

% S3
Dao = 8.5e-3;
pda = 1.75e-2;
S0_star_S3 = pda/Dao/Kp;

% S4
Dpo = 3e-3;
pdp = 0.375;
S0_star_S4 = pdp/2/Dpo;

% S5
as = 1e-2;
ws = 50;
pds = 3.3e-5;
Mt_hf = pds*Gs/as;
Mt_hf_db = mag2db(Mt_hf);

wc_max = 1/2*ws*sqrt(Mt_hf);

% S6-7-8
S = 0.09;
Z = abs(log(S))/sqrt(pi^2+log(S)^2);
Tpo = 1/(2*Z*sqrt(1-Z^2));
Spo = 2*Z*sqrt(2+4*Z^2+2*sqrt(1+8*Z^2))/(sqrt(1+8*Z^2)+4*Z^2-1);

tr = 2.35;
wn_tr = (pi-acos(Z))/tr*sqrt(1-Z^2);

ts = 8;
wn_ts = abs(log(0.05))/ts/Z; 

wn = max(wn_ts,wn_tr);

%% Weighting functions

% -- Design of Ws --
S_II = minreal(zpk(s*(s/wn+2*Z/wn)/((s/wn)^2+2*Z*s/wn+1)));
S0_star = S0_star_S4;
nu = 1;
S0 = s^(nu+p)*S0_star;

omega = logspace(-3,3,1000);
[magS0,~] = bode(S0,omega);
magS0 = squeeze(magS0);

figure(1)
semilogx(omega,mag2db(magS0),'r--');
grid on, hold on

[magS_II,~] = bode(S_II,omega);
magS_II = squeeze(magS_II);
semilogx(omega,mag2db(magS_II),'b--');
yline(mag2db(Spo))

Zs = 0.87;
wns = wn;
p1 = 0.029;
z1 = S0_star*wns^2*p1/Spo;
Ws = S0*(1+s/z1) / (1+s/p1)/(1+2*Zs*s/wns+(s/wns)^2);
[magWs,~] = bode(Ws,omega);
magWs = squeeze(magWs);
semilogx(omega,mag2db(magWs),'r');
hold off

% -- Design of Wt --
Zt = 0.707;
wnt = 4.88;
Wt = Tpo/(s^2/wnt^2+2*Z/wnt*s+1);
[magWt,~] = bode(Wt,omega);
magWt = squeeze(magWt);

figure(2)
semilogx(omega,mag2db(magWt), 'b');
grid on, hold on
yline(mag2db(Tpo));
xline(ws)
yline(Mt_hf_db);
hold off

% -- Design of Wu
new_calc = false;
nsamp = 10;
Kgrid = linspace(Ki(1),Ki(2),nsamp);
Zgrid = linspace(Zi(1),Zi(2),nsamp);
wngrid = linspace(wni(1),wni(2),nsamp);

cnt = 1;

if new_calc
    matD = zeros(1000,1000);
end

figure(3)
for ii=1:nsamp
    for jj=1:nsamp
        for kk=1:nsamp
            K_ = Kgrid(ii);
            Z_ = Zgrid(jj);
            wn_ = wngrid(kk);

            Gp = K_/(4.5*s*((s/wn_)^2+2*Z_*s/wn_+1));
            D = Gp/Gpn-1;
            [magD,~] = bode(D,omega);
            magD = squeeze(magD);
            if new_calc
                matD(cnt,:) = magD';
            end
            cnt = cnt+1;
            semilogx(omega,mag2db(magD))
            grid on, hold on
        end
    end
end

if new_calc
    figure(4)
    maxD = max(matD)';
    mod = vpck(maxD,omega);
    Wu_fit = fitmag(mod);
    [A,B,C,D] = unpck(Wu_fit);
    [num,den] = ss2tf(A,B,C,D);
    Wu = tf(num,den);
else
    Wu = 1.1259*(s+0.2323)*(s^2+2.644*s+2.78) / ((s+0.2338)*(s^2+3.228*s+6.22));
end

figure(3)
[magWu,~] = bode(Wu,omega);
magWu = squeeze(magWu);
semilogx(omega,mag2db(magWu),'LineWidth',2,'Color','r');
hold off

%% Hinf LMI
figure(5)
semilogx(omega,mag2db(magWu));
grid on, hold on
[magWt,~] = bode(1/Wt,omega);
magWt = squeeze(magWt);
semilogx(omega,mag2db(magWt));

W1 = 1/Ws;
wt = 2.7816;
W2 = (s^2/wt^2+2*Z/wt*s+1)/Tpo;

[magW2,~] = bode(W2,omega);
magW2 = squeeze(magW2);
semilogx(omega,mag2db(magW2));
hold off

wc = (0.85+2.49)/2;
lambda = 0.01*wc;

W1mod = minreal(W1*(s/(s+lambda))^(nu+p));
W2mod =1/Tpo;

[Am,Bm,Cm,Dm] = linmod('generalized_plant');
M = ltisys(Am,Bm,Cm,Dm);
M = sderiv(M,2,[1/wt 1]);
M = sderiv(M,2,[1/wt 1]);

[gopt, Gcmod] = hinflmi(M, [1 1], 0, 1e-2, [0 0 0]);
[Ac,Bc,Cc,Dc] =ltiss(Gcmod);
Gcmod = ss(Ac,Bc,Cc,Dc);
Gcmod = minreal(zpk(Gcmod));

omega2 = logspace(-150,150,4000);
Lnmod = minreal(Gcmod*Ga*Gpn*Gs*Gf);

figure(6)
nichols(Lnmod)
hold on 
myngridst(Tpo,Spo)


Gc = minreal(zpk(Gcmod/s*(s+0.01635)*(s+0.01703)/(s+5.591e-06)),1e-3);

% Nominal stability check
Ln = minreal(Gc*Ga*Gs*Gf*Gpn);
nichols(Ln)
hold off

Sn = minreal(1/(1+Ln),1e-3);
Tn = minreal(Ln/(1+Ln),1e-3);

% Robust stability
[mWu,~]=bode(1/Wu,omega);
mWu=squeeze(mWu);
figure(7)
semilogx(omega,mag2db(mWu))
grid on, hold on
[magTn,~]=bode(Tn,omega);
magTn=squeeze(magTn);
semilogx(omega,mag2db(magTn))
hold off

[magWu,~] = bode(Wu,omega);
magWu = squeeze(magWu);

Hinf_RS = norm(abs(magWu.*magTn),inf)

% Nominal performance
[magSn,~] = bode(Sn,omega);
magSn = squeeze(magSn);
figure(8)
semilogx(omega,mag2db(magSn));
grid on, hold on
[mWs,~] = bode(Ws,omega);
mWs = squeeze(mWs);
semilogx(omega,mag2db(mWs));
hold off

[magWsSn,~]=bode(minreal(1/Ws*Sn), omega);
magWsSn=squeeze(magWsSn);
Hinf_NP_Sn = norm(magWsSn,inf)

figure(9)
semilogx(omega,mag2db(magTn))
grid on, hold on
[magWt,~] = bode(Wt,omega);
magWt = squeeze(magWt);
semilogx(omega,magWt);
hold off

[magWtTn,~] = bode(minreal(1/Wt*Tn),omega);
magWtTn = squeeze(magWtTn);
Hinf_NP_Tn = norm(magWtTn,inf)

% Robust performance
[m1,~] = bode(minreal(Wu*Tn),omega); m1 = squeeze(m1);
[m2,~] = bode(minreal(Ws*Sn),omega); m2 = squeeze(m2);
mRP = m1+m2;
figure(10)
semilogx(omega,mag2db(mRP));
grid on, hold on
semilogx(omega,mag2db(m1));
semilogx(omega,mag2db(m2));
hold off

Hinf_RP = norm(mRP,inf)

%% Time domain requirements
[y,tout] = step(Tn,30);
figure(11)
plot(tout,y)
grid on

% Reference error
R0_ = R0;
Dao_ = 0;
Dpo_ = 0;
as_ = 0;
Tsim = 300;
out = sim('FCS.slx');
figure(11)
plot(out.er.Time,out.er.Data)
grid on

% Disturbance on actuator
R0_ = 0;
Dao_ = Dao;
Dpo_ = 0;
as_ = 0;
Tsim = 300;
out = sim('FCS.slx');
figure(12)
plot(out.yr.Time,out.yr.Data)
grid on

% Disturbance on plant
R0_ = 0;
Dao_ = 0;
Dpo_ = Dpo;
as_ = 0;
Tsim = 500;
out = sim('FCS.slx');
figure(13)
plot(out.yr.Time,out.yr.Data)
grid on

% Disturbance on sensor
R0_ = 0;
Dao_ = 0;
Dpo_ = 0;
as_ = as;
Tsim = 10;
out = sim('FCS.slx');
figure(14)
plot(out.yr.Time,out.yr.Data)
grid on

%% mu-analysis
Wk = (Ki(2)-Kn)/Kn;
Wwn = (wni(2)-wnn)/wnn;
WZ = (Zi(2)-Zn)/Zn;

WTmu = 1/Mt_hf;
[An,Bn,Cn,Dn] = linmod('N_WT');
Ns = minreal(zpk(ss(An,Bn,Cn,Dn)),1e-3);
[An,Bn,Cn,Dn] = ssdata(Ns);
N = pck(An,Bn,Cn,Dn);
omega = logspace(log10(ws),4,1000);
Nf = frsp(N,omega);
deltaset = [-1 0; -3 0; -1 0; 1 1];
mubnds = mu(Nf,deltaset);
figure(15)
vplot('liv,m',mubnds);

Ki = [16 64]';       Kn = mean(Ki);
Zi = [0.52 0.88]';   Zn = mean(Zi);
wni = [1.36 2.84]';  wnn = mean(wni);

Wk = (Ki(2)-Kn)/Kn;
Wwn = (wni(2)-wnn)/wnn;
WZ = (Zi(2)-Zn)/Zn;

[An,Bn,Cn,Dn] = linmod('N11');
Ns = minreal(zpk(ss(An,Bn,Cn,Dn)),1e-3);
[An,Bn,Cn,Dn] = ssdata(Ns);
N = pck(An,Bn,Cn,Dn);
omega = logspace(-3,3,1000);
Nf = frsp(N,omega);
deltaset = [-1 0; -3 0; -1 0];
mubnds = mu(Nf,deltaset);
figure(16)
vplot('liv,m',mubnds);

