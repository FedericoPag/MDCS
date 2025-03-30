clear
close all
clc

s = tf('s');

%% Parameters
Ki = [9 16]';
p1i = [0.55 1.05]';
p2i = [1.9 3.1]';

Kn = mean(Ki);
p1n = mean(p1i);
p2n = mean(p2i);

Gpn = Kn / s / (1+s/p1n) / (1+s/p2n);
p = 1;
Kp = dcgain(s^p*Gpn); 


Gs = 1;
Ga = 0.095;
Dao = 5.5e-3;
ap = 2e-2;
wp = 0.02;
as = 0.1;
ws = 40;
Kd = 1;

%% Specifications
% S1
Gf = 1/(Gs*Kd);

% S2
pr = 1.5e-1;
S0_star_1 = pr;

% S3
pda = 1.5e-2;
S0_star_2 = pda/Kp/Dao;

S0_star = min (S0_star_1,S0_star_2);
nu = 0;

% S4
pdp = 5e-4;
Ms_lf = pdp/ap;
Ms_lf_db = mag2db(Ms_lf);

% S5
pds = 5e-4;
Mt_hf = pds*Gs/as;
Mt_hf_db = mag2db(Mt_hf);

% S6-7-8
Z = abs(log(0.1)/sqrt(log(0.1)^2+pi^2));
Tpo = 1/(2*Z*sqrt(1-Z^2));
Spo = 2*Z*sqrt(2+4*Z^2+2*sqrt(1+8*Z^2))/(sqrt(1+8*Z^2)-1+4*Z^2);

wn1 = (pi-acos(Z))/3/sqrt(1-Z^2);
wn2 = abs(log(0.05))/12/Z;

wn = max(wn1,wn2);

%% Weighting functions
N = 500;

% -- Design of Ws --
omega = logspace(-3,3,N);
S0 = s^(nu+p)*S0_star;
[magS0,~] = bode(S0,omega);
magS0 = squeeze(magS0);
figure(1)
semilogx(omega,20*log10(magS0),'b--');
hold on, grid on

S_II = s*(s/wn+2*Z/wn)/((s/wn)^2+2*Z*s/wn+1);
SII_freq = freqresp(S_II,omega);
magSII = abs(squeeze(SII_freq));
semilogx(omega,20*log10(magSII),'r--');
xline(wp); yline(Ms_lf_db);
yline(mag2db(Spo))

wns = wn;
Zs = Z+0.25;
z1 = 0.001;
p1 = 0.0089;
z2 = wns^2*p1*S0_star/Spo/z1;

Ws_inv = minreal(zpk(S0 * (1+s/z2)*(1+s/z1)/(1+s/p1)/(s^2/wns^2+2*Zs/wns*s+1)));
magWs = freqresp(Ws_inv,omega);
magWs = abs(squeeze(magWs));
semilogx(omega,20*log10(magWs),'b');
hold off

% -- Design of Wt --
wnt = ws*10^((Mt_hf_db-mag2db(Tpo))/40);
Wt_inv = Tpo/(1+((2*0.707)/wnt)*s+(s/wnt)^2);

magWt = freqresp(Wt_inv,omega);
magWt = abs(squeeze(magWt));
figure(2)
semilogx(omega,20*log10(magWt));
hold on, grid on
xline(ws); yline(Mt_hf_db);
yline(mag2db(Tpo));
hold off

% -- Design of Wu --
nsamp = 10;

gridK = linspace(Ki(1),Ki(2),nsamp);
gridp1 = linspace(p1i(1),p1i(2),nsamp);
gridp2 = linspace(p2i(1),p2i(2),nsamp);

new_calc = false;

if new_calc
    matDelta = zeros(nsamp^3,N);
    cnt = 1;
    figure(3);
    for ii=1:nsamp
        for jj=1:nsamp
            for kk=1:nsamp
                K = gridK(ii);
                p1 = gridp1(jj);
                p2 = gridp2(kk);

                Gp = minreal(zpk(K/(s*(1+s/p1)*(1+s/p2))));
                Delta = Gp/Gpn-1;
                [magDelta,~] = bode(Delta,omega);
                magDelta = squeeze(magDelta);
                matDelta(cnt,:) = magDelta';
                cnt = cnt+1;
                semilogx(omega,20*log10(magDelta));
                hold on, grid on
            end
        end
    end

    maxDelta = max(matDelta)';
    Wu_mag = vpck(maxDelta,omega);
    fit = fitmag(Wu_mag);
    [A,B,C,D] = unpck(fit);
    [num,den] = ss2tf(A,B,C,D);
    Wu = tf(num,den);
else
    figure(3);
    for ii=1:nsamp
        for jj=1:nsamp
            for kk=1:nsamp
                K = gridK(ii);
                p1 = gridp1(jj);
                p2 = gridp2(kk);

                Gp = minreal(zpk(K/(s*(1+s/p1)*(1+s/p2))));
                Delta = Gp/Gpn-1;
                [magDelta,~] = bode(Delta,omega);
                magDelta = squeeze(magDelta);
                semilogx(omega,20*log10(magDelta));
                hold on, grid on
            end
        end
    end
    Wu = minreal(zpk((1.083*s^3+3.543*s^2+2.283*s+0.3379)/(s^3+4.897*s^2+5.653*s+1.208)));
end


[magWu,~] = bode(Wu,omega);
magWu = squeeze(magWu);
semilogx(omega,20*log10(magWu),'LineWidth',2,'Color','r');
hold off

%% LMI H_infinity design
% Modification of W1
wc = 1;
Ts = 0.01;
lambda = wc*Ts;
W1 = minreal(zpk(inv(Ws_inv)),1e-3);
W1_mod = minreal(zpk(W1*(s/(s+lambda))^(nu+p)),1e-3);

% Choice of W2
figure(4);
[magWu,~] = bode(Wu,omega);
magWu = squeeze(magWu);
semilogx(omega,20*log10(magWu),'LineWidth',2,'Color','r');
grid on, hold on
[magWt,~] = bode(1/Wt_inv,omega);
magWt = squeeze(magWt);
semilogx(omega,20*log10(magWt),'LineWidth',2,'Color','b');
hold off
W2 = 1/Wt_inv;
W2_mod = 1/Tpo;

% SS representation of the generalized plant
[Am,Bm,Cm,Dm] = linmod("generalized_plant");
M = ltisys(Am,Bm,Cm,Dm);
M = sderiv(M,2,[1/wnt 1]);
M = sderiv(M,2,[1/wnt 1]);

[gopt, Gc] = hinflmi(M,[1 1],0,1e-2,[0 0 0]);
[Ac,Bc,Cc,Dc] = ltiss(Gc);
Gc = ss(Ac,Bc,Cc,Dc);
Gc = minreal(zpk(Gc),1e-4);
[zGc,pGc,kGc] = zpkdata(Gc,'v');

% Removal of the high frequency poles
Gc_mod = minreal(zpk(Gc*(1-s/pGc(1))*(s-pGc(5))/(s-zGc(3))),1e-3);

%% Check performances

figure(5)
myngridst(Tpo,Spo)
hold on

% Nominal functions
Ln = minreal(zpk(Gc*Ga*Gpn*Gf*Gs),1e-3);
Tn = minreal(Ln/(1+Ln),1e-3);
Sn = minreal(1/(1+Ln),1e-3);

nichols(Ln);
hold off

% Bounds on the loop function
figure(6)
[magLn,~]=bode(Ln,omega);
magLn=squeeze(magLn); 
semilogx(omega,20*log10(magLn),'LineWidth',1);
grid on, hold on

% lower bound
wlb = logspace(-4,-1,100);
[magWs,~] = bode(1/Ws_inv,wlb);
magWs = squeeze(magWs);
[magWu,~] = bode(Wu,wlb);
magWu = squeeze(magWu);
lb = squeeze(abs((magWs+1)./(1-magWu)));
semilogx(wlb,20*log10(lb),'LineWidth',2);

% upper bound
wub = logspace(1,4,100);
[magWs,~] = bode(1/Ws_inv,wub);
magWs = squeeze(magWs);
[magWu,~] = bode(Wu,wub);
magWu = squeeze(magWu);
ub = squeeze(abs((magWs+1)./(1-magWu)));
semilogx(wlb,20*log10(ub),'LineWidth',2);

% Robust stability WuTn
[magWu_inv,~]=bode(1/Wu,omega); 
magWu_inv=squeeze(magWu_inv);
figure(7);
semilogx(omega,20*log10(magWu_inv),'LineWidth',1, 'Color','red');
hold on, grid on
[magTn,~]=bode(Tn,omega);
magTn=squeeze(magTn);
semilogx(omega,20*log10(magTn),'LineWidth',1)
hold off

[magWu,~]=bode(Wu,omega); 
magWu=squeeze(magWu);

Hinf_WuTn=norm(abs(magWu.*magTn),inf);

%% Check nominal performance in time domain

% Check on transient
figure(8)
step(Tn)
grid on

Gc_mod = 4306.5*(s+2.5)*(s+0.8)*(s+0.7079)*(s+0.008629)/((s+1521)*(s+6.261)*(s+0.5766)*(s+0.001));

% check on (S2)
R0 = 1;
Dao = 0;
ap = 0;
as = 0;
Tsim = 100*12;
out = sim('control_system.slx');
figure(9)
plot(out.e_r.Time,out.e_r.Data);
grid on

% check on (S3)
R0 = 0;
Dao = 5.5e-3;
ap = 0;
as = 0;
Tsim = 100*12;
out = sim('control_system.slx');
figure(10)
plot(out.e_yd.Time, out.e_yd.Data);
grid on

% check on (S4)
R0 = 0;
Dao = 0;
ap = 2e-2;
as = 0;
Tsim = 200*12;
out = sim('control_system.slx');
figure(11)
plot(out.e_yd.Time,out.e_yd.Data);
grid on

% check on (S5)
R0 = 0;
Dao = 0;
ap = 0;
as = 1e-1;
Tsim = 5;
out = sim('control_system.slx');
figure(12)
plot(out.e_yd.Time,out.e_yd.Data);
grid on


