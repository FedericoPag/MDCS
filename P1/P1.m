clear
close all
clc

s = tf('s');

%% PUIs and nominal model

K = [9, 16];            Kn = mean(K);
p1 = [0.55, 1.05];      p1n = mean(p1);
p2 = [1.9, 3.1];        p2n = mean(p2);

Gpn = Kn/(s*(1+s/p1n)*(1+s/p2n));
p = 1;
Kpn = dcgain(s^p*Gpn);

%% Parameters
Gs = 1;
Ga = 0.095;
Dao = 5.5e-3;
ap = 2e-2;          wp = 0.02;
as = 0.1;           ws = 40;

%% Specifications
% S1
Kd = 1;
Gf = 1/Kd/Gs;

% S2
pr = 1.5e-1;
S0_1_max = pr;

% S3
pda = 1.5e-2;
S0_2_max = pda/Kpn/Dao;

% S4
pdp = 5e-4;
Ms_lf = pdp/ap;
Ms_lf_db = mag2db(Ms_lf);

% S5
pds = 5e-4;
Mt_hf = pds*Gs/as;
Mt_hf_db = mag2db(Mt_hf);

% S6-7-8
tr = 3;
ts = 12;
S = 0.1;

Z = abs(log(S)/sqrt(pi^2+log(S)^2));
Tpo = 1/(2*Z*sqrt(1-Z^2));
Tpo_db = mag2db(Tpo);
Spo = 2*Z*sqrt(2+4*Z^2+2*sqrt(1+8*Z^2))/(sqrt(1+8*Z^2)-1+4*Z^2);
Spo_db = mag2db(Spo);

wn_min1 = (pi-acos(Z))/(tr*sqrt(1-Z^2));
wn_min2 = abs(log(0.05))/Z/ts;

%% Weighting functions
wn = wn_min1;
S_star0 = S0_2_max;
nu = 0;
N = 500;

% -- Design of Ws --
omega = logspace(-3,3,N);
S0 = s^(nu+p)*S_star0;
[magS0,~] = bode(S0,omega);
magS0 = squeeze(magS0);
figure(1)
semilogx(omega,20*log10(magS0),'b--');
hold on, grid on

SII = s*(s/wn+2*Z/wn)/((s/wn)^2+2*Z*s/wn+1);
SII_freq = freqresp(SII,omega);
magSII = abs(squeeze(SII_freq));
semilogx(omega,20*log10(magSII),'r--');
xline(wp); yline(Ms_lf_db);
yline(Spo_db)

a = S_star0;
z1 = 0.001;
p1 = 0.0086;
wns = 0.78;
Zs = 0.76;
z2 = a*wns^2*p1/(Spo*z1)+0.1;

Ws_inv = minreal(zpk(S0*(1+s/z1)*(1+s/z2)/(1+s/p1)/(1+2*Zs*s/wns+(s/wns)^2)));
magWs = freqresp(Ws_inv,omega);
magWs = abs(squeeze(magWs));
semilogx(omega,20*log10(magWs),'b');
hold off

% -- Design of Wt --
wnt = ws*10^((Mt_hf_db-Tpo_db)/40);
Wt_inv = Tpo/(1+((2*0.707)/wnt)*s+(s/wnt)^2);

magWt = freqresp(Wt_inv,omega);
magWt = abs(squeeze(magWt));
figure(2)
semilogx(omega,20*log10(magWt));
hold on, grid on
xline(ws); yline(Mt_hf_db);
yline(Tpo_db);
hold off

% -- Design of Wu --
nsamp = 10;

K = [9, 16];
p1 = [0.55, 1.05];
p2 = [1.9, 3.1];

gridK = linspace(K(1),K(2),nsamp);
gridp1 = linspace(p1(1),p1(2),nsamp);
gridp2 = linspace(p2(1),p2(2),nsamp);

new_calc = false;

if new_calc
    matDelta = zeros(nsamp^3,N);
    cnt = 1;
    figure(3)
    for ii=1:nsamp
        for jj=1:nsamp
            for kk=1:nsamp
                K_ = gridK(ii);
                p1_ = gridp1(jj);
                p2_ = gridp2(kk);
                
                Gp = minreal(zpk(K_/(s*(1+s/p1_)*(1+s/p2_))));
                Delta = (Gp/Gpn)-1;
                [magDelta,~] = bode(Delta,omega);
                magDelta = squeeze(magDelta);
                matDelta(cnt,:) = magDelta';
                cnt=cnt+1;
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
    Wu = minreal(zpk((1.083*s^3+3.543*s^2+2.283*s+0.3379)/(s^3+4.897*s^2+5.653*s+1.208)));
end

figure(4)
for ii=1:nsamp
    for jj=1:nsamp
        for kk=1:nsamp
            K_ = gridK(ii);
            p1_ = gridp1(jj);
            p2_ = gridp2(kk);
            
            Gp = minreal(zpk(K_/(s*(1+s/p1_)*(1+s/p2_))));
            Delta = (Gp/Gpn)-1;
            [magDelta,~] = bode(Delta,omega);
            magDelta = squeeze(magDelta);
            semilogx(omega,20*log10(magDelta));
            hold on, grid on
        end
    end
end

[magWu,~] = bode(Wu,omega);
magWu = squeeze(magWu);
semilogx(omega,20*log10(magWu),'LineWidth',2,'Color','r');
hold off

%% LMI H_infinity design
% Modification of W1
wc = 1;
Ts = 0.01;
lambda = Ts*wc;
W1 = minreal(zpk(inv(Ws_inv)),1e-3);
W1_mod = minreal(zpk(W1*(s/(s+lambda))^(nu+p)),1e-3);

% Choice W2
figure(5);
[magWu,~] = bode(Wu,omega);
magWu = squeeze(magWu);
semilogx(omega,20*log10(magWu),'LineWidth',2,'Color','r');
hold on, grid on
magWt = freqresp(1/Wt_inv,omega);
magWt = abs(squeeze(magWt));
semilogx(omega,20*log10(magWt));
hold off

%state space representation of the generalized_plant
% [Am,Bm,Cm,Dm]=linmod('generalized_plant');
% M=ltisys(Am,Bm,Cm,Dm);