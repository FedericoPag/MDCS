% Problem P1
%       Design of a controller Gc(s) that provides fulfillment of robust
%       stability and nominal performance requirements by using 
%       LMI H-infinity approach
%                
%                                       Carlo Migliaccio, 
%                                       Federico Pretini
%                                       17.11.2024
clear
close all 
clc

s=tf('s');

%% nominal model definition
%PUI
K=[9;16];           Kn=(K(1)+K(2))/2; 
p1=[0.55;1.05];     p1n=(p1(1)+p1(2))/2;
p2=[1.9;3.1];       p2n=(p2(1)+p2(2))/2; 

%nominal model for the plant
Gpn = minreal(zpk(Kn/(s*(1+s/p1n)*(1+s/p2n))))

p=1; 
Kpn=25/(2.5*0.8)

%% requirements translation

Gs=1; 
Ga=0.095; 
Kd=1; 

%(S1)
Gf=1/(Gs*Kd)

%(S2)
rho_r=1.5e-1;
S_star0_S2 = rho_r/abs(Kd)

%(S3)
rho_a=1.5e-2;
Dao=5.5e-3;
S_star0_S3 = rho_a/(Kpn*Dao)

%(S4)
rho_p=5e-4; 
ap=2e-2; 
wp=0.02; 
MS_LF=rho_p/ap
MS_LFdB=20*log10(MS_LF)
%constraints on wc

%(S5)
rho_s=5e-4; 
as=1e-1;
ws=40; 
MT_HF = (rho_s*Gs)/as
MT_HFdB=20*log10(MT_HF)

%(S6)-(S7)

sovr=0.1; 
zeta_II=abs(log(sovr))/sqrt(pi^2+(log(sovr))^2)
Tpo=1/(2*zeta_II*sqrt(1-zeta_II^2))
Tpo_dB=20*log10(Tpo)
Spo=(2*zeta_II*sqrt(2+4*zeta_II^2+2*sqrt(1+8*zeta_II^2)))/...
    (sqrt(1+8*zeta_II^2)+4*zeta_II^2-1)
Spo_dB=20*log10(Spo)

tro=3; 
wn_tr=(pi-acos(zeta_II))/(tro*sqrt(1-zeta_II^2))

tso=12;
alpha=5;
wn_ts=(-log(alpha/100))/(tso*zeta_II)

S_star0=S_star0_S2; 
wn = max(wn_tr, wn_ts);
nu=0;
%% Weighting function design

Num=500;

%---------------------DESIGN OF Ws-------------------------
%Ws_inv (solution 1)
omega=logspace(-3,3,Num);

S0=s^(nu+p)*S_star0; 
[magS0,~]=bode(S0,omega);
magS0=squeeze(magS0);
figure("Name","Weighting function Ws (solution 1)")
semilogx(omega,20*log10(magS0),'LineWidth',1,'LineStyle','--'); 
hold on, grid on

S_II=(s*(s/wn+(2*zeta_II/wn)))/(1+(2*zeta_II/wn)*s+(s/wn)^2);
SII_freq = freqresp(S_II, omega);
magSII=abs(squeeze(SII_freq)); 
semilogx(omega,20*log10(magSII),'LineStyle','--', 'Color','red')
title('$W_S(s)$ - Solution 1','Interpreter','latex','FontSize',14);
xlabel('Frequency (rad/s)','Interpreter','latex','FontSize',12);
ylabel('Magnitude (dB)','Interpreter','latex','FontSize',12);

%xline(wp); yline(MS_LFdB);      %mask
%yline(Spo_dB)


a=S_star0; 
z1=0.045;                          %zero at the frequency of the mask
wns=sqrt((Spo*z1)/a)            %two complex conjugate poles to reach Spo
WS1_inv = (a*s^(nu+p)*(1+s/z1))/(1+(2*0.69/wns)*s+(s/wns)^2);
magWS1=freqresp(WS1_inv,omega); 
magWS1 = abs(squeeze(magWS1)); 
semilogx(omega,20*log10(magWS1), 'LineWidth',2,'Color','k');

%Ws_inv (solution 2)
S0=s^(nu+p)*S_star0; 
[magS0,~]=bode(S0,omega);
magS0=squeeze(magS0);
figure("Name","Weighting function on Ws (solution2)")
semilogx(omega,20*log10(magS0),'LineWidth',1,'LineStyle','--'); 
hold on, grid on

S_II=(s*(s/wn+(2*zeta_II/wn)))/(1+(2*zeta_II/wn)*s+(s/wn)^2);
SII_freq = freqresp(S_II, omega);
magSII=abs(squeeze(SII_freq)); 
semilogx(omega,20*log10(magSII),'LineStyle','--', 'Color','red')

xline(wp); yline(MS_LFdB);      %mask
yline(Spo_dB)

z1=0.001;
p1=8.6e-3;
wns=0.78;
z2=(a*wns^2*p1)/(Spo*z1);
WS2_inv = minreal(zpk((a*s^(nu+p)*(1+s/z1)*(1+s/z2))/...
    ((1+s/p1)*(1+(2*0.78/wns)*s+(s/wns)^2))));
magWS2 = freqresp(WS2_inv,omega); 
magWS2=abs(squeeze(magWS2)); 
semilogx(omega,20*log10(magWS2), 'Color','k','LineWidth',1.5)
title('$W_S(s)$  - Solution 2','Interpreter','latex','FontSize',14);
xlabel('Frequency (rad/s)','Interpreter','latex','FontSize',12);
ylabel('Magnitude (dB)','Interpreter','latex','FontSize',12);


%------------------Design of W_T-------------------------

wnt=ws*10^((MT_HFdB-Tpo_dB)/40);
WT_inv = Tpo/(1+((2*0.707)/wnt)*s+(s/wnt)^2);

[magWT,~]=freqresp(WT_inv,omega); 
magWT=abs(squeeze(magWT)); 
figure("Name","Weighting function Wt")
semilogx(omega,20*log10(magWT),'LineWidth',1.5);
hold on, grid on
xline(ws); 
yline(MT_HFdB);
yline(Tpo_dB)
title(['$W_T(s)$'],'Interpreter','latex','FontSize',14);
xlabel('Frequency (rad/s)','Interpreter','latex','FontSize',12);
ylabel('Magnitude (dB)','Interpreter','latex','FontSize',12);

K=[9;16];            
p1=[0.55;1.05];     
p2=[1.9;3.1];        

% %--------------------Design of Wu---------------------------------
% nsamp=10; 
% gridK=linspace(K(1),K(2),nsamp);
% gridp1=linspace(p1(1), p1(2),nsamp); 
% gridp2=linspace(p2(1),p2(2),nsamp); 
% 
% matDelta=zeros(nsamp^3,Num); cnt=1; 
% %cloud of transfer functions
% figure("Name","Weighting function  Wu")
% for ii=1:nsamp
%     for jj=1:nsamp
%         for kk=1:nsamp
%             K_=gridK(ii); 
%             p1_=gridp1(jj); 
%             p2_=gridp2(kk);
% 
%             Gp = minreal(zpk(K_/(s*(1+s/p1_)*(1+s/p2_)))); 
%             Delta = (Gp/Gpn)-1; 
%             [magDelta,~]=bode(Delta,omega);
%             magDelta=squeeze(magDelta); 
%             matDelta(cnt,:)=magDelta';
%             cnt=cnt+1;
%             semilogx(omega,20*log10(magDelta)); 
%             hold on, grid on
%         end
%     end
% end
% 
% maxDelta=max(matDelta)'; 
% Wu_mag=vpck(maxDelta,omega);
% fit = fitmag(Wu_mag);
% [A,B,C,D]=unpck(fit);
% [numWu,denWu]=ss2tf(A,B,C,D); 
% Wu=tf(numWu,denWu)
% 
% %cloud of transfer functions
% figure("Name","Weighting function  Wu")
% for ii=1:nsamp
%     for jj=1:nsamp
%         for kk=1:nsamp
%             K_=gridK(ii); 
%             p1_=gridp1(jj); 
%             p2_=gridp2(kk);
% 
%             Gp = minreal(zpk(K_/(s*(1+s/p1_)*(1+s/p2_)))); 
%             Delta = (Gp/Gpn)-1; 
%             [magDelta,~]=bode(Delta,omega);
%             magDelta=squeeze(magDelta); 
%             semilogx(omega,20*log10(magDelta)); 
%             hold on, grid on
%         end
%     end
% end
% 
% [magWu,~]=bode(Wu,omega); 
% magWu=squeeze(magWu);
% semilogx(omega,20*log10(magWu),'LineWidth',2, 'Color','red');

Wu= minreal(zpk((1.083*s^3 + 3.543*s^2 + 2.283*s + 0.3379)/...
    (s^3 + 4.897*s^2 + 5.653*s + 1.208)));

%% LMI H_infinity design 

%Modification of W1
wc=1;               %from the specification on wc
lambda=0.01*wc; 
W1=minreal(zpk(inv(WS2_inv)),1e-3);               %Ws
W1mod=minreal(zpk( W1*((s/(s+lambda))^(nu+p)) ),1e-3); 

%choice of W2
hold off
figure("Name", "Wu vs Wt");
[magWu,~]=bode(Wu,omega); 
magWu=squeeze(magWu);
semilogx(omega,20*log10(magWu),'LineWidth',1, 'Color','red');
hold on, grid on
[magWT,~]=freqresp(1/WT_inv,omega); 
magWT=abs(squeeze(magWT)); 
semilogx(omega,20*log10(magWT),'LineWidth',1);
title('Comparison between $W_T$ and $W_u$','Interpreter','latex','FontSize',14);
xlabel('Frequency (rad/s)','Interpreter','latex','FontSize',12);
ylabel('Magnitude (dB)','Interpreter','latex','FontSize',12);
%W2=Wt
W2mod=1/Tpo; 

%state space representation of the generalized_plant
[Am,Bm,Cm,Dm]=linmod('generalized_plant');
M=ltisys(Am,Bm,Cm,Dm);

%I insert the zeros I have removed
M=sderiv(M,2,[1/wnt 1]);
M=sderiv(M,2,[1/wnt 1]);

%hinflmi controller
[gopt,Gc]=hinflmi(M,[1 1],0,1e-2,[0 0 0]);      
[Ac,Bc,Cc,Dc]=ltiss(Gc);
Gc=ss(Ac,Bc,Cc,Dc); 
Gc=minreal(zpk(Gc),1e-4);
[zGc, pGc, kGc]=zpkdata(Gc,'v')

 
%Removal of the high frequency poles
Gc_mod=minreal(zpk(Gc* ...
    ((1-s/pGc(1))*(s-pGc(5)))/(s-zGc(3))),1e-3)        

figure("Name", "Nichols diagram");
myngridst(Tpo,Spo); 
hold on,grid on

%% Check of performances

%check of nominal stability  
Ln=minreal(zpk(Gc_mod*Gpn*Gs*Ga*Gf));
Tn=Ln/(1+Ln);
Sn=1/(1+Ln);

L_II=minreal(zpk(inv(S_II)-1));
%nichols(Ln)
omega2=logspace(-10,10,1000);
[magLn,phaseLn]=nichols(Ln,omega2);
magLn=squeeze(magLn);
phaseLn=squeeze(phaseLn);
plot(phaseLn,20*log10(magLn),'LineWidth',2)

figure("Name","Big Picture");
%superimpose Gc
myngridst(Tpo,Spo); 
hold on,grid on
[magLn,phaseLn]=nichols(Ln,logspace(-150, 150,3000));
magLn=squeeze(magLn);
phaseLn=squeeze(phaseLn);
plot(phaseLn,20*log10(magLn),'LineWidth',2,'Color','blue')
Lnmod=minreal(Gc*Ga*Gpn*Gs*Gf);
[magLnmod,phaseLnmod]=nichols(Lnmod,logspace(-150, 150,3000));
magLnmod=squeeze(magLnmod);
phaseLnmod=squeeze(phaseLnmod);
plot(phaseLnmod,20*log10(magLnmod),'LineWidth',2,'Color','red')
axis([-360 0 -150 150])
title('Problem 1 -- Loop functions (big picture)','Interpreter','latex','FontSize',12);
xlabel('Phase (deg)','Interpreter','latex','FontSize',12);
ylabel('Magnitude (dB)','Interpreter','latex','FontSize',12); 
legend('','','','','$L(G_c)$','$L(G_{c,mod})$','Interpreter','latex','FontSize',12)

%bounds on the loop function L(s)
figure("Name","Bounds on L(s)")
[magLn,~]=bode(Ln,omega);
magLn=squeeze(magLn); 
semilogx(omega,20*log10(magLn),'LineWidth',1);
hold on, grid on

%lower bound
wlb=logspace(-4,-1,100);
[magWs,~]=bode(1/WS2_inv,wlb); 
magWs=squeeze(magWs);
[magWu,~]=bode(Wu,wlb); 
magWu=squeeze(magWu);
lb=squeeze((magWs-1)./(1-magWu));
semilogx(wlb,20*log10(lb),'Color','red','LineWidth',2);

%upper bound
wub=logspace(1,4,100);
[magWs,~]=bode(1/WS2_inv,wub); 
magWs=squeeze(magWs);
[magWu,~]=bode(Wu,wub); 
magWu=squeeze(magWu);
ub=squeeze(abs((magWs+1)./(1-magWu)));
semilogx(wub,20*log10(ub),'Color','green','LineWidth',2);

% check of robust stability WuTn
[magWu_inv,~]=bode(1/Wu,omega); 
magWu_inv=squeeze(magWu_inv);
figure("Name","robust stability check");
semilogx(omega,20*log10(magWu_inv),'LineWidth',1, 'Color','red');
hold on, grid on
[magTn,~]=bode(Tn,omega);
magTn=squeeze(magTn);
semilogx(omega,20*log10(magTn),'LineWidth',1)
title(['Robust stability ' ...
    '$\Vert W_u T_n \Vert_\infty < 1$'],'Interpreter','latex','FontSize',14);
xlabel('Frequency (rad/s)','Interpreter','latex','FontSize',12);
ylabel('Magnitude (dB)','Interpreter','latex','FontSize',12);

[magWu,~]=bode(Wu,omega); 
magWu=squeeze(magWu);

Hinf_WuTn=norm(abs(magWu.*magTn),inf)


%check of nominal performance
figure("Name","Nominal performance check(1)");
[magWT_inv,~]=freqresp(WT_inv,omega); 
magWT_inv=abs(squeeze(magWT_inv)); 
semilogx(omega,20*log10(magWT_inv),'LineWidth',1.5);
hold on, grid on
[magTn,~]=bode(Tn,omega);
magTn=squeeze(magTn);
semilogx(omega,20*log10(magTn),'LineWidth',1)
title(['Nominal performance ' ...
    '$\Vert W_T T_n \Vert_\infty < 1$'],'Interpreter','latex','FontSize',14);
xlabel('Frequency (rad/s)','Interpreter','latex','FontSize',12);
ylabel('Magnitude (dB)','Interpreter','latex','FontSize',12);


[magWT,~]=freqresp(1/WT_inv,omega); 
magWT=abs(squeeze(magWT)); 
Hinf_WtTn=norm(abs(magWT.*magTn),inf)


figure("Name","Nominal performance check(2)");
[magWs,~]=freqresp(WS2_inv,omega);
magWs=abs(squeeze(magWs));
semilogx(omega,20*log10(magWs),'LineWidth',1.5);
hold on, grid on
[magSn,~]=bode(Sn,omega);
magSn=squeeze(magSn);
semilogx(omega,20*log10(magSn),'LineWidth',1)
title(['Nominal performance ' ...
    '$\Vert W_S S_n \Vert < 1$'],'Interpreter','latex','FontSize',14);
xlabel('Frequency (rad/s)','Interpreter','latex','FontSize',12);
ylabel('Magnitude (dB)','Interpreter','latex','FontSize',12);

[magWs,~]=freqresp(1/WS2_inv,omega);
magWs=abs(squeeze(magWs));

Hinf_WsSn=norm(abs(magWs.*magSn),inf)

%check of robust performance 
[magWuTn,~]=bode(minreal(Wu*Tn),omega); 
magWuTn=squeeze(magWuTn);
Ws=1/WS2_inv;
[magWsSn,~]=bode(minreal(Ws*Sn),omega); magWsSn=squeeze(magWsSn);
figure("Name","Check of robust performance"); 
semilogx(omega,20*log10(magWuTn),'LineWidth',1,'LineStyle','--'); 
hold on, grid on
semilogx(omega,20*log10(magWsSn),'LineWidth',1,'LineStyle','--');
sum=magWuTn+magWsSn; 
semilogx(omega,20*log10(sum),'LineWidth',2,'Color','red')
title(['Robust performance ' ...
    '$\Vert \vert W_u T_n \vert + \vert W_S S_n\vert < 1$'],'Interpreter','latex','FontSize',14);
xlabel('Frequency (rad/s)','Interpreter','latex','FontSize',12);
ylabel('Magnitude (dB)','Interpreter','latex','FontSize',12);

Hinf_WuTn_WuSn=norm(sum,inf)

%% check of the nominal performance in the time domain

%check of transient requirements
figure("Name","Transient Analysis")
step(Tn)
grid on
title('Transient analysis','Interpreter','latex','FontSize',14);
xlabel('Time (s)','Interpreter','latex','FontSize',12);
ylabel('$y(t)$','Interpreter','latex','FontSize',12);

%check of (S2)
R0=1; 
Dao=0; 
ap=0; 
as=0; 
Tsim=100*tso;
out=sim('general_scheme.slx');
figure("Name","e_r")
plot(out.e_r.time, out.e_r.data);
grid on

%check of (S3)
R0=0; 
Dao=5.5e-3;
ap=0; 
as=0; 
Tsim=100*tso;
out=sim('general_scheme.slx');
figure("Name","e_da")
plot(out.e_yd.time, out.e_yd.data);
grid on

%check of (S4)
R0=0; 
Dao=0;
ap=2e-2; 
as=0; 
Tsim=200*tso;
out=sim('general_scheme.slx');
figure("Name","e_dp")
plot(out.e_yd.time, out.e_yd.data);
grid on

%check of (S5)
R0=0; 
Dao=0;
ap=0; 
as=1e-1;
Tsim=5;
out=sim('general_scheme.slx');
figure("Name","e_dp")
plot(out.e_yd.time, out.e_yd.data);
grid on

%% mu-analysis (TODO)






















