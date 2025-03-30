clear
close all
clc

Gs=3;
Ga=-0.27; 

p=1;
Kp=40/4.5

Kd=3; 

%Requirement on Steady-State of the feedback control system (S1) 
Gf=1/(Gs*Kd); 

%Steady-state output error (S2)
R0=1; 
rho_r=3.5e-1; 
S_star0_S2 = rho_r/(Kd*R0)

%Steady-state output error (polynomial disturbance on the actuator) (S3)
Da0=8.5e-3; 
rho_a=1.75e-2;

S_star0_S3 = rho_a/(Kp*Da0)

%Steady-state output error (polynomial disturbance on the plant) (S4)
rho_p=0.375; 
Dp0=3e-3; 

S_star0_S4= rho_p/(2*Dp0)

%Steady-state output error due to a sinusoidal disturbance on the
%sensor(S5)
ws=50; 
as=1e-2; 
rho_s=3.3e-5; 

MT_HF=(rho_s*Gs)/as
MT_HF_dB=20*log10(MT_HF)

%Transient requirements (overshoot, rise time, settling time) (S6)-(S8)
sovr=0.09; 
zeta_II = abs(log(sovr))/sqrt(pi^2+(log(sovr))^2)

Tp0=1.036; Tp0_dB=20*log10(Tp0); 
Sp0=1.35;  Sp0_dB=20*log10(Sp0);

ts=8; 
alpha=0.05; 
tr=2.35;
wn_tr=(pi-acos(zeta_II))/tr*sqrt(1-zeta_II^2)
wn_ts=-log(alpha)/(ts*zeta_II)

omega=logspace(-3, 3, 1000);
%Weighting function design W_S, W_T, W_U
s=tf('s')
wn=0.7514;
nu=1; p=1; 

%Shape in the Laplace domain of the prototype II order system 
S_II = minreal((s*((s/wn^2)+(2*(zeta_II/wn)))/((1+2*(zeta_II/wn)*s)+(s/wn)^2)))

S_star0=62.5;
S0=s^(nu+p)*S_star0;

figure(1)
a=S_star0;
p1=0.026; 
wns=0.69;
z=(a*p1*wns^2)/Sp0
WS=(a*s^(nu+p)*(1+s/z))/((1+s/p1)*(1+(2*0.82/wns)*s+(s/wns)^2))
bodemag(S_II, 'b--',S0, 'r--',WS);
hold on 
yline(Sp0_dB)

%Weighting function on T(s) (complementary sensitivity function)
wT=ws*10^((MT_HF_dB-Tp0_dB)/40);
WT=Tp0/(1+1.414/wT*s+(s/wT)^2)

figure(2)
T_II = minreal(1/((1+2*(zeta_II/wn)*s)+(s/wn)^2))
bodemag(T_II, 'b--', WT, 'k')
hold on
xline(ws)
yline(MT_HF_dB)

%Design of Wu
K=[20;60];          Kn=mean(K);
zeta=[0.65;0.75];   zetan=mean(zeta);
w_n=[1.7;2.5];      w_nn=mean(w_n); 
wnn=w_nn;

Gpn=Kn/(4.5*s*(1+(2*zetan/w_nn)*s+(s/w_nn)^2));

% Nsamp=10; 
% Kgrid=linspace(K(1), K(2),Nsamp); 
% zetagrid=linspace(zeta(1),zeta(2),Nsamp); 
% w_ngrid=linspace(w_n(1),w_n(2),Nsamp); 
% 
% cnt=1; 
% matDelta=zeros(1000,1000);
% 
% for ii=1:Nsamp
%     for jj=1:Nsamp
%         for kk=1:Nsamp
%             K_=Kgrid(ii); zeta_=zetagrid(jj); w_n_=w_ngrid(kk); 
%             Gp=K_/(4.5*s*(1+(2*zeta_/w_n_)*s+(s/w_n_)^2));
%             Delta=Gp/Gpn-1; 
%             [magDelta,~]=bode(Delta,omega);
%             magDelta=squeeze(magDelta); 
%             matDelta(cnt,:)=magDelta'; 
%             cnt=cnt+1;
%         end
%     end
% end
% 
% maxDelta=max(matDelta)'; 
% mod=vpck(maxDelta,omega); 
% Wu_fit=fitmag(mod); 
% [A,B,C,D]=unpck(Wu_fit); 
% [numWu,denWu]=ss2tf(A,B,C,D); 
% Wu=tf(numWu,denWu); 
% 
% figure("Name","Uncertainty model set"); 
% for ii=1:Nsamp
%     for jj=1:Nsamp
%         for kk=1:Nsamp
%             K_=Kgrid(ii); zeta_=zetagrid(jj); w_n_=w_ngrid(kk); 
%             Gp=K_/(4.5*s*(1+(2*zeta_/w_n_)*s+(s/w_n_)^2));
%             Delta=Gp/Gpn-1; 
%             [magDelta,~]=bode(Delta,omega);
%             magDelta=squeeze(magDelta); 
%             semilogx(omega,20*log10(magDelta));
%             hold on, zoom on, grid on
%         end
%     end
% end
% 
% [magWu,~]=bode(Wu,omega); magWu=squeeze(magWu); 
% semilogx(omega,20*log10(magWu),'LineWidth',2,'Color','red');

Wu=(1.1259*(s+0.2323)*(s^2 + 2.644*s + 2.78))/...
((s+0.2338)*(s^2 + 3.228*s + 6.22));

[magWu,~]=bode(Wu,omega); magWu=squeeze(magWu);

%% Hinf LMI

figure("Name","choice of W2"); 
semilogx(omega,20*log10(magWu),'LineWidth',1.5); 
[magWt,~]=bode(1/WT, omega);    magWt=squeeze(magWt); 
hold on,grid on, zoom on
semilogx(omega,20*log10(magWt),'LineWidth',1.5);
wt2=wT*0.7;
W2=(1+1.414/wt2*s+(s/wt2)^2)/Tp0; 
[magW2,~]=bode(W2,omega);   magW2=squeeze(magW2); 
semilogx(omega,20*log10(magW2),'LineWidth',1.5);
xlabel('Frequency (rad/s)','Interpreter','latex','FontSize',12);
ylabel('Magnitude (dB)','Interpreter','latex','FontSize',12);
title('Choice of $W_2$ for $\mathcal{H}_\infty$ synthesis','Interpreter','latex', ...
    'FontSize',14)
legend('$W_u$', '$W_T$','$W_2$','Interpreter','latex','FontSize',12)


wc=(0.85+2.49)/2; 
lambda=0.01*wc;

W1=1/WS; 
W1mod=minreal(W1*((s/(s+lambda))^(nu+p)));
W2mod=1/Tp0;

[Am,Bm,Cm,Dm]=linmod('generalized_plant'); 
M=ltisys(Am,Bm,Cm,Dm); 

M=sderiv(M,2,[1/wt2 1]); 
M=sderiv(M,2,[1/wt2 1]); 

[gopt,Gcmod]=hinflmi(M,[1 1],0,1e-2,[0 0 0]); 
[Ac,Bc,Cc,Dc]=ltiss(Gcmod); 
Gcmod=ss(Ac,Bc,Cc,Dc); 
Gcmod=minreal(zpk(Gcmod))

omega2=logspace(-150,150,4000);
Lnmod=minreal(Gcmod*Ga*Gpn*Gs*Gf);
[magLnmod,phLnmod]=bode(Lnmod,omega2); 
magLnmod=squeeze(magLnmod); 
phLnmod=squeeze(phLnmod);

figure("Name","BigPicture")
plot(phLnmod, 20*log10(magLnmod),'LineWidth',2); 
axis([-360 0 -150 150])
hold on
myngridst(Tp0,Sp0);

[zGc, pGc, kGc]=zpkdata(Gcmod,'v')
%clean the Gcmod
Gc=minreal((Gcmod) *((1-s/pGc(1))*(s-pGc(6))*(s-pGc(5))) /...
 (s-zGc(2)))/(s^nu)
Gc=minreal(zpk(Gc),1e-4); 

%check of nominal stability
Ln=minreal(Gc*Ga*Gpn*Gs*Gf);
[magLn,phLn]=bode(Ln,omega2); 
magLn=squeeze(magLn); 
phLn=squeeze(phLn);
plot(phLn,20*log10(magLn),'LineWidth',2);
title('$L_n$ vs $L_{n,mod}$','Interpreter','latex','FontSize',14);
xlabel('Phase (deg)', 'Interpreter','latex','FontSize',12); 
ylabel('Magnitude (dB)', 'Interpreter','latex','FontSize',12); 
legend('$L_n(G_{c,mod})$','','','','','$L_n(G_c)$', ...
    'Interpreter','latex','FontSize',12);


Sn=minreal(1/(1+Ln),1e-3);
Tn=minreal(Ln/(1+Ln),1e-3);

% check of robust stability
figure("Name","RS"); 
[mWui,~]=bode(1/Wu,omega); 
mWui=squeeze(mWui); 
semilogx(omega,20*log10(mWui),'LineWidth',1.5); 
[magTn,~]=bode(Tn,omega); magTn=squeeze(magTn);
hold on, grid on 
semilogx(omega,20*log10(magTn),'LineWidth',1.5);
xlabel('Frequency (rad/s)', 'Interpreter','latex','FontSize',12); 
ylabel('Magnitude (dB)', 'Interpreter','latex', 'FontSize',12); 
title('Check of robust stability ($\Vert W_u T_n \Vert_\infty < 1)$', ...
    'Interpreter','latex','FontSize',14);

[magWu,~]=bode(Wu,omega);
magWu=squeeze(magWu);
Hinf_RS = norm(abs(magWu.*magTn),inf)
%Hinf_RS=norm(Wu*Tn, inf)

% check of nominal performance 
figure("Name", "NP on Sn")
[magSn,~]=bode(Sn,omega); magSn=squeeze(magSn); 
semilogx(omega,20*log10(magSn),'LineWidth',1.5);
hold on, zoom on, grid on
[magWs,~]=bode(WS,omega); magWs=squeeze(magWs); 
semilogx(omega,20*log10(magWs),'LineWidth',1.5);
xlabel('Frequency (rad/s)', 'Interpreter','latex','FontSize',12); 
ylabel('Magnitude (dB)', 'Interpreter','latex', 'FontSize',12); 
title('Check of nominal Performance ($\Vert W_S S_n \Vert_\infty < 1)$', ...
    'Interpreter','latex','FontSize',14);

[magWsSn,~]=bode(minreal(1/WS*Sn), omega);
magWsSn=squeeze(magWsSn);
Hinf_NP_Sn = norm(magWsSn,inf)

figure("Name","NP on Tn"); 
semilogx(omega,20*log10(magTn),'LineWidth',1.5); 
hold on, zoom on, grid on
[magWt,~]=bode(WT,omega); magWt=squeeze(magWt); 
semilogx(omega,20*log10(magWt),'LineWidth',1.5);
xlabel('Frequency (rad/s)', 'Interpreter','latex','FontSize',12); 
ylabel('Magnitude (dB)', 'Interpreter','latex', 'FontSize',12); 
title('Check of nominal Performance ($\Vert W_T T_n \Vert_\infty < 1)$', ...
    'Interpreter','latex','FontSize',14);

[magWtTn,~]=bode(minreal(1/WT*Tn),omega); magWtTn=squeeze(magWtTn); 
Hinf_NP_Tn=norm(magWtTn,inf)

%check of robust performance || |WuTn| + |WsSn| || 
figure("Name","RP"); 
[magt1,~]=bode(minreal(Wu*Tn),omega);   magt1=squeeze(magt1); 
[magt2,~]=bode(minreal(WS*Sn),omega);   magt2=squeeze(magt2);
magRP=magt1+magt2; 
semilogx(omega,20*log10(magt1),'LineStyle','--'); 
hold on, grid on
semilogx(omega,20*log10(magt2),'LineStyle','--');
semilogx(omega,20*log10(magRP),'LineWidth',1.5); 
xlabel('Frequency (rad/s)', 'Interpreter','latex','FontSize',12); 
ylabel('Magnitude (dB)', 'Interpreter','latex', 'FontSize',12); 
title(['Check of Robust Performance ($\Vert \vert W_S S_n\vert +' ...
    '\vert W_u T_n \vert \Vert_\infty < 1)$'], ...
    'Interpreter','latex','FontSize',14);

Hing_RP=norm(magRP,inf)

% nominal performance(time domain)

figure("Name","Step Response"); 
[y,tout]=step(Tn,30); 
plot(tout, y,'LineWidth',1.5);
xlabel('time (s)', 'Interpreter','latex','FontSize',12); 
ylabel('$y(t)$', 'Interpreter','latex', 'FontSize',12); 
title(['Step response'], ...
    'Interpreter','latex','FontSize',14);
grid on 


figure("Name","Steady state errors");
subplot(2,2,1);
R0_=1; 
Da0_=0; 
Dp0_=0; 
as_=0;
Tsim=500; 
out=sim('FCS.slx'); 
%figure("Name","Tracking Error")
plot(out.err.time, out.err.data,'LineWidth',1.5);
xlabel('time (s)', 'Interpreter','latex','FontSize',12); 
ylabel('$e_r(t)$', 'Interpreter','latex', 'FontSize',12); 
title(['$\vert e_r^\infty \vert$'], ...
    'Interpreter','latex','FontSize',14);
hold on, grid on

% disturbance on the actuator
subplot(2,2,2);
R0_=0; 
Da0_=Da0;
Dp0_=0; 
as_=0; 
Tsim=500; 
out=sim('FCS.slx');
%figure("Name","da");
plot(out.y.time, out.y.data, 'LineWidth', 1.5)
xlabel('time (s)', 'Interpreter','latex','FontSize',12); 
ylabel('$e_r(t)$', 'Interpreter','latex', 'FontSize',12); 
title(['$\vert e_{d_a}^\infty \vert$'], ...
    'Interpreter','latex','FontSize',14);
grid on

% disturbance on the plant
subplot(2,2,3);
R0_=0; 
Da0_=0;
Dp0_=Dp0; 
as_=0; 
Tsim=500; 
out=sim('FCS.slx'); 
%figure("Name","dp");
plot(out.y.time, out.y.data, 'LineWidth', 1.5)
xlabel('time (s)', 'Interpreter','latex','FontSize',12); 
ylabel('$e_r(t)$', 'Interpreter','latex', 'FontSize',12); 
title(['$\vert e_{d_p}^\infty \vert$'], ...
    'Interpreter','latex','FontSize',14);
grid on

% disturbance on the sensor
subplot(2,2,4);
R0_=0; 
Da0_=0;
Dp0_=0; 
as_=as; 
Tsim=500; 
out=sim('FCS.slx'); 
%figure("Name","ds");
plot(out.y.time, out.y.data, 'LineWidth', 1.5)
xlabel('time (s)', 'Interpreter','latex','FontSize',12); 
ylabel('$e_r(t)$', 'Interpreter','latex', 'FontSize',12); 
title(['$\vert e_{d_s}^\infty \vert$'], ...
    'Interpreter','latex','FontSize',14);
grid on

%% mu-analysis

Wk=(K(2)-Kn)/Kn; 
Wwn=(w_n(2)-w_nn)/w_nn;
Wzeta=(zeta(2)-zetan)/zetan; 

WTmu=1/MT_HF; 
[An,Bn,Cn,Dn]=linmod('N_WT');
Ns=minreal(zpk(ss(An,Bn,Cn,Dn)),1e-3);
[An,Bn,Cn,Dn]=ssdata(Ns);
N=pck(An,Bn,Cn,Dn);
omega=logspace(log10(ws),4,1000);
Nf=frsp(N,omega);
deltaset=[-1,0; -3,0; -1,0;1,1];
mubnds=mu(Nf,deltaset);
figure("Name","mu-analysis on S5");
vplot('liv,m',mubnds);
legend('$\mu_{ub}$','$\mu_{lb}$','Interpreter','latex');


K=[16;64];          Kn=mean(K);
zeta=[0.52;0.88];   zetan=mean(zeta);
w_n=[1.36;2.84];      w_nn=mean(w_n); 
wnn=w_nn;

Wk=(K(2)-Kn)/Kn; 
Wwn=(w_n(2)-w_nn)/w_nn;
Wzeta=(zeta(2)-zetan)/zetan; 

[An,Bn,Cn,Dn]=linmod('N11');
Ns=minreal(zpk(ss(An,Bn,Cn,Dn)),1e-3);
[An,Bn,Cn,Dn]=ssdata(Ns);
N=pck(An,Bn,Cn,Dn);
omega=logspace(-3,3,1000);
Nf=frsp(N,omega);
deltaset=[-1,0; -3,0; -1,0];
mubnds=mu(Nf,deltaset);
figure("Name","stability check");
vplot('liv,m',mubnds);
legend('$\mu_{ub}$','$\mu_{lb}$','Interpreter','latex');

% mu-analysis on RP of S3
WSmu=1/(s*S_star0_S3);
[An,Bn,Cn,Dn]=linmod('N_WS');
Ns=minreal(zpk(ss(An,Bn,Cn,Dn)),1e-3);
[An,Bn,Cn,Dn]=ssdata(Ns);
N=pck(An,Bn,Cn,Dn);
omega=logspace(-8,-4,1000);
Nf=frsp(N,omega);
deltaset=[-1,0; -3,0; -1,0;1,1];
mubnds=mu(Nf,deltaset);
figure("Name","mu-analysis on S3");
vplot('liv,m',mubnds);
legend('$\mu_{ub}$','$\mu_{lb}$','Interpreter','latex');






























































return




% %mu-analysis
% Wk=(K(2)-Kn)/Kn; 
% Wwn=(w_n(2)-wnn)/wnn;
% Wzeta=(zeta(2)-zetan)/zetan;
% 
% %Robust performance on S3
% %WSmu=1/(s^(nu+p)*S_star0_S3;
% WSmu=1/(s*S_star0_S3);
% [An,Bn,Cn,Dn]=linmod('N_WS');
% Ns=minreal(zpk(ss(An,Bn,Cn,Dn)));
% [An,Bn,Cn,Dn]=ssdata(Ns);
% N=pck(An,Bn,Cn,Dn);
% omega=logspace(-8,-4,1000);
% Nf=frsp(N,omega);
% deltaset=[-1,0;-2,0;-1,0;1,1];
% mubnds=mu(Nf,deltaset);
% figure("Name","mu analysis: RP on S3");
% vplot('liv,m',mubnds);
% title('$\mu$-analysis: RP on S3','Interpreter','latex');
% legend('$\mu_{ub}$', '$\mu_{lb}$','Interpreter','latex', ...
%     'FontSize', 12);
% 
% %Robust performance on S4
% WSmu=1/(s^2*S_star0_S4);
% [An,Bn,Cn,Dn]=linmod('N_WS');
% Ns=minreal(zpk(ss(An,Bn,Cn,Dn)));
% [An,Bn,Cn,Dn]=ssdata(Ns);
% N=pck(An,Bn,Cn,Dn);
% omega=logspace(-8,-4,1000);
% Nf=frsp(N,omega);
% deltaset=[-1,0;-2,0;-1,0;1,1];
% mubnds=mu(Nf,deltaset); 
% figure("Name","mu analysis: RP on S4");
% vplot('liv,m',mubnds);
% title('$\mu$-analysis: RP on S4','Interpreter','latex');
% legend('$\mu_{ub}$', '$\mu_{lb}$','Interpreter','latex', ...
%     'FontSize', 12);
% 
% %Robust performance on S5
% WTmu=1/MT_HF;
% [An,Bn,Cn,Dn]=linmod('N_WT');
% Ns=minreal(zpk(ss(An,Bn,Cn,Dn)));
% [An,Bn,Cn,Dn]=ssdata(Ns); 
% N=pck(An,Bn,Cn,Dn); 
% omega=logspace(log10(ws),4,1000);
% Nf=frsp(N,omega); 
% deltaset=[-1,0;-2,0;-1,0;1,1];
% mubnds=mu(Nf,deltaset);
% figure("Name","mu analysis: RP on S5");
% vplot('liv,lm',mubnds);
% title('$\mu$-analysis: RP on S5','Interpreter','latex');
% legend('$\mu_{ub}$', '$\mu_{lb}$','Interpreter','latex', ...
%     'FontSize', 12);
% 
% %Stability Test
% 
% K=[16;64];          Kn=mean(K);
% zeta=[0.52;0.88];   zetan=mean(zeta);
% w_n=[1.36;2.84];      w_nn=mean(w_n); 
% wnn=w_nn;
% 
% Wk=(K(2)-Kn)/Kn; 
% Wwn=(w_n(2)-wnn)/wnn;
% Wzeta=(zeta(2)-zetan)/zetan;
% [An,Bn,Cn,Dn]=linmod('N11');
% Ns=minreal(zpk(ss(An,Bn,Cn,Dn)));
% [An,Bn,Cn,Dn]=ssdata(Ns); 
% N=pck(An,Bn,Cn,Dn); 
% omega=logspace(0,3,1000);
% Nf=frsp(N,omega); 
% deltaset=[-1,0;-2,0;-1,0];
% mubnds=mu(Nf,deltaset);
% figure("Name","mu analysis: Stability test");
% vplot('liv,m',mubnds);
% title('$\mu$-analysis: Stability test','Interpreter','latex');
% legend('$\mu_{ub}$', '$\mu_{lb}$','Interpreter','latex', ...
%     'FontSize', 12);
























