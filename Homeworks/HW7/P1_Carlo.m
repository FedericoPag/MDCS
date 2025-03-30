clear
close all
clc

s=tf('s');

%Parameter Uncertainty Intervals (PUIs)
K = [9; 16];
p1=[0.55;1.05]; 
p2=[1.9;3.1]; 

%central estimates for the parameters
Kn= (K(1)+K(2))/2; 
p1n= (p1(1)+p1(2))/2; 
p2n=(p2(1)+p2(2))/2;

%Definition of the nominal model
Gpn= minreal(Kn/(s*(1+s/p1n)*(1+s/p2n)));

%Multiplicative uncertainty model (cloud of transfer functions)
nsamples=10; 
gridK=linspace(K(1), K(2), nsamples); 
gridp1=linspace(p1(1), p1(2), nsamples);
gridp2=linspace(p2(1), p2(2), nsamples);

%This matrix will contain all of the magnitude data on Delta
matrix_Delta=zeros(1000, 1000); 

%Transfer functions cloud
w=logspace(-2, 2, 1000);
for ii=1:nsamples                   %K 
    for jj=1:nsamples               %p1
        for kk=1:nsamples           %p2
            %Uncertain plant
            G = minreal(gridK(ii)/(s*(1+s/gridp1(jj))*(1+s/gridp2(kk))));
            Delta=(G/Gpn)-1; 
            [magD, ~]=bode(Delta,w); 
            magD=squeeze(magD);
            loglog(w, magD)
            hold on, grid on
            
            %In each column there will be the magnitude at the
            %corrensponding frequency w
            matrix_Delta(ii*jj*kk, :) = magD'; 
        end
    end
end

%   WEIGHTING FUNCTION ON THE UNCERTAINTY (DESIGN)
%---First method: Weighting function Wu on the uncertainty ("by hand")---

%parameters of the weighting function (zpk)
Ku=0.2802;      z1u=0.2; 
z2u=0.6;        Wu_inf=1.083;
p1u=1.78;       p2u=(Wu_inf*z1u*z2u)/(Ku*p1u);
Wu = Ku*((1+s/z1u)*(1+s/z2u))/((1+s/p1u)*(1+s/p2u));
[magWu,~]=bode(Wu,w);   magWu=squeeze(magWu);
loglog(w,magWu, 'LineWidth',2, 'LineStyle','-', 'Color','r')

%Bode Diagram Wu vs Wt (this will be useful in the H_infinity synthesis)
figure(2)
semilogx(w,20*log10(magWu), 'LineWidth',1, 'Color','#7E2F8E')         
hold on, grid on
wT=2.762
WT = 1.0487/(1+(1.414/wT)*s+(s/wT)^2);
WT = minreal(WT)
[magWt, ~]=bode(1/WT, w); 
magWt=squeeze(magWt);
figure(2)
semilogx(w,20*log10(magWt), 'Color','blue', 'LineWidth',1); 

%---Second method: Weighting function on the uncertainty using fittmag---
%vector containing omega-by-omega the max of the magnitude
max_Delta = max(matrix_Delta)'; 

magg=vpck(max_Delta, w'); 
Wu2_magg = fitmag(magg);            %order 3 is better
[A,B,C,D]=unpck(Wu2_magg); 
[num, den]=ss2tf(A,B,C,D); 
Wu2=minreal(zpk(tf(num,den)));

[magWu2, ~] = bode(Wu2, w); 
magWu2=squeeze(magWu2);
figure(3); 
semilogx(w, 20*log10(magWu2)); 
hold off

%Redrawing the cloud of transfer functions
for ii=1:nsamples                   %K 
    for jj=1:nsamples               %p1
        for kk=1:nsamples           %p2
            %Uncertain plant
            G = minreal(gridK(ii)/(s*(1+s/gridp1(jj))*(1+s/gridp2(kk))));
            Delta=(G/Gpn)-1; 
            [magD, ~]=bode(Delta,w); 
            magD=squeeze(magD);
            loglog(w, magD)
            hold on, grid on          
        end
    end
end
loglog(w, magWu2, 'LineWidth',2, 'Color','blue', 'LineStyle','-');






