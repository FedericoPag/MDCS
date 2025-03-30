clear
close all
clc

s = tf('s');

%Parameter Uncertainty Intervals (PUIs)
K = [9 16]';
p1 = [0.55 1.05]'; 
p2 = [1.9 3.1]';

% Nominal parameter values
Kn = (K(1)+K(2))/2;
p1n = (p1(1)+p1(2))/2;
p2n = (p2(1)+p2(2))/2;

% Nominal model
Gpn = minreal(zpk(Kn/(s*(1+s/p1n)*(1+s/p2n))));

% Multiplicative Uncertainty Model
n_samples = 10;
gK = linspace(K(1),K(2),n_samples);
gp1 = linspace(p1(1),p1(2),n_samples);
gp2 = linspace(p2(1),p2(2),n_samples);
M_Delta = zeros(1000);

% Transfer functions cloud
w = logspace(-2,2,1000);
for ii=1:n_samples
    for jj=1:n_samples
        for kk=1:n_samples
            Gp = minreal(gK(ii)/(s*(1+s/gp1(jj))*(1+s/gp2(kk))));
            Delta = Gp/Gpn-1;

            % Plot
            [magD, ~] = bode(Delta,w); 
            magD = squeeze(magD);
            loglog(w, magD)
            hold on, grid on
            
            % Column = magnitude at frequency w
            M_Delta(ii*jj*kk, :) = magD';
        end
    end
end

%% Design Weighting function on uncertainty
max_D = max(M_Delta)';

magg = vpck(max_D,w');
figure(2)
Wa = fitmag(magg);
[A,B,C,D] = unpck(Wa);
[num,den] = ss2tf(A,B,C,D);
Wu2 = minreal(zpk(tf(num,den)));

[magWu2,~] = bode(Wu2,w);
magWu2 = squeeze(magWu2);

figure(3); 
semilogx(w, 20*log10(magWu2)); 
hold off

%Redrawing the cloud of transfer functions
for ii=1:n_samples
    for jj=1:n_samples
        for kk=1:n_samples
            Gp = minreal(gK(ii)/(s*(1+s/gp1(jj))*(1+s/gp2(kk))));
            Delta = Gp/Gpn-1;

            % Plot
            [magD, ~] = bode(Delta,w); 
            magD = squeeze(magD);
            loglog(w, magD)
            hold on, grid on
            
            % Column = magnitude at frequency w
            M_Delta(ii*jj*kk, :) = magD';
        end
    end
end
loglog(w, magWu2, 'LineWidth',2, 'Color','blue', 'LineStyle','-'); 
