clear; clc;
set(groot,'defaulttextinterpreter','latex');
rng('default')

load Lorenz_rho/x_25.mat
load predict_c_2324training/c_2.mat
KLD = KLdiv(x(1,:), c_2(1,:), [-20,20], 0.1);
[f1,xi1] = ksdensity(c_2(1,:)); 
[f2,xi2] = ksdensity(x(1,:)); 
    
str1 = "rho=" + (25) + ",c=" +(2);
str2 =  "KLD=" + KLD;
disp(str1)
disp(str2)

lw=0.3;
figure(1);
hold on;
plot(xi1,f1,'--','linewidth',lw,'color','blue');
plot(xi2,f2,'-','linewidth',lw,'color','red');
xlim([-20,20]);
ylim([0,0.07]);
yticks([0,0.01,0.02,0.03,0.04,0.05,0.06,0.07])
hold off;
drawnow;