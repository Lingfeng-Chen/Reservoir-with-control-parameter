C = linspace(2,15,14);
lw = 2.5;

figure(1);
hold on;
for i = 1:4
    if i == 1
        load KLD_2324training/KLD_25.mat
        plot(C,KLD,'-*blue','linewidth',lw);
    elseif i == 2
        load KLD_2324training/KLD_26.mat
        plot(C,KLD,'-*green','linewidth',lw);
    elseif i == 3
        load KLD_2324training/KLD_27.mat
        plot(C,KLD,'-*m','linewidth',lw);
    elseif i == 4
        load KLD_2324training/KLD_28.mat
        plot(C,KLD,'-*red','linewidth',lw);
    end
end
xlabel('c');
ylabel('KLD');
legend('rho=25','rho=26','rho=27','rho=28');
xlim([2,7]);
ylim([0,0.06]);
xticks([2,3,4,5,6,7,8,9,10,11,12,13,14,15]);
hold off;