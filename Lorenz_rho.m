%% Parameters
delT = 0.001;                       % Simulation Time-Step
nRb = 4000000;

% Fixed points of Lorenz
fpA = @(rho) [ sqrt(8/3*(rho-1)); sqrt(8/3*(rho-1));rho-1];
fpB = @(rho) [-sqrt(8/3*(rho-1));-sqrt(8/3*(rho-1));rho-1];
% Lorenz initial conditions near eac hfixed point
xsh = [0.6 1.1 0]';

rhoL = linspace(25,29,5);
for i = 1:5
    disp("i="+i);
    for k = 1:25
         disp("k="+k);
        if k==1
            H1 = Lorenz(fpA(rhoL(i))+xsh, delT, [10 rhoL(i) 8/3]);
            Hp1 = H1.propagate(nRb);
        else
            H1.x = Hp1(:,end,1);
            Hap = H1.propagate(nRb);
            Hp1 = cat(2,Hp1(:,:,1),Hap(:,:,1));
        end
    end

    if i==1
        x_25 = Hp1;
        s = struct("x",x_25);
    elseif i==2
        x_26 = Hp1;
        s = struct("x",x_26);
    elseif i==3
        x_27 = Hp1;
        s = struct("x",x_27);
    elseif i==4
        x_28 = Hp1;
        s = struct("x",x_28);
    else
        x_29 = Hp1;
        s = struct("x",x_29);
    end
    save(sprintf("x_%d.mat",24+i),"-fromstruct",s,'-v7.3');
end