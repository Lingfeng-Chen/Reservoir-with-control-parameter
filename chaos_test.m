clear; clc;
set(groot,'defaulttextinterpreter','latex');
rng('default')

%% Parameters
delT = 0.001;                       % Simulation Time-Step
t_waste = 20;                       % Time to settle reservoir transient
t_train = 200;                      % Post-transient time for training
n_w = t_waste/delT;                 % Number of transient samples
n_t = t_train/delT;                 % Number of training samples
n = n_w + n_t;                      % Total number of samples per transform
ind_t = (1:n_t) + n_w;              % Index of training samples
t_ind = [ind_t,...
         ind_t+n,...
         ind_t+2*n,...
         ind_t+3*n];                % Index across 4 example translations

%% Lorenz time series
disp('Simulating Attractor');

% Fixed points of Lorenz
fpA = @(rho) [ sqrt(8/3*(rho-1)); sqrt(8/3*(rho-1));rho-1];
fpB = @(rho) [-sqrt(8/3*(rho-1));-sqrt(8/3*(rho-1));rho-1];
% Lorenz initial conditions near eac hfixed point
xsh = [0.6 1.1 0]';

nPLa = linspace(23,24,2);
nPLb = linspace(21,24,4);
H = Lorenz(zeros(3,1), delT, [10 28 8/3]);

% First set of simulations: 2 examples at each fixed point
H.parms = [10 nPLa(1) 8/3]; H.x = fpA(nPLa(1))+4.0*xsh; X0a = H.propagate(n);
H.parms = [10 nPLa(2) 8/3]; H.x = fpA(nPLa(2))+2.8*xsh; X1a = H.propagate(n);
H.parms = [10 nPLa(1) 8/3]; H.x = fpB(nPLa(1))-4.0*xsh; X2a = H.propagate(n);
H.parms = [10 nPLa(2) 8/3]; H.x = fpB(nPLa(2))-2.8*xsh; X3a = H.propagate(n);
Xa = [X0a X1a X2a X3a];

%% Initialize reservoir constant parameters
N = 300;                                    % Number of reservoir states
gam = 100;                                  % Reservoir responsiveness
sig = 0.008;                                % Attractor influence
c = .004;                                   % Control Parameter
p = 0.1;                                    % Reservoir initial densitys
% Equilibrium point
x0 = zeros(size(X0a,1),1);
c0 = zeros(length(c),1);

%% Initial reservoir random parameters
A = (rand(N) - .5)*2 .* (rand(N) <= p); 
A = sparse(A / max(real(eig(A))) * 0.95);   % Stabilize base matrix
% Input matrices
B = 2*(rand(N,3)-.5)*sig;
C = 2*(rand(N,1)-.5)*c;
% Fixed point
r0 = (rand(N,1)*.2+.8).* sign(rand(N,1)-0.5); % Distribution of offset


%% Create reservoir object
R2 = ReservoirTanh(A,B,C,r0,x0,c0,delT,gam);

%% Train reservoir
Cin = ones(1,n,4);
Ca = [0*Cin 1*Cin 0*Cin 1*Cin];

% Drive reservoir
disp('Simulating Reservoir');
RTa = R2.train(Xa,Ca);
RTa = RTa(:,t_ind);

disp('Training Wa');
Wa = lsqminnorm(RTa', Xa(:,t_ind,1)')';       % Use least squares norm
disp(['Training error: ' num2str(norm(Wa*RTa - Xa(:,t_ind,1)))]);

%% Predict
nRb = 4000000;

cInds1 = 5*ones(1,nRb);
cDiff1a = [diff(cInds1,1,2), 0];
cInds1 = reshape([cInds1; cInds1+cDiff1a/2; cInds1+cDiff1a/2; cInds1+cDiff1a]', [1, length(cInds1), 4]);

for i = 1:25
    if i==1
        % Predict
        disp('Generating Reservoir Prediction');
        % Predict Full Reservoir
        R2.r = RTa(:,n_t/10);
        RCont = R2.predict_x(cInds1,Wa);
        
        % Map reservoir prediction to output prediction
        XC = Wa*RCont;
    else
        % Predict
        disp('Generating Reservoir Prediction');
        % Predict Full Reservoir
        R2.r = RCont(:,end);
        RCont = R2.predict_x(cInds1,Wa);
        
        % Map reservoir prediction to output prediction
        XCa = Wa*RCont;
        XC = cat(2,XC,XCa);
    end
end

for i = 1:25
    if i==1
        H1 = Lorenz(fpA(28)+xsh, delT, [10 28 8/3]);
        Hp = H1.propagate(nRb);
    else
        H1.x = Hp(:,end,1);
        Hap = H1.propagate(nRb);
        Hp = cat(2,Hp(:,:,1),Hap(:,:,1));
    end
end

KL = KLdiv(Hp(1,:), XC(1,:), [-20,20], 0.1);
str1 = "c=" + 5 + ",rho=" + 28;
str2 =  "KL=" + KL;

disp(str1)
disp(str2)

[f1,xi1] = ksdensity(XC(1,:)); 
[f2,xi2] = ksdensity(Hp(1,:)); 

lw = 0.3;
figure(1);
hold on;
plot(xi1,f1,'--','linewidth',lw,'color','blue');
plot(xi2,f2,'-','linewidth',lw,'color','red');
hold off;
drawnow;