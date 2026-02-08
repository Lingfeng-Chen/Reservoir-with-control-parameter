clear; clc;
set(groot,'defaulttextinterpreter','latex');
rng('default');

fSize = [36 24];
%% Parameters
delT = 0.001;                       % Simulation Time-Step
t_waste = 20;                       % Time to settle reservoir transient
t_train = 200;                      % Post-transient time for training
n_w = t_waste/delT;                 % Number of transient samples
n_t = t_train/delT;                 % Number of training samples
n = n_w + n_t;                      % Total number of samples per transform
t_ind = (1:n_t) + n_w;              % Index of training samples

%% Lorenz time series
disp('Simulating Attractor');

% initial conditions near eac hfixed point
xsh = [0.01 0.01 0.01]';
ori = [0 0 0]';

H = LinearDynamics(zeros(3,1), delT, [-0.1 5 -0.5]);

% First set of simulations: 2 examples at each fixed point
H.parms = [-0.1 5 -0.5]; H.x = ori+4.0*xsh; Xa = H.propagate(n);

%% Initialize reservoir constant parameters
N = 300;                                    % Number of reservoir states
gam = 100;                                  % Reservoir responsiveness
sig = 0.008;                                % Attractor influence
p = 0.1;                                    % Reservoir initial densitys
% Equilibrium point
x0 = zeros(size(Xa,1),1);

%% Initial reservoir random parameters
A = (rand(N) - .5)*2 .* (rand(N) <= p); 
A = sparse(A / max(real(eig(A))) * 0.01);   % Stabilize base matrix
% Input matrices
B = 2*(rand(N,3)-.5)*sig;
% Fixed point
r0 = (rand(N,1)*.2+.8).* sign(rand(N,1)-0.5); % Distribution of offset
r0 = zeros(N,1);

%% Create reservoir object
R2 = NIReservoirID2(A,B,r0,x0,delT,gam);

% Drive reservoir
disp('Simulating Reservoir');
RTa = R2.train(Xa);
RTa = RTa(:,t_ind);

disp('Training Wa');
Wa = lsqminnorm(RTa', Xa(:,t_ind,1)')';       % Use least squares norm
disp(['Training error: ' num2str(norm(Wa*RTa - Xa(:,t_ind,1)))]);

%% Predict
nRb = 100000;

% Predict
disp('Generating Reservoir Prediction');
% Predict Full Reservoir
R2.r = RTa(:,n_t/10);
[RCont,rho_ApBW,W_sum_ApBW_d,Wd] = R2.predict_x(nRb,Wa);

% Lorenz 系のパラメータ
sigma = -0.1;
rho   = 5;
beta  = -0.5;

fp = [0 0 0]';
% ヤコビアン行列 J(x,y,z)
J = [sigma, -rho, 0;
      rho, sigma, 0;
      0, 0, beta];

J2 = eye(3) + J*delT;
Jrem = -J*delT*fp;
disp("Spectral_radius")
disp(rho_ApBW);
disp("Sum(W((A+BW)^n)d)")
disp(W_sum_ApBW_d(:,end));
disp("Jrem")
disp(Jrem);
disp("Wd")
disp(Wd);

E1 = Wa*pinv(Wa)*Wa - Wa;
err1 = max(E1,[],"all");
disp(err1)
E2 = pinv(Wa)*Wa*pinv(Wa) - pinv(Wa);
err2 = max(E2,[],"all");
disp(err2)
E3 = (Wa*pinv(Wa))' - Wa*pinv(Wa);
err3 = max(E3,[],"all");
disp(err3)
E4 = (pinv(Wa)*Wa)' - pinv(Wa)*Wa;
err4 = max(E4,[],"all");
disp(err4)

figure(1);
plot(1:nRb,W_sum_ApBW_d)
legend('x','y','z')