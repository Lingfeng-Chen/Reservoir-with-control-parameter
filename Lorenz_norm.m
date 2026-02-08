clear; clc;
set(groot,'defaulttextinterpreter','latex');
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

fpA = @(rho) [ sqrt(8/3*(rho-1)); sqrt(8/3*(rho-1));rho-1];
fpB = @(rho) [-sqrt(8/3*(rho-1));-sqrt(8/3*(rho-1));rho-1];
% Lorenz initial conditions near eac hfixed point
xsh = [0.05 0.05 0.05]';

H = Lorenz(zeros(3,1), delT, [10 23 8/3]);

% First set of simulations: 2 examples at each fixed point
H.parms = [10 23 8/3]; H.x = fpA(23)+4.0*xsh; Xa = H.propagate(n);

%% ヤコビアン
% Lorenz 系のパラメータ
sigma = 10;
rho   = 23;
beta  = 8/3;

% 固定点の計算
x = sqrt(beta*(rho-1));
fp = [ x;  x; rho-1 ];

% ヤコビアン行列 J(x,y,z)
J = [-sigma, sigma, 0;
      rho - fp(3), -1, -fp(1);
      fp(2), fp(1), -beta];

max_i = 201;
norm_array = zeros(1,max_i);
norm_array2 = zeros(1,max_i);
for i = 1:max_i
    rng(i);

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
    %r0 = zeros(N,1);

    %% Create reservoir object
    % Load example variables A, B, C, and r0 that worked when tested
    %load fig_bifurcate_period_double_params.mat;
    R2 = NIReservoirID(A,B,r0,x0,delT,gam);
    %R2.d = zeros(N,1);
    %R2.d = ones(N,1)*0.1;

    R2.d = rand_vecN(N,(i-1)*10)';
    
    % Drive reservoir
    disp('Simulating Reservoir');
    RTa = R2.train(Xa);
    RTa = RTa(:,t_ind);
    
    disp('Training Wa');
    Wa = lsqminnorm(RTa', Xa(:,t_ind,1)')';       % Use least squares norm
    %disp(['Training error: ' num2str(norm(Wa*RTa - Xa(:,t_ind,1)))]);
    
    %% Predict
    nRb = 300;
    %nRb = 600;
    
    % Predict Full Reservoir
    % Predict
    disp('Generating Reservoir Prediction');
    % Predict Full Reservoir
    R2.r = RTa(:,n_t/10);
    [RCont,WB,WRW_inv,WRW_inv_x,Wd] = R2.predict_x(nRb,Wa);
    
    % Map reservoir prediction to output prediction
    % XC = Wa*RCont;
    J2 = eye(3) + J*delT;
    Jrem = -J*delT*fp;
    disp("WRW_inv")
    disp(WRW_inv);
    disp("Jacobian")
    disp(J2);
    disp("Wd")
    disp(Wd);
    disp("Jrem")
    disp(Jrem)

    no = A_inf(WRW_inv-J2);
    no2 = norm(Wd-Jrem,2);
    norm_array(i)= no;
    norm_array2(i)= no2;
end
T = 0:10:(max_i-1)*10;
logno = log(norm_array+1);
logno2 = log(norm_array2+1);

figure(1);
subplot(2,2,1)
plot(T,norm_array,'-+')
xlabel('$\left|\left| d \right|\right|_2$', 'Interpreter', 'latex')
ylabel('$\left|\left| W(A+BW)W^{\dag}-e^{J \Delta t} \right|\right|_F$', 'Interpreter', 'latex')

subplot(2,2,2)
plot(T,norm_array2,'-+')
xlabel('$\left|\left| d \right|\right|_2$', 'Interpreter', 'latex')
ylabel('$\left|\left| Wd-(I-e^{J \Delta t}) \right|\right|_2$', 'Interpreter', 'latex')

subplot(2,2,3)
plot(T,logno,'-+')
xlabel('$\left|\left| d \right|\right|_2$', 'Interpreter', 'latex')
ylabel('$log (\left|\left| W(A+BW)W^{\dag}-e^{J \Delta t} \right|\right|_F +1)$', 'Interpreter', 'latex')

subplot(2,2,4)
plot(T,logno2,'-+')
xlabel('$\left|\left| d \right|\right|_2$', 'Interpreter', 'latex')
ylabel('$log (\left|\left| Wd-(I-e^{J \Delta t}) \right|\right|_2 +1)$', 'Interpreter', 'latex')

function d = rand_vecN(N,a)
    d = randn(1,N);
    d = (d / norm(d))*a;
    %disp(d);
end

function n = A_inf(A)
    n=0;
    for i = 1:size(A,1)
        for j= 1:size(A,2)
           n=n+A(i,j)^2;
        end
    end
    n=sqrt(n);
end