classdef NIReservoirID2 < handle
    properties
        % Matrices
        A               % N x N matrix of internal reservoir connections
        B               % N x M matrix of s dynamical inputs to learn
        C               % N x K matrix of k external inputs for control
        R               % N x N matrix of autonomous reservoir connections
        % States and fixed points
        r               % N x 1 vector of current state
        rs              % N x 1 vector of reservoir fixed point
        xs              % s x 1 vector of input fixed point
        cs              % k x 1 vector of control fixed point
        d               % N x 1 vector of bias terms
        % Time
        delT            % Timescale of simulation
        gam             % Gamma: Timescale of reservoir evolution speed
    end
    
    methods
        % Constructor
        function obj = NIReservoirID2(A, B, rs, xs, delT, gam)
            % Matrices
            obj.A = A;
            obj.B = B;
            % States and fixed points
            obj.rs = rs;
            obj.xs = xs;
            obj.d = rs - A*rs - B*xs;
            %obj.d = zeros(size(A,1),1);
            % Time
            obj.delT = delT;
            obj.gam = gam;
            % Initialize reservoir states to 0
            obj.r = zeros(size(A,1),1);
        end
        
        % Training: input both inputs x and control c 
        function D = train(o, x)
            nInd = 0; N = size(o.A,1); nx = size(x,2);                 % Counter
            D = zeros(N, nx);
            D(:,1) = o.r;
            fprintf([repmat('.', [1, 100]) '\n']);
            for i = 2:nx
                if(i > nInd*nx); fprintf('='); nInd = nInd + .01; end
                o.r = o.A*o.r + o.B*x(:,i-1,1) + o.d;
                D(:,i) = o.r;
            end
            fprintf('\n');
            fprintf('train finish\n')
        end
        
        % Prediction: input only control c
        function [D,rho_ApBW,W_sum_ApBW_d,Wd] = predict_x(o, T, W)
            nInd = 0; N = size(o.A,1);   % Counter
            o.R = o.A + o.B*W;
            D = zeros(N, T);
            lambda = eigs(o.R);          % 固有値
            %disp(lambda)
            rho_ApBW = max(abs(real(lambda)));   % スペクトル半径
            W_sum_ApBW_d = zeros(size(W,1), T);
            memo = eye(size(o.A,1));
            Wd = W*o.d;
            D(:,1) = o.r;
            W_sum_ApBW_d(:,1) = Wd;
            fprintf([repmat('.', [1, 100]) '\n']);
            for i = 2:T
                if(i > nInd*T); fprintf('='); nInd = nInd + .01; end
                o.r = o.R*o.r + o.d;
                memo = memo*(o.A+o.B*W);
                W_sum_ApBW_d(:,i) = W_sum_ApBW_d(:,i-1) + W*memo*o.d;
                D(:,i) = o.r;
            end
            fprintf('\n');
        end
    end
end