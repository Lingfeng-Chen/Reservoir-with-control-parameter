classdef ReservoirID < handle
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
        function obj = ReservoirID(A, B, C, rs, xs, cs, delT, gam)
            % Matrices
            obj.A = A;
            obj.B = B;
            obj.C = C;
            % States and fixed points
            obj.rs = rs;
            obj.xs = xs;
            obj.cs = cs;
            obj.d = rs - A*rs - B*xs - C*cs;
            %obj.d = zeros(size(A,1),1);
            % Time
            obj.delT = delT;
            obj.gam = gam;
            % Initialize reservoir states to 0
            obj.r = zeros(size(A,1),1);
        end
        
        % Training: input both inputs x and control c 
        function D = train(o, x, c)
            nInd = 0; N = size(o.A,1); nx = size(x,2);                 % Counter
            D = zeros(N, nx);
            D(:,1) = o.r;
            fprintf([repmat('.', [1, 100]) '\n']);
            for i = 2:nx
                if(i > nInd*nx); fprintf('='); nInd = nInd + .01; end
                o.r = o.A*o.r + o.B*x(:,i-1,1) + o.C*c(:,i-1,1) + o.d;
                D(:,i) = o.r;
            end
            fprintf('\n');
            fprintf('train finish\n')
        end
        
        % Prediction: input only control c
        function [D,WRW_inv,WRW_inv_x,WCc,Wd,rem] = predict_x(o, c, W)
            nInd = 0; N = size(o.A,1); nc = size(c,2);   % Counter
            o.R = o.A + o.B*W;
            D = zeros(N, nc);
            W_inv = (W'*W)^(-1)*W';
            WRW_inv = W*o.R*W_inv; 
            WRW_inv_x = zeros(3, nc);
            WCc = zeros(3, nc);
            Wd = W*o.d;
            rem = zeros(3, nc);
            D(:,1) = o.r;
            WRW_inv_x(:,1) = W*o.R*W_inv*W*o.r;
            WCc(:,1) = W*o.C*c(:,1,1);
            rem(:,1) = W*(o.C*c(:,1,1)+o.d);
            fprintf([repmat('.', [1, 100]) '\n']);
            for i = 2:nc
                if(i > nInd*nc); fprintf('='); nInd = nInd + .01; end
                o.r = o.R*o.r +o.C*c(:,i-1,1) + o.d;
                WRW_inv_x(:,i) = W*o.R*W_inv*W*o.r;
                WCc(:,i) = W*o.C*c(:,i-1,1);
                rem(:,i) = W*(o.C*c(:,i-1,1)+o.d);
                D(:,i) = o.r;
            end
            fprintf('\n');
        end
    end
end