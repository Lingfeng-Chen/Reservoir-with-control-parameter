function KL = KLdiv(dis_target, dis_predict, x_range, dx)
    KL = 0;
    l = x_range(1);
    x = x_range;
    p = zeros((x(2)-x(1))/dx,1);
    q = zeros((x(2)-x(1))/dx,1);
    
    L = length(dis_target);
    eps = 1e-14;
    A=zeros(length(p),1);
    B=zeros(length(q),1);

    for i = 1:length(p)
        M_l = 0;
        for xx = dis_target
            if (l <= xx && xx <l+dx)
                M_l = M_l + 1;
            end
        end
        A(i) = M_l;
        M = 0;
        for xx = dis_predict
            if (l <= xx && xx <l+dx)
                M = M + 1;
            end
        end
        B(i) = M;
        l = l + dx;
    end
        
    sum_p = 0;
    sum_q = 0;
    for i = 1:length(p)
        if A(i) ~= 0
            sum_p = sum_p + A(i)/L;
        end
        if B(i) ~= 0
            sum_q = sum_q + B(i)/L;
        end
    end
    
    for i = 1:length(p)
        p(i) = (A(i)/L+eps)/(sum_p+eps);
        q(i) = (B(i)/L+eps)/(sum_q+eps);
    end
    
    for i = 1:length(p)
        KL = KL + (-p(i) * log2(q(i)/p(i)));
    end
