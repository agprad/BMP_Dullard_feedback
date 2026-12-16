function curve = feedback_mixed_equilibrium_curve(p)
%FEEDBACK_MIXED_EQUILIBRIUM_CURVE Local equilibrium for Fig. 14 mixtures.
% Solve the dimensional four-state subsystem with B treated as a parameter.
% Parameterization by BR retains all branches without a toolbox dependency.
loss = p.decD+p.decE;
validateattributes(loss,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(p.Rtot,{'numeric'},{'scalar','real','finite','positive'});
curve.BR = [0;linspace(0.001,0.95*p.Rtot,1000)'];
count = numel(curve.BR);
curve.B = zeros(count,1);
curve.C = zeros(count,1);
curve.BC = zeros(count,1);
curve.BCR = zeros(count,1);
curve.residual = zeros(count,1);
for k = 2:count
    v = curve.BR(k);
    production = p.lamda_r*v^p.cop_r/(p.Kh^p.cop_r+v^p.cop_r);
    total = production/loss;
    if total==0
        b = (p.k_5+p.decE)*v/(p.k5*(p.Rtot-v));
        parts = zeros(3,1);
    else
        maxw = min(total,p.Rtot-v);
        edge = @(b) partition_error(maxw,b,v,total,p);
        lower = 0;
        if edge(0)>0
            upper = max(1,2*curve.B(k-1));
            while edge(upper)>0 && upper<1e12
                upper = 2*upper;
            end
            lower = fzero(edge,[0 upper]);
        end
        balance = @(b) receptor_balance(b,v,total,p);
        upper = max([1,2*curve.B(k-1),2*lower]);
        while balance(upper)<0 && upper<1e12
            upper = 2*upper;
        end
        b = fzero(balance,[lower upper]);
        [~,parts] = receptor_balance(b,v,total,p);
    end
    curve.B(k)=b; curve.C(k)=parts(1);
    curve.BC(k)=parts(2); curve.BCR(k)=parts(3);
    C=parts(1); BC=parts(2); w=parts(3); R=p.Rtot-v-w;
    j4=p.k4*b*C-p.k_4*BC; j5=p.k5*b*R-p.k_5*v;
    j6=p.k6*BC*R-p.k_6*w; j7=p.k7*v*C-p.k_7*w;
    curve.residual(k) = max(abs([production-j4-j7-loss*C; ...
        j4-j6-loss*BC; j6+j7-loss*w; j5-j7+p.decD*w-p.decE*v]));
end
slope = diff(curve.B);
curve.foldIndices = find(slope(1:end-1).*slope(2:end)<0)+1;
end

function [residual,parts] = receptor_balance(b,v,total,p)
upper = min(total,p.Rtot-v);
edgeError = partition_error(upper,b,v,total,p);
if edgeError>=0 && edgeError<=1e-12*max(1,total)
    w = upper;
else
    w = fzero(@(w) partition_error(w,b,v,total,p),[0 upper]);
end
[~,parts] = partition_error(w,b,v,total,p);
R = p.Rtot-v-w;
residual = p.k5*b*R-(p.k_5+p.decE)*v ...
    +(p.k_7+p.decD)*w-p.k7*v*parts(1);
end

function [residual,parts] = partition_error(w,b,v,total,p)
R = p.Rtot-v-w;
loss = p.decD+p.decE;
A = [p.k4*b, -(p.k_4+p.k6*R+loss), p.k_6; ...
    p.k7*v, p.k6*R, -(p.k_6+p.k_7+loss); 1,1,1];
parts = A\[0;0;total];
residual = parts(3)-w;
end
