function [BR,S,BI,B,X,T] = run_Drosophila_feedback_mixed(n,tRange,parameters)
%RUN_DROSOPHILA_FEEDBACK_MIXED Dimensional mixture for supplement Fig. 14.
% State order: [B I BI BR C BC BCR S TG].
% Implements supplement Eqs. (4)-(8), (28)-(32) with both deltaD and deltaE.
% SBP degradation releases BMP from BC and leaves BR from BCR.
% Endocytosis removes ligand in BC, BCR and BR.
% Set decD, decE and effective decB in script_run_Figure14.m.
% Same physical units, spatial masks and outputs as the separate case solvers.
validateattributes(n,{'numeric'},{'scalar','integer','>=',2},mfilename,'n');
initial = zeros(9*n,1);
% Sparse local-reaction / nearest-neighbor Jacobian pattern.
neighbor = spdiags(ones(n,3),-1:1,n,n);
pattern = kron(sparse(ones(9)),speye(n)) + kron(speye(9),neighbor);
options = odeset('RelTol',1e-9,'AbsTol',1e-10,'JPattern',pattern);
[T,D] = ode15s(@dAdt,tRange,initial,options,n,parameters);

B = D(:,1:n);
BI = D(:,2*n+1:3*n);
BR = D(:,3*n+1:4*n);
S = D(:,7*n+1:8*n);
B = [B fliplr(B)];
BI = [BI fliplr(BI)];
BR = [BR fliplr(BR)];
S = [S fliplr(S)];
dx = parameters.Ltot/n;
X = -parameters.Ltot + ((1:2*n)-0.5)*dx;
end

function dY = dAdt(~,Y,n,p)
B = Y(1:n);
I = Y(n+1:2*n);
BI = Y(2*n+1:3*n);
BR = Y(3*n+1:4*n);
C = Y(4*n+1:5*n);
BC = Y(5*n+1:6*n);
BCR = Y(6*n+1:7*n);
S = Y(7*n+1:8*n);
TG = Y(8*n+1:9*n);

dx = p.Ltot/n;
% Source boundaries measured from the ventral midline, in um.
n2 = round(150*n/p.Ltot);
n3 = round(50*n/p.Ltot);
qB = 0;
if p.phiD+p.phiW > 0
    qB = p.V_ratio*p.phiD*p.phiW/(p.phiD+p.phiW);
end

dB = zeros(n,1); dI = zeros(n,1); dBI = zeros(n,1);
dBR = zeros(n,1); dS = zeros(n,1); dTG = zeros(n,1);
dC = zeros(n,1); dBC = zeros(n,1); dBCR = zeros(n,1);
for i = 1:n
    % Reflecting boundary faces: ghost cell equals the boundary cell.
    left = max(1,i-1);
    right = min(n,i+1);
    dorsal = double(i>=n2);
    sogBand = double(i>=n3 && i<n2);
    Tld = p.tld_conc*dorsal;
    R = p.Rtot-BR(i)-BCR(i);

    % Extracellular BMP, including release when SBP in BC degrades.
    dB(i) = p.DB/dx^2*(B(left)-2*B(i)+B(right)) + qB*dorsal ...
        - p.k3*B(i)*I(i) + p.k_3*BI(i) ...
        - p.k5*B(i)*R + p.k_5*BR(i) ...
        + p.lambda_tld*Tld*BI(i) - p.decB*B(i) ...
        - p.k4*B(i)*C(i) + p.k_4*BC(i) + p.decD*BC(i);

    % Supplement Eqs. (28)-(31), with both SBP loss mechanisms active.
    dC(i) = p.lamda_r*BR(i)^p.cop_r/(p.Kh^p.cop_r+BR(i)^p.cop_r) ...
        - p.k4*B(i)*C(i) + p.k_4*BC(i) ...
        - p.k7*BR(i)*C(i) + p.k_7*BCR(i) - (p.decD+p.decE)*C(i);

    dBC(i) = p.k4*B(i)*C(i) - p.k_4*BC(i) ...
        - p.k6*BC(i)*R + p.k_6*BCR(i) - (p.decD+p.decE)*BC(i);

    dBCR(i) = p.k6*BC(i)*R - p.k_6*BCR(i) ...
        + p.k7*BR(i)*C(i) - p.k_7*BCR(i) - (p.decD+p.decE)*BCR(i);

    % SBP degradation in BCR leaves a signaling BR complex.
    dBR(i) = p.k5*B(i)*R - p.k_5*BR(i) ...
        + (p.k_7+p.decD)*BCR(i) - p.k7*BR(i)*C(i) - p.decE*BR(i);

    % Extracellular inhibitor interactions, supplement Eqs. (5)-(8).
    dI(i) = p.DI/dx^2*(I(left)-2*I(i)+I(right)) ...
        - p.k3*B(i)*I(i) + p.k_3*BI(i) ...
        + p.k2*S(i)*TG(i) - p.k_2*I(i);

    dBI(i) = p.DBI/dx^2*(BI(left)-2*BI(i)+BI(right)) ...
        + p.k3*B(i)*I(i) - p.k_3*BI(i) - p.lambda_tld*Tld*BI(i);

    dS(i) = p.DS/dx^2*(S(left)-2*S(i)+S(right)) + p.phi_S*sogBand ...
        - p.k2*S(i)*TG(i) + p.k_2*I(i) - p.decS*S(i);

    dTG(i) = p.DT/dx^2*(TG(left)-2*TG(i)+TG(right)) + p.phi_T*dorsal ...
        - p.k2*S(i)*TG(i) + p.k_2*I(i) ...
        + p.lambda_tld*Tld*BI(i) - p.decTG*TG(i);
end
dY = [dB;dI;dBI;dBR;dC;dBC;dBCR;dS;dTG];
end
