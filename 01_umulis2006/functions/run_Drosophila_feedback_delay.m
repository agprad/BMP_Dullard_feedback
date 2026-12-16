function [BR,S,BI,B,X,T] = run_Drosophila_feedback_delay(n,tRange,parameters)
%RUN_DROSOPHILA_FEEDBACK_DELAY Case 4 with a constant feedback lag (minutes).
% parameters.tau delays only the BR signal driving SBP production (Eq. 33).
% Positive delays use dde23 with zero history. The
% spatial grid, source masks and output units match the Case 4 solver.
% function name: run_Drosophila_feedback_modified.m
%
% functionality:
%    Integrates the spatially discretized Case 4 equations with dde23 for
%    positive delays and the existing ode15s solver for zero delay.
%
% ODE system:
% 
% Component	            Umulis                              2006	Digital Cousins
% Free BMP	            B: Dpp/Scw heterodimer	            B: a single effective BMP species
% Free inhibitor        S: Sog; T: Tsg	                    I: Sog in Drosophila or Chordin in zebrafish
% Inhibitor complex	    I=Sog/Tsg	                        No separate Sog/Tsg complex
% BMP–inhibitor complex	IB=Dpp/Scw/Sog/Tsg	                BI=BMP/Sog or BMP/Chordin
% Surface-binding protein	C, BC, BCR	                    Absent
% Receptors	            Free R, signaling complex BR	    Absent
%

% Equations: main text (1)-(5), supplement (5)-(8), Case 4.
% State/derivative order: [B I BI BR C BC BCR S TG].
% Only B, I, BI, S and TG diffuse; surface species undergo endocytosis.
% No direct free-BMP decay; Tolloid cleavage releases BMP and Tsg.
% For Case 1 use run_Drosophila_receptor_binding.m instead.
%
% function input:
%    n - number of nodes to evaluate finite difference equations
%    tRange - time interval to evaluate differential equations, eg. [0 5000]
%    parameters - complete structure defined in script_run_BMP_distributions.m.
%        Change parameter values in that script before calling this function.
%        Values are used as supplied and are not overwritten here.
%        Diffusion inputs are um^2/min; production inputs are nM/min.
%        The former positional pars vector has been removed.
%
% Grid: n cell centers span the VM-to-DM half circumference; dx = Ltot/n.
%
% function output:
%    B - vector storing distribution of BMP 
%    S - vector storing distribution of Sog
%    BI - distribution of BMP-Sog-Tsg complex (paper's IB)
%    X - vector storing postional information (micron)
%    T - vector storing time information


validateattributes(n, {'numeric'}, {'scalar','integer','>=',2}, mfilename, 'n');
validateattributes(tRange,{'numeric'},{'vector','real','finite','increasing'});
assert(numel(tRange)>=2,'Supply at least a start and end time.');
tau = parameters.tau;
validateattributes(tau,{'numeric'},{'scalar','real','finite','nonnegative'});
if tau == 0
    [BR,S,BI,B,X,T] = run_Drosophila_feedback_modified(n,tRange,parameters);
    return
end

%--------------Initial condition vectors---------------------------
B0 = zeros(1,n);    %Dpp
I0 = zeros(1,n);    % Initialize vectors for Sog/Tsg
BI0 = zeros(1,n);    %Initialize vectors for Sog/Tsg/Dpp/Scw
BR0 = zeros(1,n);    % Initialize vectors for Dpp/receptors
C0 = zeros(1,n);    % Initialize vectors for Cv2
BC0 = zeros(1,n);    % Initialize vectors for Cv2/Dpp
BCR0 = zeros(1,n);    % Initialize vectors for Cv2/Dpp/receptors
S0 = zeros(1,n);    %Initialize vectors for Sog
TG0 = zeros(1,n);  %Initialize vectors for Tsg

initial = [B0 I0 BI0 BR0 C0 BC0 BCR0 S0 TG0];  % Initial condition vector

% dde23 supplies the current state Y and delayed state Z(:,1).
options = ddeset('RelTol',1e-9,'AbsTol',1e-10);
sol = dde23(@(t,Y,Z) dAdt(t,Y,Z,n,parameters),tau,initial(:), ...
    [tRange(1) tRange(end)],options);
T = tRange(:);
D = deval(sol,T).';

%------------------------- store data in vectors --------------------------
B1 = D(:, 1:n); 
BI1 = D(:, 2*n+1:3*n);
BR1 = D(:, 3*n+1:4*n);
S1 =  D(:,7*n+1:8*n);

%------------------------- Reflect the solution ---------------------------
B2 = zeros(size(B1));
BI2 = zeros(size(BI1));
BR2 = zeros(size(BR1));
S2 = zeros(size(S1));

for i=1:n
    B2(:,i) = B1(:,n+1-i);
    BI2(:,i) = BI1(:,n+1-i);
    BR2(:,i) = BR1(:,n+1-i);
    S2(:,i) = S1(:,n+1-i);
end

B = [B1 B2];
BI = [BI1 BI2];
BR = [BR1 BR2];
S = [S1 S2];


%--------------------------- make x data vector --------------------------- 
dx = parameters.Ltot/n;
X = -parameters.Ltot + ((1:2*n)-0.5)*dx;

end

%--------------------Differential Equation Vector -------------------------
function dY = dAdt(~,Y,Z,n,param)
% This function is the set of differential equations.  
% Local functions do not inherit variables from the calling function.
DB = param.DB; DI = param.DI; DBI = param.DBI;
DS = param.DS; DT = param.DT;
k2 = param.k2; k_2 = param.k_2;
k3 = param.k3; k_3 = param.k_3;
k4 = param.k4; k_4 = param.k_4;
k5 = param.k5; k_5 = param.k_5;
k6 = param.k6; k_6 = param.k_6;
k7 = param.k7; k_7 = param.k_7;
Rtot = param.Rtot;
lambda_Tld = param.lambda_tld;
lamda_r = param.lamda_r; Kh = param.Kh; cop_r = param.cop_r;
decE = param.decE; decS = param.decS; decTG = param.decTG;
 %%% geometry
Ltot = param.Ltot;   % length of the embryo (1D assumption)       microns
L2 = 150;           %microns from VM for dorsal BMP boundary
L3 = 50;            %microns from VM for ventral Sog boundary

n2 = round(L2*n/Ltot);      %275 microns for circumference/2 estimate
n3 = round(L3*n/Ltot);

%%%
dx = Ltot/n;              % Cell width; zero flux at the two domain faces
etaSog = zeros(1,n);      %Initialize prepatterns for secretion and Tld
etaB = zeros(1,n);
etaTsg = zeros(1,n);
Tld = zeros(1,n);
% Quasi-equilibrium BMP secretion including the volume ratio (nM/min).
qB = 0;
if param.phiD + param.phiW > 0
    qB = param.V_ratio * param.phiD * param.phiW ...
         / (param.phiD + param.phiW);
end

% Retain existing boundaries measured from VM; their positions are assumptions.
% Assign the interface node n2 to the dorsal domain.
for i = 1:n
    dorsal = double(i >= n2);
    sogBand = double(i >= n3 && i < n2);
    etaB(i) = qB * dorsal;
    etaTsg(i) = param.phi_T * dorsal;
    etaSog(i) = param.phi_S * sogBand;
    Tld(i) = param.tld_conc * dorsal;
end

%%
B = Y(1:n);
I = Y(n+1:2*n);
BI = Y(2*n+1:3*n);
BR = Y(3*n+1:4*n);
% Use BR(t-tau) only for the Hill production term in dC/dt.
BRdelayed = Z(3*n+1:4*n,1);
productionC = lamda_r*BRdelayed.^cop_r ./ (Kh^cop_r + BRdelayed.^cop_r);
C = Y(4*n+1:5*n);
BC = Y(5*n+1:6*n);
BCR = Y(6*n+1:7*n);
S =  Y(7*n+1:8*n);
TG = Y(8*n+1:9*n);

dB = zeros(1,n);
dI = zeros(1,n);
dBI = zeros(1,n);
dBR = zeros(1,n);
dC = zeros(1,n);
dBC = zeros(1,n);
dBCR = zeros(1,n);
dS = zeros(1,n);
dTG = zeros(1,n);

    R = Rtot - BR(1)- BCR(1);
    
    dB(1) = DB/dx^2*[B(1)-2*B(1)+B(2)] +etaB(1) - k3*B(1)*I(1)...
            + k_3*BI(1) - k5*B(1)*R + k_5*BR(1) - k4*B(1)*C(1) + k_4*BC(1)... 
            + lambda_Tld*Tld(1)*BI(1);   %

    dC(1) = productionC(1) ...
        - k4*B(1)*C(1) + k_4*BC(1) - k7*BR(1)*C(1) + k_7*BCR(1) - decE*C(1);

    dBC(1) = k4*B(1)*C(1) - k_4*BC(1) - k6*BC(1)*R + k_6*BCR(1) - decE*BC(1);

    dBCR(1) = k6*BC(1)*R - k_6*BCR(1) + k7*BR(1)*C(1) - k_7*BCR(1) - decE*BCR(1);

    dBR(1) = k5*B(1)*R - k_5*BR(1) + k_7*BCR(1) - k7*BR(1)*C(1) - decE*BR(1);
        
    dI(1) = DI/dx^2*[I(1)-2*I(1)+I(2)] - k3*B(1)*I(1) + k_3*BI(1)...
             + k2*S(1)*TG(1) - k_2*I(1);
            %+ etaSog(1) - lambda_I*Tld(1)*I(1) - decI*I(1);
    
    dBI(1) = DBI/dx^2*[BI(1)-2*BI(1)+BI(2)] + k3*B(1)*I(1) - k_3*BI(1)...
            - lambda_Tld*Tld(1)*BI(1); %- decBI*BI(1);

    dTG(1) = DT/dx^2*[TG(1)-2*TG(1)+TG(2)] + etaTsg(1) -k2*S(1)*TG(1) +k_2*I(1) + lambda_Tld*Tld(1)*BI(1) - decTG*TG(1);

    dS(1) =  DS/dx^2*[S(1)-2*S(1)+S(2)] + etaSog(1) - k2*S(1)*TG(1) +k_2*I(1) - decS*S(1);
        
    
    for i=2:1:n-1
        
        R = Rtot - BR(i)- BCR(i);
    
        dB(i) = DB/dx^2*[B(i-1)-2*B(i)+B(i+1)]+ etaB(i) - k3*B(i)*I(i)...
                + k_3*BI(i) - k4*B(i)*C(i) + k_4*BC(i) ...
                - k5*B(i)*R + k_5*BR(i) +lambda_Tld*Tld(i)*BI(i);   %

        dC(i) = productionC(i) ...
            - k4*B(i)*C(i) + k_4*BC(i) - k7*BR(i)*C(i) + k_7*BCR(i) - decE*C(i);

        dBC(i) = k4*B(i)*C(i) - k_4*BC(i) - k6*BC(i)*R + k_6*BCR(i) - decE*BC(i);

        dBCR(i) = k6*BC(i)*R - k_6*BCR(i) + k7*BR(i)*C(i) - k_7*BCR(i) - decE*BCR(i);

        dBR(i) = k5*B(i)*R - k_5*BR(i) + k_7*BCR(i) - k7*BR(i)*C(i) - decE*BR(i);

        dI(i) = DI/dx^2*[I(i-1)-2*I(i)+I(i+1)] - k3*B(i)*I(i) + k_3*BI(i)...
                + k2*S(i)*TG(i) - k_2*I(i);
               % + etaSog(i) - lambda_S*Tld(i)*S(i) - decI*S(i);

        dBI(i) = DBI/dx^2*[BI(i-1)-2*BI(i)+BI(i+1)] + k3*B(i)*I(i) - k_3*BI(i)...
                - lambda_Tld*Tld(i)*BI(i);% - decBI*BI(i);

        dTG(i) = DT/dx^2*[TG(i-1)-2*TG(i)+TG(i+1)] + etaTsg(i) -k2*S(i)*TG(i) +k_2*I(i) + lambda_Tld*Tld(i)*BI(i) - decTG*TG(i);

        dS(i) = DS/dx^2*[S(i-1)-2*S(i)+S(i+1)] + etaSog(i) - k2*S(i)*TG(i) +k_2*I(i) - decS*S(i);
        
    end
    
    R = Rtot - BR(n)- BCR(n);
    
    dB(n) = DB/dx^2*[B(n-1)-2*B(n)+B(n)] + etaB(n) - k3*B(n)*I(n)...
            + k_3*BI(n) - k4*B(n)*C(n) + k_4*BC(n)...
            - k5*B(n)*R + k_5*BR(n)+lambda_Tld*Tld(n)*BI(n);   %

    dC(n) = productionC(n) ...
        - k4*B(n)*C(n) + k_4*BC(n) - k7*BR(n)*C(n) + k_7*BCR(n) - decE*C(n);

    dBC(n) = k4*B(n)*C(n) - k_4*BC(n) - k6*BC(n)*R + k_6*BCR(n) - decE*BC(n);

    dBCR(n) = k6*BC(n)*R - k_6*BCR(n) + k7*BR(n)*C(n) - k_7*BCR(n) - decE*BCR(n);

    dBR(n) = k5*B(n)*R - k_5*BR(n) + k_7*BCR(n) - k7*BR(n)*C(n) - decE*BR(n);

    dI(n) = DI/dx^2*[I(n-1)-2*I(n)+I(n)] - k3*B(n)*I(n) + k_3*BI(n)...
            + k2*S(n)*TG(n) - k_2*I(n);
            %+ etaSog(n) - lambda_S*Tld(n)*S(n) - decI*S(n);
    
    dBI(n) = DBI/dx^2*[BI(n-1)-2*BI(n)+BI(n)] + k3*B(n)*I(n) - k_3*BI(n)...
            - lambda_Tld*Tld(n)*BI(n);% - decBI*BI(n);

    dS(n) = DS/dx^2*[S(n-1)-2*S(n)+S(n)] + etaSog(n) - k2*S(n)*TG(n) +k_2*I(n) - decS*S(n);

    dTG(n) = DT/dx^2*[TG(n-1)-2*TG(n)+TG(n)] + etaTsg(n) -k2*S(n)*TG(n) +k_2*I(n) + lambda_Tld*Tld(n)*BI(n) - decTG*TG(n);
 
 dY = [dB dI dBI dBR dC dBC dBCR dS dTG]';

end
