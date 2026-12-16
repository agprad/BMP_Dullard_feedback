function [BR, S, BI, B, X, T, species] = run_Drosophila_feedback_modified(n, tRange, parameters)
% function name: run_Drosophila_feedback_modified.m
% author: Wei Dou
%
% David Umulis Updates on 07/01/2014
% Last Update: 12/3/2013
%
% functionality:
%    This function uses a 1D finite difference method to solve the ODE for
%    Drosophila BMP gradient formation with Case 4 positive feedback.
%    Integrates the spatially discretized equations using ode15s.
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
%        useMeasuredProfiles defaults to true. Set false for step sources.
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
%    species - optional structure of all nine reflected species and totals
%              for supplementary Figures 16 and 17 (all concentrations nM)
%              plus etaB and etaSog, static source rows on X (nM/min).


validateattributes(n, {'numeric'}, {'scalar','integer','>=',2}, mfilename, 'n');
fdAdt = @dAdt;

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

%----------Solve ODE------------------------
% Spatial sources are constant in time. Build them just once per solve.
parameters = feedback_sources(n,parameters);
options = odeset('RelTol',1e-9,'AbsTol',1e-10);
[T, D] = ode15s(fdAdt,tRange,initial,options,n,parameters);    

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

if nargout > 6
    names = {'B','I','BI','BR','C','BC','BCR','S','TG'};
    for j = 1:numel(names)
        half = D(:,(j-1)*n+(1:n));
        species.(names{j}) = [half fliplr(half)];
    end
    species.totalSBP = species.C + species.BC + species.BCR;
    % Each complex contains one BMP, including the bridged BCR complex.
    species.totalSurfaceBMP = species.BC + species.BR + species.BCR;
    species.etaB = [parameters.etaB fliplr(parameters.etaB)];
    species.etaSog = [parameters.etaSog fliplr(parameters.etaSog)];
end
 
end

%--------------------Differential Equation Vector -------------------------
function dY = dAdt(~,Y,n,param)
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
dx = param.Ltot/n;
etaB = param.etaB;
etaSog = param.etaSog;
etaTsg = param.etaTsg;
Tld = param.Tld;

%%
B = Y(1:n);
I = Y(n+1:2*n);
BI = Y(2*n+1:3*n);
BR = Y(3*n+1:4*n);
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

    dC(1) = ((lamda_r*(BR(1))^(cop_r))/(Kh^(cop_r) + (BR(1))^(cop_r)))...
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

        dC(i) = ((lamda_r*(BR(i))^(cop_r))/(Kh^(cop_r) + (BR(i))^(cop_r)))...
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

    dC(n) = ((lamda_r*(BR(n))^(cop_r))/(Kh^(cop_r) + (BR(n))^(cop_r)))...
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
