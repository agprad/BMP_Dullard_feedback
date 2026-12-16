function [BR,S,BI,B,X,T,dimensionless] = run_Drosophila_receptor_binding(n,tRange,parameters)
%RUN_DROSOPHILA_RECEPTOR_BINDING Umulis 2006 Case 1, supplement Fig. 8.
% Equations (11)-(12), with extracellular equations (5)-(8).
% State order: [B I BI BR S TG]. No SBP species and no endocytosis.
% All parameters are supplied by script_run_BMP_distributions.m.
% Inputs and first six outputs: nM, minutes, um. Diffusion inputs: um^2/min.
% Internally solves dimensionless equations with scales:
%   L0 = Ltot, t0 = 1/decB, C0 = k_5/k5.
% Requires positive Ltot, decB, k5 and k_5 for these scales.
% Optional seventh output: dimensionless.state (unreflected, six blocks),
% time, position, scaled parameters, and physical scales.
% See receptor_binding_nondimensionalization.md for the derivation.
% Uses the same grid, source domains and zero-flux boundaries as Case 4.
% Each RHS equation includes both finite difference diffusion (if mobile)
% and local reactions. BR does not diffuse.

validateattributes(n,{'numeric'},{'scalar','integer','>=',2},mfilename,'n');
for name = {'Ltot','decB','k5','k_5'}
    validateattributes(parameters.(name{1}),{'numeric'}, ...
        {'scalar','real','finite','positive'},mfilename,name{1});
end
L0 = parameters.Ltot;       % um
t0 = 1/parameters.decB;     % min
C0 = parameters.k_5/parameters.k5; % nM, receptor dissociation constant

% Convert dimensional parameters once, before solving the ODEs.
p = struct;
for name = {'DB','DI','DBI','DS','DT'}
    p.(name{1}) = parameters.(name{1})*t0/L0^2;
end
for name = {'k2','k3','k5','lambda_tld'}
    p.(name{1}) = parameters.(name{1})*t0*C0;
end
for name = {'k_2','k_3','k_5','decS','decTG','decB'}
    p.(name{1}) = parameters.(name{1})*t0;
end
p.Rtot = parameters.Rtot/C0;
p.tld_conc = parameters.tld_conc/C0;
p.phi_S = parameters.phi_S*t0/C0;
p.phi_T = parameters.phi_T*t0/C0;
p.qB = 0;
if parameters.phiD+parameters.phiW > 0
    qB = parameters.V_ratio*parameters.phiD*parameters.phiW ...
        /(parameters.phiD+parameters.phiW);
    p.qB = qB*t0/C0;
end
p.Ltot = 1;
p.dorsal_start = 150/L0;
p.sog_start = 50/L0;
% Preserve original rounding at half-grid interfaces (avoid roundoff from
% changing round(150*n/L0) into round((150/L0)*n)).
p.dorsal_first_node = round(150*n/L0);
p.sog_first_node = round(50*n/L0);

initial = zeros(6*n,1);
% Scale AbsTol as well, retaining the same physical concentration accuracy.
options = odeset('RelTol',1e-9,'AbsTol',1e-10/C0);
[theta,U] = ode15s(@dAdt,tRange/t0,initial,options,n,p);
T = theta*t0;
D = U*C0;

if nargout > 6
    dimensionless.state = U;
    dimensionless.stateOrder = {'B','I','BI','BR','S','TG'};
    dimensionless.time = theta;
    dimensionless.position = ((1:n)-0.5)/n; % VM to DM, unreflected
    dimensionless.parameters = p;
    dimensionless.scales = struct('concentration_nM',C0, ...
        'time_min',t0,'length_um',L0);
end

B = D(:,1:n);
BI = D(:,2*n+1:3*n);
BR = D(:,3*n+1:4*n);
S = D(:,4*n+1:5*n);
B = [B fliplr(B)];
BI = [BI fliplr(BI)];
BR = [BR fliplr(BR)];
S = [S fliplr(S)];
dx = parameters.Ltot/n;
X = -parameters.Ltot + ((1:2*n)-0.5)*dx;
end

function dY = dAdt(~,Y,n,p)
% All states, coordinates, times and coefficients below are dimensionless.
B = Y(1:n);
I = Y(n+1:2*n);
BI = Y(2*n+1:3*n);
BR = Y(3*n+1:4*n);
S = Y(4*n+1:5*n);
TG = Y(5*n+1:6*n);

dx = p.Ltot/n;
% Same physical source boundaries, now expressed as fractions of L0.
n2 = p.dorsal_first_node;
n3 = p.sog_first_node;

dB = zeros(n,1); dI = zeros(n,1); dBI = zeros(n,1);
dBR = zeros(n,1); dS = zeros(n,1); dTG = zeros(n,1);
for i = 1:n
    % Reflecting boundary faces: ghost cell equals the boundary cell.
    left = max(1,i-1);
    right = min(n,i+1);
    dorsal = double(i>=n2);
    sogBand = double(i>=n3 && i<n2);
    Tld = p.tld_conc*dorsal;
    R = p.Rtot-BR(i);

    % Eq. (11): BMP diffusion, source, binding, cleavage and free decay.
    dB(i) = p.DB/dx^2*(B(left)-2*B(i)+B(right)) + p.qB*dorsal ...
        - p.k3*B(i)*I(i) + p.k_3*BI(i) ...
        - p.k5*B(i)*R + p.k_5*BR(i) ...
        + p.lambda_tld*Tld*BI(i) - p.decB*B(i);

    % Eq. (12): reversible receptor binding only, without endocytosis.
    dBR(i) = p.k5*B(i)*R - p.k_5*BR(i);
    % dBR(i) = B(i)*p.Rtot/(B(i)+p.k_5/p.k5) ;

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
dY = [dB;dI;dBI;dBR;dS;dTG];
end
