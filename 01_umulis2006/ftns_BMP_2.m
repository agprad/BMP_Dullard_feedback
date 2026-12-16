function dYdt = ftns_BMP_2(~,Y,p,Z)
%FTNS_BMP_2 Umulis et al. (2006), full spatial Case 4 model.
% Sources: main paper Eqs. (1)-(5), pp. 11614-11615; supplement
% sections 2, 3, 4.4, 4.6, 4.8, 5 and 5.1; Table 1 (p. 28).
% Units throughout: nM, minutes, micrometers. Diffusivities in Table 1
% are in um^2/SECOND and are multiplied by 60 below.
%
% p = ftns_BMP_2() returns parameters, including the spatial grid p.x.
% Supply secretion profiles before integrating (scalar or N-by-1):
%   p.phiD : intracellular Dpp production, nM/min (WT amplitude 1000)
%   p.phiW : intracellular Scw production, nM/min (WT amplitude 10000)
%   p.phiS : extracellular Sog secretion, nM/min (WT amplitude 400)
%   p.phiT : extracellular Tsg secretion, nM/min (WT amplitude 36)

% Profiles are REQUIRED: their exact boundaries are not numerically
% specified in the supplied methods. Dpp/Tsg are dorsal, Scw is broad,
% and Sog is ventrolateral (main Fig. 1). Do not substitute uniform Sog.
%
% State order retains the first seven entries of the original draft:
%   U = [B C BC BCR BR I IB S T], one row per grid point;
%   Y = U(:), i.e. species blocks, not interleaved cell states.
% R = Rtot - BR - BCR is algebraic; Tld is prescribed, not a state.
% Only B,I,IB,S,T diffuse. Only BR is signaling competent.
%
% After assigning the four secretion profiles:
%   N = numel(p.x); Y0 = zeros(9*N,1);
%   opts = odeset('RelTol',1e-6,'AbsTol',1e-8);
%   [t,Y] = ode15s(@(t,Y) ftns_BMP_2(t,Y,p),[0 60],Y0,opts);
%   BR = Y(:,4*N+(1:N));
% Zero initial conditions apply to all nine states; R initially = Rtot.
%
% For a positive delay p.tau, use dde23, NOT an ODE solver:
%   sol = dde23(@(t,Y,Z) ftns_BMP_2(t,Y,p,Z),p.tau,Y0,[0 60]);
% Z(:,1) must be Y(t-tau). The delay applies only to Hill production.
% The main-paper simulations set tau=0. This file does not reproduce
% the separate Cases 1-3 or the reduced type-II-receptor model.

if nargin == 0
    dYdt = default_parameters();
    return
end
N = numel(p.x);
assert(isvector(Y) && numel(Y)==9*N,'ftns_BMP_2:StateSize', ...
    'Y must have 9*N elements in species blocks.');
U = reshape(Y,N,9);
B=U(:,1); C=U(:,2); BC=U(:,3); BCR=U(:,4); BR=U(:,5);
I=U(:,6); IB=U(:,7); S=U(:,8); T=U(:,9);
R = p.Rtot - BR - BCR; % Supplement Eq. (32), constant surface total

phiD = profile(p.phiD,N,'phiD');
phiW = profile(p.phiW,N,'phiW');
phiS = profile(p.phiS,N,'phiS');
phiT = profile(p.phiT,N,'phiT');

% MODULE I: supplement Eqs. (1)-(3) before quasi-equilibrium reduction:
% dD/dt    = phiD - K1*D*W - K2*D^2
% dW/dt    = phiW - K1*D*W - K3*W^2
% dDWin/dt = K1*D*W - gamma1*DWin
% The paper solves these at steady state, choosing
% Omega = K1/(2*sqrt(K2*K3)) = 1/2. Consequently,
% gamma1*DWin = phiD*phiW/(phiD+phiW).
% This avoids inventing arbitrary K1,K2,K3,gamma1 values. No extra
% factor of 2 is inserted in the homodimer terms of the printed equations.
qB = zeros(N,1);
active = phiD+phiW > 0;
qB(active) = p.V_ratio * phiD(active).*phiW(active) ...
    ./ (phiD(active)+phiW(active));

% Reversible mass-action fluxes. k_2 denotes k_{-2}, etc.
J2 = p.k2*S.*T - p.k_2*I;       % S + T <-> I
J3 = p.k3*I.*B - p.k_3*IB;      % I + B <-> IB
J4 = p.k4*B.*C - p.k_4*BC;      % B + C <-> BC
J5 = p.k5*B.*R - p.k_5*BR;      % B + R <-> BR
J6 = p.k6*BC.*R - p.k_6*BCR;    % BC + R <-> BCR
J7 = p.k7*BR.*C - p.k_7*BCR;    % BR + C <-> BCR
cleavage = p.lambda_Tld*p.Tol.*IB; % IB -> B + T (Sog is cleaved)

BRsignal = BR;
if p.tau > 0
    assert(nargin==4 && size(Z,1)==9*N && size(Z,2)==1, ...
        'ftns_BMP_2:DelayState','Supply delayed state Z using dde23.');
    BRsignal = Z(4*N+(1:N),1);
end
% Evaluate the Hill function at t-tau; never multiply it by (t-tau).
productionC = p.Lambda*BRsignal.^p.nu ./ ...
    (p.Kh^p.nu + BRsignal.^p.nu);

% MODULE II: supplement Eqs. (4)-(8), with receptor fluxes in B.
% Case 4 has deltaB=0: BMP is removed through surface endocytosis.
dB  = p.DB*(p.L*B) + qB - J3 - J4 - J5 + cleavage;
dS  = p.DS*(p.L*S) + phiS - J2 - p.deltaS*S;
dT  = p.DT*(p.L*T) + phiT - J2 + cleavage - p.deltaT*T;
dI  = p.DI*(p.L*I) + J2 - J3;
dIB = p.DIB*(p.L*IB) + J3 - cleavage;
% There are no added decay terms for I or IB in printed Eqs. (7)-(8).

% MODULE III: main Eqs. (2)-(5); supplement (28)-(32), deltaD=0.
% SBP and all BMP-bearing surface complexes internalize at deltaE.
dC   = productionC - J4 - J7 - p.deltaE*C;
dBC  = J4 - J6 - p.deltaE*BC;
dBCR = J6 + J7 - p.deltaE*BCR;
dBR  = J5 - J7 - p.deltaE*BR;

dU = [dB dC dBC dBCR dBR dI dIB dS dT];
dYdt = dU(:);
end

function p = default_parameters()
% Supplement Table 1, with Case 4 choices from section 4.6.
p.k2=0.3;   p.k_2=1.8;
p.k3=5.7;   p.k_3=0.18;
p.k4=1;     p.k_4=2;
p.k5=0.024; p.k_5=4;
p.k6=0.5;   p.k_6=10;
p.k7=0.13;  p.k_7=10;
p.DB=73*60; p.DS=50*60; p.DT=66*60;
p.DI=45*60; p.DIB=42*60;
p.V_ratio=1e-3;
p.lambda_Tld=5; p.Tol=6; % lambda_Tld distinct from SBP Lambda
p.Rtot=320;             % Main Fig. 2 (160 used in some local analyses)
p.deltaS=0.15; p.deltaT=0.05; p.deltaE=0.03;
p.Lambda=24; p.Kh=31.63; p.nu=2; p.tau=0;
% Half circumference 275 um (full circumference ~550), 55 nodes,
% dorsal midline at 0, ventral midline at 275; supplement section 5.1.
p.x=linspace(0,275,55)';
p.L = neumann_laplacian(p.x);
p.phiD=[]; p.phiW=[]; p.phiS=[]; p.phiT=[];
% If changing the grid, rebuild L (same ghost-point rule as below).
end

function L = neumann_laplacian(x)
% Central differences; reflected ghost nodes impose zero normal flux
% at both symmetry midlines. Endpoint nodes have half integration weight.
N=numel(x); dx=x(2)-x(1);
L=spdiags(ones(N,1)*[1 -2 1],-1:1,N,N);
L(1,2)=2; L(N,N-1)=2;
L=L/dx^2;
end

function v = profile(v,N,name)
assert(~isempty(v) && isreal(v) && all(isfinite(v(:))) ...
    && all(v(:)>=0) && (isscalar(v) || numel(v)==N), ...
    'ftns_BMP_2:SourceProfile', ...
    'Set p.%s to a nonnegative scalar or N-element secretion profile.',name);
v=v(:);
if isscalar(v), v=repmat(v,N,1); end
end
