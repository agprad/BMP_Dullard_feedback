function parameters = case4_parameters()
% Fixed case 4 parameters shared by the plotting script and Dullard screen.
% Parameters: Umulis 2006, supplement Table 1, Case 4 / Figure 2.
% Units throughout: nM, minutes, micrometers.
parameters = struct;

% Binding: forward rates in nM^-1 min^-1, reverse rates in min^-1.
parameters.k2 = 0.30;  parameters.k_2 = 1.8;
parameters.k3 = 5.7;   parameters.k_3 = 0.18;
parameters.k4 = 1.0;   parameters.k_4 = 2.0;
parameters.k5 = 0.024; parameters.k_5 = 4.0;
parameters.k6 = 0.50;  parameters.k_6 = 10.0;
parameters.k7 = 0.13;  parameters.k_7 = 10.0;

% Diffusion in um^2/min (table values are um^2/s, hence *60).
parameters.DB = 73*60;
parameters.DI = 45*60;
parameters.DBI = 42*60;
parameters.DS = 50*60;
parameters.DT = 66*60;

% Production in nM/min.
parameters.phi_S = 400;
parameters.phi_T = 36;
parameters.phiD = 1000;  % Table: 1 uM/min
parameters.phiW = 10000; % Table: 10 uM/min
parameters.V_ratio = 1e-3;

% Tolloid, receptors and removal.
parameters.lambda_tld = 5; % nM^-1 min^-1
parameters.tld_conc = 6;   % nM
parameters.Rtot = 320;     % nM; Fig. 13 caption / Table 1 Fig. 2 footnote
parameters.decS = 0.15;    % min^-1
parameters.decTG = 0.05;   % min^-1
parameters.decE = 0.03;    % min^-1
parameters.decD = 0;       % SBP degradation releasing ligand, min^-1 (Case 3)
parameters.decB = 0;       % Free-BMP decay, min^-1

% Positive feedback.
parameters.lamda_r = 24; % Maximum SBP production, nM/min
parameters.Kh = 31.63;   % nM
parameters.cop_r = 2;    % Hill exponent
parameters.Ltot = 275;  % Half circumference, um
end
