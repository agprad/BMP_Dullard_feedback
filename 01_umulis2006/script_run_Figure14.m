% Supplementary Figure 14: interpolate between Cases 3 and 4.
% Run this script independently of script_run_BMP_distributions.m.
clear;
clc;
addpath(fullfile(fileparts(mfilename('fullpath')),'functions'));

% EDIT THIS LINE: use one ratio for one plot, or a vector for several plots.
decayFractions = [1 2/3 1/3 0]; % For one panel, e.g. decayFractions = 2/3;
n = 55;
endTime = 10000; % Case 3 can approach the upper branch slowly.
validateattributes(endTime,{'numeric'},{'scalar','real','finite','>=',120});
tRange = unique([0:0.25:120, 121:min(1000,endTime), 1050:50:endTime, endTime]);

% Physical baseline values: nM, minutes and micrometers.
% Rtot is kept fixed across ratios; edit it below to match your comparison.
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
parameters.Rtot = 160;     % nM; Table 1 baseline, held fixed across all ratios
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

% Figure 14 fixes total SBP loss while trading decay against endocytosis.
deltaTotal = 0.03;      % min^-1
freeBMPDecay = 1;       % min^-1 before multiplication by decay fraction
validateattributes(decayFractions,{'numeric'}, ...
    {'vector','nonempty','real','finite','>=',0,'<=',1});
assert(endTime>=120,'Use endTime>=120 minutes.');
figure14Results = struct([]);
cells = n:-1:max(1,n-10); % 11 cells nearest the dorsal midline

for panel = 1:numel(decayFractions)
    fraction = decayFractions(panel);
    parameters.decD = fraction*deltaTotal;
    parameters.decE = (1-fraction)*deltaTotal;
    parameters.decB = fraction*freeBMPDecay;
    fprintf('Figure 14: ratio=%g, decD=%g, decE=%g, decB=%g\n', ...
        fraction,parameters.decD,parameters.decE,parameters.decB);

    [BR,S,BI,B,X,T] = run_Drosophila_feedback_mixed(n,tRange,parameters);
    equilibrium = feedback_mixed_equilibrium_curve(parameters);
    [~,row60] = min(abs(T-60));

    fig = figure('Color','w','Position',[100 100 850 650], ...
        'Name',sprintf('Figure 14: decay fraction %g',fraction));
    hEq = plot(equilibrium.B,equilibrium.BR,'k-','LineWidth',1.5);
    hold on
    for j = 1:numel(cells)
        hOrbit = plot(B(:,cells(j)),BR(:,cells(j)),'b-','LineWidth',1);
    end
    h60 = plot(B(row60,1:n),BR(row60,1:n),'r-','LineWidth',1.4);
    xlabel('Extracellular BMP (nM)');
    ylabel('BMP-receptor BR (nM)');
    title(sprintf('Figure 14: deltaD/(deltaD + deltaE) = %g',fraction));
    % Show the complete trajectories if a simulated BMP peak exceeds 5 nM.
    xlim([0 max(5,1.05*max(B(:,cells),[],'all'))]);
    ymax = max(45,1.1*max(BR(:,cells),[],'all'));
    ylim([0 ymax]);
    legend([hEq hOrbit h60],{'Local equilibrium','Cell trajectories','60 min'}, ...
        'Location','best');

    figure14Results(panel).decayFraction = fraction;
    figure14Results(panel).parameters = parameters;
    figure14Results(panel).T = T;
    figure14Results(panel).X = X;
    figure14Results(panel).B = B;
    figure14Results(panel).BR = BR;
    figure14Results(panel).S = S;
    figure14Results(panel).BI = BI;
    figure14Results(panel).equilibrium = equilibrium;
    figure14Results(panel).figure = fig;
end
