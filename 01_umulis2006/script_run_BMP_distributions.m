clear;
clc;
stageDir = fileparts(mfilename('fullpath'));
addpath(fileparts(stageDir));
setup_bmp();

n = 55;
modelCase = 4; % 1-4: existing cases; 5: supplementary Figure 15; 6: Dullard
plotTimes = [15 30 45 60 10000];
tRange = [0 plotTimes]; % Return profiles at the exact requested times.
if modelCase == 4 || modelCase == 5
    % Dense output for the cell trajectories in Figure 2c or 15a.
    % ode15s still chooses its own adaptive internal integration steps.
    tRange = unique([0:0.25:120 plotTimes]);
end

parameters = case4_parameters();
parameters.useMeasuredProfiles = true; % Cases 4 and 6. Use false for steps.

% Select receptor model. Other extracellular parameters remain the same.
switch modelCase
    case 1
        solver = @run_Drosophila_receptor_binding;
        parameters.Rtot = 3200; % Section 7.2 / Fig. 8 choice; Table 1 default is 160.
        parameters.decB = 1;    % Extracellular free-BMP decay, min^-1
    case 2
        solver = @run_Drosophila_receptor_degradation;
        parameters.Rtot = 3200; % Section 7.2 / Fig. 10 choice
        parameters.decE = 0.03; % BR internalization rate, min^-1
        parameters.decB = 0;    % No direct free-BMP decay
    case 3
        solver = @run_Drosophila_feedback_decay;
        parameters.Rtot = 160; % Table 1 baseline
        parameters.decB = 1;   % Free-BMP decay, min^-1 (section 4.5)
        parameters.decD = 0.03; % SBP degradation, min^-1
        parameters.decE = 0;   % No endocytosis
        % parameters.k3=1.71; % Binding affinity of Dpp/Scw reduced to Sog/Tsg
        % Figure 12c alternative: parameters.decB=0.92; parameters.k3=1.71;
    case 4
        solver = @run_Drosophila_feedback_modified;
    case 5
        solver = @run_Drosophila_feedback_delay;
        parameters.tau = 10; % Figure 15, in minutes
        if parameters.tau > 0
            delayEndTime = 120; % Increase to include a later delayed profile.
            % Sample trajectories densely through 120 min. Integrate past
            % that only if a later profile was explicitly requested.
            tRange = unique([0:0.25:120 delayEndTime]);
        end
    case 6
         solver = @run_Drosophila_feedback_Dullard;

         % Draw one independent log-uniform parameter set per script run.
         % Use rng(1) before running this script to reproduce a draw.

         phi_Dd = [0.1 1000];
         delta0 = [0.0001 100];
         decDd  = [0.0001 100];
         
         randomFractions = rand(1,3);
         parameters.phi_Dd = 10^(log10(phi_Dd(1)) + ...
             randomFractions(1)*log10(phi_Dd(2)/phi_Dd(1))); % nM/min
         parameters.delta0 = 10^(log10(delta0(1)) + ...
             randomFractions(2)*log10(delta0(2)/delta0(1))); % nM^-1 min^-1
         parameters.decDd = 10^(log10(decDd(1)) + ...
             randomFractions(3)*log10(decDd(2)/decDd(1))); % min^-1
         fprintf('Sampled Dullard parameters: phi_Dd = %.6g nM/min, delta0 = %.6g nM^-1 min^-1, decDd = %.6g min^-1\n', ...
             parameters.phi_Dd, parameters.delta0, parameters.decDd);
    otherwise
        error('Choose modelCase = 1, 2, 3, 4, 5 or 6.');
end

% Change any parameter above, or add experiment overrides here:
% All cases use zero initial species, no delay, and Omega=0.5.

% Run simulation
% Case 1 integrates dimensionless equations internally and returns physical units.
% Cases 2, 3 and 4 integrate directly in dimensional units.
% To inspect scaled states, call its solver directly with a seventh output:
% [BR,S,BI,B,X,T,dimensionless] = solver(n,tRange,parameters); % Case 1 only
if modelCase == 4
    [BR,S,BI,B,X,T,case4Species] = solver(n,tRange,parameters);
else
    [BR,S,BI,B,X,T] = solver(n,tRange,parameters);
end



%% Plotting

% Case 1 and 2 plots
if modelCase == 1 || modelCase == 2

[~,rows] = min(abs(T - plotTimes),[],1);
labels = compose('%g min',plotTimes);

figure('Color','w');
tiledlayout(1,2);

nexttile
plot(X,B(rows,:).','LineWidth',1.4);
xlabel('Position relative to dorsal midline (\mum)');
ylabel('Free BMP (nM)');
title(sprintf('Case %d: extracellular BMP',modelCase));
legend(labels,'Location','best');

nexttile
plot(X,BR(rows,:).','LineWidth',1.4);
xlabel('Position relative to dorsal midline (\mum)');
ylabel('Signaling BR (nM)');
title(sprintf('Case %d: BMP-receptor',modelCase));
legend(labels,'Location','best');

end

% Case 3 plots
if modelCase == 3

% The last output is used as a steady-state approximation.
% Increase the final simulation time if these profiles are still evolving.
Bss = B(end,:);
BRss = BR(end,:);

figure('Color','w','Position',[100 100 1100 450]);
layout = tiledlayout(1,2,'TileSpacing','compact');
title(layout,sprintf('Case 3: steady-state approximation at %g min',T(end)));


% Figure 12b/c: BR on the left axis, extracellular BMP on the right.
nexttile
yyaxis left
hBR = plot(X,BRss,'k-','LineWidth',1.5);
ylabel('BMP-receptor BR (nM)');
yyaxis right
hB = plot(X,Bss,'b--','LineWidth',1.5);
ylabel('Extracellular BMP (nM)');
ax = gca;
ax.YAxis(1).Color = 'k';
ax.YAxis(2).Color = 'b';
xlabel('Position relative to dorsal midline (\mum)');
title('Steady-state spatial profiles');
xlim([-parameters.Ltot parameters.Ltot]);
legend([hBR hB],{'BR','Extracellular BMP'},'Location','best');

end

% Cases 4 and 6 share the extracellular BMP and BR spatial plots.
% Case 4 corresponds to supplementary Figure 13 / main Figure 2a-b.
% Add 5 to plotTimes at the top to include the early main-text profile.
% Main Figure 2c is a separate trajectory/equilibrium diagram.
if modelCase == 4 || modelCase == 6

[~,rows] = min(abs(T-plotTimes),[],1);
labels = compose('%g min',T(rows));
colors = lines(numel(rows));

figure('Color','w','Position',[100 100 1100 450]);
layout = tiledlayout(1,2,'TileSpacing','compact');
if modelCase == 6
    title(layout,'Case 6: positive feedback with Dullard');
else
    title(layout,'Case 4: positive feedback with endocytosis');
end

nexttile
colororder(colors);
plot(X,B(rows,:).','LineWidth',1.5);
xlabel('Position relative to dorsal midline (\mum)');
ylabel('Extracellular BMP (nM)');
title('Extracellular BMP');
xlim([-parameters.Ltot parameters.Ltot]);
legend(labels,'Location','best');

nexttile
colororder(colors);
plot(X,BR(rows,:).','LineWidth',1.5);
xlabel('Position relative to dorsal midline (\mum)');
ylabel('BMP-receptor BR (nM)');
title('Signaling BR');
xlim([-parameters.Ltot parameters.Ltot]);
legend(labels,'Location','best');

end

% %% Supplementary Figures 16 and 17 (Case 4)
% if modelCase == 4
% 
% [~,componentRows] = min(abs(T-plotTimes),[],1);
% componentLabels = compose('%g min',T(componentRows));
% componentColors = lines(numel(componentRows));
% 
% % Figure 16: each component gets its own figure window.
% fields16 = {'S','TG','I','B','BI','BC'};
% titles16 = {'a. Sog','b. Tsg','c. Sog/Tsg','d. Dpp/Scw (BMP)', ...
%     'e. Sog/Tsg/BMP','f. SBP/BMP'};
% for j = 1:numel(fields16)
%     figure('Color','w','Position',[100 100 800 550], ...
%         'Name',['Figure 16: ' titles16{j}]);
%     colororder(componentColors);
%     values = case4Species.(fields16{j});
%     plot(X,values(componentRows,:).','LineWidth',1.4);
%     xlabel('Position relative to dorsal midline (\mum)');
%     ylabel('Concentration (nM)');
%     title(['Figure 16: ' titles16{j}]);
%     xlim([-parameters.Ltot parameters.Ltot]);
%     legend(componentLabels,'Location','best','FontSize',8);
% end
% 
% % Figure 17: receptor signaling, total SBP, ternary complex, surface BMP.
% figure('Color','w','Position',[100 100 1100 750]);
% layout17 = tiledlayout(2,2,'TileSpacing','compact');
% title(layout17,'Figure 17: Case 4 surface-associated components');
% fields17 = {'BR','totalSBP','BCR','totalSurfaceBMP'};
% titles17 = {'a. BMP-receptor','b. Total SBP (C + BC + BCR)', ...
%     'c. SBP/BMP/receptor','d. Total BMP on surface (BC + BR + BCR)'};
% for j = 1:numel(fields17)
%     nexttile
%     colororder(componentColors);
%     values = case4Species.(fields17{j});
%     plot(X,values(componentRows,:).','LineWidth',1.4);
%     xlabel('Position relative to dorsal midline (\mum)');
%     ylabel('Concentration (nM)');
%     title(titles17{j});
%     xlim([-parameters.Ltot parameters.Ltot]);
%     legend(componentLabels,'Location','best','FontSize',8);
% end
% 
% end

%% Main-text Figure 2c: cell trajectories in BMP-BR space (Case 4)
if modelCase == 4

% This MATCONT branch uses states [C BC BCR BR], with B active.
branchFile = fullfile(stageDir,'matcont','case4_equilibrium.mat');
mc = load(branchFile);
% Verify the local receptor/feedback parameters match the spatial model.
branchParameters = mc.P0;
spatialParameters = [parameters.lamda_r; parameters.Kh; parameters.cop_r; ...
    parameters.Rtot; parameters.k4; parameters.k_4; parameters.k5; ...
    parameters.k_5; parameters.k6; parameters.k_6; parameters.k7; ...
    parameters.k_7; parameters.decE];
assert(size(mc.x,1)==5 && mc.ActiveParams==14, ...
    'Use the Case 4 equilibrium branch with B as its sole active parameter.');
assert(max(abs(branchParameters(1:13)-spatialParameters))<1e-10, ...
    'MATCONT and spatial receptor/feedback parameters differ.');

cells = n:-1:max(1,n-10); % Cell 1 is nearest the dorsal midline.
trajectoryRows = T<=120;
snapshotTimes = [15 30 35 40 45 60 120];
[~,snapshotRows] = min(abs(T-snapshotTimes),[],1);

figure('Color','w','Position',[100 100 850 650]);
hEquilibrium = plot(mc.x(5,:),mc.x(4,:),'k-','LineWidth',1.5);
hold on
for j = 1:numel(cells)
    hTrajectory = plot(B(trajectoryRows,cells(j)),BR(trajectoryRows,cells(j)), ...
        'b-','LineWidth',1);
    % Number the 11 selected spatial cells at the ends of their trajectories.
    lastRow = find(trajectoryRows,1,'last');
    text(B(lastRow,cells(j)),BR(lastRow,cells(j)),sprintf(' %d',j), ...
        'Color','b','FontSize',9);
end
for j = 1:numel(snapshotRows)
    row = snapshotRows(j);
    % At fixed time, connect the spatial samples across the simulated half.
    hSnapshot = plot(B(row,1:n),BR(row,1:n),'r-','LineWidth',1);
end
xlabel('Extracellular BMP (nM)');
ylabel('BMP-receptor BR (nM)');
title('Figure 2c: Case 4 trajectories and spatial snapshots');
xlim([0 5]);
ylim([0 max(45,1.1*max(BR(trajectoryRows,:),[],'all'))]);
legend([hEquilibrium hTrajectory hSnapshot], ...
    {'Local equilibrium','Cell trajectories (0-120 min)', ...
    'Spatial snapshots: 15, 30, 35, 40, 45, 60, 120 min'},'Location','best');
end

%% Supplementary Figure 15: Case 4 with feedback delay
if modelCase == 5
    panelPair = find(parameters.tau == [0 5 10],1);
    trajectoryTitle = 'Cell trajectories';
    profileTitle = 'BR profiles';
    if ~isempty(panelPair)
        panelLetters = 'abcdef';
        trajectoryTitle = ['Figure 15' panelLetters(2*panelPair-1)];
        profileTitle = ['Figure 15' panelLetters(2*panelPair)];
    end
    branchFile = fullfile(stageDir,'matcont','case4_equilibrium.mat');
    mc = load(branchFile);
    branchParameters = mc.P0;
    spatialParameters = [parameters.lamda_r; parameters.Kh; parameters.cop_r; ...
        parameters.Rtot; parameters.k4; parameters.k_4; parameters.k5; ...
        parameters.k_5; parameters.k6; parameters.k_6; parameters.k7; ...
        parameters.k_7; parameters.decE];
    assert(size(mc.x,1)==5 && mc.ActiveParams==14 && ...
        max(abs(branchParameters(1:13)-spatialParameters))<1e-10, ...
        'Use a Case 4 MATCONT branch with B active and matching parameters.');

    cells = n:-1:max(1,n-10);
    trajectoryRows = T<=120;
    snapshotTimes = [15 30 35 40 45 60 120];
    [~,snapshotRows] = min(abs(T-snapshotTimes),[],1);
    profileTimes = [15 30 45 60 T(end)];
    [~,profileRows] = min(abs(T-profileTimes),[],1);

    figure('Color','w','Position',[100 100 1150 500]);
    tiledlayout(1,2,'TileSpacing','compact');
    nexttile
    hEq = plot(mc.x(5,:),mc.x(4,:),'k-','LineWidth',1.5);
    hold on
    hOrbit = plot(B(trajectoryRows,cells),BR(trajectoryRows,cells),'b-');
    hSnapshots = plot(B(snapshotRows,1:n).',BR(snapshotRows,1:n).','r-');
    hSnapshots(snapshotTimes==60).LineWidth = 1.8;
    xlabel('Extracellular BMP (nM)');
    ylabel('BMP-receptor BR (nM)');
    title(sprintf('%s, delay = %g min',trajectoryTitle,parameters.tau));
    xlim([0 8]);
    ylim([0 40]);
    legend([hEq hOrbit(1) hSnapshots(snapshotTimes==60)], ...
        {'Local equilibrium','Cell trajectories','Snapshots (60 min in bold)'}, ...
        'Location','best');

    nexttile
    plot(X,BR(profileRows,:).','LineWidth',1.4);
    xlabel('Position relative to dorsal midline (\mum)');
    ylabel('BMP-receptor BR (nM)');
    title(profileTitle);
    legend(compose('%g min',T(profileRows)),'Location','best');
end

%% Figure 3a: homozygous knockouts at 60 minutes
if modelCase == 4
pSogNull = parameters;
pSogNull.phi_S = 0;
pTsgNull = parameters;
pTsgNull.phi_T = 0;
pTldNull = parameters;
pTldNull.tld_conc = 0;

[BRwt,~,~,~,X] = run_Drosophila_feedback_modified(n,[0 60],parameters);
BRsogNull = run_Drosophila_feedback_modified(n,[0 60],pSogNull);
BRtsgNull = run_Drosophila_feedback_modified(n,[0 60],pTsgNull);
BRtldNull = run_Drosophila_feedback_modified(n,[0 60],pTldNull);

figure;
hold on
plot(X,BRwt(end,:),'k-','LineWidth',1.5,'DisplayName','Wild type')
% sog and tsg null profiles coincide. Draw the wider solid line underneath.
plot(X,BRsogNull(end,:),'r-','LineWidth',2.5,'DisplayName','sog^{-/-}')
plot(X,BRtsgNull(end,:),'b--','LineWidth',1.3,'DisplayName','tsg^{-/-}')
plot(X,BRtldNull(end,:),'m-.','LineWidth',1.5,'DisplayName','tld^{-/-}')
xlabel('Position relative to dorsal midline (\mum)')
ylabel('BR at 60 min (nM)')
legend('Location','best')

% Figure 3b: heterozygous mutants at 60 minutes
pSogHet = parameters;
pSogHet.phi_S = 0.5*parameters.phi_S;
pTsgHet = parameters;
pTsgHet.phi_T = 0.5*parameters.phi_T;
pTldHet = parameters;
pTldHet.tld_conc = 0.5*parameters.tld_conc;

BRsogHet = run_Drosophila_feedback_modified(n,[0 60],pSogHet);
BRtsgHet = run_Drosophila_feedback_modified(n,[0 60],pTsgHet);
BRtldHet = run_Drosophila_feedback_modified(n,[0 60],pTldHet);

figure('Color','w','Name','Figure 3b');
hold on
plot(X,BRwt(end,:),'k-','LineWidth',1.5,'DisplayName','Wild type');
plot(X,BRsogHet(end,:),'r--','LineWidth',1.5,'DisplayName','sog^{+/-}');
plot(X,BRtsgHet(end,:),'b-.','LineWidth',1.5,'DisplayName','tsg^{+/-}');
plot(X,BRtldHet(end,:),'m:','LineWidth',1.5,'DisplayName','tld^{+/-}');
xlabel('Position relative to dorsal midline (\mum)');
ylabel('BR at 60 min (nM)');
title('Figure 3b: heterozygous mutants');
legend('Location','best');

% Figure 3c: Dpp and Scw dosage at 60 minutes.
pDppHet = parameters;
pDppHet.phiD = 0.5*parameters.phiD;
pDppDouble = parameters;
pDppDouble.phiD = 2*parameters.phiD;
pScwDouble = parameters;
pScwDouble.phiW = 2*parameters.phiW;

BRdppHet = run_Drosophila_feedback_modified(n,[0 60],pDppHet);
BRdppDouble = run_Drosophila_feedback_modified(n,[0 60],pDppDouble);
BRscwDouble = run_Drosophila_feedback_modified(n,[0 60],pScwDouble);

figure('Color','w','Name','Figure 3c');
hold on
plot(X,BRwt(end,:),'k-','LineWidth',2,'DisplayName','Wild type');
plot(X,BRdppHet(end,:),'b--','LineWidth',1.5,'DisplayName','dpp^{+/-}');
plot(X,BRdppDouble(end,:),'b:','LineWidth',1.8,'DisplayName','2x dpp');
plot(X,BRscwDouble(end,:),'r-.','LineWidth',1.3,'DisplayName','2x scw');
xlabel('Position relative to dorsal midline (\mum)');
ylabel('BR at 60 min (nM)');
title('Figure 3c: BMP misexpression');
legend('Location','best');

% Figure 3d: receptor dosage at 60 minutes.
receptorMultipliers = [0.5 2 10];
receptorStyles = {'r--','m-.','g:'};
BRreceptorDosage = zeros(numel(receptorMultipliers),numel(X));
for k = 1:numel(receptorMultipliers)
    pReceptor = parameters;
    pReceptor.Rtot = receptorMultipliers(k)*parameters.Rtot;
    BRreceptor = run_Drosophila_feedback_modified(n,[0 60],pReceptor);
    BRreceptorDosage(k,:) = BRreceptor(end,:);
end

figure('Color','w','Name','Figure 3d');
hold on
plot(X,BRwt(end,:),'k-','LineWidth',2,'DisplayName','Wild type');
for k = 1:numel(receptorMultipliers)
    plot(X,BRreceptorDosage(k,:),receptorStyles{k},'LineWidth',1.5, ...
        'DisplayName',sprintf('%gx receptors',receptorMultipliers(k)));
end
xlabel('Position relative to dorsal midline (\mum)');
ylabel('BR at 60 min (nM)');
title('Figure 3d: Receptor misexpression');
legend('Location','best');

% Figure 3e: SBP dosage at 60 minutes.
sbpMultipliers = [0.5 2 0];
sbpLabels = {'0.5x SBP','2x SBP','sbp^{-/-}'};
sbpStyles = {'b--','b:','r-'};
BRsbpDosage = zeros(numel(sbpMultipliers),numel(X));
for k = 1:numel(sbpMultipliers)
    pSBP = parameters;
    pSBP.lamda_r = sbpMultipliers(k)*parameters.lamda_r;
    BRsbp = run_Drosophila_feedback_modified(n,[0 60],pSBP);
    BRsbpDosage(k,:) = BRsbp(end,:);
end

figure('Color','w','Name','Figure 3e');
hold on
plot(X,BRwt(end,:),'k-','LineWidth',2,'DisplayName','Wild type');
for k = 1:numel(sbpMultipliers)
    plot(X,BRsbpDosage(k,:),sbpStyles{k},'LineWidth',1.5, ...
        'DisplayName',sbpLabels{k});
end
xlabel('Position relative to dorsal midline (\mum)');
ylabel('BR at 60 min (nM)');
title('Figure 3e: SBP misexpression');
legend('Location','best');

% Figure 3f: embryo size variability at 60 minutes.
sizeMultipliers = [1.4 0.6];
sizeLabels = {'40% larger','40% smaller'};
sizeStyles = {'b--','r:'};
diffusionFields = {'DB','DI','DBI','DS','DT'};
BRsize = zeros(numel(sizeMultipliers),numel(X));
for k = 1:numel(sizeMultipliers)
    pSize = parameters;
    % Changing D by 1/s^2 is equivalent to changing grid spacing by s.
    for j = 1:numel(diffusionFields)
        field = diffusionFields{j};
        pSize.(field) = parameters.(field)/sizeMultipliers(k)^2;
    end
    BRvariant = run_Drosophila_feedback_modified(n,[0 60],pSize);
    BRsize(k,:) = BRvariant(end,:);
end

figure('Color','w','Name','Figure 3f');
hold on
plot(X,BRwt(end,:),'k-','LineWidth',2,'DisplayName','Wild type');
for k = 1:numel(sizeMultipliers)
    plot(X,BRsize(k,:),sizeStyles{k},'LineWidth',1.6,'DisplayName',sizeLabels{k});
end
xlabel('Position scaled to wild-type size (\mum)');
ylabel('BR at 60 min (nM)');
title('Figure 3f: Embryo size variability');
legend('Location','best');
end
