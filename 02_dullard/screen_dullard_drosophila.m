function results = screen_dullard_drosophila(options)
% LHS screen of Dullard parameters against WT, sog-/-, and sog-/+ data.
% Run a small screen first, then increase NumSamples.
% r = screen_dullard_drosophila(NumSamples=10, Seed=1);
% Both solvers use peak-normalized Dpp/Sog profiles by default. For the original
% steps, call screen_dullard_drosophila(UseMeasuredProfiles=false).
% All other parameters come from case4_parameters and remain fixed, except
% phi_S is multiplied by 1, 0, or 0.5 for the three genotypes.
% Scores compare BR (the signaling proxy) with relative pMad profiles.
% One WT-peak divisor preserves relative genotype amplitudes.
% Each genotype has its own score, ranking, and best sample.
arguments
    options.NumSamples (1,1) double {mustBeInteger,mustBePositive} = 1000
    options.Seed (1,1) double {mustBeInteger,mustBeNonnegative} = 1
    options.Bounds (3,2) double {mustBeFinite,mustBePositive} = ...
        [0.1 1000; 0.0001 100; 0.0001 100]
    options.N (1,1) double {mustBeInteger,mustBePositive} = 55
    options.SampleTime (1,1) double {mustBeFinite,mustBePositive} = 60
    options.UseMeasuredProfiles (1,1) logical = true
    options.DataDirectory (1,1) string = ""
    options.OutputDirectory (1,1) string = ""
    options.CheckpointEvery (1,1) double {mustBeInteger,mustBePositive} = 10
    options.MakePlot (1,1) logical  = true
end
assert(options.N >= 2, 'N must be at least 2.');
stageDir = fileparts(mfilename('fullpath'));
addpath(fileparts(stageDir));
root = setup_bmp();
if strlength(options.DataDirectory) == 0
    options.DataDirectory = fullfile(stageDir,'data');
end
if strlength(options.OutputDirectory) == 0
    options.OutputDirectory = fullfile(root,'output','dullard_screen');
end
if ~isfolder(options.OutputDirectory)
    mkdir(options.OutputDirectory);
end
outputFile = fullfile(options.OutputDirectory, ...
    "screen_" + string(datetime('now','Format','yyyyMMdd_HHmmss_SSS')) + ".mat");
results.options = options;
results.design = parameter_gen_dullard(options.NumSamples,options.Bounds,options.Seed);
results.fixedParameters = case4_parameters();
results.fixedParameters.useMeasuredProfiles = options.UseMeasuredProfiles;
if options.UseMeasuredProfiles
    % Cache the peak-normalized profiles before genotype-specific dosage.
    results.fixedParameters.sourceProfiles = measured_dpp_sog_profiles(options.N);
end
results.genotypes = {'WT','sog-/-','sog-/+'};
results.sogMultipliers = [1 0 0.5];
results.scoreMode = 'wt_peak';
results.outputFile = outputFile;
results.solverFile = which('run_Drosophila_feedback_Dullard');
results.solverSource = fileread(results.solverFile);
results.sourceModel = fileread(which('feedback_sources'));
results.normalizationNote = ...
    'One scale shared across genotypes; experimental data retained in supplied relative units.';

% MOO uses 36 points on [-1,0], with the dorsal midline at zero.
% Exclude positions outside each measured data domain instead of extrapolating.
results.fitX = linspace(-1,0,36);
files = {'WTData.mat','SogHomoData.mat','SogHeterData.mat'};
results.data = cell(1,3); % preserves the original datasets
results.target = nan(3,36); % stores the interpolated experimental intensities.
results.weights = ones(3,36); % initially gives every position a weight of 1.
for g = 1:3
    loaded = load(fullfile(options.DataDirectory,files{g}),'data');
    data = loaded.data;
    assert(all(isfinite(data.x(:))) && all(isfinite(data.y(:))), ...
        'Experimental coordinates and intensities must be finite.');
    results.data{g} = data;
    results.target(g,:) = interp1(data.x,data.y,results.fitX,'pchip',NaN); % interpolate onto target grid
end

% Reproduce the MOO sog-/- weighting; retain unweighted RMSE separately.
results.weights(2,results.fitX > -0.6 & results.fitX < -0.45) = 0.1; % Not sure why reduced weights between -0.6 and -0.45 Only the sog−/− dataset receives this adjustment.
results.validData = isfinite(results.target);
assert(all(sum(results.validData,2) >= 2), 'Insufficient data coverage.');

% Case 4 is evaluated against the same data as a fixed reference.
[baseBR,baseBMP,X] = simulate_genotypes(@run_Drosophila_feedback_modified, ...
    results.fixedParameters,options.N,options.SampleTime,results.sogMultipliers);
results.X = X;
results.baseline.BR = baseBR;
results.baseline.BMP = baseBMP;
[results.baseline.scales,results.baseline.rmse,results.baseline.unweightedRMSE] = ...
    score_profiles(baseBR,results);

count = options.NumSamples;
results.BR = nan(count,2*options.N,3);
results.BMP = nan(count,2*options.N,3);
results.scales = nan(count,1);
results.rmse = inf(count,3);
results.unweightedRMSE = inf(count,3);
results.completed = false(count,1);
results.success = false(count,1);
results.errors = strings(count,1);
results.seconds = nan(count,1);
write_checkpoint(results);

for sample = 1:count
    started = tic;
    p = results.fixedParameters;
    for j = 1:3
        p.(results.design.names{j}) = results.design.values(sample,j);
    end
    try
        [BR,BMP] = simulate_genotypes(@run_Drosophila_feedback_Dullard, ...
            p,options.N,options.SampleTime,results.sogMultipliers); 
        [scales,rmse,unweighted] = score_profiles(BR,results);
        results.BR(sample,:,:) = permute(BR,[3 2 1]);%3 genotypes × 110 positions originally changed to 1 sample × 110 positions × 3 genotypes
        results.BMP(sample,:,:) = permute(BMP,[3 2 1]);
        results.scales(sample,:) = scales;
        results.rmse(sample,:) = rmse.';
        results.unweightedRMSE(sample,:) = unweighted.';
        results.success(sample) = true;
    catch exception
        results.errors(sample) = string(exception.identifier) + " " + string(exception.message);
        warning('DullardScreen:SampleFailed','Sample %d failed: %s',sample,exception.message);
    end
    results.seconds(sample) = toc(started);
    results.completed(sample) = true;
    fprintf('Sample %d/%d, success=%d, %.1f seconds\n', ...
        sample,count,results.success(sample),results.seconds(sample));
    if mod(sample,options.CheckpointEvery) == 0 || sample == count
        write_checkpoint(results);
    end
end

% Preserve separate objectives and rankings for each genotype.
results.summary = array2table(results.design.values,'VariableNames',results.design.names);
results.summary.Dmax = results.design.values(:,1)./results.design.values(:,3);
results.summary.alpha = results.design.values(:,2).*results.summary.Dmax;
results.summary.RMSE_WT = results.rmse(:,1);
results.summary.RMSE_sogNull = results.rmse(:,2);
results.summary.RMSE_sogHet = results.rmse(:,3);
results.summary.success = results.success;
scenarioNames = {'WT','sogNull','sogHet'};
for g = 1:3
    name = scenarioNames{g};
    [~,results.ranking.(name)] = sort(results.rmse(:,g));
    results.bestIndex.(name) = [];
    if any(results.success)
        sample = results.ranking.(name)(1);
        results.bestIndex.(name) = sample;
        fprintf('%s best sample %d, RMSE = %.6g\n', ...
            results.genotypes{g},sample,results.rmse(sample,g));
    end
end
write_checkpoint(results);
fprintf('Saved screen to %s\n',outputFile);
if options.MakePlot && any(results.success)
    plot_dullard_screen(results);
end
end

function [profiles,bmp,X] = simulate_genotypes(solver,p,n,time,multipliers)
profiles = zeros(3,2*n);
bmp = zeros(3,2*n);
for g = 1:3
    genotypeParameters = p;
    genotypeParameters.phi_S = p.phi_S*multipliers(g);
    [BR,~,~,B,X,T] = solver(n,[0 time/2 time],genotypeParameters);
    assert(abs(T(end)-time) < 1e-8, 'Solver stopped before the comparison time.');
    assert(all(isfinite(BR(:))) && all(isfinite(B(:))), 'Nonfinite solver output.');
    assert(min(BR(:)) >= -1e-7 && min(B(:)) >= -1e-7, 'Negative solver concentrations.');
    assert(max(BR(:)) <= p.Rtot+1e-6, 'BR exceeds total receptor concentration.');
    profiles(g,:) = BR(end,:);
    bmp(g,:) = B(end,:);
end
end

function [scales,rmse,unweighted] = score_profiles(profiles,r)
% Constant endpoint extension uses the model's reflecting boundary condition.
x = [-r.fixedParameters.Ltot r.X r.fixedParameters.Ltot]/r.fixedParameters.Ltot;
prediction = zeros(3,numel(r.fitX));
for g = 1:3
    values = [profiles(g,1) profiles(g,:) profiles(g,end)]; % profiles(g,1) is the first concentration.
                                                            %profiles(g,:) is the entire profile.
                                                            % profiles(g,end) is the last concentration.
    prediction(g,:) = interp1(x,values,r.fitX,'pchip');
end

wtPeak = max(profiles(1,:));
assert(wtPeak > 0 && isfinite(wtPeak), 'WT peak must be positive.');
scales = 1/wtPeak;
rmse = zeros(3,1);
unweighted = zeros(3,1);
for g = 1:3
    valid = r.validData(g,:);
    residual = scales*prediction(g,valid)-r.target(g,valid);
    rmse(g) = sqrt(mean(r.weights(g,valid).*residual.^2));
    unweighted(g) = sqrt(mean(residual.^2));
end
assert(all(isfinite(rmse(:))), 'Nonfinite profile scores.');
end

function write_checkpoint(results)
% Replace the checkpoint only after the new MAT file has been fully written.
temporaryFile = results.outputFile + ".tmp.mat";
save(temporaryFile,'results','-v7.3');
movefile(temporaryFile,results.outputFile,'f');
end

