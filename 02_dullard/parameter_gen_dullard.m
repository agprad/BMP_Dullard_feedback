function design = parameter_gen_dullard(numSamples, bounds, seed)
% Latin hypercube in log10 space using Statistics and Machine Learning Toolbox.
% Columns are phi_Dd (nM/min), delta0 (nM^-1 min^-1), decDd (min^-1).

%The arguments block checks that the sample count is a positive integer and the bounds are finite and positive.
arguments
    numSamples (1,1) double {mustBeInteger,mustBePositive} = 1000
    bounds (3,2) double {mustBeFinite,mustBePositive} = ...
        [0.1 1000; 0.0001 100; 0.0001 100]
    seed (1,1) double {mustBeInteger,mustBeNonnegative} = 1
end
%assert checks that each upper bound is at least its lower bound
assert(all(bounds(:,2) >= bounds(:,1)), 'Each upper bound must exceed its lower bound.');

% Restore the caller's random state after generating a reproducible design.
previousState = rng;
restoreState = onCleanup(@() rng(previousState));
rng(seed,'twister');
unitSamples = lhsdesign(numSamples,3,'Criterion','correlation');
logBounds = log10(bounds);
design.names = {'phi_Dd','delta0','decDd'};
design.units = {'nM/min','nM^-1 min^-1','min^-1'};
design.bounds = bounds;
design.seed = seed;
design.method = 'lhsdesign';
design.criterion = 'correlation';
design.unitSamples = unitSamples;
design.values = 10.^(logBounds(:,1).' + unitSamples.*diff(logBounds,1,2).');
end
