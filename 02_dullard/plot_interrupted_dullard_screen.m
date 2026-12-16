function selection = plot_interrupted_dullard_screen(r)
% Plot the best saved successful sample per genotype from a checkpoint.
% saved = load('output/dullard_screen/screen_NAME.mat','results');
% selection = plot_interrupted_dullard_screen(saved.results);
% The checkpoint and the supplied results structure are not modified.
assert(isfield(r,'completed') && isfield(r,'success') && isfield(r,'rmse'), ...
    'Pass the results structure loaded from a Dullard screen checkpoint.');
assert(size(r.rmse,2) == 3 && size(r.rmse,3) == 1, ...
    'Expected separate WT-peak RMSE columns for WT, sog-/-, and sog-/+.');

savedSuccess = r.completed(:) & r.success(:);
assert(any(savedSuccess), 'This checkpoint contains no completed successful samples to plot.');
scenarioNames = {'WT','sogNull','sogHet'};
selection.completed = nnz(r.completed);
selection.successful = nnz(savedSuccess);
selection.total = size(r.rmse,1);
bestSamples = zeros(3,1);
bestScores = zeros(3,1);
for g = 1:3
    eligible = find(savedSuccess & isfinite(r.rmse(:,g)));
    assert(~isempty(eligible), 'No finite saved scores for genotype %s.',r.genotypes{g});
    [score,position] = min(r.rmse(eligible,g));
    name = scenarioNames{g};
    selection.bestIndex.(name) = eligible(position);
    selection.rmse.(name) = score;
    bestSamples(g) = eligible(position);
    bestScores(g) = score;
    fprintf('%s: best saved sample %d, RMSE = %.6g\n', ...
        r.genotypes{g},eligible(position),score);
end
selection.parameters = array2table(r.design.values(bestSamples,:), ...
    'VariableNames',r.design.names);
selection.parameters = addvars(selection.parameters,string(r.genotypes(:)), ...
    bestSamples,bestScores,'Before',1, ...
    'NewVariableNames',{'Genotype','SampleIndex','RMSE'});
disp(selection.parameters);
fprintf('Checkpoint: %d/%d attempts saved, %d successful.\n', ...
    selection.completed,selection.total,selection.successful);

% Supply the derived indices only to a local copy for the existing renderer.
% This reuses the full-data and half-data comparison plots without simulation.
plotResults = r;
plotResults.bestIndex = selection.bestIndex;
plot_dullard_screen(plotResults);
end
