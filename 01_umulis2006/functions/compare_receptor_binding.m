function comparison = compare_receptor_binding(n,tRange,parameters)
%COMPARE_RECEPTOR_BINDING Compare Case 1 dimensional and scaled solvers.
% After setting parameters in your run script:
%   comparison = compare_receptor_binding(n,tRange,parameters);
% Both solutions are compared in physical units at identical output times.
% A two-value tRange is expanded to 101 output times for plotting.
% No wall-clock timings are used: the comparison checks solution agreement.
if numel(tRange)==2
    tRange = linspace(tRange(1),tRange(2),101);
end

[d.BR,d.S,d.BI,d.B,d.X,d.T] = ...
    run_Drosophila_receptor_binding_dimensional(n,tRange,parameters);
[u.BR,u.S,u.BI,u.B,u.X,u.T] = ...
    run_Drosophila_receptor_binding(n,tRange,parameters);
assert(isequal(d.X,u.X),'Spatial grids differ.');
assert(isequal(size(d.T),size(u.T)) && ...
    max(abs(d.T-u.T)) <= 1e-10*max(1,max(abs(d.T))), ...
    'Output times differ.');

species = {'B';'BR';'BI';'S'};
maxAbsoluteError = zeros(4,1);
relativePeakError = zeros(4,1);
for k = 1:4
    name = species{k};
    delta = abs(u.(name)-d.(name));
    maxAbsoluteError(k) = max(delta(:));
    peak = max(abs(d.(name)),[],'all');
    if peak==0
        relativePeakError(k) = 0;
        if maxAbsoluteError(k)>0, relativePeakError(k)=Inf; end
    else
        relativePeakError(k) = maxAbsoluteError(k)/peak;
    end
end
comparison.errors = table(species,maxAbsoluteError,relativePeakError, ...
    'VariableNames',{'Species','MaxAbsoluteError_nM','ErrorDividedByPeak'});
comparison.dimensional = d;
comparison.dimensionlessSolver = u;
comparison.parameters = parameters;
disp(comparison.errors);

% Separate solver figures, with matching time colors and axis limits.
rows = unique(round(linspace(2,numel(d.T),min(5,numel(d.T)-1))));
colors = lines(numel(rows));
solutions = {d,u};
titles = {'Dimensional solver','Dimensionless solver (converted to physical units)'};
comparison.figures = gobjects(1,2);
for j = 1:2
    solution = solutions{j};
    comparison.figures(j) = figure('Color','w','Position',[100 100 1100 450], ...
        'Name',titles{j});
    layout = tiledlayout(1,2);
    title(layout,titles{j});
    for name = {'B','BR'}
        nexttile; hold on
        for k = 1:numel(rows)
            row = rows(k);
            plot(solution.X,solution.(name{1})(row,:), ...
                'Color',colors(k,:),'LineWidth',1.5, ...
                'DisplayName',sprintf('%g min',solution.T(row)));
        end
        xlabel('Position from dorsal midline (\mum)');
        ylabel([name{1} ' (nM)']);
        title(name{1});
        xlim([d.X(1) d.X(end)]);
        peak = max([d.(name{1})(rows,:) u.(name{1})(rows,:)],[],'all');
        if peak>0, ylim([0 1.05*peak]); end
        legend('Location','eastoutside','FontSize',8);
    end
end
end
