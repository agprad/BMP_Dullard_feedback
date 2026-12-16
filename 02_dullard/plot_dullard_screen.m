    function plot_dullard_screen(r)
% Plot half and full profiles from a completed, saved Dullard screen.
% saved = load('output/dullard_screen/screen_NAME.mat','results');
% plot_dullard_screen(saved.results);
assert(isfield(r,'bestIndex') && isstruct(r.bestIndex), ...
    'Load a completed screen with separate bestIndex fields for each genotype.');
scenarioNames = {'WT','sogNull','sogHet'};
figure('Color','w','Name','Drosophila Dullard screen');
layout = tiledlayout(1,3,'TileSpacing','compact');
title(layout,sprintf('Best sample per genotype, WT-peak scaling, %g min',r.options.SampleTime), ...
    'Interpreter','none');
for g = 1:3
    sample = r.bestIndex.(scenarioNames{g});
    nexttile;
    data = r.data{g};
    negativeSide = data.x <= 0;
    plot(data.x(negativeSide),data.y(negativeSide),'k-','LineWidth',1.5);
    hold on;
    plot(r.X/r.fixedParameters.Ltot, ...
        squeeze(r.BR(sample,:,g))*r.scales(sample),'b-','LineWidth',1.5);
    plot(r.X/r.fixedParameters.Ltot, ...
        r.baseline.BR(g,:)*r.baseline.scales,'r--','LineWidth',1.2);
    xlim([-1 0]);
    xlabel('Position / half circumference');
    ylabel('Relative signaling');
    title(sprintf('%s, sample %d',r.genotypes{g},sample));
    legend('Data','Best Dullard sample','Case 4','Location','best');
end

figure('Color','w','Name','Drosophila Dullard screen - full profiles');
layout = tiledlayout(1,3,'TileSpacing','compact');
title(layout,sprintf('Full profiles, WT-peak scaling, %g min',r.options.SampleTime));
for g = 1:3
    sample = r.bestIndex.(scenarioNames{g});
    nexttile;
    data = r.data{g};
    plot(data.x,data.y,'k-','LineWidth',1.5);
    hold on;
    % The solvers already return reflected full-embryo model profiles.
    plot(r.X/r.fixedParameters.Ltot, ...
        squeeze(r.BR(sample,:,g))*r.scales(sample),'b-','LineWidth',1.5);
    plot(r.X/r.fixedParameters.Ltot, ...
        r.baseline.BR(g,:)*r.baseline.scales,'r--','LineWidth',1.2);
    xlim([-1 1]);
    xlabel('Position / half circumference');
    ylabel('Relative signaling');
    title(sprintf('%s, sample %d',r.genotypes{g},sample));
    legend('Data','Best Dullard sample','Case 4','Location','best');
end
end
