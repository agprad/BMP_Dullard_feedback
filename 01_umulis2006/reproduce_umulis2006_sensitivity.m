function sensitivity = reproduce_umulis2006_sensitivity()
% Fig. 4b-f computational sensitivity panels. Run main driver first.
root=fileparts(fileparts(mfilename('fullpath'))); out=fullfile(root,'output','umulis2006');
a=load(fullfile(out,'results.mat'),'results'); p=a.results.parameters;
N=numel(p.x); pattern=kron(sparse(ones(9)),speye(N))+kron(speye(9),spones(p.L));
opts=odeset('RelTol',1e-7,'AbsTol',1e-9,'JPattern',pattern);
threshold=.5*max(a.results.WT.BR(a.results.WT.t==60,:));
fields={'Rtot','k5','k_5','k4','size'};
values={logspace(log10(16),log10(1.6e5),27),logspace(-2,1,25), ...
    logspace(-2,1,25),logspace(-2,1,25),linspace(.25,1.75,25)};
f=figure('Visible','off','Color','w','Position',[100 100 1100 850]);
tiledlayout(3,2,'TileSpacing','compact');
for panel=1:5
    field=fields{panel}; vals=values{panel}; widths=zeros(numel(vals),2);
    residual=zeros(size(vals));
    for j=1:numel(vals)
        fprintf('Figure 4: %s %d/%d\n',field,j,numel(vals)); q=p;
        if strcmp(field,'size'), q.L=p.L/vals(j)^2;
        else, q.(field)=vals(j); end
        [~,y]=ode15s(@(t,y)ftns_BMP_2(t,y,q),[0 60 1000],zeros(9*N,1),opts);
        br=y(2:3,4*N+(1:N));
        for k=1:2
            % Count contiguous cells from DM; penalize secondary peaks.
            v=br(k,:); mask=v>threshold;
            split=any(diff(v(2:end-1))>1e-3 & v(2:end-2)>threshold);
            if ~split && mask(1)
                first=find(~mask,1); if isempty(first), first=N+1; end
                widths(j,k)=first-1;
            end
        end
        residual(j)=max(abs(ftns_BMP_2(1000,y(end,:)',q)));
    end
    sensitivity.(field)=struct('values',vals,'widths',widths, ...
        'residualAt1000',residual);
    nexttile; hold on
    if strcmp(field,'size')
        plot(vals,widths(:,1),'bo',vals,widths(:,2),'r.');
    else
        set(gca,'XScale','log');
        plot(vals,widths(:,1),'bo',vals,widths(:,2),'r.');
    end
    xlabel(field,'Interpreter','none'); ylabel('Cells above WT half-maximum');
    ylim([0 28]); title(sprintf('Figure 4%c',char('b'+panel-1)));
    legend('60 min','1000 min','Location','best');
end
save(fullfile(out,'sensitivity.mat'),'sensitivity','threshold');
exportgraphics(f,fullfile(out,'figure4.png'),'Resolution',160);
savefig(f,fullfile(out,'figure4.fig')); close(f);
end
