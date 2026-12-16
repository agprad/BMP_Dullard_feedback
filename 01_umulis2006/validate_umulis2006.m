function diagnostics = validate_umulis2006()
% Numerical refinement and explicit source-geometry alternatives.
root=fileparts(fileparts(mfilename('fullpath'))); out=fullfile(root,'output','umulis2006');
a=load(fullfile(out,'results.mat')); p=a.results.parameters;
names={'baseline','dorsal_Tld','lateral_Sog_band','dorsal_Tld_lateral_Sog','109_nodes'};
metrics=zeros(5,5);
for k=1:5
    q=p;
    if k==5
        q.x=linspace(0,275,109)'; n=numel(q.x); dx=q.x(2)-q.x(1);
        q.L=spdiags(ones(n,1)*[1 -2 1],-1:1,n,n);
        q.L(1,2)=2; q.L(n,n-1)=2; q.L=q.L/dx^2;
        d=double(q.x<=137.5); q.phiD=1000*d; q.phiW=10000*ones(n,1);
        q.phiT=36*d; q.phiS=400*(1-d);
    end
    if k==2 || k==4, q.Tol=6*double(q.x<=137.5); end
    if k==3 || k==4
        % 220 um cutoff is an illustrative alternative, not a paper value.
        q.phiS=400*double(q.x>137.5 & q.x<=220);
    end
    n=numel(q.x); pattern=kron(sparse(ones(9)),speye(n))+kron(speye(9),spones(q.L));
    opts=odeset('RelTol',1e-8,'AbsTol',1e-10,'JPattern',pattern);
    [~,y]=ode15s(@(t,y)ftns_BMP_2(t,y,q),[0 30 60 1000],zeros(9*n,1),opts);
    br=y(3,4*n+(1:n));
    halfwidth=trapz(q.x,double(br>.5*max(br)));
    metrics(k,:)=[max(y(2,1:n)),max(br),halfwidth, ...
        max(y(4,4*n+(1:n))),max(abs(ftns_BMP_2(1000,y(4,:)',q)))];
    fprintf('%s: B30=%.4g BR60=%.4g half-width=%.4g um\n',names{k},metrics(k,1:3));
end
diagnostics=array2table(metrics,'VariableNames', ...
    {'B_peak_30','BR_peak_60','BR_halfwidth_um_60','BR_peak_1000','residual_1000'}, ...
    'RowNames',names);
writetable(diagnostics,fullfile(out,'diagnostics.csv'),'WriteRowNames',true);
save(fullfile(out,'diagnostics.mat'),'diagnostics');
end
