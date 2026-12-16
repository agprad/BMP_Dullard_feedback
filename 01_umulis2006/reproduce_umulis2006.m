function results = reproduce_umulis2006()
% Reproduce computational main-paper panels; see reproduction_notes.md.
% Run: results = reproduce_umulis2006;
% Outputs: output/umulis2006/*.png, *.fig and results.mat.
root=fileparts(fileparts(mfilename('fullpath')));
out=fullfile(root,'output','umulis2006');
if ~exist(out,'dir'), mkdir(out); end
p=ftns_BMP_2(); N=numel(p.x);
% Explicit geometric assumption: dorsal half produces Dpp/Tsg; adjacent
% ventral half produces Sog. Scw is ubiquitous. No rate fitting is used.
dorsal=double(p.x<=137.5);
p.phiD=1000*dorsal; p.phiW=10000*ones(N,1);
p.phiT=36*dorsal; p.phiS=400*(1-dorsal);
% Sparse Jacobian pattern: reactions local, diffusion nearest-neighbor.
pattern=kron(sparse(ones(9)),speye(N))+kron(speye(9),spones(p.L));
opts=odeset('RelTol',1e-7,'AbsTol',1e-9,'JPattern',pattern);
times=unique([0:0.5:120 150:10:1000]);
fprintf('WT simulation\n');
base=simulate(p,times,opts,[]);
results.parameters=p; results.WT=base;
results.assumption='Dpp/Tsg: x<=137.5 um; Sog: x>137.5 um; Scw everywhere';
fprintf('WT BMP peak at 30 min: %.4g nM; BR at 60 min: %.4g nM\n', ...
    max(base.B(base.t==30,:)),max(base.BR(base.t==60,:)));

% Fig. 1e: equilibrium curve including unstable branch, parameterized by
% BR rather than by B, so folds are retained without time integration.
curve=equilibrium_curve(p);
results.equilibrium=curve;
f=figure('Visible','off','Color','w','Position',[100 100 650 480]);
plot(curve.B,curve.BR,'k-','LineWidth',1.5); hold on
b=linspace(0,5,400);
plot(b,p.Rtot*p.k5*b./(p.k5*b+p.k_5+p.deltaE),'r--');
xlim([0 5]); ylim([0 45]); xlabel('Extracellular BMP (nM)');
ylabel('BMP-receptor BR (nM)'); title('Figure 1e: local equilibrium');
legend('Positive feedback (all branches)','Without SBP','Location','northwest');
saveplot(f,out,'figure1e');

f=figure('Visible','off','Color','w','Position',[100 100 1100 800]);
tl=tiledlayout(2,2,'TileSpacing','compact');
nexttile; transient(base,p,1); title('2a: extracellular BMP');
nexttile; transient(base,p,5); title('2b: signaling receptor');
nexttile([1 2]); hold on
plot(curve.B,curve.BR,'k-','LineWidth',1.2);
for j=1:11
    sel=base.t<=120; plot(base.B(sel,j),base.BR(sel,j),'b-');
end
for ti=[15 30 35 40 45 60 120]
    k=find(base.t==ti); plot(base.B(k,:),base.BR(k,:),'r-');
end
xlabel('Extracellular BMP (nM)'); ylabel('BR (nM)');
xlim([0 6]); ylim([0 45]); title('2c: local trajectories and instantaneous spatial profiles');
title(tl,'Figure 2 reconstruction - assumed secretion boundaries');
saveplot(f,out,'figure2');

% Figure 3: dosage/mutant experiments, always measured at 60 min.
f=figure('Visible','off','Color','w','Position',[100 100 1150 950]);
tl=tiledlayout(3,2,'TileSpacing','compact');
fields={{'phiS','phiT','Tol'},{'phiS','phiT','Tol','phiW'}, ...
    {'phiD','phiD','phiW'},{'Rtot','Rtot','Rtot'}, ...
    {'Lambda','Lambda','Lambda'},{'size','size'}};
factors={[0 0 0],[.5 .5 .5 .5],[.5 2 2],[.5 2 10],[.5 2 0],[1.4 .6]};
labels={{'sog null','tsg null','tld null'}, ...
    {'sog +/-','tsg +/-','tld +/-','scw +/-'}, ...
    {'dpp +/-','2x dpp','2x scw'},{'0.5x R','2x R','10x R'}, ...
    {'0.5x SBP production','2x SBP production','SBP null'}, ...
    {'40% larger','40% smaller'}};
titles={'3a: homozygous','3b: heterozygous','3c: BMP dosage', ...
    '3d: receptor dosage','3e: SBP dosage','3f: embryo size'};
for panel=1:6
    nexttile; hold on; plotprofile(p,base.BR(base.t==60,:),'WT');
    for j=1:numel(factors{panel})
        q=p; field=fields{panel}{j}; fac=factors{panel}(j);
        if strcmp(field,'size')
            q.L=p.L/fac^2; % plot normalized spatial position as paper Fig 3f
        else
            q.(field)=q.(field)*fac;
        end
        fprintf('%s: %s\n',titles{panel},labels{panel}{j});
        run=simulate(q,[0 60],opts,[]);
        plotprofile(p,run.BR(end,:),labels{panel}{j});
        results.mutants{panel,j}=run;
    end
    title(titles{panel}); xlabel('Position (um, WT-normalized)');
    ylabel('BR at 60 min (nM)'); legend('Location','northeast','FontSize',8);
end
title(tl,'Figure 3 reconstruction (constant-SBP panel omitted: rate unspecified)');
saveplot(f,out,'figure3');

% Figure 5: impose 2% BMP INPUT after 35 min (main Discussion says 35;
% caption says same initial 30 min). Scale both monomer sources to make
% the harmonic-mean heterodimer input exactly 2%, without changing shape.
first=simulate(p,0:.5:35,opts,[]);
q=p; q.phiD=.02*p.phiD; q.phiW=.02*p.phiW;
second=simulate(q,[35:.5:120 150:10:1000],opts,first.Y(end,:)');
low=second; low.t=[first.t;second.t(2:end)];
low.Y=[first.Y;second.Y(2:end,:)];
low.B=low.Y(:,1:N); low.BR=low.Y(:,4*N+(1:N));
results.lowExposure=low;
f=figure('Visible','off','Color','w','Position',[100 100 1100 800]);
tl=tiledlayout(2,2,'TileSpacing','compact');
nexttile; transient(base,p,1,[15 30 45 1000]); title('5a: sufficient exposure, BMP');
nexttile; transient(low,p,1,[15 30 45 1000]); title('5c: reduced input after 35 min, BMP');
nexttile; transient(base,p,5,[15 30 45 1000]); title('5b: sufficient exposure, BR');
nexttile; transient(low,p,5,[15 30 45 1000]); title('5d: reduced exposure, BR');
title(tl,'Figure 5 reconstruction'); saveplot(f,out,'figure5');

results.steadyResidual=max(abs(ftns_BMP_2(1000,base.Y(end,:)',p)));
save(fullfile(out,'results.mat'),'results');
fprintf('Saved %s\nWT residual at 1000 min: %.3g nM/min\n',out,results.steadyResidual);
end

function run=simulate(p,times,opts,y0)
N=numel(p.x); if isempty(y0), y0=zeros(9*N,1); end
[run.t,run.Y]=ode15s(@(t,y)ftns_BMP_2(t,y,p),times,y0,opts);
run.B=run.Y(:,1:N); run.BR=run.Y(:,4*N+(1:N));
assert(all(isfinite(run.Y(:))) && min(run.Y(:))>-1e-6,'Invalid concentrations');
assert(max(max(run.Y(:,3*N+(1:N))+run.BR))<=p.Rtot+1e-5,'Receptor conservation failed');
end

function transient(run,p,species,times)
if nargin<4, times=[5 15 30 45 60 1000]; end
N=numel(p.x); hold on
for ti=times
    [~,k]=min(abs(run.t-ti));
    plotprofile(p,run.Y(k,(species-1)*N+(1:N)),sprintf('%g min',ti));
end
xlabel('Position (um)'); ylabel('Concentration (nM)'); legend('Location','northeast');
end

function plotprofile(p,v,label)
plot([-flipud(p.x(2:end));p.x],[fliplr(v(2:end)) v], ...
    'LineWidth',1.25,'DisplayName',label); xlim([-275 275]);
end

function saveplot(f,out,name)
exportgraphics(f,fullfile(out,[name '.png']),'Resolution',160);
savefig(f,fullfile(out,[name '.fig'])); close(f);
end

function curve=equilibrium_curve(p)
% At equilibrium Ctot = Lambda/deltaE * Hill(BR).
% Parameterize by BR=v. From BR balance:
% C = a0 + a1*BCR; BC = Ctot-C-BCR. BCR balance becomes a
% quadratic in BCR for each trial B. Instead solve the two remaining
% balances for B and BCR using base-MATLAB fminsearch in log variables.
% See separate scalar reduction below, which avoids optimization toolbox.
vs=linspace(.001,70,1600); bs=nan(size(vs));
for i=1:numel(vs)
    v=vs(i); total=p.Lambda/p.deltaE*v^p.nu/(p.Kh^p.nu+v^p.nu);
    % Given BCR=w, BR balance determines B once C is eliminated using
    % BC steady-state: BC=(k4*B*C+k_6*w)/(k_4+k6*R+deltaE).
    % Use nested scalar roots for C partition then BR balance.
    fun=@(b) br_balance(b,v,total,p);
    if fun(0)*fun(100)<0, bs(i)=fzero(fun,[0 100]); end
end
curve.B=bs; curve.BR=vs;
end

function residual=br_balance(b,v,total,p)
% For fixed B and BR, C/BC/BCR are a linear steady-state network
% once R=Rtot-BR-BCR is specified. Solve BCR self-consistently.
maxw=min(total,p.Rtot-v);
g=@(w) partition(b,v,total,w,p);
if maxw<=0, residual=NaN; return; end
w=fzero(@(w) g(w)-w,[0 maxw]);
R=p.Rtot-v-w;
a=p.k_4+p.k6*R+p.deltaE;
% BC = (k4*b*C + k_6*w)/a and C+BC+w=total.
C=(total-w-p.k_6*w/a)/(1+p.k4*b/a);
residual=p.k5*b*R-(p.k_5+p.deltaE)*v-p.k7*v*C+p.k_7*w;
end

function wnew=partition(b,v,total,w,p)
R=p.Rtot-v-w;
% Stationary distribution of the three SBP-containing states, normalized
% to total; degradation is replenished into free C at steady state.
A=[p.k4*b, -(p.k_4+p.k6*R+p.deltaE), p.k_6; ...
   p.k7*v, p.k6*R, -(p.k_6+p.k_7+p.deltaE); 1 1 1];
u=A\[0;0;total]; wnew=u(3);
end
