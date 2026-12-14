function out=reproduce_fig7(c,prepared)
if nargin<2
    reg=release_regime(c);
    modal=release_modal(c);
    threshold=release_threshold_study(c);
else
    reg=prepared.regime;modal=prepared.modal;threshold=prepared.threshold;
end
diagnostics=release_threshold_report(c,threshold,'fig7');
blue=[0 .447 .698]; red=[.835 .369 0]; gold=[.88 .60 0]; grey=[.38 .38 .38];
f=figure('Visible',c.visible,'Color','w','Units','centimeters','Position',[2 2 17.8 11.1]);
pos=[.075 .192 .384 .692;.554 .625 .165 .26;.812 .625 .17 .26; ...
     .554 .192 .165 .26;.812 .192 .17 .26];
ax=gobjects(1,5);
for j=1:5
    ax(j)=axes(f,'Position',pos(j,:)); hold(ax(j),'on'); release_axis(ax(j));
    tx=-.24;if j==1,tx=-.12;end
    text(ax(j),tx,1.06,char('a'+j-1),'Units','normalized','FontWeight','bold');
end
% Classify by the left fold, collective saddle-node and right fold, in order.
r=reg.boundaries;D=r(:,1);sgrid=logspace(-2,1,361);phase=zeros(numel(D),numel(sgrid));
for j=1:numel(D)
    phase(j,:)=1+(sgrid>=r(j,2));
    if isfinite(r(j,3))
        phase(j,sgrid>=r(j,3))=4;
        if isfinite(r(j,4)),phase(j,sgrid>=r(j,3) & sgrid<r(j,4))=3;end
    end
end
a=ax(1);
surf(a,sgrid,D,zeros(size(phase)),phase,'EdgeColor','none');view(a,2);
colormap(a,[.86 .94 .86;.92 .92 .92;1 .90 .7;.83 .91 .97]);clim(a,[1 4]);
set(a,'XScale','log','YScale','log','XLim',[.01 10],'YLim',[.001 1],'Layer','top','Box','on');
lh=gobjects(1,4);
lh(1)=plot(a,r(:,3),D,'Color',blue,'LineWidth',1.5);
lh(2)=plot(a,r(:,2),D,'Color',gold,'LineWidth',1.1);
plot(a,r(:,4),D,'Color',gold,'LineWidth',1.1);
dm=60/(4-3*20^(1/3)*(.5/2)^(2/3));
lh(3)=plot(a,dm*D,D,'--','Color',red,'LineWidth',1.1);
lh(4)=xline(a,4,'--','Color',grey);
yline(a,.01,':'); xlabel(a,'Coupling \sigma_1'); ylabel(a,'Diffusion D');
[~,ii]=min(abs(D-.01)); full=r(ii,3);
plot(a,dm*.01,.01,'x','Color',red,'MarkerSize',6,'LineWidth',1.6);
plot(a,full,.01,'o','Color',blue,'MarkerFaceColor',blue,'MarkerSize',5);
text(a,dm*.01,.0135,sprintf('%.2f',dm*.01),'HorizontalAlignment','center','FontSize',7);
text(a,full*1.37,.0135,sprintf('%.2f',full),'HorizontalAlignment','center','FontSize',7);
plot(a,[.5 2],[.005 .01],'kp','MarkerFaceColor','k','MarkerSize',6);
text(a,.5,.0037,'Case A','FontSize',7,'HorizontalAlignment','center');
text(a,2.6,.007,'Case B','FontSize',7);
ip=find(isfinite(r(:,3)) & isfinite(r(:,4)) & abs(r(:,3)-r(:,4))<1e-7,1);
if ~isempty(ip)
    plot(a,r(ip,3),D(ip),'o','MarkerFaceColor','w','Color',gold,'MarkerSize',4);
    text(a,3,D(ip)*1.10,'Pinch-off','FontSize',6);
end
text(a,.04,.065,{'I: monostable','two wells'},'FontSize',7,'HorizontalAlignment','center');
text(a,.65,.060,{'II: monostable','one well'},'FontSize',7,'HorizontalAlignment','center');
% A leader ends inside the calculated mixed-well strip, on log axes.
mixed=find(isfinite(r(:,4)) & r(:,4)>r(:,3));
if ~isempty(mixed)
    [~,k]=min(abs(log(D(mixed)/.00175))); j=mixed(k);
    target=sqrt(r(j,3)*r(j,4));
    plot(a,[.94 target],D(j)*[1 1],'-','Color',[.55 .27 0],'LineWidth',.9);
    plot(a,target,D(j),'>','MarkerSize',3.5,'Color',[.55 .27 0], ...
        'MarkerFaceColor',[.55 .27 0],'Tag','MixedRegionPointer');
    text(a,.88,D(j),{'III: bistable','mixed wells'},'FontSize',6.5, ...
        'HorizontalAlignment','right','Color',[.50 .24 0]);
end
text(a,4.7,.00185,{'IV: bistable','one well each'},'FontSize',6,'HorizontalAlignment','center');
lg=legend(a,lh,{'MVFP saddle-node','Conditional-well fold','Gaussian closure','Convexity threshold'}, ...
    'Location','northwest','FontSize',6.5,'Box','off','AutoUpdate','off');
% Unconstrained regression on all preparations. Markers are observations.
lg.ItemTokenSize=[13 7];
off=cellfun(@(z)z.offset,modal.cases);
a0=cellfun(@(z)z.a(1),modal.cases);
a10=cellfun(@(z)interp1(z.t,z.a,10),modal.cases);
fitcoef=[polyfit(off,a0,1);polyfit(off,a10,1)];
xx=linspace(min(off),max(off),101);
a=ax(2);xline(a,0,':');yline(a,0,':');
plot(a,xx*1e4,polyval(fitcoef(1,:),xx)*1e3,'--','Color',grey,'Tag','Fit0');
plot(a,xx*1e4,polyval(fitcoef(2,:),xx)*1e3,'-','Color',blue,'Tag','Fit10');
p0=plot(a,off*1e4,a0*1e3,'s','Color',grey,'MarkerSize',3.5,'MarkerFaceColor','w');
p10=plot(a,off*1e4,a10*1e3,'o','Color',blue,'MarkerSize',3.5,'MarkerFaceColor',blue);
legend(a,[p0 p10],{'t = 0','t = 10'},'Location','southwest','FontSize',6,'Box','off');
xlim(a,[-3.55 3.55]);xlabel(a,'Offset (10^{-4})');ylabel(a,'Projection (10^{-3})');
a=ax(3);growth=gobjects(1,3);cc=[blue;red];
for j=1:numel(modal.cases)
    z=modal.cases{j};ix=z.t>=10 & z.t<=15;side=1+(z.offset>0);
    growth(side)=plot(a,z.t(ix)-10,log(abs(z.a(ix)/interp1(z.t,z.a,10))),'Color',cc(side,:));
end
growth(3)=plot(a,[0 5],modal.spectrum.lambdaReal(1)*[0 5],'k--','LineWidth',1.4);
xlabel(a,'Elapsed time from 10');ylabel(a,'Log growth');xlim(a,[0 5]);
lg=legend(a,growth,{'Lower','Upper','Rate'},'FontSize',5.8,'Location','northwest','Box','off');
lg.ItemTokenSize=[10 6];
a=ax(4); set(a,'YScale','log');styles={'-','-.'};marks={'o','s'};
for j=1:2
    z=threshold(j);
    if isempty(z.law),continue;end
    cal=ismember(z.T,[50 55]); held=ismember(z.T,[60 65 70 75]); other=~(cal|held);
    plot(a,z.T,z.law.deltaPrediction,styles{j},'Color',cc(j,:),'LineWidth',1.2);
    plot(a,z.T,5*z.floor,':','Color',cc(j,:));
    plot(a,z.T(other),z.delta(other),marks{j},'MarkerSize',3.5,'Color',cc(j,:));
    plot(a,z.T(cal),z.delta(cal),'d','MarkerSize',4,'MarkerFaceColor',cc(j,:),'Color',cc(j,:));
    plot(a,z.T(held),z.delta(held),'*','MarkerSize',5,'Color',cc(j,:),'Tag','HeldOutPoints');
end
xlabel(a,'Horizon');ylabel(a,'Threshold offset');
if ~c.light,xlim(a,[37 103]);ylim(a,[1e-6 1.3e-3]);end
% An external key leaves every held-out point visible on both grids.
dh=gobjects(1,5);
dh(1)=plot(a,nan,nan,'-','Color',blue);dh(2)=plot(a,nan,nan,'-.','Color',red);
dh(3)=plot(a,nan,nan,'kd','MarkerFaceColor','k','MarkerSize',3);
dh(4)=plot(a,nan,nan,'k*','MarkerSize',4);dh(5)=plot(a,nan,nan,'k:');
lg=legend(a,dh,{sprintf('N_x %d',c.grids(1)),sprintf('N_x %d',c.grids(2)), ...
    'Calibration','Held out','5x floor'},'FontSize',6.4,'NumColumns',5,'Box','off');
lg.ItemTokenSize=[11 6];lg.Units='normalized';lg.Position=[.375 .025 .585 .044];
p=c.B;rr=release_roots(p,c.solver.xGridN,c.rootFNodes);val=zeros(3,4);
for j=1:3
    en=compute_mvfp_free_energy_trace(rr.x,rr.rho(:,j),0,p);
    val(j,:)=[en.entropy en.localPotential en.interaction en.total];
end
a=ax(5);bars=bar(a,val);palette=[.35 .7 .9;.4 .4 .4;gold;.56 .35 .66];
for j=1:4,set(bars(j),'FaceColor',palette(j,:),'EdgeColor','none');end
set(a,'XTick',1:3,'XTickLabel',{'L','U','R'});ylabel(a,'Free energy');ylim(a,[-.48 .25]);
eg=legend(a,bars,{'Entropy','Local','Interaction','Total'},'FontSize',6,'NumColumns',2,'Box','off');
eg.ItemTokenSize=[9 6];eg.Units='normalized';eg.Position=[.78 .478 .207 .066];
ins=axes(f,'Position',[.899 .223 .068 .077]);b=bar(ins,[val(2,4) val(3,4)],'FaceColor','flat');
b.CData=[blue;red];set(ins,'XTick',[1 2],'XTickLabel',{'U','R'});release_axis(ins);set(ins,'FontSize',5.5);
ylim(ins,[min(val(2:3,4))-.001 max(val(2:3,4))+.001]);
release_export(f,'fig7',c);
out=struct('regime',reg,'modal',modal,'projectionFits',fitcoef,'threshold',threshold, ...
    'diagnostics',diagnostics,'components',val,'figure',f);
end
