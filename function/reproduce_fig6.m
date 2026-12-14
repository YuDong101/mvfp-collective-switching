function out=reproduce_fig6(c)
% The energy scan, fitted basin, and residence trajectories have different grids.
s=c.solver; s.fluxScheme='upwind';
if ~c.light, s.xGridN=1001; s.odeRelTol=1e-4; s.odeAbsTol=1e-8; end
refs=release_roots(c.B,s.xGridN,c.rootFNodes);
iu=find(~refs.stable,1); assert(~isempty(iu));
ba=release_basin(c.B,s,c);
local=c;
local.basinBracket=c.energyBasinBracket;
local.basinWidth=c.energyBasinWidth;
bf=release_basin(c.B,c.solver,local);
local.referencePb=bf.midpoint;
PP=c.basinP0;
if ~c.light, PP=unique([PP bf.bracket]); end
tr=cell(size(PP)); GG=tr; minimum=nan(size(PP)); duration=minimum;
times=0:.5:c.T;
for j=1:numel(PP)
    o=release_trace(c.B,PP(j),s,times);
    tr{j}=o;
    GG{j}=compute_mvfp_free_energy_trace(o.x,o.rho,times,c.B);
    d=trapz(o.x,abs(o.rho-refs.rho(:,iu)),1);
    minimum(j)=min(d);
    duration(j)=trapz(times,double(d<=.1));
end
% Resolve the decay-rate comparison separately, without changing the scan cadence.
if c.light
    ix=2; o=tr{ix}; a=GG{ix};
else
    fine=unique([0:.1:c.T 0:.005:8 35:.005:46]);
    o=release_trace(c.B,.071,s,fine);
    a=compute_mvfp_free_energy_trace(o.x,o.rho,fine,c.B);
end
modal=release_modal(local);
[f,ax]=release_canvas(3,3,c);
for k=7:9,delete(findall(ax(k),'Type','text','String',char('a'+k-1)));end
blue=[0 .447 .698]; red=[.835 .369 0]; purple=[.56 .35 .66]; green=[0 .62 .451];
colors=[purple;green;blue]; styles={':','--','-.'};
rep=[0 .071 .1]; if c.light,rep(2)=.07;end
for i=1:3
    j=find(abs(PP-rep(i))<1e-12,1);
    z=tr{j}; energy=GG{j};
    plot(ax(1),times,energy.totalChange,styles{i},'Color',colors(i,:),'LineWidth',1.1, ...
        'DisplayName',sprintf('P_0 = %.3g',PP(j)));
    for k=[4 7]
        plot(ax(k),z.F,energy.total,styles{i},'LineWidth',1.1,'Color',colors(i,:));
        plot(ax(k),z.F(1),energy.total(1),'o','Color',colors(i,:),'MarkerSize',3,'MarkerFaceColor','w');
        plot(ax(k),z.F(end),energy.total(end),'o','Color',colors(i,:),'MarkerSize',3,'MarkerFaceColor',colors(i,:));
    end
end
lg=legend(ax(1),'Location','east','FontSize',6,'Box','off');
curves=[a.totalChange;a.entropy-a.entropy(1);a.localPotential-a.localPotential(1);a.interaction-a.interaction(1)];
ch=plot(ax(2),o.t,curves','LineWidth',1.1);
set(ch(1),'Color','k');set(ch(2),'Color',red,'LineStyle','--');
set(ch(3),'Color',[.85 .59 0],'LineStyle','-.');set(ch(4),'Color',purple,'LineStyle',':');
lg.ItemTokenSize=[10 7];
lg=legend(ax(2),ch,{'Total','Entropy','Local','Interaction'},'FontSize',6,'Location','east','Box','off');
lg.ItemTokenSize=[10 7];
text(ax(2),.04,.14,sprintf('P_0 = %.3g',o.P0),'Units','normalized','FontSize',6);
mask=a.minusDGdt>0 & a.rhsFreeEnergyDecay>0;
semilogy(ax(3),o.t(mask),a.minusDGdt(mask),'k',o.t(mask),a.rhsFreeEnergyDecay(mask),'--','LineWidth',1.1);
set(ax(3),'YScale','log');
if ~c.light
    xlim(ax(3),[39 43]); ylim(ax(3),[4e-4 2]);
    ylim(ax(1),[-.46 .03]); ylim(ax(2),[-.46 .05]);
end
legend(ax(3),{'Time diff.','RHS rate'},'Location','northwest','FontSize',6,'Box','off');
refColors=[blue;purple;red]; refNames={'Stable left','Unstable','Stable right'};
refStyles={'--',':','--'}; h=gobjects(1,3);
for j=1:numel(refs.F)
    fr=compute_mvfp_free_energy_trace(refs.x,refs.rho(:,j),0,c.B);
    mk='d'; face=refColors(j,:);
    if ~refs.stable(j),mk='x';face='none';end
    for k=[7 4]
        h(j)=plot(ax(k),refs.F(j),fr.total,mk,'Color',refColors(j,:), ...
            'MarkerFaceColor',face,'MarkerSize',5,'LineWidth',1);
    end
end
legend(ax(4),h,refNames,'FontSize',6,'Location','southeast','Box','off');
xlim(ax(7),[-.2 .4]);ylim(ax(7),[.026 .037]);
if ~c.light,xlim(ax(4),[-1.6 .4]);ylim(ax(4),[-.44 .06]);end
finalF=cellfun(@(q)q.F(end),tr);
bandColors=[.42 .42 .42;green]; guides={'-.',':'};
for k=[5 8]
    bands=[ba.bracket;bf.bracket];
    for i=1:2
        b=bands(i,:);
        patch(ax(k),b([1 2 2 1]),[-1.6 -1.6 .4 .4],bandColors(i,:), ...
            'FaceAlpha',.23,'EdgeColor','none','HandleVisibility','off');
        linesB(i)=xline(ax(k),mean(b),guides{i},'Color',bandColors(i,:),'LineWidth',1.1);
    end
    for j=1:numel(refs.F)
        yline(ax(k),refs.F(j),refStyles{j},'Color',refColors(j,:),'HandleVisibility','off');
    end
    plot(ax(k),PP,finalF,'k.-','MarkerSize',9,'HandleVisibility','off');
    ylim(ax(k),[-1.65 .35]); xlim(ax(k),[-.002 .102]);
    if k==5,lg=legend(ax(k),linesB,{'Upwind','Fitted flux'},'Location','west','FontSize',6,'Box','off');lg.ItemTokenSize=[11 7];end
end
xlim(ax(8),[.07015 .07155]);xticks(ax(8),[.0703 .0713]);
yyaxis(ax(6),'left'); plot(ax(6),PP,minimum,'o-','MarkerSize',3,'Color',blue,'MarkerFaceColor',blue);
ylabel(ax(6),'Minimum distance');
yyaxis(ax(6),'right'); plot(ax(6),PP,duration,'s--','MarkerSize',3,'Color',red,'MarkerFaceColor',red);
ylabel(ax(6),'Time within 0.1'); xlim(ax(6),[-.002 .102]);
dd=c.modalOffsets; res=nan(2,numel(dd)); sideColors=[blue;[.8 .55 0]];
ls={'-','--'}; legs=gobjects(1,4);
for side=1:2
    cases=modal.cases((side-1)*numel(dd)+(1:numel(dd)));
    res(side,:)=cellfun(@(z)z.residence.tRes,cases);
    cal=[2 4 6]; test=[1 3 5]; col=sideColors(side,:);
    if all(isfinite(res(side,cal)))
        rate=modal.spectrum.lambdaReal(1);
        amp=mean(res(side,cal)+log(dd(cal))/rate);
        legs(side)=semilogx(ax(9),dd,amp-log(dd)/rate,ls{side},'Color',col,'LineWidth',1.1);
    else
        legs(side)=semilogx(ax(9),nan,nan,ls{side},'Color',col);
    end
    semilogx(ax(9),dd(cal),res(side,cal),'s','MarkerSize',4,'MarkerFaceColor',col,'Color',col);
    semilogx(ax(9),dd(test),res(side,test),'o','MarkerSize',4,'MarkerFaceColor','w','Color',col);
end
legs(3)=plot(ax(9),nan,nan,'ks','MarkerFaceColor','k','MarkerSize',3);
legs(4)=plot(ax(9),nan,nan,'ko','MarkerSize',3);
set(ax(9),'XScale','log');
lg=legend(ax(9),legs,{'Lower side','Upper side','Calibration','Held out'},'Location','northeast','FontSize',6,'Box','off');
lg.ItemTokenSize=[10 7];
for k=1:3,xlabel(ax(k),'Time');end
ylabel(ax(1),'Free-energy change');ylabel(ax(2),'Component change');ylabel(ax(3),'Energy decay rate');
for k=[4 7],xlabel(ax(k),'Field');ylabel(ax(k),'G');end
for k=[5 8],xlabel(ax(k),'Initial weight P_0');ylabel(ax(k),'F(100)');end
xlabel(ax(6),'Initial weight P_0');xlabel(ax(9),'Absolute preparation offset');ylabel(ax(9),'Residence time');
for k=[7 8],text(ax(k),1,1.06,'Detail','Units','normalized','HorizontalAlignment','right','FontSize',7);end
release_export(f,'fig6',c);
out=struct('traces',{tr},'freeEnergy',{GG},'upwindBasin',ba,'fittedBasin',bf, ...
    'referencePb',bf.midpoint,'minimum',minimum,'duration',duration,'residence',modal,'figure',f);
end
