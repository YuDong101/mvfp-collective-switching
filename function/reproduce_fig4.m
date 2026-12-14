function out=reproduce_fig4(c)
f=figure('Visible',c.visible,'Color','w','Units','centimeters','Position',[2 2 17.8 13.0]);
ax=gobjects(1,6);
for k=1:6
    pos=[.085+.328*mod(k-1,3) .57-.46*floor((k-1)/3) .226 .33];
    ax(k)=axes(f,'Position',pos);hold(ax(k),'on');release_axis(ax(k));
    text(ax(k),-.20,1.065,char('a'+k-1),'Units','normalized','FontWeight','bold');
end
s=c.solver;g=mvfp_grid_cache(s);p=c.A;
for PP=[.06 .07 .08],r=initial_density(g.x,p,PP,.02,s);plot(ax(1),g.x,r,'DisplayName',sprintf('%.2f',PP));end
xlabel(ax(1),'x');ylabel(ax(1),'Initial density');lg=legend(ax(1),'Location','southeast','FontSize',6,'Box','off');lg.ItemTokenSize=[10 6];
o=release_trace(p,.07,s,0:c.dt:c.longT);imagesc(ax(2),o.t,o.x,log10(max(o.rho,0)+1e-6));set(ax(2),'YDir','normal');clim(ax(2),[-4 1.4]);ylim(ax(2),[-.65 .65]);if ~c.light,xline(ax(2),100,'w:');end
text(ax(2),.96,.94,'P_0 = 0.07','Units','normalized','Color','w','HorizontalAlignment','right','FontSize',7);
cb=colorbar(ax(2),'northoutside');cb.FontSize=6.5;cb.Ticks=[-4 -2 0 1.4];cb.TickLabels={'\leq-4','-2','0','\geq1.4'};
cb.Title.String='L_\rho';cb.Units='normalized';cb.Position=[.413 .935 .226 .017];ax(2).Position=[.413 .57 .226 .33];set(ax(2),'Box','on');xlabel(ax(2),'Time');ylabel(ax(2),'x');
pg=release_fig4_grid(c.light);
t=0:.5:c.T;PM=zeros(numel(pg),numel(t));arr=nan(size(pg));
% Original window scan ends at 0.12. The extended preparations have
% 0.1-spaced event samples. Only the heatmap is resampled to 0.5.
arrivalStep=.5*ones(size(pg));
if ~c.light,arrivalStep(pg>.12)=.1;end
for j=1:numel(pg)
    eventTimes=0:arrivalStep(j):c.T;
    a=release_trace(p,pg(j),s,eventTimes);
    PM(j,:)=interp1(a.t,a.P(2,:),t);
    e=b2_event(a.t,a.P(2,:),.5);
    arr(j)=e.time;
end
edges=release_linear_mesh(ax(3),t,pg,PM);
contour(ax(3),t,pg,PM,[.5 .5],'w-','LineWidth',1,'Tag','HalfContour');clim(ax(3),[0 1]);cb=colorbar(ax(3),'northoutside');cb.FontSize=6.5;cb.Title.String='P_{fixed}';cb.Units='normalized';cb.Position=[.741 .935 .226 .017];ax(3).Position=[.741 .57 .226 .33];xlabel(ax(3),'Time');ylabel(ax(3),'Initial weight P_0');
traces=cell(1,3);for j=1:3,PP=[.06 .07 .08];a=release_trace(p,PP(j),s,0:.5:c.longT);traces{j}=a;plot(ax(4),a.t,a.P(2,:),'DisplayName',sprintf('%.2f',PP(j)));end
if ~c.light,xline(ax(4),100,':','HandleVisibility','off');end
yline(ax(4),.5,':','HandleVisibility','off');xlabel(ax(4),'Time');ylabel(ax(4),'Occupancy');ylim(ax(4),[0 1.03]);lg=legend(ax(4),'Location','northwest','FontSize',6,'Box','off');lg.ItemTokenSize=[11 7];
brackets=cell(2,4);times=[50 100 200 400];if c.light,times=[1 2 4 6];end
for k=1:2
 ss=s;ss.xGridN=c.grids(k);xx=[];yy=[];ee=[];
 if c.light,scan=linspace(0,.3,5);
 elseif k==1,scan=0:.01:.12;
 else
  scan=[0 .04 .12];for bb=1:3,co=brackets{1,bb};scan=[scan co.lower-.001 co.upper+.001];end
  scan=unique(max(0,min(.12,scan)));
 end
 scanValues=zeros(numel(scan),4);
 for zz=1:numel(scan),aa=release_trace(p,scan(zz),ss,unique([0 times]));scanValues(zz,:)=interp1(aa.t,aa.P(2,:),times);end
 for j=1:4
  zz=find(scanValues(1:end-1,j)<.5 & scanValues(2:end,j)>=.5,1);
  bounds=[scan(1) scan(end)];if ~isempty(zz),bounds=scan(zz:zz+1);end
  b=release_readout_bracket(p,ss,times(j),bounds,1.25e-4);brackets{k,j}=b;
  if isfinite(b.lower),xx(end+1)=times(j);yy(end+1)=mean([b.lower b.upper]);ee(end+1)=(b.upper-b.lower)/2;end
 end
 errorbar(ax(5),xx,yy,ee,'-o','MarkerSize',3,'DisplayName',sprintf('Nx=%d',c.grids(k)));
end
if strcmp(brackets{1,4}.status,'no-crossing-in-preparation-range'),text(ax(5),.56,.42,{'T=400:','No crossing'},'Units','normalized','FontSize',6);end
xlabel(ax(5),'Horizon');ylabel(ax(5),'Threshold P_{0c}');lg=legend(ax(5),'Location','southeast','FontSize',6,'Box','off');lg.ItemTokenSize=[11 7];
if ~c.light,xlim(ax(5),[40 400]);ylim(ax(5),[0 .13]);end
yline(ax(6),c.T,':','HandleVisibility','off');plot(ax(6),pg,arr,'o-','MarkerSize',3,'DisplayName','Reached');cens=~isfinite(arr);plot(ax(6),pg(cens),c.T*ones(1,sum(cens)),'^','MarkerSize',3,'MarkerFaceColor','none','DisplayName','Censored');xlabel(ax(6),'Initial weight P_0');ylabel(ax(6),'First half arrival');lg=legend(ax(6),'FontSize',6,'Location','northeast','Box','off');lg.ItemTokenSize=[11 7];
drawnow;pos=ax(1).Position;ins=axes(f,'Position',[pos(1)+.115*pos(3) pos(2)+.5*pos(4) .4*pos(3) .32*pos(4)]);hold(ins,'on');release_axis(ins);
for PP=[.06 .07 .08],r=initial_density(g.x,p,PP,.02,s);plot(ins,g.x,r);end
xlim(ins,[-.55 -.38]);ins.FontSize=6;title(ins,'Left packet','FontSize',6);
drawnow;pos=ax(5).Position;ins2=axes(f,'Position',[pos(1)+.57*pos(3) pos(2)+.68*pos(4) .36*pos(3) .24*pos(4)]);hold(ins2,'on');release_axis(ins2);
for k=1:2,b=brackets{k,2};if isfinite(b.lower),errorbar(ins2,k,mean([b.lower b.upper]),(b.upper-b.lower)/2,'o','MarkerSize',3);end,end
if ~c.light,yticks(ins2,[.07045 .07055]);ylim(ins2,[.07043 .07056]);end
set(ins2,'XTick',[1 2],'XTickLabel',{'2k','4k'},'FontSize',5);title(ins2,'T = 100','FontSize',6);
overlay=nan(2,2);
for j=1:2
    b=[brackets{:,j}];
    if all(isfinite([b.lower b.upper]))
        overlay(j,:)=[min([b.lower]) max([b.upper])];
        mid=mean(overlay(j,:));
        errorbar(ax(3),times(j),mid,mid-overlay(j,1),overlay(j,2)-mid, ...
            'o','Color',[.835 .24 .06],'MarkerSize',4,'CapSize',4,'Clipping','off');
    end
end
release_export(f,'fig4',c);out=struct('heatmap',o,'P0',pg,'occupancy',PM,'cellEdges',edges,'overlay',overlay,'arrival',arr,'arrivalStep',arrivalStep,'brackets',{brackets},'traces',{traces},'figure',f);
end
