function out=reproduce_fig2(c)
s=c.solver;if ~c.light,s.odeRelTol=1e-6;s.odeAbsTol=1e-10;end
pg=c.caseAP0;t=0:c.dt:c.T;curves=cell(size(pg));land=curves;arr=nan(numel(pg),5);
[f,ax]=release_canvas(2,3,c);
for j=1:numel(pg)
 o=release_trace(c.A,pg(j),s,t);curves{j}=o;l=release_landscape(o);land{j}=l;
 plot(ax(1),t,o.P(2,:),'DisplayName',sprintf('%.4g',pg(j)));
 plot(ax(2),t,o.F);hb=plot(ax(3),t,l.barrier(:,2));
 for k=1:4,e=b2_event(t,o.P(2,:),k*.2);arr(j,k)=e.time;end
 ev=release_events(o);arr(j,5)=ev.fold;
 if isfinite(ev.fold),plot(ax(3),ev.fold,0,'x','MarkerSize',6,'Color',hb.Color,'HandleVisibility','off');ax(3).ColorOrderIndex=mod(j,8)+1;end
end
lg=legend(ax(1),'NumColumns',8,'FontSize',7,'Box','off');lg.ItemTokenSize=[14 7];lg.Layout.Tile='north';ylabel(ax(1),'Fixed-zero occupancy');ylabel(ax(2),'Field F');ylabel(ax(3),'Right barrier B');
ix=find(abs(pg-.08)<1e-12,1);o=curves{ix};l=land{ix};x=linspace(-1,1,801)';
U=effective_potential_from_F(x,c.A,o.F);U=U-min(U,[],1);
imagesc(ax(4),t,x,U);set(ax(4),'YDir','normal');clim(ax(4),[0 1]);colorbar(ax(4),'Location','northoutside');
plot(ax(4),t,l.extrema,'LineWidth',1.2);ylabel(ax(4),'x');
hh=gobjects(1,6);
for k=1:5
 hh(k)=plot(ax(5),pg,arr(:,k),'-o','MarkerSize',3);
 cens=~isfinite(arr(:,k));plot(ax(5),pg(cens),c.T*ones(1,sum(cens)),'^','Color',[.2 .2 .2],'MarkerSize',3,'MarkerFaceColor','none','HandleVisibility','off');
end
hh(6)=plot(ax(5),NaN,NaN,'^','Color',[.2 .2 .2],'MarkerSize',3);
lg=legend(ax(5),hh,{'0.2','0.4','0.6','0.8','Well loss','Censored'},'Location','southwest','FontSize',6,'Box','off');lg.ItemTokenSize=[9 6];
xlabel(ax(5),'Initial weight P_0');ylabel(ax(5),'Event time');
controls=cell(2,3);modes={'full','frozen','uncoupled'};
for j=1:2
 PP=[.06 .08];
 for k=1:3
  if j==2 && k==1,a=o;else,a=release_trace(c.A,PP(j),s,t,modes{k});end
  controls{j,k}=a;if j==2,plot(ax(6),t,a.P(2,:),'DisplayName',modes{k});end
 end
end
yline(ax(6),.5,':','HandleVisibility','off');lg=legend(ax(6),'Location','west','FontSize',6,'Box','off');lg.ItemTokenSize=[10 7];ylabel(ax(6),'Fixed-zero occupancy');
for k=[1 2 3 4 6],xlabel(ax(k),'Time');end
for k=[1 6],ylim(ax(k),[0 1.03]);end
ylim(ax(4),[-1 1]);for k=[1 2 3 4 6],xlim(ax(k),[0 c.T]);end
drawnow;pos=ax(6).Position;ins=axes(f,'Position',[pos(1)+.20*pos(3) pos(2)+.67*pos(4) .48*pos(3) .20*pos(4)]);hold(ins,'on');release_axis(ins);
for k=1:3,plot(ins,k,controls{1,k}.P(2,end),'o','MarkerSize',3);end
set(ins,'XTick',[],'XLim',[.7 3.3],'FontSize',6);title(ins,'P_0=0.06 endpoints','FontSize',6);
release_export(f,'fig2',c);out=struct('curves',{curves},'arrivals',arr,'controls',{controls},'figure',f);
end
