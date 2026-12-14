function out=reproduce_fig3(c)
f=figure('Visible',c.visible,'Color','w','Units','centimeters','Position',[2 2 17.8 7.2]);ax=gobjects(1,3);
for j=1:3,ax(j)=axes(f,'Position',[.07+(j-1)*.32 .16 .25 .59]);hold(ax(j),'on');release_axis(ax(j));text(ax(j),-.12,1.08,char('a'+j-1),'Units','normalized','FontWeight','bold');end
PP=[0 .08 .16];curves=cell(3,2);transport=curves;events=cell(3,2);hh=gobjects(1,8);ec=[0 .447 .698;0 .620 .451;.56 .35 .66;.835 .369 0];em={'o','s','d','^'};
for j=1:3
 for k=1:2
  s=c.solver;s.xGridN=c.grids(k);o=release_trace(c.A,PP(j),s,0:c.dt:c.T);
  p=c.A;p.D=0;d=b2_characteristics(p,PP(j),c.grids(k),.0025,c.T);
  curves{j,k}=o;transport{j,k}=d;styles={'-','--'};
  h1=plot(ax(j),o.t,o.P(2,:),styles{k},'Color',[0 .447 .698]);
  h2=plot(ax(j),d.t,d.P,styles{k},'Color',[.45 .45 .45]);
  if j==1,hh(2*k-1)=h1;hh(2*k)=h2;end
  e=release_events(o);events{j,k}=e;
  if j>1 && k==1
   tags={'Onset','Half','Fold','95%'};
   for q=1:4
    if isfinite(e.order(q)),plot(ax(j),e.order(q),interp1(o.t,o.P(2,:),e.order(q)),em{q},'Color',ec(q,:),'MarkerSize',4,'MarkerFaceColor',ec(q,:));end
   end
  end
 end
 yline(ax(j),.5,':','HandleVisibility','off');xlabel(ax(j),'Time');ylabel(ax(j),'Occupancy');ylim(ax(j),[-.02 1.05]);title(ax(j),sprintf('P_0 = %.2g',PP(j)),'FontSize',8);
end
for q=1:4,hh(q+4)=plot(ax(1),NaN,NaN,em{q},'Color',ec(q,:),'MarkerSize',4,'MarkerFaceColor',ec(q,:));end
lg=legend(ax(1),hh,{sprintf('D=.005, Nx%d',c.grids(1)),sprintf('D=0, nodes%d',c.grids(1)),sprintf('D=.005, Nx%d',c.grids(2)),sprintf('D=0, nodes%d',c.grids(2)),'Onset','Half','Fold','95%'},'NumColumns',4,'FontSize',6,'Box','off');lg.Position=[.09 .82 .85 .14];
drawnow;
for j=1:3
 pos=ax(j).Position;xx=.48;if j==2,xx=.12;end
 ins=axes(f,'Position',[pos(1)+xx*pos(3) pos(2)+.34*pos(4) .46*pos(3) .34*pos(4)]);hold(ins,'on');release_axis(ins);set(ins,'FontSize',6);
 o=curves{j,1};for k=1:2,oo=curves{j,k};plot(ins,oo.t,oo.P(2,:),styles{k},'Color',[0 .447 .698]);end
 if j>1,e=events{j,1};for q=1:4,if isfinite(e.order(q)),plot(ins,e.order(q),interp1(o.t,o.P(2,:),e.order(q)),em{q},'Color',ec(q,:),'MarkerSize',3);end,end;end
 if j==1
  for k=1:2
   zero=transport{j,k};plot(ins,zero.t,zero.P,styles{k},'Color',[.45 .45 .45]);
  end
  peak=max(o.P(2,:))+eps;ylim(ins,[-.08*peak 1.1*peak]);ins.YAxis.Exponent=0;ytickformat(ins,'%.3f');
 elseif isfinite(events{j,1}.half),xlim(ins,events{j,1}.half+[-8 5]);xticks(ins,round(e.half)+[-6 0 4]);end
end
release_export(f,'fig3',c);out=struct('curves',{curves},'characteristics',{transport},'events',{events},'figure',f);
end
