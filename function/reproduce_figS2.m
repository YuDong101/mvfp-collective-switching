function out=reproduce_figS2(c,controls)
if nargin<2,controls=release_controls(c);end
[f,ax]=release_canvas(1,3,c);styles={'-','--'};colors=[0 .447 .698;.8 .6 0;.4 .4 .4];pm={'o','s'};
for k=1:3
 for i=1:2
  z=controls.cases{i,2,k};plot(ax(1),z.trace.t,z.progress,styles{i},'Color',colors(k,:),'DisplayName',sprintf('%s Nx%d',controls.modes{k},c.grids(i)));
 end
 for j=1:2
  e=controls.cases{1,j,k}.halfProgress;yy=k+(j-1.5)*.2;
  if isfinite(e.time),plot(ax(2),e.bracket,[yy yy],'-','Color',colors(k,:));plot(ax(2),e.time,yy,pm{j},'MarkerSize',3,'Color',colors(k,:));
  else,plot(ax(2),c.T,yy,'>','MarkerSize',4,'MarkerFaceColor','none','Color',colors(k,:));end
 end
end
xlabel(ax(1),'Time');ylabel(ax(1),'Normalized progress');ylim(ax(1),[-.03 1.04]);lg=legend(ax(1),'FontSize',6,'Location','northwest','Box','off');lg.ItemTokenSize=[10 7];
xlabel(ax(2),'Half-progress time');set(ax(2),'YTick',1:3,'YTickLabel',controls.modes);
xlim(ax(2),[0 c.T*1.08]);ylim(ax(2),[.5 3.5]);ph=gobjects(1,3);ph(1)=plot(ax(2),NaN,NaN,'ko');ph(2)=plot(ax(2),NaN,NaN,'ks');ph(3)=plot(ax(2),NaN,NaN,'k>');legend(ax(2),ph,{'P_0=.06','P_0=.08','Censored'},'FontSize',5.5,'Location','west');
% These are identities of the 17 historical observations, not stored outcomes.
recordP=[0 .04 .06 .0647 .07 .08 .1 .16 .06 .07 .08 0 .04 .06 .07 .08 .1];
recordT=[100*ones(1,8) 200*ones(1,3) 400*ones(1,6)];
fieldShown=[true(1,8) false(1,3) true(1,6)];records=cell(1,17);yt=[];labels={};col=lines(4);marks={'o','s','d','^'};
for j=1:17
 T=recordT(j);dt=.5;if T==100,dt=.1;end
 if c.light,T=c.longT;dt=c.dt;end
 s=c.solver;
 if recordT(j)==100 && ~c.light
     s.odeRelTol=1e-6; s.odeAbsTol=1e-10;
 end
 a=release_trace(c.A,recordP(j),s,0:dt:T);e=release_events(a);
 % Occupancy-only paper selection suppresses new F only for its displayed fold.
 e.displayedFold=e.fold;if ~fieldShown(j),e.displayedFold=NaN;end
 records{j}=struct('P0',recordP(j),'historicalT',recordT(j),'computedT',T,'fieldShownInPaper',fieldShown(j),'events',e);
 if ~isfinite(e.half),continue;end
 ev=[e.onset e.half e.displayedFold e.ninetyfive];
 for k=1:4,if isfinite(ev(k)),plot(ax(3),ev(k)-e.half,j,marks{k},'Color',col(k,:),'MarkerSize',3);end,end
 yt(end+1)=j;label=sprintf('%d/%.2f',recordT(j),recordP(j));if ~fieldShown(j),label=[label '*'];end;labels{end+1}=label;
end
xline(ax(3),0,':');set(ax(3),'YTick',yt,'YTickLabel',labels,'FontSize',6);xlabel(ax(3),'Lag from half occupancy');
xlim(ax(3),[-6.8 4.6]);ylim(ax(3),[1.2 18.2]);eh=gobjects(1,4);for k=1:4,eh(k)=plot(ax(3),NaN,NaN,marks{k},'Color',col(k,:),'MarkerSize',3);end
legend(ax(3),eh,{'Onset','Half','Fold','95%'},'FontSize',5.5,'Location','south','NumColumns',2);
release_export(f,'figS2',c);out=struct('controls',controls,'historicalRecords',{records},'occupancyOnlyMeaning','Paper observation selection, not physical absence of F in this new calculation','figure',f);
end
