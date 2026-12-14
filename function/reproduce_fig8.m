function out=reproduce_fig8(c)
% Approved layout without precision-target rings.
f=figure('Visible',c.visible,'Color','w','Units','centimeters','Position',[2 2 17.8 17]);
ax=gobjects(1,9);
for j=1:4,ax(j)=axes(f,'Position',[.07+(j-1)*.237 .735 .19 .215]);end
for j=1:3,ax(j+4)=axes(f,'Position',[.08+(j-1)*.31 .43 .25 .215]);end
ax(8)=axes(f,'Position',[.08 .09 .40 .24]);ax(9)=axes(f,'Position',[.60 .09 .36 .24]);
tags={'a1','a2','a3','a4','b1','b2','b3','c','d'};
for j=1:9,hold(ax(j),'on');release_axis(ax(j));text(ax(j),-.15,1.04,tags{j},'Units','normalized','FontWeight','bold');end
DD=[.001 .005 .01 .05];PP=[0 .2 .4 .8];t=0:.2:c.T;timecurves=cell(4,4);ensembles=timecurves;timeLegend=gobjects(1,4);
s=c.solver;if ~c.light,s.xGridN=1001;s.odeRelTol=1e-4;s.odeAbsTol=1e-8;s.fluxScheme='upwind';end
for i=1:4
 p=c.A;p.D=DD(i);
 for j=1:4
  a=release_trace(p,PP(j),s,t);v=release_legacy_particles(p,PP(j),t,1000,c.legacyParticleR,c.legacyParticleDt,11+50000*i+1000*j,true);
  timecurves{i,j}=a;ensembles{i,j}=v;
  mu=mean(v,1);se=std(v,0,1)/sqrt(size(v,1));col=lines(4);co=col(j,:);
  fill(ax(i),[t fliplr(t)],[mu-se fliplr(mu+se)],co,'FaceAlpha',.15,'EdgeColor','none');
  plot(ax(i),t,mu,':','Color',co);h=plot(ax(i),t,a.P(2,:),'Color',co,'DisplayName',sprintf('P_0=%.1f',PP(j)));if i==1,timeLegend(j)=h;end
 end
 xlabel(ax(i),'Time');ylabel(ax(i),'Occupancy');ylim(ax(i),[0 1.03]);title(ax(i),sprintf('D=%.3g',DD(i)));
end
legend(ax(1),timeLegend,{'0','0.2','0.4','0.8'},'FontSize',5.5,'Location','northwest','AutoUpdate','off');
drawnow;pos=ax(4).Position;ins=axes(f,'Position',[pos(1)+.51*pos(3) pos(2)+.15*pos(4) .43*pos(3) .3*pos(4)]);hold(ins,'on');release_axis(ins);
earlyColors=lines(4);earlyMarkers={'o','s','^','d'};earlySamples=find(t<=10 & mod(0:numel(t)-1,10)==0);
for j=1:4
 plot(ins,t,timecurves{4,j}.P(2,:),'Color',earlyColors(j,:));
 mu=mean(ensembles{4,j},1);se=std(ensembles{4,j},0,1)/sqrt(size(ensembles{4,j},1));
 errorbar(ins,t(earlySamples),mu(earlySamples),se(earlySamples),'LineStyle','none', ...
  'Marker',earlyMarkers{j},'MarkerFaceColor','none','MarkerSize',2.2,'Color',earlyColors(j,:),'CapSize',2);
end
xlim(ins,[0 min(10,c.T)]);ylim(ins,[-.04 1.08]);xticks(ins,[0 min(10,c.T)]);yticks(ins,[0 1]);
maps=release_endpoint_maps(c,true,true);m=maps.config;
release_draw_map(ax(5),m,maps.PT(:,:,1),[0 1]);release_draw_map(ax(6),m,maps.particleMean,[0 1]);
absoluteDifference=abs(maps.particleMean-maps.PT(:,:,1));release_draw_map(ax(7),m,absoluteDifference,[0 1],.5);colormap(ax(7),hot(256));
for j=5:6,colorbar(ax(j));end
cb=colorbar(ax(7));ticks=[0 .01 .05 .1 .5 1];cb.Ticks=sqrt(ticks);cb.TickLabels=string(ticks);
title(ax(5),'MVFP');title(ax(6),'Unreflected particles');title(ax(7),'Absolute difference');
contourColors=lines(numel(maps.P0));
for k=1:numel(maps.P0),contour(ax(8),m.sigma,m.D,maps.PT(:,:,k),[.6 .6],'Color',contourColors(k,:),'DisplayName',sprintf('%.1f',maps.P0(k)));end
set(ax(8),'XScale','log','YScale','log');xlabel(ax(8),'Coupling');ylabel(ax(8),'Diffusion');legend(ax(8),'Location','northwest','FontSize',6,'NumColumns',2);
stats=cell(3);values=cell(3);wall=zeros(3);
for i=1:3
 ph=zeros(1,3);low=ph;up=ph;
 for j=1:3
  R=c.particleCounts(i,j);v=zeros(1,R);watch=tic;
  for r=1:R
   seed=110000+100000*i+1000*j+r;
   z=b2_particle_single(c.B,c.particleP0(j),c.particleN(i),seed,c.longT,c.particleDt);v(r)=z.P(end);
   if mod(r,8)==0||r==R,qq=release_wilson(v(1:r));fprintf('Reflecting N%d P%.3f R%d SEM %.5g Wilson half %.5g\n',c.particleN(i),c.particleP0(j),r,qq.SEM,qq.halfWidth);end
  end
  wall(i,j)=toc(watch);values{i,j}=v;z=release_wilson(v);stats{i,j}=z;ph(j)=z.probability;low(j)=ph(j)-z.lower;up(j)=z.upper-ph(j);
 end
 errorbar(ax(9),c.particleP0+(i-2)*.00009,ph,low,up,'-o','DisplayName',sprintf('N=%d',c.particleN(i)));
end
xlabel(ax(9),'Initial weight P_0');ylabel(ax(9),'Left-outcome probability');ylim(ax(9),[-.05 1.05]);legend(ax(9),'Location','best','FontSize',6);
release_export(f,'fig8',c);out=struct('timecurves',{timecurves},'ensembles',{ensembles},'maps',maps,'absoluteDifference',absoluteDifference,'reflectingStatistics',{stats},'reflectingValues',{values},'reflectingWallSeconds',wall,'figure',f);
end
