function out=reproduce_fig1(c)
p=c.A; s=c.solver;g=mvfp_grid_cache(s);pg=c.fig1P0;data=nan(numel(pg),10);
for j=1:numel(pg)
 rho=initial_density(g.x,p,pg(j),.02,s);F=p.sigma1*trapz(g.x,g.x.*rho)+p.bias;
 ex=effective_potential_extrema_from_F(F,p);
 [~,~,a,b,~,~,~,~,bl,br]=compute_mvfp_mfpt_point_from_F(F,p,g.x,-1,1,c.mfptN);
 data(j,:)=[F ex.xL ex.xs ex.xR ex.xSingle bl/p.D br/p.D a/log(10)-2 b/log(10)-2 trapz(g.x,rho)];
end
[f,ax]=release_canvas(2,2,c);
for P0=[0 .25 .5 .75 1]
 r=initial_density(g.x,p,P0,.02,s);F=p.sigma1*trapz(g.x,g.x.*r)+p.bias;
 U=effective_potential_from_F(g.x,p,F);plot(ax(1),g.x,U-min(U),'DisplayName',sprintf('P_0 = %.2g',P0));
end
xlabel(ax(1),'x');ylabel(ax(1),'Frozen potential');ylim(ax(1),[0 1]);lg=legend(ax(1),'Location','north','NumColumns',2,'FontSize',6,'Box','off');lg.ItemTokenSize=[11 7];
plot(ax(2),pg,data(:,2:5));xlabel(ax(2),'Initial weight P_0');ylabel(ax(2),'Extremum position');
lg=legend(ax(2),{'Left minimum','Saddle','Right minimum','Single minimum'},'Location','northeast','FontSize',6.5,'Box','off');lg.ItemTokenSize=[11 7];
yyaxis(ax(3),'left');plot(ax(3),pg,data(:,7));ylabel(ax(3),'Right to left barrier B');
yyaxis(ax(3),'right');plot(ax(3),pg,data(:,6),'--');ylabel(ax(3),'Left to right barrier B');xlabel(ax(3),'Initial weight P_0');
yyaxis(ax(4),'left');plot(ax(4),pg,data(:,9));yline(ax(4),0,':','HandleVisibility','off');ylabel(ax(4),'Right log MFPT ratio');
yyaxis(ax(4),'right');plot(ax(4),pg,data(:,8),'--');ylabel(ax(4),'Left log MFPT ratio');xlabel(ax(4),'Initial weight P_0');
release_export(f,'fig1',c);out=struct('P0',pg,'values',data,'figure',f);
end
