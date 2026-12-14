function out=reproduce_fig5(c)
% Group the roots by stability and the sign of the stationary mean.
p=c.B; sc=c.branchSigma; branches=cell(size(sc));
Y=nan(numel(sc),3,7);
for j=1:numel(sc)
    p.sigma1=sc(j);
    r=release_roots(p,1001,c.rootFNodes);
    branches{j}=r;
    for k=1:numel(r.F)
        group=3;
        if r.stable(k), group=1+(r.M(k)>=0); end
        assert(isnan(Y(j,group,1)),'Two roots have the same branch label.');
        Y(j,group,:)=[r.M(k) r.F(k) r.P(k) r.extrema(k,:)];
    end
end
f=figure('Visible',c.visible,'Color','w','Units','centimeters','Position',[2 2 17.8 12.5]);
lay=tiledlayout(f,2,3,'TileSpacing','loose','Padding','loose');
ax=gobjects(1,5);
for k=1:4, ax(k)=nexttile(lay); end
ax(5)=nexttile(lay,[1 2]);
for k=1:5
    hold(ax(k),'on'); release_axis(ax(k));
    text(ax(k),-.13,1.07,char('a'+k-1),'Units','normalized','FontWeight','bold');
end
col=[0 .447 .698;.835 .369 0;.56 .35 .66];
styles={'-','-','--'}; labels={'Stable left','Stable right','Unstable'};
for i=1:3
    set(ax(i),'XScale','log','XLim',[.01 10],'XTick',[.01 .1 1 10]);
    for x=[.5 2], xline(ax(i),x,':','Color',[.56 .56 .56],'HandleVisibility','off'); end
    for k=1:3
        plot(ax(i),sc,Y(:,k,i),styles{k},'Color',col(k,:),'LineWidth',1.2,'DisplayName',labels{k});
    end
    xlabel(ax(i),'Coupling \sigma_1');
end
ylabel(ax(1),'Stationary mean'); ylabel(ax(2),'Field F^*'); ylabel(ax(3),'Occupancy P_{ss}');
legend(ax(2),'Location','northwest','Box','off','FontSize',6);
ylim(ax(1),[-.55 .46]);ylim(ax(2),[-6 3.6]);ylim(ax(3),[-.04 1.04]);
p=c.B; r=release_roots(p,1001,c.rootFNodes);
for j=1:numel(r.F)
    k=3; if r.stable(j), k=1+(r.M(j)>=0); end
    U=effective_potential_from_F(r.x,p,r.F(j));
    plot(ax(4),r.x,U-min(U),styles{k},'LineWidth',1.2,'Color',col(k,:));
end
text(ax(4),.58,.50,'\sigma_1 = 2','Units','normalized','HorizontalAlignment','center');
xlabel(ax(4),'x');ylabel(ax(4),'Shifted potential');ylim(ax(4),[-.03 1]);
marks={'o','x','s','d'}; ls={'-','--','-',':'};
set(ax(5),'XScale','log','XLim',[.01 10],'YLim',[-1 1]);
xline(ax(5),4,'-.k','HandleVisibility','off');
for k=1:3
    for e=1:4
        y=Y(:,k,e+3); ix=find(isfinite(y));
        if isempty(ix), continue; end
        plot(ax(5),sc,y,ls{e},'Color',col(k,:),'LineWidth',.9, ...
            'Marker',marks{e},'MarkerIndices',ix(1:9:end),'MarkerSize',3,'MarkerFaceColor','w');
    end
end
h=gobjects(1,4);
for e=1:4
    h(e)=plot(ax(5),nan,nan,ls{e},'Color','k','Marker',marks{e},'MarkerSize',3);
end
legend(ax(5),h,{'Left minimum','Saddle','Right minimum','Single minimum'}, ...
    'NumColumns',2,'Location','northwest','Box','off','FontSize',6);
xlabel(ax(5),'Coupling \sigma_1');ylabel(ax(5),'Potential extrema');
release_export(f,'fig5',c);
out=struct('sigma1',sc,'branches',{branches},'branchCurves',Y,'figure',f);
end
