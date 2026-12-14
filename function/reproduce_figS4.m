function out=reproduce_figS4(c,maps)
if nargin<2,maps=release_endpoint_maps(c,false,false);end
[f,ax]=release_canvas(1,5,c);m=maps.config;
for j=1:5
 delete(findall(ax(j),'Type','text','String',char('a'+j-1)));text(ax(j),0,1.10,sprintf('a%d',j),'Units','normalized','FontWeight','bold');
 k=find(abs(maps.P0-j*.1)<1e-12,1);
 release_draw_map(ax(j),m,maps.PT(:,:,k),[0 1]);
 contour(ax(j),m.sigma,m.D,maps.PT(:,:,k),[.6 .6],'w--','LineWidth',1);
 title(ax(j),sprintf('P_0=%.1f',maps.P0(k)));if j>1,ylabel(ax(j),'');end
end
colorbar(ax(5));release_export(f,'figS4',c);out=struct('maps',maps,'figure',f);
end
