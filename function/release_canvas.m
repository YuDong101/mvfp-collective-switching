function [f,ax]=release_canvas(rows,cols,c,wide)
if nargin<4,wide=178;end
f=figure('Visible',c.visible,'Color','w','Units','centimeters','Position',[2 2 wide/10 max(6.5,rows*6.2)]);
lay=tiledlayout(f,rows,cols,'TileSpacing','loose','Padding','loose');
ax=gobjects(1,rows*cols);
for k=1:numel(ax)
 ax(k)=nexttile(lay);hold(ax(k),'on');release_axis(ax(k));
 text(ax(k),0,1.10,char('a'+k-1),'Units','normalized','FontWeight','bold','Clipping','off');
end
end
