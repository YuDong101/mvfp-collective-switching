function edges=release_linear_mesh(ax,t,p,values)
% Centered cells on the measured, nonuniform preparation grid.
assert(isequal(size(values),[numel(p) numel(t)]));
xe=boundaries(t); ye=boundaries(p);
[X,Y]=meshgrid(xe,ye);
% Flat shading uses the leading vertex per face. The extra row and column
% preserve the last measured row and column as full cells.
Z=values([1:end end],[1:end end]);
surface(ax,X,Y,zeros(size(X)),Z,'FaceColor','flat','EdgeColor','none', ...
    'CDataMapping','scaled','Tag','OccupancyCells');
view(ax,2); axis(ax,'xy');
set(ax,'Layer','top','Box','on','XLim',t([1 end]),'YLim',p([1 end]));
edges=struct('t',xe,'P0',ye);
end
function e=boundaries(v)
v=v(:)'; assert(numel(v)>1 && all(diff(v)>0));
e=[v(1)-(v(2)-v(1))/2 (v(1:end-1)+v(2:end))/2 v(end)+(v(end)-v(end-1))/2];
end
