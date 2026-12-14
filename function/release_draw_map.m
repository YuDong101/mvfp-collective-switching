function release_draw_map(a,m,z,limits,power)
% Exact original logarithmic cell edges; one independent face per sample.
if nargin<5,power=1;end
xe=edges(m.sigma);ye=edges(m.D);[xl,yl]=meshgrid(xe(1:end-1),ye(1:end-1));[xr,yr]=meshgrid(xe(2:end),ye(2:end));
ok=isfinite(z);n=nnz(ok);set(a,'Color',[.9 .9 .9]);
if n>0
 vx=[xl(ok) xr(ok) xr(ok) xl(ok)]';vy=[yl(ok) yl(ok) yr(ok) yr(ok)]';
 patch(a,'Faces',reshape(1:4*n,4,n)','Vertices',[vx(:) vy(:) zeros(4*n,1)], ...
  'FaceVertexCData',repelem(z(ok).^power,4),'FaceColor','flat','EdgeColor','none','CDataMapping','scaled');
end
view(a,2);
set(a,'XScale','log','YScale','log','Box','on');xlim(a,[min(m.sigma) max(m.sigma)]);ylim(a,[min(m.D) max(m.D)]);
if nargin>3,clim(a,limits);end
xlabel(a,'Coupling');ylabel(a,'Diffusion');
end
function e=edges(v)
lv=log10(v(:)');e=10.^[lv(1)-.5*(lv(2)-lv(1)) .5*(lv(1:end-1)+lv(2:end)) lv(end)+.5*(lv(end)-lv(end-1))];
end
