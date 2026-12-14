function o=release_roots(p,N,nF)
% Residual and derivative turning points within rigorous finite-domain bounds.
if nargin<3,nF=801;end
x=linspace(-1,1,N)';lo=p.bias-p.sigma1-.1;hi=p.bias+p.sigma1+.1;
fg=linspace(lo,hi,nF);rv=zeros(size(fg));dv=rv;
for j=1:numel(fg),[rv(j),dv(j)]=rd(fg(j),p,x);end
turn=[];
for j=1:numel(fg)-1
 if dv(j)*dv(j+1)<0,turn(end+1)=fzero(@(f)der(f,p,x),fg(j:j+1),optimset('TolX',1e-12));end
end
nodes=unique([fg turn]);r=arrayfun(@(f)res(f,p,x),nodes);ff=nodes(abs(r)<1e-10);
for j=1:numel(nodes)-1
 if r(j)*r(j+1)<0,ff(end+1)=fzero(@(f)res(f,p,x),nodes(j:j+1),optimset('TolX',1e-12));end
end
ff=sort(ff);ff=ff([true diff(ff)>1e-8]);nr=numel(ff);
o=struct('x',x,'F',ff,'rho',zeros(N,nr),'M',zeros(1,nr),'P',zeros(1,nr),'chi',zeros(1,nr),'extrema',[],'residual',zeros(1,nr));
for j=1:nr
 [rr,m,m2]=mvfp_steady_density_from_F(ff(j),p,x);o.rho(:,j)=rr;o.M(j)=m;
 o.P(j)=b2_occupancy(x,rr,0);o.chi(j)=p.sigma1*(m2-m*m)/p.D;
 o.extrema(j,:)=[NaN NaN NaN NaN];ex=effective_potential_extrema_from_F(ff(j),p);
 o.extrema(j,:)=[ex.xL ex.xs ex.xR ex.xSingle];o.residual(j)=res(ff(j),p,x);
end
o.stable=o.chi<1;o.coverage=[lo hi];assert(max(abs(o.residual))<1e-8);
end
function [r,d]=rd(f,p,x)
[~,m,m2]=mvfp_steady_density_from_F(f,p,x);r=p.sigma1*m+p.bias-f;d=p.sigma1*(m2-m*m)/p.D-1;
end
function r=res(f,p,x),[r,~]=rd(f,p,x);end
function d=der(f,p,x),[~,d]=rd(f,p,x);end
