function out=release_basin(p,s,c)
% Original tail classifier: L1, tail change, RHS, field distance and tie gap.
r=release_roots(p,s.xGridN,c.rootFNodes);stable=find(r.stable);assert(numel(stable)==2);
br=c.basinBracket;if strcmp(s.fluxScheme,'upwind'),br=[.0703 .0705];end
if c.light,out=struct('bracket',br,'midpoint',mean(br),'status','light-unrefined');return;end
if strcmp(s.fluxScheme,'upwind')
 % Historical energy figure uses ADJACENT converged T100 scan preparations.
 % Its continuum-reference L1 tolerance is .04, field tolerance .005.
 % The tighter fitted-flux tail classifier must not redefine this bracket.
 rec=zeros(2,4);ids=zeros(1,2);
 for jj=1:2
  a=release_trace(p,br(jj),s,[0 50 100]);dd=zeros(1,2);
  for kk=1:2,dd(kk)=trapz(a.x,abs(a.rho(:,end)-r.rho(:,stable(kk))));end
  [best,kk]=min(dd);fd=abs(a.F(end)-r.F(stable(kk)));ids(jj)=kk;rec(jj,:)=[br(jj) kk best fd];
  assert(best<=.04 && fd<=.005,'MVFP:UpwindBasin','Historical upwind convergence gate failed');
 end
 assert(isequal(ids,[2 1]));out=struct('bracket',br,'midpoint',mean(br),'status','adjacent-converged-T100-scan','records',rec);return
end
records=[];cl=[classify(br(1)) classify(br(2))];
assert(isequal(cl,[-1 1]),'MVFP:BasinEndpoints','Unresolved basin endpoints');
while diff(br)>c.basinWidth
 mid=mean(br);z=classify(mid);assert(z~=0,'MVFP:BasinUnresolved','Basin classifier unresolved');
 if z<0,br(1)=mid;else,br(2)=mid;end
end
out=struct('bracket',br,'midpoint',mean(br),'status','classified','records',records);
 function z=classify(P0)
  a=release_trace(p,P0,s,unique([0:5:c.basinT c.basinT-20:5:c.basinT]));
  tail=a.rho(:,a.t>=c.basinT-20);dd=zeros(1,2);td=dd;
  for jj=1:2,v=r.rho(:,stable(jj));dd(jj)=trapz(a.x,abs(a.rho(:,end)-v));td(jj)=max(trapz(a.x,abs(tail-v),1));end
  [best,jj]=min(dd);g=mvfp_grid_cache(s);change=trapz(a.x,abs(tail(:,end)-tail(:,1)));
  rh=trapz(a.x,abs(mvfp_rhs(g,a.rho(:,end),p)));fd=abs(a.F(end)-r.F(stable(jj)));
  pass=td(jj)<=.01 && change<=.001 && rh<=.001 && fd<=.01 && abs(diff(dd))>=.002;
  z=0;if pass,if jj==1,z=1;else,z=-1;end,end
  records=[records;P0 z best td(jj) change rh fd];
 end
end
