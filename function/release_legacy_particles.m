function values=release_legacy_particles(p,P0,t,N,R,dt,seed,individualSeeds,clip)
if nargin<9,clip=8;end
% Original unreflected EM with distant numerical clip +/-8, never reflecting.
values=zeros(R,numel(t));[xl,xr]=initial_representatives(frozenP_initial_info(P0,p),p);
if ~individualSeeds,rng(seed,'twister');end
T=max(t);steps=ceil(T/dt);dt=T/steps;records=round(t/dt);
for r=1:R
 if individualSeeds,rng(seed+r,'twister');end
 nl=round(P0*N);x=[xl+.02*randn(nl,1);xr+.02*randn(N-nl,1)];x=x(randperm(N));
 rec=1;while rec<=numel(t)&&records(rec)==0,values(r,rec)=mean(x<=0);rec=rec+1;end
 for j=1:steps
  drift=(p.u-p.sigma1)*x-p.v*x.^3+p.sigma1*mean(x)+p.bias;
  x=x+drift*dt+sqrt(2*p.D*dt)*randn(N,1);x=min(max(x,-clip),clip);
  while rec<=numel(t)&&records(rec)==j,values(r,rec)=mean(x<=0);rec=rec+1;end
 end
end
end
