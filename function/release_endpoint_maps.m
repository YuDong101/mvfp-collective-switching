function out=release_endpoint_maps(c,includeZero,particle)
m=release_map_config(c.light);PP=m.P0;if ~includeZero,PP=PP(2:end);end
vals=nan(numel(m.D),numel(m.sigma),numel(PP));mass=vals;boundary=vals;minimum=vals;pm=nan(numel(m.D),numel(m.sigma));ps=pm;
watch=tic;
for k=1:numel(PP)
 for i=1:numel(m.D)
  for j=1:numel(m.sigma)
   p=c.A;p.D=m.D(i);p.sigma1=m.sigma(j);
   a=release_trace(p,PP(k),m.solver,[0 c.T/2 c.T]);
   rho=normalize_density(a.x,a.rho(:,end));vals(i,j,k)=b2_occupancy(a.x,rho,0);
   mass(i,j,k)=abs(a.mass(end)-1);boundary(i,j,k)=boundary_density_mass(a.x,a.rho(:,end));minimum(i,j,k)=min(a.rho(:,end));
   if particle && k==1
    % One original twister sequence per map cell, sequential realizations.
    vv=release_legacy_particles(p,PP(k),[0 c.T],m.N,m.R,m.dt,m.seed+1000*i+j,false,m.xClip);
    pm(i,j)=mean(vv(:,end));ps(i,j)=std(vv(:,end))/sqrt(m.R);
   end
  end
  fprintf('Endpoint maps P0 %.1f D row %d/%d, elapsed %.1fs\n',PP(k),i,numel(m.D),toc(watch));
 end
end
mask=mass<=1e-3 & boundary<=1e-3;masked=vals;masked(~mask)=NaN;
out=struct('config',m,'P0',PP,'PT',vals,'maskedPT',masked,'massError',mass,'boundaryMass',boundary, ...
 'minimum',minimum,'particleMean',pm,'particleSEM',ps,'wallSeconds',toc(watch));
end
