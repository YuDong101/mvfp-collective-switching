function o=release_trace(p,P0,c,t,mode)
% Same prepared density is retained for frozen/uncoupled interventions.
if nargin<5, mode='full'; end
g=mvfp_grid_cache(c); r=initial_density(g.x,p,P0,.02,c);
F0=p.sigma1*(g.wx'*r)/(g.w'*r)+p.bias;
fixed=[]; if strcmp(mode,'frozen'), fixed=F0; end
if strcmp(mode,'uncoupled'), p.sigma1=0; end
watch=tic;
if strcmp(c.fluxScheme,'upwind')
 [tt,y]=release_upwind_integrate(g,p,t,r,c,fixed);
else
 [tt,y]=mvfp_bordered_integrate(g,p,t,r,c,fixed);
end
mass=y*g.w; M=(y*g.wx)./mass;
o=struct('par',p,'P0',P0,'mode',mode,'solver',c,'x',g.x,'t',tt', ...
 'rho',y','mass',mass','minDensity',min(y,[],2)', ...
 'P',b2_occupancy(g.x,y',[ -.02 0 .02])./mass', ...
 'M',M','F',(p.sigma1*M+p.bias)','wallSeconds',toc(watch));
if ~isempty(fixed), o.F(:)=fixed; end
o.massError=max(abs(mass-1)); o.minimum=min(y(:));
o.boundaryMass=max(arrayfun(@(j)boundary_density_mass(g.x,y(j,:)'),1:numel(tt)));
assert(o.massError<1e-6 && o.minimum>=-max(1e-10,10*c.odeAbsTol), ...
 'MVFP:DensityGate','Raw mass or nonnegativity gate failed');
end
