function out=b2_characteristics(par,P0,n,dt,T)
% Fixed deterministic quadrature weights, same continuous Gaussian packets.
prep=par;prep.D=.005;cfg=struct('xMax',1,'xGridN',n,'initStd',.02,'thresholdMode','fixed','fluxScheme','exponential-fit','massDiscretization','nodal-control-volume');
g=mvfp_grid_cache(cfg);rho0=initial_density(g.x,prep,P0,.02,cfg);w=g.w.*rho0;
z=g.x;t=(0:.1:T)';P=zeros(size(t));M=P;M2=P;contact=false;z0=z;
active=w>0;z=z(active);weights=w(active);rec=1;
[P(rec),M(rec),M2(rec)]=obs(z,weights);tic;
for step=1:round(T/dt)
 k1=drift(z,weights,par);k2=drift(z+dt*k1/2,weights,par);k3=drift(z+dt*k2/2,weights,par);k4=drift(z+dt*k3,weights,par);
 z=z+dt*(k1+2*k2+2*k3+k4)/6;
 if any(~isfinite(z)),error('B2:Characteristics:Nonfinite','Nonfinite characteristic');end
 if any(abs(z)>1+1e-12),contact=true;break;end
 if mod(step,round(.1/dt))==0,rec=rec+1;[P(rec),M(rec),M2(rec)]=obs(z,weights);end
end
out=struct('status','valid','P0',P0,'nodes',n,'dt',dt,'T',T,'t',t(1:rec),'P',P(1:rec),'M',M(1:rec),'M2',M2(1:rec),'F',par.sigma1*M(1:rec)+par.bias,'x0',z0,'rho0',rho0,'quadratureWeights',w,'mass',sum(w),'initialGridOccupancy',b2_occupancy(g.x,rho0,0),'nodeIndicatorInitialOccupancy',sum(w(g.x<=0)),'finalNodes',z,'domainContact',contact,'wallIntegrationSeconds',toc,'positiveDPreparation',prep,'method','weighted deterministic RK4, fixed trapezoid*rho0 weights; no noise, no clipping, contraction allowed');
if contact,out.status='failed-domain-contact';end
out.t50=b2_event(out.t,out.P,.5);
end
function f=drift(z,w,p),m=sum(w.*z)/sum(w);f=(p.u-p.sigma1)*z-p.v*z.^3+p.sigma1*m+p.bias;end
function [P,M,M2]=obs(z,w),mass=sum(w);P=sum(w(z<=0))/mass;M=sum(w.*z)/mass;M2=sum(w.*z.^2)/mass;end
