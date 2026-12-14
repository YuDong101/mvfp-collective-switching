function out=release_modal(c)
N=c.solver.xGridN;sp=b2_spectrum(c.B,max(201,N),1,3);assert(strcmp(sp.status,'valid'));
s=c.solver;s.xGridN=max(201,N);g=mvfp_grid_cache(s);
e=real(sp.right(:,1));psi=real(sp.left(:,1));
if sum(g.w.*g.x.*e)<0,e=-e;psi=-psi;end
lin=mvfp_revision_fitted_linearization(g,sp.rho,c.B);
seed=abs((g.w.*psi)'*lin.apply(sp.rho))/sp.lambdaReal(1);
offset=[-c.modalOffsets c.modalOffsets];cases=cell(size(offset));
for j=1:numel(offset)
 t=0:c.dt:max(c.longT,16);a=release_trace(c.B,c.referencePb+offset(j),s,t);
 eta=a.rho-sp.rho;proj=(g.w.*psi)'*eta;dist=sum(g.w.*abs(eta),1);
 stable=sum(g.w.*abs(eta-e*proj),1);ratio=stable./max(dist,realmin);
 cfg=struct('entryRadius',.05,'stableFractionMax',.2,'residualSeedFractionMax',.01,'minLocalSamples',5,'minLocalDuration',.5);
 window=mvfp_revision_outgoing_modal_window(t,dist,proj,ratio,seed,cfg);
 ev=mvfp_revision_residence_events(t,dist,.10,.05);
 cases{j}=struct('P0',a.P0,'offset',offset(j),'t',t,'a',proj,'distance',dist, ...
  'residualRatio',ratio,'window',window,'residence',ev,'initialMassError',a.massError);
end
out=struct('spectrum',sp,'right',e,'left',psi,'residualSeed',seed,'cases',{cases});
end
