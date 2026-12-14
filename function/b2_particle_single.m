function out=b2_particle_single(par,P0,N,seed,T,dt)
% Production EM kernel; direct independent Brownian increments, not paired.
assert(N>=1000 && ismember(P0,[.070 .071 .072]) && T<=200 && dt==.005);
si=RandStream('mt19937ar','Seed',seed);sn=RandStream('mt19937ar','Seed',seed+50000000);
[xl,xr]=initial_representatives(frozenP_initial_info(P0,par),par);nl=round(P0*N);
x=b2_reflect([xl+.02*randn(si,nl,1);xr+.02*randn(si,N-nl,1)],1);x0=x;
t=(0:.1:T)';P=zeros(size(t));M=P;M2=P;rec=1;[P(1),M(1),M2(1)]=obs(x);watch=tic;
for step=1:round(T/dt)
 f=(par.u-par.sigma1)*x-par.v*x.^3+par.sigma1*mean(x)+par.bias;
 x=b2_reflect(x+f*dt+sqrt(2*par.D*dt)*randn(sn,N,1),1);
 if mod(step,round(.1/dt))==0,rec=rec+1;[P(rec),M(rec),M2(rec)]=obs(x);end
end
out=struct('status','valid','par',par,'P0',P0,'N',N,'nL',nl,'actualInitialP',P(1),'seed',seed,'noiseSeed',seed+50000000,'rng','mt19937ar','T',T,'dt',dt,'t',t,'P',P,'M',M,'M2',M2,'F',par.sigma1*M+par.bias,'x0',x0,'xFinal',x,'packetCenters',[xl xr],'initStd',.02,'wallIntegrationSeconds',toc(watch),'boundary','reflect +/-1','readout','mean(x<=0)','increments','direct independent sqrt(dt)*normal');
assert(all(P>=0&P<=1)&&mean(x0<=0)==nl/N&&all(abs(x)<=1));
end
function [p,m,m2]=obs(x),p=mean(x<=0);m=mean(x);m2=mean(x.^2);end
