function results=release_stationary_check(c)
% Supplemental Sec. S5: two trajectories from the right stationary density.
results=struct([]);
if c.light,return;end
p=c.B;ref=release_roots(p,1001,c.rootFNodes);
[~,k]=max(ref.F); x=ref.x;rho=ref.rho(:,k);
assert(ref.stable(k) && abs(trapz(x,rho)-1)<1e-10);
[cdf,idx]=unique(cumtrapz(x,rho));
N=c.particleN(1);dt=c.particleDt;
warmup=20;t=(0:.1:warmup+c.longT)';observe=t>=warmup;
for r=1:2
    seed=610000+r;
    init=RandStream('mt19937ar','Seed',seed);
    noise=RandStream('mt19937ar','Seed',seed+50000000);
    z=interp1(cdf,x(idx),rand(init,N,1),'linear');
    assert(all(isfinite(z)));
    P=zeros(size(t)); P(1)=mean(z<=0); initialMean=mean(z);
    every=round(.1/dt);
    for step=1:round(t(end)/dt)
        drift=(p.u-p.sigma1)*z-p.v*z.^3+p.sigma1*mean(z)+p.bias;
        z=b2_reflect(z+drift*dt+sqrt(2*p.D*dt)*randn(noise,N,1),1);
        if mod(step,every)==0, P(1+step/every)=mean(z<=0);end
    end
    event=b2_event(t(observe)-warmup,P(observe),.90,5);
    results(r).seed=seed;
    results(r).initialMean=initialMean;
    results(r).maxOccupancy=max(P(observe));
    results(r).event=event;
    results(r).time=t;
    results(r).occupancy=P;
    fprintf('Right stationary sample %d, maximum occupancy %.3g, sustained transition %d.\n', ...
        r,results(r).maxOccupancy,isfinite(event.time));
end
end
