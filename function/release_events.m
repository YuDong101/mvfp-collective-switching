function e=release_events(o)
P=o.P(2,:);t=o.t;rate=gradient(P,t);[pk,ix]=max(rate);
e.onsetFractions=[.05 .10 .20];
e.onsetSensitivity=nan(1,3);
if ix>1 && ix<numel(t) && pk>0
 for j=1:numel(e.onsetFractions)
  a=b2_event(t(1:ix),rate(1:ix),e.onsetFractions(j)*pk);
  e.onsetSensitivity(j)=a.time;
 end
end
e.onset=e.onsetSensitivity(2);
a=b2_event(t,P,.5);e.half=a.time;a=b2_event(t,P,.95);e.ninetyfive=a.time;
e.fold=NaN;A=o.par.u-o.par.sigma1;
if A>0,fc=2*A^1.5/(3*sqrt(3*o.par.v));a=b2_event(t,-o.F,fc);e.fold=a.time;end
e.order=[e.onset e.half e.fold e.ninetyfive];
end
