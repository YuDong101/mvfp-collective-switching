function br=release_readout_bracket(p,s,T,bounds,width,stopTime)
% T is the observation time. All horizons of one matched scan share a stop time.
matched = nargin>=6;
if ~matched, stopTime=T; end
assert(stopTime>=T && bounds(1)<bounds(2) && width>0);
dt=.1;if isfield(s,'outputTimeStep'),dt=s.outputTimeStep;end
times=unique([0:dt:stopTime T stopTime]);
index=find(times==T,1);
lo=bounds(1);hi=bounds(2);a=val(lo);b=val(hi);
br=struct('T',T,'lower',NaN,'upper',NaN,'P',[a b],'status','no-crossing-in-preparation-range');
if a>=.5 || b<.5,return;end
while hi-lo>width
 mid=(lo+hi)/2;v=val(mid);if v<.5,lo=mid;a=v;else,hi=mid;b=v;end
end
br.lower=lo;br.upper=hi;br.P=[a b];br.status='bracketed';
 function P=val(P0)
  o=release_trace(p,P0,s,times);
  if matched
   assert(o.massError<=1e-6 && o.minimum>=-1e-10 && o.boundaryMass<=1e-6, ...
       'MVFP:ReadoutDiagnostics','Invalid density at preparation %.16g',P0);
  end
  P=o.P(2,index);
 end
end
