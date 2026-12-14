function e=b2_event(t,p,q,dwell)
% First upward entry sustained for dwell on piecewise-linear saved readout.
if nargin<4,dwell=0;end
t=t(:);p=p(:);assert(numel(t)==numel(p)&&all(diff(t)>0)&&all(isfinite(p)));
e=struct('status','censored','time',NaN,'bracket',[NaN NaN],'confirmationTime',NaN,'slope',NaN,'recrossCount',sum(p(1:end-1)>=q & p(2:end)<q),'observationEnd',t(end));
starts=find([p(1)>=q;p(1:end-1)<q & p(2:end)>=q]);
for j=starts(:)'
 if j==1,hit=t(1);br=[t(1) t(1)];slope=NaN;
 else,br=t(j-1:j)';slope=(p(j)-p(j-1))/(t(j)-t(j-1));hit=t(j-1)+(q-p(j-1))/slope;end
 confirm=hit+dwell;if confirm>t(end),continue;end
 ix=t>=hit & t<=confirm;
 % For dwell=0 the bracket already establishes a hit. Floating interpolation
 % may be a few ulps below q and must not turn a reached event into censoring.
 if dwell==0 || (all(p(ix)>=q-1e-12) && interp1(t,p,confirm)>=q-1e-12)
  e.status='reached';e.time=hit;e.bracket=br;e.confirmationTime=confirm;e.slope=slope;return
 end
end
end
