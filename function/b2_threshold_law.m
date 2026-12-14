function out=b2_threshold_law(Pb,calibrationMid,times,lambda,PbHalf,calHalf,lambdaChange)
% Geometric amplitude fitted ONLY to T50/55; Pb is common to both deltas.
calT=[50 55];delta=calibrationMid(:)'-Pb;assert(all(delta>0));
A=exp(mean(log(delta)+lambda*calT));times=times(:)';dp=A*exp(-lambda*times);
pred=Pb+dp;lo=inf(size(times));hi=-lo;
for sPb=[-1 1],for s1=[-1 1],for s2=[-1 1],for sl=[-1 1]
 pb=Pb+sPb*PbHalf;cal=calibrationMid(:)'+[s1 s2].*calHalf(:)';lam=lambda+sl*lambdaChange;
 dd=cal-pb;assert(all(dd>0),'Unresolved calibration offset');aa=exp(mean(log(dd)+lam*calT));yy=pb+aa*exp(-lam*times);lo=min(lo,yy);hi=max(hi,yy);
end,end,end,end
out=struct('calibrationTimes',calT,'A',A,'times',times,'deltaPrediction',dp,'thresholdPrediction',pred,'predictedThresholdLower',lo,'predictedThresholdUpper',hi,'dThreshold_dPb',1-dp*.5*sum(1./delta),'dThreshold_dLambda',-(times-mean(calT)).*dp,'commonPbCornerPropagation',true,'uncertaintyMeaning','Deterministic localization plus observed spectral change envelope; not confidence or continuum bounds');
end
