function out=release_threshold_summary(grids,refinement)
% Use the same basin midpoint in the calibration and the prediction.
out=grids;
T=grids(1).T;
assert(isequal(grids(2).T,T) && isequal(grids(1).Nx,refinement.Nx));
[found,idx]=ismember(refinement.T,T); assert(all(found));
change=abs(refinement.delta-grids(1).delta(idx));
timeAllowance=repmat(max(change),size(T));
timeAllowance(idx)=change;
spatial=abs(grids(1).delta-grids(2).delta);
rateShift=abs(grids(1).spectrum.lambdaReal(1)-grids(2).spectrum.lambdaReal(1));
cal=ismember(T,[50 55]); test=ismember(T,[60 65 70 75]);
assert(isequal(T(cal),[50 55]) && nnz(test)==4);
for j=1:2
    z=grids(j);
    mid=mean(z.brackets,2)';
    width=diff(z.brackets,1,2)'/2;
    L=b2_threshold_law(z.basin.midpoint,mid(cal),T,z.spectrum.lambdaReal(1), ...
        diff(z.basin.bracket)/2,width(cal),rateShift);
    out(j).law=L;
    out(j).timeRefinement=struct('T',refinement.T,'deltaChange',change);
    floorWidth=z.half+spatial+timeAllowance;
    out(j).floor=floorWidth;
    out(j).resolved=z.delta>5*floorWidth;
    low=z.brackets(:,1); high=z.brackets(:,2);
    pLo=L.predictedThresholdLower(:); pHi=L.predictedThresholdUpper(:);
    extra=spatial(:)+timeAllowance(:);
    raw=low<=pHi & high>=pLo;
    expanded=low<=pHi+extra & high>=pLo-extra;
    residual=100*(z.delta-L.deltaPrediction)./z.delta;
    role=repmat("additional",numel(T),1);
    role(cal)="calibration"; role(test)="held_out";
    col=@(v)repmat(v,numel(T),1);
    out(j).diagnostics=table(col(z.Nx),T(:),role,col(z.basin.bracket(1)), ...
        col(z.basin.bracket(2)),col(z.basin.midpoint),col(z.spectrum.lambdaReal(1)), ...
        col(L.A),low,high,z.delta(:),L.deltaPrediction(:),residual(:), ...
        spatial(:),timeAllowance(:),floorWidth(:),z.delta(:)./floorWidth(:), ...
        pLo,pHi,raw,expanded,'VariableNames',{'Nx','T','role','Pb_lo','Pb_hi', ...
        'Pb_mid','lambda_u','A','P0c_lo','P0c_hi','delta','pred_delta', ...
        'relative_residual_pct','grid_shift','temporal_change','floor', ...
        'delta_over_floor','threshold_prediction_lo','threshold_prediction_hi', ...
        'raw_overlap','refined_overlap'});
end
end
