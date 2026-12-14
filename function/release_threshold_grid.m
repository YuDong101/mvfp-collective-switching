function grid=release_threshold_grid(c,Nx,refine)
% Matched basin and half-occupancy brackets on one spatial grid.
s=c.solver; s.xGridN=Nx;
T=c.horizons;
if refine
    T=c.refinementTimes;
    s.odeRelTol=1e-9; s.odeAbsTol=1e-13; s.outputTimeStep=.05;
end
basin=release_basin(c.B,s,c);
pb=basin.midpoint;
br=nan(numel(T),2); P=br;
if ~c.light
    for j=1:numel(T)
        switch c.thresholdSearch
            case 'paper'
                % Pilot localization from the original matched-grid protocol.
                d=c.searchPilot(1)*exp(-c.searchPilot(2)*T(j));
                w=max(.6*d,2e-6);
                for expansion=0:12
                    bounds=max(0,min(1,pb+d+[-w w]));
                    b=release_readout_bracket(c.B,s,T(j),bounds,c.thresholdWidth,max(T));
                    if strcmp(b.status,'bracketed'),break;end
                    w=2*w;
                end
            case 'wide'
                b=release_readout_bracket(c.B,s,T(j),[pb .12],c.thresholdWidth);
            otherwise
                error('MVFP:SearchMode','Unknown threshold search mode.');
        end
        assert(strcmp(b.status,'bracketed') && b.P(1)<.5 && b.P(2)>=.5, ...
            'MVFP:Bracket','Unresolved crossing at Nx=%d, T=%g',Nx,T(j));
        br(j,:)=[b.lower b.upper]; P(j,:)=b.P;
        fprintf('Threshold Nx %d, T %g, bracket [%.12g, %.12g]\n',Nx,T(j),br(j,:));
    end
end
grid=struct('Nx',Nx,'basin',basin,'T',T,'brackets',br,'readouts',P, ...
    'delta',mean(br,2)'-pb,'half',diff(br,1,2)'/2+diff(basin.bracket)/2, ...
    'law',[],'spectrum',[],'search',c.thresholdSearch);
if ~refine
    grid.spectrum=b2_spectrum(c.B,max(201,Nx),1,3);
    assert(strcmp(grid.spectrum.status,'valid'));
end
end
