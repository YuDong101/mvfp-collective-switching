function c=release_config(light)
% All quantities are dimensionless. Formal defaults are used unless requested.
c.light=light;
c.A=struct('u',4,'v',20,'bias',-.5,'D',.005,'sigma1',.5,'sigma2',0);
c.B=c.A; c.B.D=.01; c.B.sigma1=2;
c.solver=struct('xMax',1,'xGridN',2001,'initStd',.02,'thresholdMode','fixed', ...
 'odeRelTol',1e-8,'odeAbsTol',1e-12,'massDiscretization','nodal-control-volume', ...
 'fluxScheme','exponential-fit');
c.grids=[2001 4001]; c.dt=.1; c.T=100; c.longT=200; c.basinT=400;
c.referencePb=.071313232421875; % exact historical preparation reference, displayed .0713
c.basinBracket=[.07130 .07133]; c.basinWidth=6e-7; c.thresholdWidth=6.25e-7;
c.horizons=[40 45 50 55 60 65 70 75 80 90 100];
% The pilot locates search intervals only. Predictions use fresh spectral
% rates and the two measured calibration offsets, never these pilot values.
c.thresholdSearch='paper'; % 'wide' for an independent search from the basin
c.searchPilot=[.0261892420059655 .0916155368345324];
c.refinementTimes=[60 75];
c.modalOffsets=1e-5*[1 2 4 8 16 32]; c.arrivalOffsets=1e-5*[-1 1 2 4 8];
c.caseAP0=[0 .04 .06 .0647 .07 .08 .10 .16];
c.fig1P0=unique([linspace(0,1,501) .06 .0647 .07 .08 .09]); c.mfptN=20001;
c.branchSigma=unique([logspace(-2,1,96) linspace(2,6,81)]);
c.branchFocus=linspace(1,4,121);
% Figure 6 refines the adjacent preparations 0.0704 and 0.08.
c.energyBasinBracket=[.0704 .08]; c.energyBasinWidth=1e-6;
c.basinP0=[0 .05 .06 .065 .068 .0695 .07 .0703 .0705 .0707 .071 .0713 .0715 .072 .075 .08 .1];
c.regimeD=unique([logspace(-3,0,121) .005 .01 .02 .1]); c.rootFNodes=801;
c.particleN=[1000 4000 16000]; c.particleP0=[.070 .071 .072];
c.particleCounts=[160 160 160;160 160 160;80 160 96];
c.particleDt=.005; c.legacyParticleDt=.02; c.legacyParticleR=30;
c.exportSVG=false; c.visible='off';
if light
 c.solver.xGridN=101; c.solver.odeRelTol=1e-5; c.solver.odeAbsTol=1e-9;
 c.grids=[101 151]; c.dt=.5; c.T=4; c.longT=6; c.basinT=8;
 c.fig1P0=linspace(0,1,11); c.mfptN=301;
 c.branchSigma=unique([logspace(-2,1,9) .5 2 4]); c.branchFocus=linspace(1,4,5);
 c.caseAP0=[0 .08 .16]; % Figure 6 refines the adjacent preparations 0.0704 and 0.08.
c.energyBasinBracket=[.0704 .08]; c.energyBasinWidth=1e-6;
c.basinP0=[0 .07 .08 .1];
 c.regimeD=[.005 .01 .1]; c.rootFNodes=121;
 c.particleN=[1000 1000 1000]; c.particleCounts=2*ones(3); c.legacyParticleR=2;
end
end
