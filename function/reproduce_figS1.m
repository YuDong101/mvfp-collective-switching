function out=reproduce_figS1(c,study,modal)
if nargin<2,study=release_threshold_study(c);end
if nargin<3,modal=release_modal(c);end
diagnostics=release_threshold_report(c,study,'figS1');
[f,ax]=release_canvas(1,3,c);
if ~c.light
    xregion(ax(1),60,75,'FaceColor',[.79 .86 .94],'FaceAlpha',.45, ...
        'HandleVisibility','off','Tag','HeldOutWindow');
end
cc=[0 .447 .698;.835 .369 0];hh=gobjects(1,2);
for j=1:2
 z=study(j);
 if ~isempty(z.law)
  resid=(z.delta-z.law.deltaPrediction)./z.delta;
  lo=(z.brackets(:,1)'-z.law.predictedThresholdUpper)./z.delta;
  hi=(z.brackets(:,2)'-z.law.predictedThresholdLower)./z.delta;
  for k=1:numel(z.T),plot(ax(1),z.T(k)*[1 1],symlog(100*[lo(k) hi(k)]),'-','Color',cc(j,:),'HandleVisibility','off');end
  hh(j)=plot(ax(1),z.T,symlog(100*resid),'o-','MarkerSize',3,'Color',cc(j,:),'DisplayName',sprintf('Nx=%d',z.Nx));
 end
end
ticks=[-10 -1 -.1 0 .1 1 10];set(ax(1),'YTick',symlog(ticks),'YTickLabel',string(ticks));yline(ax(1),0,':','HandleVisibility','off');xlabel(ax(1),'Horizon');ylabel(ax(1),'Relative residual (%)');
if all(isgraphics(hh))
    lg=legend(ax(1),hh,{sprintf('N_x %d',study(1).Nx),sprintf('N_x %d',study(2).Nx)}, ...
        'Location','southwest','Box','off','FontSize',6,'AutoUpdate','off');
    lg.ItemTokenSize=[11 7];
    ylim(ax(1),[-4.7 3.7]);
end
starts=nan(1,numel(modal.cases));
for j=1:numel(modal.cases)
 z=modal.cases{j};rank=mod(j-1,6)+1;side=ceil(j/6);col=[0 .447 .698];if side==2,col=[.835 .369 0];end
 marks={'o','s'};
 if ~isempty(z.window.indices),ix=z.window.indices(1);starts(j)=z.t(ix);plot(ax(2),rank+(side-1)*.14,100*z.residualRatio(ix),marks{side},'MarkerSize',3,'Color',col);end
 plot(ax(2),rank+(side-1)*.14,100*interp1(z.t,z.residualRatio,10),'x','MarkerSize',3,'Color',col);
 plot(ax(2),rank+(side-1)*.14,100*interp1(z.t,z.residualRatio,12),'+','MarkerSize',3,'Color',col);
end
xlabel(ax(2),'Offset rank');ylabel(ax(2),'Single-mode L1 residual (%)');
mh=gobjects(1,4);mh(1)=plot(ax(2),NaN,NaN,'o','Color',cc(1,:));mh(2)=plot(ax(2),NaN,NaN,'s','Color',cc(2,:));mh(3)=plot(ax(2),NaN,NaN,'kx');mh(4)=plot(ax(2),NaN,NaN,'k+');
lg=legend(ax(2),mh,{'Lower start','Upper start','t=10','t=12'},'FontSize',5.5,'Location','best','NumColumns',2,'Box','off');lg.ItemTokenSize=[10 6];
NN=[201 1001 2001 4001];if c.light,NN=[101 151 201 251];end
lambda=zeros(size(NN));spectra=cell(size(NN));
for j=1:numel(NN)
 ix=find([study.Nx]==NN(j),1);
 if ~isempty(ix)&&study(ix).spectrum.Nx==NN(j),sp=study(ix).spectrum;else,sp=b2_spectrum(c.B,NN(j),1,3);end
 assert(strcmp(sp.status,'valid'));spectra{j}=sp;lambda(j)=sp.lambdaReal(1);
end
dx=2./(NN-1);fit=polyfit(dx(end-1:end).^2,lambda(end-1:end),1);rich=fit(2);
plot(ax(3),dx.^2*1e4,(lambda-rich)*1e6,'o-');xlabel(ax(3),'Squared grid spacing (10^{-4})');ylabel(ax(3),'Eigenvalue shift (10^{-6})');
expanded=[];
if ~c.light
    expanded=b2_spectrum(c.B,3001,1.5,3);
    assert(strcmp(expanded.status,'valid'));
end
release_export(f,'figS1',c);out=struct('diagnostics',diagnostics,'expanded',expanded,'threshold',study,'modal',modal,'windowStartTimes',starts,'spectra',{spectra},'lambda',lambda,'richardsonOrder2',rich,'figure',f);
end
function y=symlog(x)
% Piecewise linear inside 0.1%, logarithmic outside; monotone and odd.
y=x/.1;ix=abs(x)>.1;y(ix)=sign(x(ix)).*(1+log10(abs(x(ix))/.1));
end
