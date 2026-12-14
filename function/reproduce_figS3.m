function out=reproduce_figS3(c)
[f,ax]=release_canvas(1,2,c);dd=c.arrivalOffsets;tr=cell(size(dd));arr=nan(3,3,numel(dd));slopes=nan(3,3);
for k=1:numel(dd)
 a=release_trace(c.B,c.referencePb+dd(k),c.solver,0:c.dt:c.longT);tr{k}=a;
 for i=1:3,for j=1:3,q=[.4 .5 .6];e=b2_event(a.t,a.P(i,:),q(j));arr(i,j,k)=e.time;end,end
end
cols=lines(3);mk={'o','s','^'};ls={'-','--',':'};
for i=1:3,for j=1:3
 y=squeeze(arr(i,j,:))';ix=dd>0 & isfinite(y);
 plot(ax(1),log(dd(ix)),y(ix),mk{j},'Color',cols(i,:));
 if nnz(ix)>=3,b=polyfit(log(dd(ix)),y(ix),1);slopes(i,j)=b(1);plot(ax(1),log(dd(ix)),polyval(b,log(dd(ix))),ls{j},'Color',cols(i,:));end
end,end
xlabel(ax(1),'Log positive preparation offset');ylabel(ax(1),'Arrival time');
hh=gobjects(1,6);seps=[-.02 0 .02];qs=[.4 .5 .6];labels=cell(1,6);
for j=1:3,hh(j)=plot(ax(1),NaN,NaN,'-','Color',cols(j,:));labels{j}=sprintf('Separator %.2f',seps(j));hh(j+3)=plot(ax(1),NaN,NaN,mk{j},'Color','k');labels{j+3}=sprintf('Level %.1f',qs(j));end
lg=legend(ax(1),hh,labels,'FontSize',5.8,'NumColumns',1,'Location','northeast','Box','off');lg.ItemTokenSize=[11 7];
basin=release_basin(c.B,c.solver,c);scan=linspace(basin.bracket(1),basin.bracket(2),101);sens=nan(size(scan));yy=squeeze(arr(2,2,:))';
for j=1:numel(scan)
 delta=c.referencePb+dd-scan(j);ix=dd>0 & delta>0 & isfinite(yy);
 if nnz(ix)>=3,b=polyfit(log(delta(ix)),yy(ix),1);sens(j)=b(1);end
end
hs=plot(ax(2),(scan-c.referencePb)*1e7,sens);sp=b2_spectrum(c.B,max(201,c.solver.xGridN),1,3);hr=yline(ax(2),-1/sp.lambdaReal(1),'--');
for i=1:3,for j=1:3,plot(ax(2),(3*(i-1)+j-5)*.04,slopes(i,j),mk{j},'Color',cols(i,:));end,end
xlabel(ax(2),'Reference shift (10^{-7})');ylabel(ax(2),'Arrival-time slope');
hf=plot(ax(2),NaN,NaN,'ko');legend(ax(2),[hs hr hf],{'Basin bracket scan','Independent inverse rate','Nine readout fits'},'FontSize',5.5,'Location','southeast');
release_export(f,'figS3',c);out=struct('referencePb',c.referencePb,'traces',{tr},'arrivals',arr,'slopes',slopes,'newBasin',basin,'sensitivity',sens,'spectrum',sp,'figure',f);
end
