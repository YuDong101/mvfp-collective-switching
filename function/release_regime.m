function out=release_regime(c)
% Port of the verified Boltzmann residual/derivative root construction.
D=c.regimeD;x=linspace(-1,1,c.solver.xGridN)';rows=nan(numel(D),4);
for j=1:numel(D)
 p=c.B;p.D=D(j);
 sl=fzero(@(s)leftgap(s,p,x),[0 2],optimset('TolX',1e-10));
 sg=linspace(1,12.5,45);vv=arrayfun(@(s)peakval(s,p,x),sg);k=find(vv(1:end-1)<0 & vv(2:end)>=0,1);
 sn=NaN;sr=NaN;
 if ~isempty(k)
  sn=fzero(@(s)peakval(s,p,x),sg(k:k+1),optimset('TolX',1e-10));
  [~,fp]=peak(sn,p,x);
  if sn<4 && abs(fp)<fold(sn)
   hi=min(4-1e-4,3);
   if hi>sn+1e-5
    ga=rightgap(sn+1e-5,p,x);gb=rightgap(hi,p,x);
    if ga*gb<0,sr=fzero(@(s)rightgap(s,p,x),[sn+1e-5 hi],optimset('TolX',1e-10));end
   end
  end
 end
 rows(j,:)=[D(j) sl sn sr];
 fprintf('Regime boundary D row %d/%d\n',j,numel(D));
end
if ~c.light
 dp=exp(fzero(@(ld)pinch(exp(ld),c.B,x),log([.015 .035]),optimset('TolX',1e-10)));
 pp=c.B;pp.D=dp;[sn,~]=snsolve(pp,x);sl=fzero(@(s)leftgap(s,pp,x),[0 2]);
 rows(end+1,:)=[dp sl sn sn];
 de=exp(fzero(@(ld)exitgap(exp(ld),c.B,x),log([.08 .25]),optimset('TolX',1e-10)));
 pp.D=de;sl=fzero(@(s)leftgap(s,pp,x),[0 2]);rows(end+1,:)=[de sl 10 NaN];
 rows=sortrows(rows,1);D=rows(:,1)';
end
out=struct('D',D,'boundaries',rows,'definition','full MVFP saddle-node and branch-conditioned well folds; no stored phase data');
end
function v=fold(s),v=2*max(4-s,0)^1.5/(3*sqrt(60));end
function v=leftgap(s,p,x)
p.sigma1=s;f=fzero(@(f)res(f,p,x),[-s-.55 0]);v=abs(f)-fold(s);
end
function v=rightgap(s,p,x)
p.sigma1=s;[pv,fp]=peak(s,p,x);if ~isfinite(fp)||pv<0,v=-1;return;end
fr=fzero(@(f)res(f,p,x),[fp s-.4]);v=abs(fr)-fold(s);
end
function v=peakval(s,p,x),[v,~]=peak(s,p,x);end
function [v,f]=peak(s,p,x)
p.sigma1=s;fg=linspace(-.15,max(.8,min(s-.4,s*.65+.3)),121);
[m,m2]=moments(fg,p,x);d=s*(m2-m.^2)/p.D-1;ix=find(d(1:end-1)>0 & d(2:end)<=0);v=-1;f=NaN;
for j=ix
 z=fzero(@(ff)der(ff,p,x),fg(j:j+1),optimset('TolX',1e-12));r=res(z,p,x);
 if r>v,v=r;f=z;end
end
end
function r=res(f,p,x),m=moments(f,p,x);r=p.sigma1*m+p.bias-f;end
function d=der(f,p,x),[m,m2]=moments(f,p,x);d=p.sigma1*(m2-m*m)/p.D-1;end
function [m,m2]=moments(F,p,x)
U=-.5*(p.u-p.sigma1)*x.^2+.25*p.v*x.^4-x*F(:)';z=-U/p.D;z=z-max(z,[],1);q=exp(z);Z=trapz(x,q,1);
m=trapz(x,x.*q,1)./Z;m2=trapz(x,x.^2.*q,1)./Z;
end
function [sn,fp]=snsolve(p,x)
sg=linspace(1,12.5,45);vv=arrayfun(@(s)peakval(s,p,x),sg);k=find(vv(1:end-1)<0 & vv(2:end)>=0,1);assert(~isempty(k));
sn=fzero(@(s)peakval(s,p,x),sg(k:k+1),optimset('TolX',1e-10));[~,fp]=peak(sn,p,x);
end
function v=pinch(D,p,x),p.D=D;[s,f]=snsolve(p,x);v=abs(f)-fold(s);end
function v=exitgap(D,p,x),p.D=D;v=peakval(10,p,x);end
