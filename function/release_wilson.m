function s=release_wilson(values)
% Nominal fixed-sample 95% Wilson intervals at the attained sample size.
v=values(:);assert(all(isfinite(v))&&all(v>=0&v<=1));n=numel(v);k=sum(v>=.5);ph=k/n;z=1.959963984540054;
center=(ph+z*z/(2*n))/(1+z*z/n);half=z*sqrt(ph*(1-ph)/n+z*z/(4*n*n))/(1+z*z/n);
s=struct('n',n,'k',k,'probability',ph,'lower',center-half,'upper',center+half, ...
 'halfWidth',half,'mean',mean(v),'SEM',std(v)/sqrt(n),'targetMet',n>=40&&half<=.1&&std(v)/sqrt(n)<=.03);
end
