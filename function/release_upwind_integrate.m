function [t,rho]=release_upwind_integrate(g,p,times,rho0,c,Ffixed)
% Algebraic field keeps the ORIGINAL upwind spatial RHS with sparse Newton.
n=numel(g.x); F0=p.sigma1*(g.wx'*rho0)/(g.w'*rho0)+p.bias;
if ~isempty(Ffixed)
 op=odeset('RelTol',c.odeRelTol,'AbsTol',c.odeAbsTol,'Jacobian',operator(g,p,Ffixed));
 [t,rho]=ode15s(@(~,r)mvfp_rhs_fixed_feedback(g,r,p,Ffixed),times,rho0,op); return
end
op=odeset('RelTol',c.odeRelTol,'AbsTol',c.odeAbsTol, ...
 'Mass',spdiags([ones(n,1);0],0,n+1,n+1),'MassSingular','yes', ...
 'MStateDependence','none','Jacobian',@(~,y)jac(g,p,y));
[t,y]=ode15s(@(~,y)rhs(g,p,y),times,[rho0;F0],op); rho=y(:,1:n);
end
function z=rhs(g,p,y)
r=y(1:end-1); z=[mvfp_rhs_fixed_feedback(g,r,p,y(end));p.sigma1*(g.wx'*r)/(g.w'*r)+p.bias-y(end)];
end
function J=jac(g,p,y)
r=y(1:end-1);n=numel(r);F=y(end);A=operator(g,p,F);
b=(p.u-p.sigma1)*g.x-p.v*g.x.^3+F;bf=(b(1:end-1)+b(2:end))/2;
rf=r(1:end-1);rf(bf<0)=r(find(bf<0)+1);
dv=[-rf(1)/g.w(1);(rf(1:end-1)-rf(2:end))./g.w(2:end-1);rf(end)/g.w(end)];
m=g.w'*r;M=g.wx'*r/m;cv=p.sigma1*g.w.*(g.x-M)/m;
J=[A sparse(dv);sparse(cv') -1];assert(all(size(J)==n+1));
end
function A=operator(g,p,F)
n=numel(g.x);b=(p.u-p.sigma1)*g.x-p.v*g.x.^3+F;bf=(b(1:end-1)+b(2:end))/2;
face=sparse([(1:n-1)';(1:n-1)'],[(1:n-1)';(2:n)'], ...
 [max(bf,0)+p.D/g.dx;min(bf,0)-p.D/g.dx],n-1,n);
div=sparse([(1:n-1)';(2:n)'],[(1:n-1)';(1:n-1)'],[-1./g.w(1:n-1);1./g.w(2:n)],n,n-1);
A=div*face;
end
