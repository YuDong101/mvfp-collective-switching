function out=b2_spectrum(par,Nx,L,k)
% Sparse full-feedback operator on exact quadrature-mass tangent space.
% Householder H sends sqrt(w)/norm(sqrt(w)) to e_n. First n-1 H columns
% span zero mass. Shift-invert uses sparse A and Sherman-Morrison, never J.
g=mvfp_grid_cache(struct('xMax',L,'xGridN',Nx,'massDiscretization','nodal-control-volume','fluxScheme','exponential-fit'));
F=fzero(@(f)res(f,par,g.x),[.03 .06],optimset('TolX',1e-14));
[rho,m,m2]=mvfp_steady_density_from_F(F,par,g.x);lin=mvfp_revision_fitted_linearization(g,rho,par);
sw=sqrt(g.w);a=sw/norm(sw);v=a;v(end)=v(end)-1;v=v/norm(v);
H=@(z)z-2*v*(v'*z);expand=@(z)H([z;zeros(1,size(z,2))]);
restrict=@(z)first(H(z),Nx-1);
sigma=.2;D=decomposition(lin.A-sigma*speye(Nx),'lu');Dt=decomposition(lin.A'-sigma*speye(Nx),'lu');
u=D\lin.b;ut=Dt\lin.c;den=1+lin.c'*u;dent=1+lin.b'*ut;
assert(abs(den)>1e-12 && abs(dent)>1e-12,'Singular low-rank resolvent');
invR=@(z)sm(D,u,lin.c,den,z);invL=@(z)sm(Dt,ut,lin.b,dent,z);
op=@(z)restrict(sw.*invR(expand(z)./sw));
opt=@(z)restrict(invL(sw.*expand(z))./sw);
eo=struct('tol',1e-11,'maxit',2000,'p',min(Nx-1,max(24,4*k+4)),'v0',sin((1:Nx-1)')); 
[V,E,flag]=eigs(op,Nx-1,k,'largestabs',eo);lam=sigma+1./diag(E);
[~,ord]=sort(real(lam),'descend');lam=lam(ord);V=V(:,ord);
[W,EL,flagL]=eigs(opt,Nx-1,k,'largestabs',eo);ll=sigma+1./diag(EL);
right=expand(V)./sw;left=zeros(Nx,k);rr=zeros(1,k);lr=rr;mass=rr;pair=rr;leftMass=rr;fullLeft=rr;gauge=rr;
for j=1:k
 [dif,idx]=min(abs(ll-conj(lam(j))));assert(dif<1e-6,'Unpaired left mode');
 q=sw.*expand(W(:,idx));e=right(:,j);e=e/sum(g.w.*abs(e));q=q/conj(q'*e);right(:,j)=e;
 rr(j)=sum(g.w.*abs(lin.apply(e)-lam(j)*e))/max(sum(g.w.*abs(lam(j)*e)),realmin);
 % Adjoint residual is projected: unrestricted adjoint may have a mass covector.
 r=lin.A'*q+lin.c*(lin.b'*q)-conj(lam(j))*q;
 lr(j)=norm(restrict(r./sw))/max(norm(conj(lam(j))*q./sw),realmin);
 mass(j)=abs(g.w'*e);pair(j)=abs(q'*e-1);leftMass(j)=abs(a'*(q./sw));
 % Lift the tangent-space adjoint to a genuine full-space adjoint by adding
 % its constant mass covector. This leaves zero-mass quadrature pairing fixed.
 alpha=(g.w'*r)/(g.w'*g.w);gauge(j)=alpha/conj(lam(j));q=q+gauge(j)*g.w;
 fullLeft(j)=norm(lin.A'*q+lin.c*(lin.b'*q)-conj(lam(j))*q)/max(norm(conj(lam(j))*q),realmin);
 left(:,j)=q./g.w;pair(j)=abs(q'*e-1);
end
Jrho=lin.apply(rho);zeroResidual=sum(g.w.*abs(Jrho));
out=struct('status','valid','par',par,'Nx',Nx,'L',L,'F',F,'rho',rho,'x',g.x,'w',g.w,'mean',m,'variance',m2-m*m, ...
 'lambdaReal',real(lam),'lambdaImag',imag(lam),'right',right,'left',left,'rightRelativeResidual',rr,'leftProjectedRelativeResidual',lr, ...
 'massDefect',mass,'pairingDefect',pair,'leftMassGaugeDefect',leftMass,'leftFullRelativeResidual',fullLeft,'leftMassGaugeCorrection',gauge,'eigsFlag',flag,'eigsLeftFlag',flagL, ...
 'excludedMassZeroModeResidual',zeroResidual,'massConservationDefect',norm(g.w'*lin.A,inf)+abs(g.w'*lin.b), ...
 'stableModeIdentity','Three modes nearest shift=.2, positive mode then leading negative modes; matched Nx201 full-spectrum validation required', ...
 'positiveModesAmongComputed',sum(real(lam)>1e-7),'completePositiveCountCertified',false,'massZeroModeExplicitlyExcluded',true);
if flag~=0||flagL~=0||max(rr)>1e-7||max(lr)>1e-7||max(fullLeft)>1e-7||max(pair)>1e-6||max(mass)>1e-8,out.status='failed-spectral-gate';end
if Nx<=201
 Q=null(sw');J=full(lin.A)+lin.b*lin.c';ev=eig(Q'*(sw.*J./sw')*Q);[~,o]=sort(real(ev),'descend');ev=ev(o);
 out.lowNxFullEigenvalues=ev;out.lowNxLeadingDifference=max(abs(ev(1:k)-lam));out.completePositiveCountCertified=true;out.fullPositiveCount=sum(real(ev)>1e-7);
end
end
function y=first(y,n),y=y(1:n,:);end
function y=sm(D,u,c,den,z),y=D\z;y=y-u*((c'*y)/den);end
function r=res(f,p,x),[~,m]=mvfp_steady_density_from_F(f,p,x);r=p.sigma1*m+p.bias-f;end
