function out=release_controls(c)
PP=[.06 .08];modes={'full','frozen','uncoupled'};cases=cell(2,2,3);arr=nan(2,2,3);
for i=1:2
 s=c.solver;s.xGridN=c.grids(i);g=mvfp_grid_cache(s);
 for j=1:2
  r=initial_density(g.x,c.A,PP(j),.02,s);F0=c.A.sigma1*trapz(g.x,g.x.*r)+c.A.bias;
  for k=1:3
   o=release_trace(c.A,PP(j),s,0:c.dt:c.T,modes{k});
   if k==1,rr=release_roots(c.A,s.xGridN,c.rootFNodes);pin=rr.P(find(rr.stable,1));
   elseif k==2,rr=mvfp_steady_density_from_F(F0,c.A,g.x);pin=b2_occupancy(g.x,rr,0);
   else,p=c.A;p.sigma1=0;rr=mvfp_steady_density_from_F(p.bias,p,g.x);pin=b2_occupancy(g.x,rr,0);end
   progress=(o.P(2,:)-o.P(2,1))/(pin-o.P(2,1));ev=b2_event(o.t,progress,.5);
   cases{i,j,k}=struct('trace',o,'PInfinity',pin,'progress',progress,'halfProgress',ev);arr(i,j,k)=ev.time;
  end
 end
end
out=struct('cases',{cases},'arrival',arr,'P0',PP,'modes',{modes});
end
