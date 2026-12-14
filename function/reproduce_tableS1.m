function out=reproduce_tableS1(c)
PP=[0 .06 .08 .16 .0713];rows=zeros(5,7);caseName={'A';'A';'A';'A';'B'};
for j=1:5
 p=c.A;if j==5,p=c.B;end
 g=mvfp_grid_cache(c.solver);r=initial_density(g.x,p,PP(j),.02,c.solver);
 [xl,xr]=initial_representatives(frozenP_initial_info(PP(j),p),p);m=trapz(g.x,g.x.*r);
 rows(j,:)=[PP(j) b2_occupancy(g.x,r,0) m p.sigma1*m+p.bias xl xr .02];
end
out=array2table(rows,'VariableNames',{'P0','PInitial','M1Initial','FInitial','LeftCenter','RightCenter','Width'});out=addvars(out,caseName,'Before',1,'NewVariableNames','Case');disp(out);
% Runtime output only; no precomputed table is distributed with the source.
writetable(out,fullfile(c.outputDir,'tableS1.csv'));
end
