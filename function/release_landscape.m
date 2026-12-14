function land=release_landscape(o)
n=numel(o.t);land.extrema=nan(n,4);land.barrier=nan(n,2);
for j=1:n
 ex=effective_potential_extrema_from_F(o.F(j),o.par);
 land.extrema(j,:)=[ex.xL ex.xs ex.xR ex.xSingle];
 if isfinite(ex.xs)
  U=effective_potential_from_F([ex.xL ex.xs ex.xR],o.par,o.F(j));
  land.barrier(j,:)=[U(2)-U(1) U(2)-U(3)]/o.par.D;
 end
end
end
