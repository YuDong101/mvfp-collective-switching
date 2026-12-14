function out=release_threshold_study(c)
% Compute both grids before propagating common basin and rate uncertainty.
for j=1:2
    grids(j)=release_threshold_grid(c,c.grids(j),false); %#ok<AGROW>
end
if c.light, out=grids; return; end
refinement=release_threshold_grid(c,c.grids(1),true);
out=release_threshold_summary(grids,refinement);
end
