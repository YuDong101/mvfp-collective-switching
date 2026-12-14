function diagnostics=release_threshold_report(c,study,name)
diagnostics=table();
if c.light, return; end
diagnostics=vertcat(study.diagnostics);
held=diagnostics(diagnostics.role=="held_out",:);
fprintf('Held-out max |residual| %.5f%%. Overlap %d/%d, with refinement %d/%d.\n', ...
    max(abs(held.relative_residual_pct)),sum(held.raw_overlap),height(held), ...
    sum(held.refined_overlap),height(held));
writetable(diagnostics,fullfile(c.outputDir,[name '_thresholds.csv']));
end
