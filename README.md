# From slow redistribution to collective switching: self-consistent feedback and state selection

Run any entry in MATLAB R2024b (base MATLAB). Each script computes its results from the model and writes to `generated_figures/`. No input files are needed.

```matlab
run('fig4.m')
run('fig7.m')
run('tableS1.m')
```

| Script | Output |
| --- | --- |
| `fig1.m` | Frozen potentials, barriers and first-passage times |
| `fig2.m` | Feedback dynamics and shared-density controls |
| `fig3.m` | Diffusion control and burst timing |
| `fig4.m` | Finite-time occupancy, thresholds and first arrivals |
| `fig5.m` | Stationary branches and conditioned potentials |
| `fig6.m` | Free energy, basin selection and residence times |
| `fig7.m` | Regimes, modal projections and threshold scaling |
| `fig8.m` | Particle comparisons, endpoint maps and finite-size scaling |
| `figS1.m` | Threshold residuals, modal decay and spectral convergence |
| `figS2.m` | Control progress and event ordering |
| `figS3.m` | Readout sensitivity |
| `figS4.m` | Endpoint maps by initial weight |
| `tableS1.m` | Preparation table and two right-basin checks from Sec. S5 |

Figures are exported as PDF and PNG. The workspace variable `result` contains the numerical output. Figures 7 and S1 also write the 22 matched-grid tests to CSV. Common settings are in `function/release_config.m`.

Allow seconds to a few minutes per short entry and about 15–30 minutes each for Figures 7 and S1. Estimated serial times are about 24 hours for Figure 8 and 1–2 hours for Figure S4. Figure 8 includes the five deterministic maps used in Figure S4.

For a quick test with smaller grids and samples, use the following commands. Test outputs go to `generated_figures/light/`.

```matlab
MVFP_LIGHT_VALIDATION = true;
run('fig8.m')
clear MVFP_LIGHT_VALIDATION
```
