# Flux sampling at 99% of the optimum (HPC run)

Branch `hpc/anaerobic-sampling-99`. The flux sampling of R1 major 5 is repeated with the solution space defined as all flux distributions with at least 99% of the optimal growth (or, where growth is fixed, with glucose uptake within the corresponding bound); `optFrac = 0.99` is the default of `runSampling`, `analyzeSampling`, `makeFigures`, `chain_diagnostics.py` and `paper_figures/sample_array.sh`.

## Requirements

MATLAB (R2024b or later), Gurobi 13.0.2 with licence, the RAVEN toolbox develop3 checkout, and PolytopeSamplerMatlab. Set `RAVEN_ROOT`, `GUROBI_HOME`, `POLYTOPESAMPLER_ROOT`, `MATLAB_PREFDIR` and `YEAST_GEM_ROOT` (the root of this checkout). Python with `numpy`, `h5py` and `arviz` is required for the diagnostics.

## Steps

From `analysis/anaerobic`:

```bash
sbatch -A <account> -t 08:00:00 paper_figures/sample_array.sh        # 148 chains at optFrac 0.99
```

Tasks 0-51 are seed 1 of 4 models x 13 scenarios; tasks 52-147 are seeds 2-4 of 4 models x 8 flux scenarios. Each task writes `results/sampling/<variant>__<scenario>__opt0.99[__seedN].mat`. When all tasks have finished:

```bash
matlab -batch "addpath('common','r1_major5_degeneracy','paper_figures'); analyzeSampling(0.99); makeFigures(0.99)"
python r1_major5_degeneracy/chain_diagnostics.py 0.99
python paper_figures/make_supplementary.py
```

## What to commit

Commit only the small result tables, not the `.mat` sample files (`results/sampling/` is large):

- `r1_major5_degeneracy/results/analysis_opt0.99/*.tsv`
- `r1_major5_degeneracy/results/chains/{diagnostics,quantiles,crps}_opt0.99.tsv`
- `paper_figures/results/` (figures) and `paper_figures/supplementary/` (tables) as regenerated

Report the maximum rank-normalised split R-hat and the minimum bulk and tail effective sample size from `chains/diagnostics_opt0.99.tsv`. The manuscript text in `response/MANUSCRIPT_EDITS.md` marks the values that depend on this run with "[recompute at 99%]": the CRPS per model (Supplementary Table S12), the number of 13C intervals wider than 1% of the glucose uptake, and the variation of growth and of the glycerol, ethanol and CO2 rates between samples.
