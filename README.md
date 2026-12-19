# Comet assay analysis

Code and data for the comet assay analyses reported in (Iglesias et al, 2027).

Each analysis compares genotypes within one haematopoietic population, using
% Tail DNA measured in individual nuclei. The statistical model and the
nucleus selection rule are described under **Methods** below.

## Contents

```
comet_glmm.R        fits the model and writes the result tables and diagnostics
comet_superplot.R   draws the SuperPlots from the model results
data/               one input file per population (see Data format)
results/            output of the two scripts, one folder per analysis
```

## Data format

One row per nucleus. Columns are separated by `;` and the decimal mark is `,`
(read in R with `read.csv2`).

| Column | Description |
| --- | --- |
| `population` | Cell population analysed (e.g. LT, HPC, ProB) |
| `experiment` | Independent experiment, `E1`, `E2`, … |
| `mouse` | Internal mouse identifier, `M001`, `M002`, … |
| `group` | Genotype and treatment combined (e.g. `KOpIpC`) |
| `genotype` | `WT`, `Het`, `KO`, `ER` or `ER_het` |
| `treatment` | `untreated` or `treated` |
| `nucleus` | Internal nucleus identifier, unique within a population |
| `tail_DNA` | % Tail DNA of the nucleus (0–100) |
| `OTM` | Olive tail moment of the nucleus |

Mouse and nucleus identifiers are internal to this dataset and are assigned in
order of experiment and group. The same animal keeps the same identifier
across populations.

## Reproducing the analysis

Requires R with `glmmTMB`, `emmeans`, `DHARMa` and `ggplot2`:

```r
install.packages(c("glmmTMB", "emmeans", "DHARMa", "ggplot2"))
```

Run the model first, then the figures, giving the same output folder to both:

```sh
Rscript comet_glmm.R      data/LT_homo_nuclei.csv  results/homo/LT
Rscript comet_superplot.R data/LT_homo_nuclei.csv  results/homo/LT
```

`comet_glmm.R` writes `effects.csv` (odds ratios, 95% confidence intervals and
P values), `group_estimates.csv` (model-estimated % Tail DNA per group),
`model_fit.csv` (AIC, BIC, variance components, degrees of freedom) and
`diagnostics.png` (simulated residuals). `comet_superplot.R` writes
`superplot_all_groups.png` and, for 2 × 2 designs, `superplot_treated.png`.

Both scripts adapt to the design of the input file. Treatment is included only
where both levels are present, and the degrees of freedom are derived from the
number of mice, groups and experiments in that file.

## Methods

**Statistical analysis of comet assay data.** The mouse was treated as the
experimental unit; nuclei were analysed as repeated measurements within mice and
never as independent replicates. For each mouse (one slide per mouse) a fixed
set of 150 nuclei was analysed, selected before analysis to avoid gel-edge
artefacts: with nuclei ordered by image acquisition, the first 150 nuclei of the
last third of the slide were taken, or the last 150 when the last third
contained fewer; slides with 150 scored nuclei or fewer were used in full.

% Tail DNA was analysed at the level of individual nuclei with a beta
generalised linear mixed model (logit link) including genotype, treatment and
their interaction as fixed effects (genotype alone where only one treatment
level was available), random intercepts for experiment and for mouse, and a
mouse-specific dispersion parameter (`glmmTMB`). This specification was selected
among identity, log, logit and probit links, two random-effect structures and
three dispersion models by AIC and BIC and by inspection of simulated residuals
(`DHARMa`); conclusions were unchanged across link functions and across a
parallel analysis of per-mouse median % Tail DNA. Effects are reported as odds
ratios with 95% confidence intervals, estimated with `emmeans`; P values are
reported as supporting information.

Because genotype and treatment are assigned at the level of the animal,
confidence intervals and P values were computed from a t distribution with
degrees of freedom derived from the number of mice (mice − groups −
[experiments − 1]), giving 2 to 6 residual degrees of freedom depending on the
population; these are approximations. Each analysis comprised 6 to 12 mice from
2 to 4 independent experiments, with 150 nuclei per mouse. Residual diagnostics
showed a systematic deviation in the central part of the distribution in all
populations, consistent with the bimodal distribution of % Tail DNA among
nuclei. No correction for multiple populations was applied: LT-HSCs were the
pre-specified population of interest and the remaining populations are reported
descriptively. Analyses were performed in R (version 4.5.0) with `glmmTMB`
(1.1.15.2), `emmeans` (2.0.5) and `DHARMa` (0.5.1).

## Citation

This repository accompanies a manuscript in preparation (Iglesias et al, 2027).

## License

Code (`comet_glmm.R`, `comet_superplot.R`) is released under the MIT License
(see `LICENSE`). The data files in `data/` are released under CC BY 4.0
(see `LICENSE-DATA`).
