## =============================================================================
## Comet assay: beta GLMM of % Tail DNA in single nuclei
##
## Model (chosen by AIC/BIC and residual diagnostics among the models tested):
##   - response   : % Tail DNA of each nucleus, as a proportion (0-1)
##   - family     : beta, logit link (effects are odds ratios)
##   - fixed      : genotype * treatment  (genotype alone if there is one treatment)
##   - random     : (1 | experiment) + (1 | mouse)   mouse nested in experiment
##   - dispersion : one value per mouse (dispformula = ~ mouse)
##
## Input : one <population>_nuclei.csv written by select_nuclei_all.R
##         (";" between columns, "," as decimal mark)
## Output: in the output folder
##         effects.csv          genotype effect (and interaction), 95% CI and P
##         group_estimates.csv  model-estimated % Tail DNA per group, 95% CI
##         model_fit.csv        AIC, BIC, variance components, convergence
##         diagnostics.png      simulated residuals (DHARMa): QQ plot and
##                              residuals vs predicted
##
## Usage : Rscript comet_glmm.R LT_homo_BM_nuclei.csv results_LT_homo_BM
## Packages: install.packages(c("glmmTMB", "emmeans", "DHARMa"))
## =============================================================================

library(glmmTMB)   # GLMM with beta family and dispersion model
library(emmeans)   # contrasts and confidence intervals
library(DHARMa)    # residual diagnostics for GLMMs

args    <- commandArgs(trailingOnly = TRUE)
file    <- if (length(args) >= 1) args[1] else "LT_homo_BM_nuclei.csv"
out_dir <- if (length(args) >= 2) args[2] else "glmm_results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)


## --- 1. Data -----------------------------------------------------------------
dat <- read.csv2(file)

## % Tail DNA as a proportion. The beta distribution does not allow exactly
## 0 or 1, so values are kept within [0.0005, 0.9995].
dat$p <- pmin(pmax(dat$tail_DNA / 100, 0.0005), 0.9995)

## Reference genotype: WT if present (otherwise ER, for the ER population)
ref <- if ("WT" %in% dat$genotype) "WT" else "ER"
dat$genotype   <- relevel(factor(dat$genotype), ref)
dat$experiment <- factor(dat$experiment)
dat$mouse      <- factor(dat$mouse)

## Treatment enters the model only if both levels are present
two_treatments <- length(unique(dat$treatment)) == 2
if (two_treatments) dat$treatment <- factor(dat$treatment, levels = c("untreated", "treated"))
fixed <- if (two_treatments) "genotype * treatment" else "genotype"

cat("Nuclei per mouse:\n"); print(table(dat$mouse, dat$genotype))


## --- 2. Model ----------------------------------------------------------------
f <- as.formula(paste("p ~", fixed, "+ (1 | experiment) + (1 | mouse)"))
m <- glmmTMB(f, family = beta_family(link = "logit"),
             dispformula = ~ mouse, data = dat)
print(summary(m))


## --- 3. Degrees of freedom for CIs and P values --------------------------------
## Genotype and treatment are assigned to mice, so the information comes from
## the mice, not from the nuclei:
##   df = mice - groups - (experiments - 1)
## e.g. 12 mice, 4 groups, 3 experiments -> 6. CIs and P values use a t
## distribution with these df (an approximation; see Methods).
groups   <- if (two_treatments) interaction(dat$genotype, dat$treatment, drop = TRUE) else dat$genotype
n_mice   <- nlevels(dat$mouse)
n_groups <- nlevels(droplevels(factor(groups)))
n_exp    <- nlevels(dat$experiment)
df       <- n_mice - n_groups - (n_exp - 1)
cat("\nMice:", n_mice, "| groups:", n_groups, "| experiments:", n_exp, "| df:", df, "\n")


## --- 4. Effects: genotype vs reference, within each treatment ------------------
## On the logit scale a difference is a log odds ratio; type = "response"
## returns odds ratios (OR > 1: more DNA in the tail than the reference).
by_trt <- if (two_treatments) "treatment" else NULL
e  <- emmeans(m, ~ genotype, by = by_trt, df = df)
ct <- as.data.frame(summary(contrast(e, "trt.vs.ctrl"), infer = TRUE, type = "response"))
ct$comparison <- if (two_treatments) paste0(ct$contrast, ", ", ct$treatment) else as.character(ct$contrast)
effects <- ct[, c("comparison", "odds.ratio", "lower.CL", "upper.CL", "df", "p.value")]

## Interaction: does the genotype effect differ between treated and untreated?
## Ratio of odds ratios = OR(treated) / OR(untreated)
if (two_treatments) {
  e2 <- emmeans(m, ~ genotype * treatment, df = df)
  it <- as.data.frame(summary(contrast(e2, interaction = c("trt.vs.ctrl", "trt.vs.ctrl")),
                              infer = TRUE, type = "response"))
  it$comparison <- "interaction: OR(treated) / OR(untreated)"
  effects <- rbind(effects, it[, c("comparison", "odds.ratio", "lower.CL", "upper.CL", "df", "p.value")])
}
names(effects) <- c("comparison", "odds_ratio", "lower_95", "upper_95", "df", "p_value")
write.csv2(effects, file.path(out_dir, "effects.csv"), row.names = FALSE)
cat("\n=== Effects (odds ratios, 95% CI, P) ===\n"); print(effects, digits = 3)


## --- 5. Model-estimated % Tail DNA per group -----------------------------------
## Back-transformed from the logit scale (x 100 = %). Useful for figures.
g <- as.data.frame(summary(emmeans(m, as.formula(paste("~", fixed)), df = df), type = "response"))
g$tail_DNA_pct <- 100 * g$response
g$lower_95     <- 100 * g$lower.CL
g$upper_95     <- 100 * g$upper.CL
g <- g[, intersect(c("genotype", "treatment", "tail_DNA_pct", "lower_95", "upper_95"), names(g))]
write.csv2(g, file.path(out_dir, "group_estimates.csv"), row.names = FALSE)
cat("\n=== Estimated % Tail DNA per group ===\n"); print(g, digits = 3)


## --- 6. Model fit ----------------------------------------------------------------
vc  <- VarCorr(m)$cond
fit <- data.frame(AIC           = AIC(m),
                  BIC           = BIC(m),
                  sd_experiment = attr(vc$experiment, "stddev"),   # logit scale
                  sd_mouse      = attr(vc$mouse, "stddev"),        # logit scale
                  converged     = m$fit$convergence == 0 && m$sdr$pdHess,
                  df            = df)
write.csv2(fit, file.path(out_dir, "model_fit.csv"), row.names = FALSE)
cat("\n=== Model fit ===\n"); print(fit, digits = 4)
if (!fit$converged) warning("The model did not converge properly: check the data.")


## --- 7. Diagnostics ----------------------------------------------------------------
## Simulated residuals should be uniform if the model fits:
## QQ plot close to the diagonal; residual boxes centred on 0.5.
## With many nuclei the tests on the plot flag small deviations: judge the shape.
png(file.path(out_dir, "diagnostics.png"), width = 10, height = 5, units = "in", res = 120)
plot(simulateResiduals(m, n = 250), title = basename(file))
dev.off()

cat("\nResults written to", normalizePath(out_dir), "\n")