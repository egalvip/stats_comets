## =============================================================================
## Comet assay: SuperPlots for one population
##
## Run comet_glmm.R first: this script uses its results, so the figures show
## exactly the estimates of the model.
##
##   Small points : % Tail DNA of single nuclei, coloured by experiment
##   Large symbols: median of each mouse; lines join mice of the same experiment
##   Black bar    : % Tail DNA estimated by the GLMM for each group, with 95% CI
##   Brackets     : genotype vs reference within each treatment: odds ratio and P
##
## Input : <population>_nuclei.csv (from select_nuclei_all.R) and the folder
##         written by comet_glmm.R for that population
## Output: in that folder
##         superplot_all_groups.png   every group of the population
##         superplot_treated.png      treated groups only (2 x 2 designs)
##
## Usage : Rscript comet_superplot.R LT_homo_BM_nuclei.csv results_LT_homo_BM
## Packages: install.packages("ggplot2")
## =============================================================================

library(ggplot2)

args    <- commandArgs(trailingOnly = TRUE)
file    <- if (length(args) >= 1) args[1] else "LT_homo_BM_nuclei.csv"
res_dir <- if (length(args) >= 2) args[2] else "glmm_results"


## --- 1. Data and model results -----------------------------------------------
nuc     <- read.csv2(file)
effects <- read.csv2(file.path(res_dir, "effects.csv"))
est     <- read.csv2(file.path(res_dir, "group_estimates.csv"))

two_treatments <- length(unique(nuc$treatment)) == 2
ref <- if ("WT" %in% nuc$genotype) "WT" else "ER"            # reference genotype, as in comet_glmm.R

## x-axis label of each group
labels <- c(WT = "WT", WTpIpC = "WT\n+ pIpC", Het = "Het", HetpIpC = "Het\n+ pIpC",
            KO = "KO", KOpIpC = "KO\n+ pIpC", ER = "ER", ERhet = "ER het")

## group order on the x axis: untreated before treated, reference genotype first
grp <- unique(nuc[, c("group", "genotype", "treatment")])
grp <- grp[order(grp$treatment != "untreated", grp$genotype != ref), ]
nuc$group <- factor(nuc$group, levels = grp$group)

## one value per mouse: median of its nuclei
mice <- aggregate(tail_DNA ~ experiment + mouse + group, data = nuc, FUN = median)

## model estimates (black bars), matched to the groups
est$group <- grp$group[match(paste(est$genotype, if (two_treatments) est$treatment else ""),
                             paste(grp$genotype, if (two_treatments) grp$treatment else ""))]


## --- 2. Brackets: genotype vs reference within each treatment ------------------
fmt_p <- function(p) if (p < 0.001) "P < 0.001" else sprintf("P = %.3f", p)
brackets <- do.call(rbind, lapply(split(grp, grp$treatment), function(g) {
  if (nrow(g) < 2) return(NULL)                                 # nothing to compare
  row <- if (two_treatments) effects[grepl(paste0(", ", g$treatment[1], "$"), effects$comparison), ]
  else effects[!grepl("interaction", effects$comparison), ]
  data.frame(g1 = g$group[g$genotype == ref], g2 = g$group[g$genotype != ref],
             label = sprintf("OR %.2f, %s", row$odds_ratio, fmt_p(row$p_value)))
}))


## --- 3. The plot ---------------------------------------------------------------
exp_levels <- sort(unique(nuc$experiment))
exp_cols   <- setNames(c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00")[seq_along(exp_levels)],
                       exp_levels)                               # Okabe-Ito, colour-vision safe
exp_shapes <- setNames(c(21, 22, 24, 23, 25, 21)[seq_along(exp_levels)], exp_levels)

superplot <- function(groups) {
  n <- droplevels(nuc[nuc$group %in% groups, ])
  m <- droplevels(mice[mice$group %in% groups, ])
  s <- est[est$group %in% groups, ]
  b <- brackets[brackets$g1 %in% groups & brackets$g2 %in% groups, ]
  
  ## x positions: nuclei of each experiment side by side within the group
  k <- match(n$experiment, exp_levels)
  n$x <- as.numeric(n$group) + (k - (length(exp_levels) + 1) / 2) * (0.44 / max(1, length(exp_levels) - 1))
  m$x <- as.numeric(m$group)
  s$x <- match(s$group, levels(n$group)) + 0.36                 # black bar beside the group
  
  ytop <- max(n$tail_DNA) * 1.05
  b$x1 <- match(b$g1, levels(n$group)); b$x2 <- match(b$g2, levels(n$group))
  b$y  <- ytop                                                  # brackets never overlap
  
  set.seed(1)                                                   # same jitter every time
  ggplot() +
    geom_jitter(data = n, aes(x, tail_DNA, colour = experiment),
                width = 0.09, height = 0, size = 0.4, alpha = 0.3) +
    geom_line(data = m, aes(x, tail_DNA, colour = experiment, group = experiment)) +
    geom_point(data = m, aes(x, tail_DNA, fill = experiment, shape = experiment),
               size = 2.8, colour = "black", stroke = 0.4) +
    geom_errorbar(data = s, aes(x = x, ymin = lower_95, ymax = upper_95), width = 0.1) +
    geom_errorbar(data = s, aes(x = x, ymin = tail_DNA_pct, ymax = tail_DNA_pct),
                  width = 0.22, linewidth = 0.9) +
    geom_segment(data = b, aes(x = x1, xend = x2, y = y, yend = y)) +
    geom_segment(data = b, aes(x = x1, xend = x1, y = y, yend = y * 0.975)) +
    geom_segment(data = b, aes(x = x2, xend = x2, y = y, yend = y * 0.975)) +
    geom_text(data = b, aes(x = (x1 + x2) / 2, y = y * 1.02, label = label),
              vjust = 0, size = 2.6) +
    scale_colour_manual(values = exp_cols, name = NULL) +
    scale_fill_manual(values = exp_cols, name = NULL) +
    scale_shape_manual(values = exp_shapes, name = NULL) +
    scale_x_continuous(breaks = seq_along(levels(n$group)), labels = labels[levels(n$group)]) +
    scale_y_continuous(expand = expansion(mult = c(0, 0))) +
    coord_cartesian(ylim = c(0, ytop * 1.1)) +                 # clips, never drops, a long CI
    labs(x = NULL, y = "Tail DNA (%)") +
    theme_classic(base_size = 9) +
    theme(legend.position = "bottom")
}


## --- 4. Save -------------------------------------------------------------------
all_groups <- levels(nuc$group)
ggsave(file.path(res_dir, "superplot_all_groups.png"), superplot(all_groups),
       width = max(3.3, 1.2 + 0.6 * length(all_groups)), height = 3.4, dpi = 400)

if (two_treatments) {
  treated <- grp$group[grp$treatment == "treated"]
  ggsave(file.path(res_dir, "superplot_treated.png"), superplot(treated),
         width = 3.3, height = 3.4, dpi = 400)
}
cat("SuperPlots written to", normalizePath(res_dir), "\n")