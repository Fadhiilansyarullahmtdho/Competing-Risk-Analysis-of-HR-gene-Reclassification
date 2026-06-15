#!/usr/bin/env Rscript
# 04_markov_hierarchical.R
# Gray's test (H2 corroboration), Model 3 multistate Markov + derived quantities + SA6
# piecewise (Jan-2024), and Model 2 hierarchical random-gene-intercept model.
# Install once: install.packages(c("msm","lme4","cmprsk"))

get_root <- function() {
  a <- commandArgs(FALSE); f <- grep("--file=", a, value = TRUE)
  if (length(f)) dirname(dirname(normalizePath(sub("--file=", "", f)))) else "."
}
root  <- get_root()
out_d <- file.path(root, "outputs", "supplementary")
main_d<- file.path(root, "outputs", "main")
dir.create(out_d, showWarnings = FALSE, recursive = TRUE)
dir.create(main_d, showWarnings = FALSE, recursive = TRUE)

# ─────────────────── Gray's test (H2 corroboration) ───────────────────
inc_f <- file.path(root, "data", "incident_cohort.csv")
ic <- read.csv(inc_f)
if (requireNamespace("cmprsk", quietly = TRUE)) {
  cat("Gray's test (cumulative incidence by gene group) ...\n")
  grp <- ifelse(ic$group == "BRCA1/2", "BRCA1/2", "non-BRCA")
  # any-direction reclassification: combine upgrade(1)+downgrade(2) as event 1, censor=0
  fstatus <- ifelse(ic$event %in% c(1, 2), 1, 0)
  ci <- cmprsk::cuminc(ftime = ic$time, fstatus = fstatus, group = grp)
  gray_p <- ci$Tests[1, "pv"]
  cat(sprintf("  Gray's test p-value (any-direction reclassification) = %.3g\n", gray_p))
  write.csv(data.frame(test = "Gray (any-direction)",
                       p_two_sided = signif(gray_p, 4),
                       note = "one-tailed = p/2 if BRCA1/2 higher; combine with bootstrap CI for H2"),
            file.path(main_d, "gray_test_result.csv"), row.names = FALSE)
  cat("  gray_test_result.csv written.\n")
} else {
  cat("cmprsk not installed; skipping Gray's test. install.packages('cmprsk')\n")
}

# ─────────────────── Model 3: multistate Markov ───────────────────
suppressMessages(library(msm))
d <- read.csv(file.path(root, "data", "markov_long.csv"))
d <- d[order(d$AlleleID, d$year), ]
cat(sprintf("\nMarkov: %d observations on %d alleles\n", nrow(d), length(unique(d$AlleleID))))

Q <- rbind(c(0,0.05,0.05,0.05), c(0,0,0,0.02), c(0,0,0,0.02), c(0.05,0.05,0.05,0))
rownames(Q) <- colnames(Q) <- c("V","P","B","C")
Qc <- crudeinits.msm(state ~ year, subject = AlleleID, data = d, qmatrix = Q)

m <- tryCatch(msm(state ~ year, subject = AlleleID, data = d, qmatrix = Qc,
                  control = list(fnscale = 4000, maxit = 1000)),
              error = function(e){ cat("  msm failed:", conditionMessage(e), "\n"); NULL })
if (!is.null(m)) {
  sn <- c("V","P","B","C")
  Qhat <- qmatrix.msm(m, ci = "none")
  Qclean <- matrix(as.numeric(as.vector(Qhat)), nrow = 4, ncol = 4, dimnames = list(sn, sn))
  write.csv(Qclean, file.path(out_d, "tableS4_markov_intensities.csv"))
  soj <- sojourn.msm(m)
  P5raw <- pmatrix.msm(m, t = 5)
  P5 <- matrix(as.numeric(as.vector(P5raw)), nrow = 4, ncol = 4, dimnames = list(sn, sn))
  summ <- data.frame(
    quantity = c("mean_sojourn_VUS_years","P_VtoP_5y","P_VtoB_5y","P_any_5y"),
    value = c(round(soj$estimates[1],3), round(P5["V","P"],4),
              round(P5["V","B"],4), round(P5["V","P"]+P5["V","B"],4)))
  write.csv(summ, file.path(out_d, "tableS4b_markov_derived_quantities.csv"), row.names = FALSE)
  cat(sprintf("  Mean sojourn in VUS = %.2f y ; P(reclassified within 5y) = %.3f\n",
              soj$estimates[1], P5["V","P"]+P5["V","B"]))
  # SA6 piecewise at 2024
  m.pw <- tryCatch(msm(state ~ year, subject = AlleleID, data = d, qmatrix = Qc,
                       pci = 2024, control = list(fnscale = 4000, maxit = 1000)),
                   error = function(e){ cat("  piecewise failed:", conditionMessage(e), "\n"); NULL })
  if (!is.null(m.pw)) {
    write.csv(data.frame(model = c("homogeneous","piecewise_2024"),
                         AIC = c(AIC(m), AIC(m.pw))),
              file.path(out_d, "tableS5_markov_changepoint.csv"), row.names = FALSE)
    cat(sprintf("  SA6: dAIC (homog - piecewise) = %.1f\n", AIC(m) - AIC(m.pw)))
  }
} else cat("  Markov did not converge; reduce permitted transitions and retry.\n")

# ─────────────────── Model 2: hierarchical random-gene-intercept ───────────────────
cat("\nModel 2 hierarchical (random gene intercept) ...\n")
if (requireNamespace("lme4", quietly = TRUE)) {
  ic$reclass5 <- as.integer(ic$event %in% c(1,2) & ic$time <= 5)
  fit <- tryCatch(lme4::glmer(reclass5 ~ (1|gene) + consequence + star + expert_panel,
                              data = ic, family = binomial),
                  error = function(e){ cat("  glmer failed:", conditionMessage(e), "\n"); NULL })
  if (!is.null(fit)) {
    re <- as.data.frame(lme4::ranef(fit)$gene)
    write.csv(re, file.path(out_d, "tableS6_hierarchical_gene_effects.csv"))
    cat("  Gene random effects -> tableS6_hierarchical_gene_effects.csv\n")
  }
} else cat("  lme4 not installed; skipped.\n")

cat("\nR step complete.\n")
