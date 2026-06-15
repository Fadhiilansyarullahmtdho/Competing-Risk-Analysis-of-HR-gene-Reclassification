#!/usr/bin/env Rscript
# 06_figures_formal.R
# Regenerate all main + supplementary figures in a formal, journal-ready style that
# conforms to JCO Precision Oncology figure guidance:
#   - typeface Helvetica/Arial 7-9 pt
#   - JCO colour palette (ggsci)
#   - vector output (PDF + EPS with embedded fonts) + 300-dpi PNG backup
#   - CIF curve carries a "number at risk" table beneath it
#
# Install once:
#   install.packages(c("ggplot2","dplyr","tidyr","readr","scales","patchwork",
#                      "ggsci","forcats","stringr","ggalluvial","cmprsk"),
#                    repos = "https://cloud.r-project.org")
#
# Run:  Rscript scripts/06_figures_formal.R

suppressMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr)
  library(scales);  library(patchwork); library(forcats); library(stringr)
})
have <- function(p) requireNamespace(p, quietly = TRUE)

get_root <- function() {
  a <- commandArgs(FALSE); f <- grep("--file=", a, value = TRUE)
  if (length(f)) dirname(dirname(normalizePath(sub("--file=", "", f)))) else "."
}
root  <- get_root()
DATA  <- file.path(root, "data")
MAIN  <- file.path(root, "outputs", "main")
SUPP  <- file.path(root, "outputs", "supplementary")
FIG   <- file.path(root, "outputs", "figures_formal")
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

FONT <- "Helvetica"     # Arial also acceptable to JCO; Helvetica is always present on macOS

# ---- shared formal theme ----
theme_jco <- function(base = 9) {
  theme_classic(base_size = base, base_family = FONT) +
    theme(
      axis.title   = element_text(size = base, color = "black"),
      axis.text    = element_text(size = base - 1, color = "black"),
      axis.line    = element_line(linewidth = 0.4, color = "black"),
      axis.ticks   = element_line(linewidth = 0.4, color = "black"),
      plot.title   = element_text(size = base + 1, face = "bold", hjust = 0),
      plot.subtitle= element_text(size = base - 1, color = "grey30"),
      legend.title = element_blank(),
      legend.text  = element_text(size = base - 1),
      legend.key.height = unit(10, "pt"),
      legend.position = "top",
      plot.margin  = margin(6, 10, 6, 6)
    )
}
jco_cols <- if (have("ggsci")) ggsci::pal_jco()(10) else
            c("#0073C2","#EFC000","#868686","#CD534C","#7AA6DC","#003C67")

save_fig <- function(plot, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".pdf")), plot, width = w, height = h, device = cairo_pdf)
  tryCatch(ggsave(file.path(FIG, paste0(name, ".eps")), plot, width = w, height = h, device = cairo_ps),
           error = function(e) message("  EPS export skipped for ", name, ": ", conditionMessage(e)))
  ggsave(file.path(FIG, paste0(name, ".png")), plot, width = w, height = h, dpi = 300, bg = "white")
  message("  wrote ", name, " (.pdf/.eps/.png)")
}

coh <- read_csv(file.path(DATA, "incident_cohort.csv"), show_col_types = FALSE)

# ============================================================ Figure 2: CIF + risk table
message("Figure 2 (CIF with number-at-risk) ...")
tryCatch({
  stopifnot(have("cmprsk"))
  ci <- cmprsk::cuminc(ftime = coh$time, fstatus = coh$event, group = coh$group)
  keys <- setdiff(names(ci), "Tests")
  cif <- bind_rows(lapply(keys, function(k) {
    parts <- strsplit(k, " ", fixed = TRUE)[[1]]
    cause <- tail(parts, 1); grp <- paste(head(parts, -1), collapse = " ")
    tibble(group = grp,
           cause = ifelse(cause == "1", "Upgrade (\u2192P/LP)", "Downgrade (\u2192B/LB)"),
           time = ci[[k]]$time, cif = ci[[k]]$est * 100)
  })) %>% filter(time <= 9)

  p_cif <- ggplot(cif, aes(time, cif, color = group, linetype = cause)) +
    geom_step(linewidth = 0.8) +
    scale_color_manual(values = jco_cols[c(1, 4)]) +
    scale_linetype_manual(values = c("Upgrade (\u2192P/LP)" = "solid",
                                     "Downgrade (\u2192B/LB)" = "22")) +
    scale_x_continuous(limits = c(0, 9), breaks = 0:9, expand = c(0.01, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Years since variant entered as VUS",
         y = "Cumulative incidence of\nreclassification (%)") +
    theme_jco() +
    guides(color = guide_legend(order = 1), linetype = guide_legend(order = 2))

  # number-at-risk table
  times <- 0:9
  nrisk <- bind_rows(lapply(unique(coh$group), function(g) {
    s <- coh[coh$group == g, ]
    tibble(group = g, time = times, n = vapply(times, function(t) sum(s$time >= t), integer(1)))
  }))
  p_tab <- ggplot(nrisk, aes(time, fct_rev(factor(group)), label = n)) +
    geom_text(size = 2.8, family = FONT) +
    scale_x_continuous(limits = c(0, 9), breaks = 0:9, expand = c(0.01, 0)) +
    labs(x = NULL, y = NULL, subtitle = "No. of variants at risk") +
    theme_classic(base_size = 9, base_family = FONT) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x = element_blank(), axis.text.y = element_text(color = "black"),
          plot.subtitle = element_text(size = 8, face = "bold"),
          plot.margin = margin(0, 10, 4, 6))

  fig2 <- p_cif / p_tab + plot_layout(heights = c(4, 1))
  save_fig(fig2, "Fig2_CIF_brca_vs_nonbrca", 6.0, 5.2)
}, error = function(e) message("  Fig 2 failed: ", conditionMessage(e)))

# ============================================================ Figure 3: forest plot
message("Figure 3 (forest plot) ...")
tryCatch({
  t3 <- read_csv(file.path(MAIN, "table3_hazard_ratios.csv"), show_col_types = FALSE) %>%
    filter(!is.na(HR), HR > 0)
  relabel <- function(x) x %>%
    str_replace("C\\(group.*?\\)\\[T\\.BRCA1/2\\]", "BRCA1/2  (ref: non-BRCA HRD genes)") %>%
    str_replace("C\\(consequence.*?\\)\\[T\\.truncating\\]", "Protein-truncating variant  (ref: missense)") %>%
    str_replace("C\\(consequence.*?\\)\\[T\\.splice\\]", "Splice-region variant  (ref: missense)") %>%
    str_replace("C\\(consequence.*?\\)\\[T\\.inframe_indel\\]", "In-frame insertion/deletion  (ref: missense)") %>%
    str_replace("C\\(consequence.*?\\)\\[T\\.other\\]", "Other molecular consequence  (ref: missense)") %>%
    str_replace("^star$", "ClinVar review status  (per additional star)") %>%
    str_replace("^entry_c$", "Calendar year of VUS entry  (per year)") %>%
    str_replace("^lognsub$", "No. of submitting laboratories  (per log unit)")
  t3 <- t3 %>% mutate(label = relabel(term),
                      cause = factor(cause, levels = c("upgrade", "downgrade"),
                                     labels = c("Upgrade (\u2192P/LP)", "Downgrade (\u2192B/LB)")),
                      label = fct_rev(factor(label)))
  fig3 <- ggplot(t3, aes(HR, label, color = cause)) +
    geom_vline(xintercept = 1, linetype = "22", color = "grey50", linewidth = 0.4) +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.22, linewidth = 0.5) +
    geom_point(size = 1.9) +
    scale_color_manual(values = jco_cols[c(1, 4)], guide = "none") +
    scale_x_log10(breaks = c(0.1, 0.25, 0.5, 1, 2, 5, 10, 25, 50, 100)) +
    facet_wrap(~ cause, nrow = 1) +
    labs(x = "Cause-specific hazard ratio (log scale)", y = NULL) +
    theme_jco() +
    theme(legend.position = "none",
          strip.background = element_rect(fill = "grey95", color = NA),
          strip.text = element_text(face = "bold", size = 9),
          panel.spacing = unit(14, "pt"))
  save_fig(fig3, "Fig3_forest_hazard_ratios", 7.6, 4.4)
}, error = function(e) message("  Fig 3 failed: ", conditionMessage(e)))

# ============================================================ Figure 4: actionability
message("Figure 4 (actionability) ...")
tryCatch({
  a <- read_csv(file.path(SUPP, "tableS3_actionability_annual.csv"), show_col_types = FALSE)
  fig4 <- ggplot(a, aes(factor(upgrade_year), parp_eligible_upgrades)) +
    geom_col(fill = jco_cols[1], width = 0.7) +
    geom_text(aes(label = parp_eligible_upgrades), vjust = -0.4, size = 2.7, family = FONT) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(x = "Calendar year of upgrade", y = "Newly PARP-eligible upgrades") +
    theme_jco()
  save_fig(fig4, "Fig4_actionability", 6.0, 4.0)
}, error = function(e) message("  Fig 4 failed: ", conditionMessage(e)))

# ============================================================ Supp Fig S1: state composition
message("Figure S1 (state composition) ...")
tryCatch({
  s1 <- read_csv(file.path(SUPP, "tableS1_state_composition_by_year.csv"), show_col_types = FALSE)
  names(s1)[1] <- "year"
  s1l <- pivot_longer(s1, c(V, P, B, C), names_to = "state", values_to = "n") %>%
    mutate(state = recode(state, V = "Uncertain", P = "Pathogenic/LP",
                          B = "Benign/LB", C = "Conflicting"),
           state = factor(state, levels = c("Pathogenic/LP","Uncertain","Conflicting","Benign/LB")))
  figS1 <- ggplot(s1l, aes(year, n, fill = state)) +
    geom_area(alpha = 0.9) +
    scale_fill_manual(values = c("Pathogenic/LP" = jco_cols[4], "Uncertain" = jco_cols[2],
                                 "Conflicting" = jco_cols[3], "Benign/LB" = jco_cols[1])) +
    scale_x_continuous(breaks = unique(s1l$year)) +
    scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.05))) +
    labs(x = "December snapshot", y = "Number of variants") +
    theme_jco()
  save_fig(figS1, "FigS1_state_composition", 6.5, 4.2)
}, error = function(e) message("  Fig S1 failed: ", conditionMessage(e)))

# ============================================================ Supp Fig S3: incident by gene
message("Figure S3 (incident by gene) ...")
tryCatch({
  t1 <- read_csv(file.path(MAIN, "table1_cohort_description.csv"), show_col_types = FALSE) %>%
    filter(gene != "TOTAL") %>%
    mutate(grp = ifelse(gene %in% c("BRCA1","BRCA2"), "BRCA1/2", "non-BRCA"),
           gene = fct_reorder(gene, n_incident_VUS))
  figS3 <- ggplot(t1, aes(n_incident_VUS, gene, fill = grp)) +
    geom_col(width = 0.72) +
    scale_fill_manual(values = jco_cols[c(1, 3)]) +
    scale_x_continuous(labels = comma, expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Incident VUS (2016\u20132025)", y = NULL) +
    theme_jco()
  save_fig(figS3, "FigS3_incident_by_gene", 6.0, 4.4)
}, error = function(e) message("  Fig S3 failed: ", conditionMessage(e)))

# ============================================================ Supp Fig S5: per-gene CIF
message("Figure S5 (per-gene 5-year CIF) ...")
tryCatch({
  s7 <- read_csv(file.path(SUPP, "tableS7_cif_per_gene.csv"), show_col_types = FALSE) %>%
    mutate(cif = suppressWarnings(as.numeric(cif5_any_pct))) %>%
    filter(!is.na(cif)) %>%
    mutate(grp = ifelse(gene %in% c("BRCA1","BRCA2"), "BRCA1/2", "non-BRCA"),
           gene = fct_reorder(gene, cif))
  figS5 <- ggplot(s7, aes(cif, gene, fill = grp)) +
    geom_col(width = 0.72) +
    geom_text(aes(label = sprintf("%.1f", cif)), hjust = -0.15, size = 2.6, family = FONT) +
    scale_fill_manual(values = jco_cols[c(1, 3)]) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(x = "5-year cumulative incidence of any reclassification (%)", y = NULL) +
    theme_jco()
  save_fig(figS5, "FigS5_cif_per_gene", 6.2, 4.4)
}, error = function(e) message("  Fig S5 failed: ", conditionMessage(e)))

# ============================================================ Supp Fig S6: conflicting trend
message("Figure S6 (conflicting trend) ...")
tryCatch({
  s1 <- read_csv(file.path(SUPP, "tableS1_state_composition_by_year.csv"), show_col_types = FALSE)
  names(s1)[1] <- "year"
  s1 <- s1 %>% mutate(total = V + P + B + C, pct_conf = 100 * C / total)
  figS6 <- ggplot(s1, aes(year, pct_conf)) +
    geom_line(color = jco_cols[3], linewidth = 0.8) +
    geom_point(color = jco_cols[3], size = 1.8) +
    scale_x_continuous(breaks = s1$year) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
    labs(x = "December snapshot", y = "Conflicting classifications (%)") +
    theme_jco()
  save_fig(figS6, "FigS6_conflicting_trend", 6.2, 4.0)
}, error = function(e) message("  Fig S6 failed: ", conditionMessage(e)))

# ============================================================ Supp Fig S2: alluvial
message("Figure S2 (alluvial transitions) ...")
tryCatch({
  stopifnot(have("ggalluvial"))
  library(ggalluvial)
  M <- read.csv(file.path(SUPP, "tableS10_transition_counts.csv"), row.names = 1, check.names = FALSE)
  fl <- as.data.frame(as.table(as.matrix(M)))
  names(fl) <- c("from", "to", "n"); fl <- fl[fl$n > 0, ]
  lev <- c("V", "P", "B", "C")
  fl$from <- factor(fl$from, levels = lev); fl$to <- factor(fl$to, levels = lev)
  figS2 <- ggplot(fl, aes(axis1 = from, axis2 = to, y = n)) +
    geom_alluvium(aes(fill = from), alpha = 0.7, width = 0.18) +
    geom_stratum(width = 0.18, fill = "grey90", color = "grey40") +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3, family = FONT) +
    scale_fill_manual(values = c(V = jco_cols[2], P = jco_cols[4], B = jco_cols[1], C = jco_cols[3]),
                      guide = "none") +
    scale_x_continuous(breaks = 1:2, labels = c("From state", "To state"), expand = c(0.05, 0.05)) +
    labs(y = "Number of one-step transitions") +
    theme_jco() +
    theme(axis.line.x = element_blank(), axis.ticks.x = element_blank())
  save_fig(figS2, "FigS2_alluvial_transitions", 5.6, 5.0)
}, error = function(e) message("  Fig S2 failed (install 'ggalluvial'?): ", conditionMessage(e)))

message("\nDone. Formal figures (PDF + EPS + PNG) are in outputs/figures_formal/")
