#!/usr/bin/env Rscript
# Install R dependencies for the pipeline (steps 04 and 06).
pkgs <- c("cmprsk","msm","lme4",
          "ggplot2","patchwork","ggalluvial","ggsci",
          "dplyr","tidyr","readr","scales","forcats","stringr")
new <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(new)) install.packages(new, repos = "https://cloud.r-project.org")
cat("R dependencies ready.\n")
