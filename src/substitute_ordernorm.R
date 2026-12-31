# Fit a substitute orderNorm transformation to public RTs (Chaouch-Orozco et al., 2021).
# Usage: Rscript substitute_ordernorm.R <ldtset.csv> <output rds>
suppressPackageStartupMessages(library(bestNormalize))
a <- commandArgs(trailingOnly = TRUE)
rt <- read.csv(a[1])$RT * 1000
rt <- rt[!is.na(rt) & rt > 200 & rt <= 2000]
saveRDS(orderNorm(rt), a[2])
cat("trials", length(rt), " range", range(rt), " saved", a[2], "\n")
