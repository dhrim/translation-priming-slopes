# Usage: Rscript fit_ordernorm.R <trimmed.csv> <RT column> data/orderNorm_original.rds
suppressPackageStartupMessages(library(bestNormalize))
a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 3) stop("usage: Rscript fit_ordernorm.R <trimmed.csv> <RT column> <output rds>")
d <- read.csv(a[1])
if (!a[2] %in% names(d)) stop("no column named ", a[2])
rt <- d[[a[2]]]
if (anyNA(rt) || any(rt <= 200 | rt > 2000)) stop("RTs must be trimmed to 200-2000 ms, without missing values")
bn <- orderNorm(rt)
dir.create(dirname(a[3]), recursive = TRUE, showWarnings = FALSE)
saveRDS(bn, a[3])
cat("trials", length(rt), " range", range(rt), " saved", a[3], "\n")
