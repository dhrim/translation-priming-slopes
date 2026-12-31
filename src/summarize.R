#!/usr/bin/env Rscript
suppressPackageStartupMessages({ library(lme4); library(lmerTest); library(bestNormalize); library(data.table); library(jsonlite) })
ON_DEFAULT <- Sys.getenv("ORDERNORM")

summarize_run <- function(out, on_path = ON_DEFAULT, write = TRUE) {
  d <- fread(file.path(out, "trials.csv"))
  n_all <- nrow(d); d <- d[status == "ok"]
  d[, `:=`(subj = factor(subj), item = factor(item), prime_c = ifelse(prime_type == "related", 0.5, -0.5),
           dir = factor(dir, levels = c("L1toL2", "L2toL1")))]
  d[, `:=`(p_L1toL2 = prime_c * (dir == "L1toL2"), p_L2toL1 = prime_c * (dir == "L2toL1"))]
  zs <- unique(d[, .(subj, z_obs)]); z_sd <- sd(zs$z_obs)
  d[, z_std := if (is.finite(z_sd) && z_sd > 0) (z_obs - mean(zs$z_obs)) / z_sd else 0]
  o <- readRDS(on_path); rng <- range(o$x)
  d[, on_rt := suppressWarnings(predict(o, newdata = rt_ms, warn = FALSE))]
  on_outside <- mean(d$rt_ms < rng[1] | d$rt_ms > rng[2])
  pp <- d[, .(control = mean(rt_ms[prime_c < 0]), related = mean(rt_ms[prime_c > 0])), by = .(subj, dir)][, priming := control - related]
  dd <- pp[is.finite(priming), { tt <- t.test(priming); .(n = .N, mean_ms = mean(priming), sd_ms = sd(priming), t = unname(tt$statistic), d = unname(tt$statistic) / sqrt(.N)) }, by = dir]
  res <- list(d_by_direction = dd, n_trials_all = n_all, n_trials_ok = nrow(d), on_outside_prop = on_outside, on_range_ms = rng)
  forms <- list(slopes = on_rt ~ dir + p_L1toL2 + p_L2toL1 + z_std + dir:z_std + p_L1toL2:z_std + p_L2toL1:z_std + (1 + p_L1toL2 + p_L2toL1 | subj) + (1 | item),
                intercepts = on_rt ~ dir + p_L1toL2 + p_L2toL1 + z_std + dir:z_std + p_L1toL2:z_std + p_L2toL1:z_std + (1 | subj) + (1 | item))
  fit <- NULL
  for (nm in names(forms)) {
    fit <- tryCatch({
      m <- lmerTest::lmer(forms[[nm]], data = d, REML = FALSE, control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
      cf <- summary(m)$coefficients
      g <- function(term, col) unname(cf[term, col])
      list(model = nm,
           slope_L1toL2 = g("p_L1toL2:z_std", "Estimate"), se_L1toL2 = g("p_L1toL2:z_std", "Std. Error"), p_L1toL2 = g("p_L1toL2:z_std", "Pr(>|t|)"),
           slope_L2toL1 = g("p_L2toL1:z_std", "Estimate"), se_L2toL1 = g("p_L2toL1:z_std", "Std. Error"), p_L2toL1 = g("p_L2toL1:z_std", "Pr(>|t|)"),
           prime_on_L1toL2 = g("p_L1toL2", "Estimate"), prime_on_L2toL1 = g("p_L2toL1", "Estimate"),
           singular = isSingular(m), converged = is.null(m@optinfo$conv$lme4$messages),
           varcomp = as.data.frame(VarCorr(m))[, c("grp", "var1", "var2", "vcov", "sdcor")])
    }, error = function(e) list(model = nm, error = conditionMessage(e)))
    if (is.null(fit$error) && fit$converged && !fit$singular) break
  }
  res$slope <- fit
  if (is.null(fit$error)) {
    res$judgement <- list(R2_support = (fit$slope_L2toL1 < 0 && fit$p_L2toL1 < .05),
                          R2prime_support = (fit$slope_L2toL1 < 0 && fit$p_L2toL1 < .05 && fit$slope_L1toL2 > 0 && fit$p_L1toL2 < .05))
  }
  if (write) write_json(res, file.path(out, "summary.json"), auto_unbox = TRUE, pretty = TRUE, digits = 8)
  res
}

if (!exists("SUMMARIZE_NO_MAIN")) {
  a <- commandArgs(trailingOnly = TRUE)
  res <- summarize_run(a[1], if (length(a) >= 2) a[2] else ON_DEFAULT)
  fit <- res$slope
  cat(toJSON(list(d = res$d_by_direction[, .(dir, n, mean_ms, d)], on_outside_prop = res$on_outside_prop,
                  slope = fit[intersect(c("model", "slope_L1toL2", "se_L1toL2", "p_L1toL2", "slope_L2toL1", "se_L2toL1", "p_L2toL1", "singular", "converged", "error"), names(fit))],
                  judgement = res$judgement), auto_unbox = TRUE, pretty = TRUE, digits = 5), "\n")
}
