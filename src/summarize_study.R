#!/usr/bin/env Rscript
suppressPackageStartupMessages({ library(lme4); library(lmerTest); library(bestNormalize); library(data.table); library(jsonlite) })
ON <- Sys.getenv("ORDERNORM")
a <- commandArgs(trailingOnly = TRUE); out <- a[1]
t0 <- Sys.time()
d0 <- fread(file.path(out, "trials.csv"))
ierr <- d0[, .(e = mean(status == "error")), by = item]
bad <- ierr[e > 0.4, item]
d <- d0[status == "ok" & !(item %in% bad)]
res <- list(n_all = nrow(d0), err_rate = mean(d0$status == "error"), rtout_rate = mean(d0$status == "rt_out"), items_removed = length(bad))
for (dr in c("L1toL2", "L2toL1")) {
  x <- d[dir == dr]
  A <- tapply(x$rt_ms[x$prime_type == "control"], x$subj[x$prime_type == "control"], mean)
  B <- tapply(x$rt_ms[x$prime_type == "related"], x$subj[x$prime_type == "related"], mean)
  k <- intersect(names(A), names(B)); v <- A[k] - B[k]; v <- v[is.finite(v)]
  tt <- tryCatch(t.test(v), error = function(e) NULL)
  res[[paste0("D1_", dr)]] <- mean(v)
  res[[paste0("D1t_", dr)]] <- if (is.null(tt)) NA else unname(tt$statistic)
  res[[paste0("D1p_", dr)]] <- if (is.null(tt)) NA else tt$p.value
  res[[paste0("D1n_", dr)]] <- length(v)
}
e <- copy(d)
e[, `:=`(subj = factor(subj), item = factor(item), prime_c = ifelse(prime_type == "related", 0.5, -0.5), dir = factor(dir, levels = c("L1toL2", "L2toL1")))]
e[, `:=`(p1 = prime_c * (dir == "L1toL2"), p2 = prime_c * (dir == "L2toL1"))]
zs <- unique(e[, .(subj, z_obs)]); zsd <- sd(zs$z_obs)
e[, z := (z_obs - mean(zs$z_obs)) / zsd]
zq <- unique(e[, .(subj, z)]); zm <- mean(zq$z^2)
e[, z2 := z^2 - zm]
o <- readRDS(ON); e[, on_rt := suppressWarnings(predict(o, newdata = rt_ms, warn = FALSE))]
REs <- c("(1 + p1 + p2 | subj) + (1 + prime_c | item)", "(1 | subj) + (1 | item)")
fitit <- function(fx, terms) {
  last <- NULL
  for (i in seq_along(REs)) {
    r <- tryCatch({
      m <- lmerTest::lmer(as.formula(paste(fx, "+", REs[i])), data = e, REML = FALSE, control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
      cf <- summary(m)$coefficients
      c(setNames(as.list(unname(cf[terms, "Estimate"])), terms), setNames(as.list(unname(cf[terms, "Std. Error"])), paste0("se_", terms)),
        setNames(as.list(unname(cf[terms, "Pr(>|t|)"])), paste0("p_", terms)),
        list(re_level = i, singular = isSingular(m), converged = is.null(m@optinfo$conv$lme4$messages)))
    }, error = function(err) list(re_level = i, error = conditionMessage(err)))
    if (is.null(r$error) && r$converged && !r$singular) return(r)
    last <- r
  }
  last
}
ok1 <- function(r) is.null(r$error) && isTRUE(r$converged) && !isTRUE(r$singular)
lin <- fitit("on_rt ~ dir + p1 + p2 + z + dir:z + p1:z + p2:z", c("p1:z", "p2:z"))
quad <- fitit("on_rt ~ dir + p1 + p2 + z + z2 + dir:z + dir:z2 + p1:z + p2:z + p1:z2 + p2:z2", c("p1:z2", "p2:z2"))
res$lin <- lin; res$quad <- quad
res$fit_ok <- ok1(lin) && ok1(quad)
res$fallback <- isTRUE(lin$re_level == 2) || isTRUE(quad$re_level == 2)
res$sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
write_json(res, file.path(out, "feat.json"), auto_unbox = TRUE, digits = 10)
