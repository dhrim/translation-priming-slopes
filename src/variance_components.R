#!/usr/bin/env Rscript

WORK  <- Sys.getenv("REPO", ".")
suppressPackageStartupMessages({ library(lme4); library(data.table); library(jsonlite) })
OUT <- file.path(WORK, "work/out"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

LEVELS <- list(
  co2021 = list(file = file.path(WORK, "data/co2021/ldtset.csv"),
                subj = "subject", item = "item", rt = "RT", acc = "accuracy", acc_ok = "yes",
                target_status = "target.sta", word = "word",
                prime_type = "prime.type", related = "related", control = "control",
                lang = "target.lan", L2_target = "eng", L1_target = "spa",
                prof = "prof", usage = "bil.dom", rt_unit = "sec"),
  co2023 = list(file = file.path(WORK, "data/co2023/ldt.data.immersion.csv"),
                subj = "participant", item = "target", rt = "rt", acc = "accuracy", acc_ok = NA,
                target_status = "answer", word = "word",
                prime_type = "condition", related = "related", control = "control",
                lang = "language", L2_target = "english", L1_target = "spanish",
                prof = "lextale", usage = "composite_score", group = "group", rt_unit = "ms")
)
RT_MIN_MS <- 200; RT_MAX_MS <- 2000

prep <- function(nm) {
  L <- LEVELS[[nm]]; d <- fread(L$file)
  if (!is.null(L$target_status) && !is.na(L$target_status)) d <- d[get(L$target_status) == L$word]
  d <- d[get(L$prime_type) %in% c(L$related, L$control)]
  if (!is.na(L$acc_ok)) d <- d[get(L$acc) == L$acc_ok] else d <- d[get(L$acc) == 1 | get(L$acc) == TRUE]
  rt_ms <- if (identical(L$rt_unit, "sec")) d[[L$rt]] * 1000 else d[[L$rt]]
  d[, rt_ms := rt_ms][rt_ms >= RT_MIN_MS & rt_ms <= RT_MAX_MS]
  d[, `:=`(subj = factor(get(L$subj)), item = factor(get(L$item)),
           prime_c = ifelse(get(L$prime_type) == L$related, -0.5, 0.5),
           dir = factor(ifelse(get(L$lang) == L$L2_target, "L1toL2", "L2toL1")),
           logrt = log(rt_ms))]
  d[, `:=`(p_L1toL2 = prime_c * (dir == "L1toL2"), p_L2toL1 = prime_c * (dir == "L2toL1"))]
  if (!is.na(L$prof))  d[, prof_z  := as.numeric(scale(get(L$prof)))]
  if (!is.na(L$usage)) d[, usage_z := as.numeric(scale(get(L$usage)))]
  d
}

fit_direction_corr <- function(d, nm) {
  f <- logrt ~ dir * prime_c + (1 + p_L1toL2 + p_L2toL1 | subj) + (1 | item)
  m <- lmer(f, data = d, REML = TRUE, control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
  vc <- as.data.frame(VarCorr(m))
  conv <- if (is.null(m@optinfo$conv$lme4$messages)) "ok" else paste(m@optinfo$conv$lme4$messages, collapse = " | ")
  sing <- isSingular(m)
  corr <- vc[vc$grp == "subj" & !is.na(vc$var2) & vc$var1 == "p_L1toL2" & vc$var2 == "p_L2toL1", "sdcor"]
  res <- list(dataset = nm, formula = deparse(f), n_subj = nlevels(d$subj), n_item = nlevels(d$item), n_trials = nrow(d),
              converged = conv, singular = sing,
              varcomp = vc[, c("grp", "var1", "var2", "vcov", "sdcor")],
              corr_priming_L1toL2_L2toL1 = if (length(corr)) corr else NA,
              fixed = as.data.frame(summary(m)$coefficients))
  write.csv(vc, file.path(OUT, sprintf("%s_varcomp.csv", nm)), row.names = FALSE)
  write.csv(res$fixed, file.path(OUT, sprintf("%s_fixed.csv", nm)))
  res
}

same_sample_targets <- function(d, nm) {
  pp <- d[, .(control = mean(rt_ms[prime_c > 0]), related = mean(rt_ms[prime_c < 0])), by = .(subj, dir)][, priming := control - related]
  dd <- pp[, { tt <- t.test(priming); .(n = .N, mean_ms = mean(priming), sd_ms = sd(priming), t = unname(tt$statistic), d = unname(tt$statistic) / sqrt(.N), p = tt$p.value) }, by = dir]
  write.csv(dd, file.path(OUT, sprintf("%s_priming_by_direction.csv", nm)), row.names = FALSE)
  slopes <- list()
  for (v in intersect(c("usage_z", "prof_z"), names(d))) {
    f <- as.formula(sprintf("logrt ~ dir * prime_c * %s + (1 + p_L1toL2 + p_L2toL1 | subj) + (1 | item)", v))
    m <- lmer(f, data = d, REML = TRUE, control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
    co <- summary(m)$coefficients
    b <- fixef(m); V <- as.matrix(vcov(m))
    n1 <- sprintf("prime_c:%s", v); n2 <- sprintf("dirL2toL1:prime_c:%s", v)
    a1 <- setNames(as.numeric(names(b) == n1), names(b)); a2 <- a1; a2[n2] <- 1
    sl <- data.frame(moderator = v,
                     direction = c("L1toL2", "L2toL1"),
                     slope = c(sum(a1 * b), sum(a2 * b)),
                     se = c(sqrt(drop(t(a1) %*% V %*% a1)), sqrt(drop(t(a2) %*% V %*% a2))))
    sl$note <- "log RT scale; positive = more priming (control - related) per 1 SD of the moderator"
    write.csv(co, file.path(OUT, sprintf("%s_%s_fixed.csv", nm, v)))
    write.csv(sl, file.path(OUT, sprintf("%s_%s_simple_slopes.csv", nm, v)), row.names = FALSE)
    slopes[[v]] <- list(fixed = as.data.frame(co), simple_slopes = sl, singular = isSingular(m))
  }
  list(priming_by_direction = dd, slopes = slopes)
}

{
  results <- list(run_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), rt_window_ms = c(RT_MIN_MS, RT_MAX_MS),
                  R = R.version.string, lme4 = as.character(packageVersion("lme4")))
  for (nm in names(LEVELS)) {
    cat("\n==========", nm, "==========\n")
    d <- prep(nm); cat("after exclusions: trials", nrow(d), " subj", nlevels(d$subj), " items", nlevels(d$item), "\n")
    results[[nm]]$direction_corr <- fit_direction_corr(d, nm)
    print(results[[nm]]$direction_corr$varcomp); cat("corr(priming L1toL2, L2toL1) =", results[[nm]]$direction_corr$corr_priming_L1toL2_L2toL1, "\n")
    results[[nm]]$targets <- same_sample_targets(d, nm)
    print(results[[nm]]$targets$priming_by_direction)
  }
  write_json(results, file.path(OUT, "refit_results.json"), auto_unbox = TRUE, pretty = TRUE, digits = 8)
}
