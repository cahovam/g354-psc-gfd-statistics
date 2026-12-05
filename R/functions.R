## =============================================================================
## functions.R
## Shared statistical core for the g354-psc-gfd-statistics repository.
## No analysis is run from this file; the numbered scripts source it.
##
## Study: single-arm 12-month gluten-free diet in PSC, paired run-in design.
##   Run-in V0 to V1 (habitual diet, internal control), on diet V1 to V3.
##   Procedure visits V1 and V3 (preparation and fasting), routine V0 and V2.
##   Primary within-patient contrast is V1 versus V3.
##
## Software of record: R 4.5.3 (microbiome R 4.6.1).
## Packages: lme4, lmerTest, survival, vegan, permute.
##
## Conventions: snake_case functions, ALL_CAPS constants, "<-" for assignment,
## namespace prefixes on external calls, stopifnot for input checks.
## =============================================================================

## =============================================================================
## Shared constants (override at the top of a script if the study uses other
## codes; these are defaults, not study-specific values)
## =============================================================================

VISITS            <- c("V0", "V1", "V2", "V3")
PROCEDURE_VISITS  <- c("V1", "V3")   # bowel preparation and fasting
ROUTINE_VISITS    <- c("V0", "V2")
PRIMARY_FROM      <- "V1"            # primary contrast start
PRIMARY_TO        <- "V3"            # primary contrast end

## Scheduled visit times in years relative to V1 (six-month intervals), used by
## Model B. If the input table carries a numeric "time_years" column, Model B
## uses that per-record value instead, so measured intervals can be supplied.
VISIT_TIME_YEARS  <- c(V0 = -0.5, V1 = 0.0, V2 = 0.5, V3 = 1.0)

ADHERENCE_LEVELS  <- c("on_diet_adherent", "non_adherent", "unclassified")

SEED              <- 1

## =============================================================================
## Command-line arguments and input/output
## =============================================================================

## parse_args(): minimal parser for "--indir" and "--outdir", with defaults.
parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  get_opt <- function(flag, default) {
    i <- match(flag, args)
    if (is.na(i) || i == length(args)) default else args[i + 1L]
  }
  list(indir  = get_opt("--indir", "data"),
       outdir = get_opt("--outdir", "output"))
}

## read_csv_strict(): read a tidy CSV and check that required columns exist.
read_csv_strict <- function(path, required = character()) {
  stopifnot(file.exists(path))
  d <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  missing <- setdiff(required, names(d))
  if (length(missing) > 0L) {
    stop(sprintf("%s is missing columns: %s",
                 basename(path), paste(missing, collapse = ", ")))
  }
  d
}

## write_result(): write a result table as CSV, prefixing the file name with a
## label (for example the analysis set) so repeated runs stay separate.
write_result <- function(df, outdir, label, name) {
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  file <- file.path(outdir, sprintf("%s__%s.csv", label, name))
  utils::write.csv(df, file, row.names = FALSE)
  invisible(file)
}

## write_session_info(): record the R version and loaded packages.
write_session_info <- function(outdir, name = "session_info") {
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  writeLines(utils::capture.output(utils::sessionInfo()),
             file.path(outdir, sprintf("%s.txt", name)))
}

## =============================================================================
## Analysis-set helpers
## =============================================================================

## patient_ids_for_set(): return the patient ids that belong to an analysis
## set, using the patient table. "fas" is everyone.
patient_ids_for_set <- function(patients, set = c("fas", "completers",
                                                  "on_diet_adherent",
                                                  "non_adherent")) {
  set <- match.arg(set)
  if (set == "fas")        return(patients$patient_id)
  if (set == "completers") return(patients$patient_id[patients$completer == 1L])
  patients$patient_id[patients$adherence_group == set]
}

## =============================================================================
## Model A: change between two visits (default V1 to V3)
## =============================================================================

## model_A(): linear mixed model on two visits with a patient random intercept.
## df needs columns patient_id, visit, value. log_scale fits log(value) and
## reports percent change. Returns a one-row data frame.
model_A <- function(df, from = PRIMARY_FROM, to = PRIMARY_TO,
                    log_scale = FALSE) {
  d <- df[df$visit %in% c(from, to) & !is.na(df$value), ]
  d$visit <- factor(d$visit, levels = c(from, to))
  stopifnot(nlevels(d$visit) == 2L)
  d$y <- if (log_scale) log(d$value) else d$value

  m  <- lmerTest::lmer(y ~ visit + (1 | patient_id), data = d, REML = TRUE)
  co <- summary(m)$coefficients
  term <- paste0("visit", to)
  est <- co[term, "Estimate"]
  se  <- co[term, "Std. Error"]
  p   <- co[term, "Pr(>|t|)"]
  lo  <- est - 1.96 * se
  hi  <- est + 1.96 * se

  n_to <- length(unique(d$patient_id[d$visit == to]))
  out <- data.frame(
    model   = "A",
    scale   = if (log_scale) "log" else "native",
    n_patients = length(unique(d$patient_id)),
    n_to    = n_to,
    estimate = if (log_scale) exp(est) - 1 else est,
    ci_low   = if (log_scale) exp(lo)  - 1 else lo,
    ci_high  = if (log_scale) exp(hi)  - 1 else hi,
    p_value  = p,
    unit     = if (log_scale) "percent_change" else "native_change",
    stringsAsFactors = FALSE
  )
  out
}

## =============================================================================
## Model B: segmented run-in model with a visit-type indicator
## =============================================================================

## lincom(): linear combination of fixed effects with a Wald interval
## (large-sample normal approximation).
lincom <- function(model, L) {
  b <- lme4::fixef(model)
  V <- as.matrix(stats::vcov(model))
  L <- L[names(b)]
  L[is.na(L)] <- 0
  est <- sum(L * b)
  se  <- sqrt(as.numeric(t(L) %*% V %*% L))
  p   <- 2 * stats::pnorm(-abs(est / se))
  c(estimate = est, se = se, ci_low = est - 1.96 * se,
    ci_high = est + 1.96 * se, p_value = p)
}

## model_B(): segmented model over V0 to V3 with a change of slope at V1 and a
## binary procedure-visit indicator. The intervention effect is the on-diet
## slope minus the run-in slope. df needs patient_id, visit, value.
## time_years maps visit to time in years from V1.
model_B <- function(df, log_scale = FALSE, time_years = VISIT_TIME_YEARS) {
  d <- df[df$visit %in% names(time_years) & !is.na(df$value), ]
  d$t   <- if ("time_years" %in% names(d)) d$time_years else time_years[d$visit]
  d$run_in  <- pmin(d$t, 0)                 # slope before V1 (t <= 0)
  d$on_diet <- pmax(d$t, 0)                 # slope after V1 (t >= 0)
  d$proc    <- as.integer(d$visit %in% PROCEDURE_VISITS)
  d$y <- if (log_scale) log(d$value) else d$value

  m <- lmerTest::lmer(y ~ run_in + on_diet + proc + (1 | patient_id),
                      data = d, REML = TRUE)

  ## intervention effect = on_diet slope minus run_in slope, per year
  L <- c(`(Intercept)` = 0, run_in = -1, on_diet = 1, proc = 0)
  est <- lincom(m, L)

  out <- data.frame(
    model   = "B",
    scale   = if (log_scale) "log" else "native",
    n_patients = length(unique(d$patient_id)),
    n_to    = NA_integer_,   # kept for a common schema with model_A
    estimate = if (log_scale) exp(est["estimate"]) - 1 else est["estimate"],
    ci_low   = if (log_scale) exp(est["ci_low"])  - 1 else est["ci_low"],
    ci_high  = if (log_scale) exp(est["ci_high"]) - 1 else est["ci_high"],
    p_value  = est["p_value"],
    unit     = if (log_scale) "relative_per_year" else "native_per_year",
    stringsAsFactors = FALSE, row.names = NULL
  )
  out
}

## =============================================================================
## Responder analysis and agreement
## =============================================================================

## responder_at(): TRUE if the value at a visit fell by at least "drop"
## (default 0.25) from the reference visit. Returns a named logical by patient.
responder_at <- function(df, visit, ref = PRIMARY_FROM, drop = 0.25) {
  w <- stats::reshape(df[df$visit %in% c(ref, visit), c("patient_id", "visit", "value")],
                      idvar = "patient_id", timevar = "visit", direction = "wide")
  ref_col <- paste0("value.", ref)
  vis_col <- paste0("value.", visit)
  ok <- stats::complete.cases(w[[ref_col]], w[[vis_col]])
  res <- (w[[vis_col]][ok] <= (1 - drop) * w[[ref_col]][ok])
  stats::setNames(res, w$patient_id[ok])
}

## cohen_kappa(): unweighted Cohen kappa for two categorical vectors of equal
## length (used for responder agreement between two visits).
cohen_kappa <- function(a, b) {
  stopifnot(length(a) == length(b))
  lv <- union(unique(a), unique(b))
  a <- factor(a, levels = lv); b <- factor(b, levels = lv)
  tab <- table(a, b)
  n  <- sum(tab)
  po <- sum(diag(tab)) / n
  pe <- sum(rowSums(tab) * colSums(tab)) / n^2
  as.numeric((po - pe) / (1 - pe))
}

## =============================================================================
## Sign test and paired tests
## =============================================================================

## paired_sign_test(): exact two-sided sign test on the direction of the
## within-patient change from "from" to "to". Ties are dropped.
paired_sign_test <- function(df, from = PRIMARY_FROM, to = PRIMARY_TO) {
  w <- stats::reshape(df[df$visit %in% c(from, to), c("patient_id", "visit", "value")],
                      idvar = "patient_id", timevar = "visit", direction = "wide")
  d <- w[[paste0("value.", to)]] - w[[paste0("value.", from)]]
  d <- d[!is.na(d) & d != 0]
  n_pos <- sum(d > 0); n <- length(d)
  p <- if (n == 0L) NA_real_ else stats::binom.test(n_pos, n, 0.5)$p.value
  data.frame(n_pairs = n, n_increase = n_pos, n_decrease = n - n_pos,
             p_value = p, stringsAsFactors = FALSE)
}

## paired_wilcoxon(): paired Wilcoxon signed-rank test with a Hodges-Lehmann
## estimate and 95% confidence interval. Operates on the supplied scale (pass
## log-transformed values for a fold-change read-out).
paired_wilcoxon <- function(df, from = PRIMARY_FROM, to = PRIMARY_TO) {
  w <- stats::reshape(df[df$visit %in% c(from, to), c("patient_id", "visit", "value")],
                      idvar = "patient_id", timevar = "visit", direction = "wide")
  x1 <- w[[paste0("value.", from)]]; x3 <- w[[paste0("value.", to)]]
  ok <- stats::complete.cases(x1, x3)
  x1 <- x1[ok]; x3 <- x3[ok]
  tt <- suppressWarnings(stats::wilcox.test(x3, x1, paired = TRUE,
                                            conf.int = TRUE, exact = FALSE))
  data.frame(n_pairs = length(x1),
             hl_estimate = unname(tt$estimate),
             ci_low = tt$conf.int[1], ci_high = tt$conf.int[2],
             median_change = stats::median(x3 - x1),
             p_value = tt$p.value, stringsAsFactors = FALSE)
}

## =============================================================================
## Censored outcomes (serum bile acids, below-detection features)
## =============================================================================

## censor_status(): classify a value against its limits.
## Returns "left" (<= lloq), "right" (>= uloq) or "observed".
censor_status <- function(value, lloq, uloq) {
  ifelse(is.na(value), "left",
    ifelse(value <= lloq, "left",
      ifelse(value >= uloq, "right", "observed")))
}

## sign_test_censored(): sign test on the direction of a paired change when the
## direction is fixed by the censoring limits. A pair where both values are on
## the same censoring side (direction undetermined) is a tie.
## Each measurement is turned into an interval [lo, hi]; the change is positive
## if the "to" interval lies entirely above the "from" interval.
sign_test_censored <- function(df, from = PRIMARY_FROM, to = PRIMARY_TO) {
  make_interval <- function(value, status, lloq, uloq) {
    lo <- ifelse(status == "left", 0,    ifelse(status == "right", uloq, value))
    hi <- ifelse(status == "left", lloq, ifelse(status == "right", Inf,  value))
    cbind(lo, hi)
  }
  wk <- df[df$visit %in% c(from, to), ]
  wk$status <- censor_status(wk$value, wk$lloq, wk$uloq)
  split_pat <- split(wk, wk$patient_id)
  dir <- vapply(split_pat, function(p) {
    f <- p[p$visit == from, ]; t <- p[p$visit == to, ]
    if (nrow(f) != 1L || nrow(t) != 1L) return(NA_integer_)
    fi <- make_interval(f$value, f$status, f$lloq, f$uloq)
    ti <- make_interval(t$value, t$status, t$lloq, t$uloq)
    if (ti[1, "lo"] > fi[1, "hi"]) return(1L)   # increase certain
    if (ti[1, "hi"] < fi[1, "lo"]) return(-1L)  # decrease certain
    0L                                          # direction undetermined
  }, integer(1))
  dir <- dir[!is.na(dir) & dir != 0L]
  n_pos <- sum(dir > 0); n <- length(dir)
  p <- if (n == 0L) NA_real_ else stats::binom.test(n_pos, n, 0.5)$p.value
  data.frame(n_pairs = n, n_increase = n_pos, n_decrease = n - n_pos,
             p_value = p, stringsAsFactors = FALSE)
}

## censored_mi(): doubly censored multiple imputation of a paired change on the
## log scale, with Rubin pooling. The marginal log distribution is estimated by
## an interval-censored normal fit (survival::survreg); censored measurements
## are drawn from a truncated normal inside their censoring interval, the
## observed ones kept, and the mean paired log change pooled over imputations.
## Reported as geometric percent change with a 95% interval.
censored_mi <- function(df, from = PRIMARY_FROM, to = PRIMARY_TO,
                        n_imp = 100L) {
  wk <- df[df$visit %in% c(from, to), ]
  wk$status <- censor_status(wk$value, wk$lloq, wk$uloq)

  ## interval-censored normal fit on log scale for the marginal distribution
  loglo <- with(wk, ifelse(status == "left", log(pmax(lloq, .Machine$double.eps)) - 10,
                    ifelse(status == "right", log(uloq), log(value))))
  loghi <- with(wk, ifelse(status == "left", log(lloq),
                    ifelse(status == "right", log(uloq) + 10, log(value))))
  surv  <- survival::Surv(time = loglo, time2 = loghi, type = "interval2")
  fit   <- survival::survreg(surv ~ 1, dist = "gaussian")
  mu    <- stats::coef(fit)[[1]]
  sigma <- fit$scale

  rtrunc_norm <- function(lo, hi, mu, sigma) {
    plo <- stats::pnorm(lo, mu, sigma); phi <- stats::pnorm(hi, mu, sigma)
    stats::qnorm(stats::runif(1, plo, phi), mu, sigma)
  }
  draw_value <- function(row) {
    if (row$status == "observed") return(log(row$value))
    if (row$status == "left")  return(rtrunc_norm(-Inf, log(row$lloq), mu, sigma))
    rtrunc_norm(log(row$uloq), Inf, mu, sigma)
  }

  pat <- unique(wk$patient_id)
  ests <- numeric(n_imp); vars <- numeric(n_imp)
  for (m in seq_len(n_imp)) {
    dlog <- vapply(pat, function(id) {
      f <- wk[wk$patient_id == id & wk$visit == from, ]
      t <- wk[wk$patient_id == id & wk$visit == to, ]
      if (nrow(f) != 1L || nrow(t) != 1L) return(NA_real_)
      draw_value(t) - draw_value(f)
    }, numeric(1))
    dlog <- dlog[!is.na(dlog)]
    ests[m] <- mean(dlog)
    vars[m] <- stats::var(dlog) / length(dlog)
  }
  q  <- mean(ests)
  u  <- mean(vars)
  b  <- stats::var(ests)
  tt <- u + (1 + 1 / n_imp) * b
  se <- sqrt(tt)
  data.frame(n_pairs = length(pat),
             geo_percent_change = exp(q) - 1,
             ci_low  = exp(q - 1.96 * se) - 1,
             ci_high = exp(q + 1.96 * se) - 1,
             stringsAsFactors = FALSE)
}

## =============================================================================
## Multiplicity
## =============================================================================

## bh_within_family(): add a q column with Benjamini-Hochberg applied inside
## each family. df must have a "family" column and a p-value column.
bh_within_family <- function(df, p_col = "p_value", q_col = "q_value") {
  df[[q_col]] <- NA_real_
  for (fam in unique(df$family)) {
    i <- df$family == fam & !is.na(df[[p_col]])
    df[[q_col]][i] <- stats::p.adjust(df[[p_col]][i], method = "BH")
  }
  df
}

## =============================================================================
## Compositional helpers (microbiome and volatilome)
## =============================================================================

## clr(): centred log-ratio of a samples-by-features matrix, with a pseudocount
## added to zeros. Each row is divided by its geometric mean on the log scale.
clr <- function(mat, pseudocount = 0.5) {
  m <- mat
  m[m == 0] <- pseudocount
  logm <- log(m)
  sweep(logm, 1, rowMeans(logm), "-")
}

## prevalence_filter(): keep features present in at least "min_prev" fraction
## of samples. mat is samples by features.
prevalence_filter <- function(mat, min_prev = 0.10) {
  keep <- colMeans(mat > 0) >= min_prev
  mat[, keep, drop = FALSE]
}

## rarefied_alpha(): average alpha diversity over repeated rarefaction to a
## fixed depth. Returns observed richness, Shannon and inverse Simpson per
## sample. mat is samples by features (counts).
rarefied_alpha <- function(mat, depth, reps = 100L) {
  ok <- rowSums(mat) >= depth
  mat <- mat[ok, , drop = FALSE]
  acc <- matrix(0, nrow(mat), 3,
                dimnames = list(rownames(mat),
                                c("observed", "shannon", "invsimpson")))
  for (r in seq_len(reps)) {
    rr <- vegan::rrarefy(mat, depth)
    acc[, "observed"]   <- acc[, "observed"]   + vegan::specnumber(rr)
    acc[, "shannon"]    <- acc[, "shannon"]    + vegan::diversity(rr, "shannon")
    acc[, "invsimpson"] <- acc[, "invsimpson"] + vegan::diversity(rr, "invsimpson")
  }
  as.data.frame(acc / reps)
}

## permanova_within_patient(): PERMANOVA on a distance matrix testing the visit
## effect, with permutations restricted to within-patient swaps. Returns the
## marginal R2, pseudo-F and permutation p value.
permanova_within_patient <- function(dist_obj, meta, nperm = 4999L) {
  ctrl <- permute::how(blocks = factor(meta$patient_id), nperm = nperm)
  fit  <- vegan::adonis2(dist_obj ~ visit, data = meta,
                         permutations = ctrl, by = "margin")
  data.frame(r2 = fit$R2[1], pseudo_F = fit$F[1], p_value = fit$`Pr(>F)`[1],
             stringsAsFactors = FALSE)
}

## signflip_test(): sign-flip test on a set of per-patient shift vectors. The
## statistic is the squared norm of the mean shift across patients; the null
## flips the sign of each patient's whole vector. shift is patients by
## features.
signflip_test <- function(shift, nperm = 4999L) {
  stat <- function(s) sum(colMeans(s)^2)
  obs <- stat(shift)
  n <- nrow(shift)
  null <- replicate(nperm, {
    signs <- sample(c(-1, 1), n, replace = TRUE)
    stat(shift * signs)
  })
  data.frame(statistic = obs,
             p_value = (1 + sum(null >= obs)) / (nperm + 1),
             stringsAsFactors = FALSE)
}

## =============================================================================
## Volatilome preprocessing
## =============================================================================

## qc_rsd(): relative standard deviation per feature across QC injections,
## computed only where the feature is present above the LOD in at least
## "min_detect" of QC injections. mat is QC samples by features (linear scale).
qc_rsd <- function(mat, lod, min_detect = 0.80) {
  apply(mat, 2, function(x) {
    det <- x > lod
    if (mean(det) < min_detect) return(NA_real_)
    stats::sd(x[det]) / mean(x[det])
  })
}

## filter_voc_features(): keep features detected in more than "min_detect" of
## study samples and with a QC RSD below "max_rsd". Returns the kept feature
## names.
filter_voc_features <- function(study_mat, qc_mat, lod,
                                min_detect = 0.30, max_rsd = 0.30) {
  detected  <- colMeans(study_mat > lod) > min_detect
  rsd       <- qc_rsd(qc_mat, lod)
  reproduce <- !is.na(rsd) & rsd < max_rsd
  colnames(study_mat)[detected & reproduce]
}

## impute_left_censored(): below-LOD imputation on the log2 scale. For each
## feature a normal is fitted to the log2 of the detected values, and censored
## entries are drawn from that normal truncated at the LOD, so every imputed
## value stays below the LOD. This is a light reimplementation of the QRILC
## idea with truncation at a real, global LOD. mat is samples by features
## (linear scale).
impute_left_censored <- function(mat, lod) {
  log2lod <- log2(lod)
  out <- log2(mat)
  for (j in seq_len(ncol(mat))) {
    x   <- mat[, j]
    det <- x > lod
    if (sum(det) < 3L) {            # too few to fit, floor at the LOD
      out[!det, j] <- log2lod
      next
    }
    mu <- mean(log2(x[det])); sigma <- stats::sd(log2(x[det]))
    k  <- sum(!det)
    p  <- stats::runif(k, 0, stats::pnorm(log2lod, mu, sigma))
    out[!det, j] <- stats::qnorm(p, mu, sigma)
  }
  out
}

## pqn(): probabilistic quotient normalization on a linear-scale samples-by-
## features matrix, reference = median across samples. Returns the normalized
## linear matrix (apply log2 afterwards if needed).
pqn <- function(mat) {
  ref <- apply(mat, 2, stats::median)
  quot <- sweep(mat, 2, ref, "/")
  f <- apply(quot, 1, stats::median, na.rm = TRUE)
  sweep(mat, 1, f, "/")
}

## =============================================================================
## Long-to-wide helper for a samples-by-features matrix
## =============================================================================

## long_to_matrix(): turn a long table (row, col, value) into a dense matrix,
## filling absent combinations with "fill".
long_to_matrix <- function(df, row, col, value, fill = 0) {
  rows <- sort(unique(df[[row]])); cols <- sort(unique(df[[col]]))
  m <- matrix(fill, length(rows), length(cols), dimnames = list(rows, cols))
  m[cbind(match(df[[row]], rows), match(df[[col]], cols))] <- df[[value]]
  m
}
