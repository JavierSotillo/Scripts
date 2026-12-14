# =============================================================================
# Pairwise agreement (Cohen's kappa) and paired comparison of sensitivity and
# specificity (exact McNemar test with Holm adjustment) between diagnostic tests
# for urogenital schistosomiasis.
#
# Mutengo MM et al. Diagnostic accuracy of molecular and non-molecular assays
# for urogenital schistosomiasis in Zambian schoolchildren: a latent class and
# composite reference standard analysis. Tropical Medicine and Health.
#
# Produces Additional file 2 (Table S2) and Additional file 3 (Table S3).
# Input: Additional file 1 (Table S1), one row per participant (n = 89).
# =============================================================================

# ---- Settings ----------------------------------------------------------------
input_file  <- "data/Table_S1.xlsx"   # Additional file 1 (Table S1)
input_skip  <- 2                      # rows above the header in Table S1
output_dir  <- "results"
alpha       <- 0.05

# Column names in Table S1 and the labels used in the output
tests <- c(qPCR = "qPCR", Microscopy = "Microscopy", `LAMP-Sh` = "Sh-LAMP",
           `LAMP-G` = "LAMP-G", HAEMATURIA = "Microhaematuria", ELISA = "ELISA")
references <- c(Microscopy = "Microscopy", LCA_RESULT = "LCA", CRS = "CRS")

# ---- Packages ----------------------------------------------------------------
for (p in c("readxl")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(readxl)

# ---- Data --------------------------------------------------------------------
raw <- as.data.frame(read_excel(input_file, skip = input_skip))
to01 <- function(x) {
  x <- toupper(trimws(as.character(x)))
  ifelse(x == "POSITIVE", 1L, ifelse(x == "NEGATIVE", 0L, NA_integer_))
}
dat <- as.data.frame(lapply(raw[, c(names(tests), names(references)[-1])], to01))
names(dat) <- c(unname(tests), unname(references)[-1])
dat <- dat[stats::complete.cases(dat), ]
stopifnot(nrow(dat) == 89)
dir.create(output_dir, showWarnings = FALSE)

# ---- Cohen's kappa (Table S2) --------------------------------------------------
# Asymptotic 95% CI with SE = sqrt(po(1 - po) / (n(1 - pe)^2)); test of
# kappa = 0 with SE0 = sqrt(pe / (n(1 - pe))). Interpretation after Landis and Koch.
kappa_stats <- function(a, b) {
  n  <- length(a)
  po <- mean(a == b)
  pe <- mean(a) * mean(b) + (1 - mean(a)) * (1 - mean(b))
  k  <- (po - pe) / (1 - pe)
  se <- sqrt(po * (1 - po) / (n * (1 - pe)^2))
  se0 <- sqrt(pe / (n * (1 - pe)))
  z <- stats::qnorm(1 - alpha / 2)
  c(agreement_pct = 100 * po, kappa = k, ci_low = k - z * se, ci_high = k + z * se,
    p = 2 * stats::pnorm(-abs(k / se0)))
}
landis_koch <- function(k) {
  cut(k, c(-Inf, 0, 0.20, 0.40, 0.60, 0.80, 1),
      labels = c("poor", "slight", "fair", "moderate", "substantial", "almost perfect"))
}
pairs <- utils::combn(unname(tests), 2)
s2 <- do.call(rbind, lapply(seq_len(ncol(pairs)), function(i) {
  st <- kappa_stats(dat[[pairs[1, i]]], dat[[pairs[2, i]]])
  data.frame(test1 = pairs[1, i], test2 = pairs[2, i], t(st))
}))
s2$LandisKoch <- as.character(landis_koch(s2$kappa))
s2_out <- transform(s2, agreement_pct = round(agreement_pct, 1), kappa = round(kappa, 2),
                    ci_low = round(ci_low, 2), ci_high = round(ci_high, 2), p = signif(p, 3))
utils::write.csv(s2_out, file.path(output_dir, "Table_S2_kappa.csv"), row.names = FALSE)

# ---- Exact McNemar test (Table S3) ---------------------------------------------
# Within each reference standard, every pair of tests is compared for sensitivity
# (reference-positive participants) and specificity (reference-negative
# participants). Exact two-sided McNemar test = binomial test on the discordant
# pairs. A test is not compared with the reference standard that contains it as
# the sole criterion (microscopy against microscopy). p-values are adjusted with
# the Holm method within each reference standard and measure.
mcnemar_exact <- function(x, y) {
  b <- sum(x == 1 & y == 0); c <- sum(x == 0 & y == 1)
  p <- if (b + c == 0) 1 else stats::binom.test(b, b + c, 0.5)$p.value
  c(discordant_1only = b, discordant_2only = c, p_exact = p)
}
s3 <- list()
for (r in names(references)) {
  ref  <- if (r == "Microscopy") dat[["Microscopy"]] else dat[[references[[r]]]]
  cand <- setdiff(unname(tests), if (r == "Microscopy") "Microscopy" else character(0))
  rp   <- utils::combn(cand, 2)
  for (m in c("sensitivity", "specificity")) {
    keep <- if (m == "sensitivity") ref == 1 else ref == 0
    rows <- lapply(seq_len(ncol(rp)), function(i) {
      t1 <- rp[1, i]; t2 <- rp[2, i]
      x <- dat[[t1]][keep]; y <- dat[[t2]][keep]
      if (m == "specificity") { x <- 1 - x; y <- 1 - y }   # 1 = correct result
      st <- mcnemar_exact(x, y)
      data.frame(reference = references[[r]], measure = m, test1 = t1, test2 = t2,
                 value1 = round(100 * mean(x), 1), value2 = round(100 * mean(y), 1),
                 t(st))
    })
    block <- do.call(rbind, rows)
    block$p_holm <- stats::p.adjust(block$p_exact, method = "holm")
    s3[[paste(r, m)]] <- block
  }
}
s3 <- do.call(rbind, s3); rownames(s3) <- NULL
utils::write.csv(transform(s3, p_exact = signif(p_exact, 3), p_holm = signif(p_holm, 3)),
                 file.path(output_dir, "Table_S3_mcnemar.csv"), row.names = FALSE)

cat("Table S2:", nrow(s2), "pairs; Table S3:", nrow(s3), "comparisons\n")
cat("Written to", normalizePath(output_dir), "\n")
print(sessionInfo()$R.version$version.string)
