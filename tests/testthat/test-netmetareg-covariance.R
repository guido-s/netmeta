#
# Setup
#

# Smoking cessation data with a study-level covariate
#
data(smokingcessation)
smoke <- smokingcessation
smoke$x <- rep(1:2, 12)
#
pw.smoke <- pairwise(list(treat1, treat2, treat3),
                     event = list(event1, event2, event3),
                     n = list(n1, n2, n3),
                     data = smoke, sm = "OR")
#
contr.smoke <- data.frame(TE = pw.smoke$TE, seTE = pw.smoke$seTE,
                          t1 = pw.smoke$treat1, t2 = pw.smoke$treat2,
                          study = pw.smoke$studlab, x = pw.smoke$x)

# Continuous outcome with a three-arm study
#
arms <- data.frame(
  study = c("S1", "S1", "S1", rep(paste0("S", 2:7), each = 2)),
  treat = c("A", "B", "C", "A", "B", "A", "C", "B", "C", "A", "B", "A", "C",
            "B", "C"),
  mean = c(10, 12, 15, 9, 11, 11, 14, 10, 13, 12, 12, 8, 13, 11, 12),
  sd = 4,
  n = c(20, 25, 30, rep(40, 12)))

#
# Tests
#

test_that("netmetareg() gives same results for arm- and contrast-level data", {
  nma1 <- netmeta(pw.smoke, reference.group = "A")
  nma2 <- netmeta(TE, seTE, t1, t2, study, data = contr.smoke, sm = "OR",
                  reference.group = "A")
  #
  for (method.tau in c("FE", "REML")) {
    nmr1 <- netmetareg(nma1, x, method.tau = method.tau)
    nmr2 <- netmetareg(nma2, x, method.tau = method.tau)
    #
    expect_equal(as.matrix(nmr1$V), as.matrix(nmr2$V))
    expect_equal(coef(nmr1), coef(nmr2), tolerance = 1e-6)
    expect_equal(vcov(nmr1), vcov(nmr2), tolerance = 1e-6)
  }
})

test_that("netmetareg() uses shared-arm variance without sample sizes", {
  data(dietaryfat)
  dat <- dietaryfat
  dat$x <- log(dat$years1 + dat$years2)
  #
  pw <- pairwise(list(treat1, treat2, treat3), list(d1, d2, d3),
                 time = list(years1, years2, years3),
                 studlab = ID, data = dat)
  nma <- netmeta(pw, reference.group = "1")
  nmr <- netmetareg(nma, x, method.tau = "FE", assumption = "common")
  #
  V <- as.matrix(nmr$V)
  sel <- which(rowSums(V != 0) > 1)
  arm3 <- subset(dat, !is.na(treat3))
  #
  expect_length(sel, 2)
  expect_equal(unname(V[sel[1], sel[2]]), 1 / arm3$d1)
})

test_that("ratio of means: covariance in multi-arm study is considered", {
  pw <- pairwise(treat = treat, mean = mean, sd = sd, n = n,
                 studlab = study, data = arms, sm = "ROM")
  nma1 <- netmeta(pw, reference.group = "A", method.tau = "REML",
                  keeprma = TRUE)
  nma2 <- netmeta(pw$TE, pw$seTE, pw$treat1, pw$treat2, pw$studlab,
                  sm = "ROM", reference.group = "A", method.tau = "REML")
  #
  # Variance of log mean in arm A of study S1
  #
  expect_equal(unname(as.matrix(nma1$rma.tau$V)[1, 2]), 4^2 / (20 * 10^2))
  expect_equal(nma1$tau, nma2$tau)
  expect_equal(nma1$TE.random, nma2$TE.random)
  expect_equal(nma1$seTE.random, nma2$seTE.random)
  #
  pw$x <- as.numeric(factor(pw$studlab)) %% 3
  nma3 <- netmeta(pw, reference.group = "A")
  nmr <- netmetareg(nma3, x, method.tau = "FE", assumption = "common")
  expect_equal(unname(as.matrix(nmr$V)[1, 2]), 4^2 / (20 * 10^2))
})

test_that("netmetareg() works for redundant comparisons in four-arm study", {
  # Two reference and two other treatments in study S1: four comparisons, but
  # only three are independent
  #
  arms4 <- data.frame(
    study = c(rep("S1", 4), rep(paste0("S", 2:7), each = 2)),
    treat = c("A", "B", "C", "D", "A", "C", "A", "D", "B", "C", "B", "D",
              "A", "C", "B", "D"),
    event = c(20, 25, 30, 28, 15, 22, 18, 25, 30, 33, 21, 30, 12, 20, 25, 24),
    n = 100)
  pw <- pairwise(treat = treat, event = event, n = n, studlab = study,
                 data = arms4, sm = "OR")
  dir <- c(A = 0, B = 0, C = 1, D = 1)
  dat <- data.frame(TE = pw$TE, seTE = pw$seTE,
                    treat1 = pw$treat1, treat2 = pw$treat2,
                    study = pw$studlab,
                    x = as.numeric(factor(pw$studlab)) %% 3,
                    d1 = dir[pw$treat1], d2 = dir[pw$treat2])
  nma <- netmeta(TE, seTE, treat1, treat2, study, data = dat, sm = "OR",
                 reference.group = "A")
  nmr <- netmetareg(nma, x, method.tau = "FE", consistency = FALSE,
                    assumption = "common",
                    direction1 = "d1", direction2 = "d2")
  #
  expect_equal(sum(nmr$data$studlab == "S1"), 4)
  expect_true(all(is.finite(coef(nmr))))
})
