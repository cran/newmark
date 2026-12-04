# Oracle: fixtures/siteResponse-reference.rds, written by the installed
# newmark 1.7.1 (build d57b64f) in its own R process, never together with
# newmark 5: the outputs of F_ST20 and SaF_ST17 on the examples of their
# manual pages.
siteReference <- function() readRDS(test_path("fixtures", "siteResponse-reference.rds"))

test_that("evaluateSiteFactor reproduces the ST20 factor of newmark 1.7.1", {
  Reference <- siteReference()
  Factor <- evaluateSiteFactor(PGA = c(0.05, 0.2, 0.5), Tn = 0.2, VS30 = 300, Vref = 760, model = "ST20")
  expectReproduces(as.list(Factor), stats::setNames(as.list(Reference$factorST20), c("muLnF", "sigmaLnF", "ID")))
  Factor <- evaluateSiteFactor(PGA = 0.1, Tn = 1.0, VS30 = 760, Vref = 3000, model = "ST20")
  expectReproduces(as.list(Factor), stats::setNames(as.list(Reference$factorST20at3000), c("muLnF", "sigmaLnF", "ID")))
})

test_that("evaluateSiteSa reproduces SaF_ST17 of newmark 1.7.1", {
  Site <- evaluateSiteSa(Sa = c(0.1, 0.2, 0.3, 0.4), PGA = rep(0.1, 4), Tn = 0.5, VS30 = 300, Vref = 760,
                         model = "ST17")
  expectReproduces(as.list(Site), stats::setNames(as.list(siteReference()$siteSaST17), c("muLnSaF", "sigmaLnSaF", "ID")))
})

test_that("the site ordinate is the rock ordinate shifted by the factor", {
  Factor <- evaluateSiteFactor(PGA = c(0.05, 0.3), Tn = 0.3, VS30 = 250, Vref = 760, model = "ST20")
  Site <- evaluateSiteSa(Sa = c(0.2, 0.6), PGA = c(0.05, 0.3), Tn = 0.3, VS30 = 250, Vref = 760, model = "ST20")
  expect_equal(Site$muLnSaF, log(c(0.2, 0.6)) + Factor$muLnF)
  expectReproduces(Site$sigmaLnSaF, Factor$sigmaLnF)
})

test_that("the reference condition is the unit factor, one row per PGA", {
  for (Model in c("ST20", "ST17")) {
    Factor <- evaluateSiteFactor(PGA = c(0.1, 0.2, 0.4), Tn = 0.5, VS30 = 760, Vref = 760, model = Model)
    expect_equal(Factor$muLnF, c(0, 0, 0))
    expect_equal(Factor$sigmaLnF, c(0, 0, 0))
  }
})

test_that("ST20 below its published range warns once per operation and keeps the value", {
  expect_warning(Low <- evaluateSiteFactor(0.4, 0.2, 150, 760, "ST20"),
                 "^VS30 = 150 m/s is below the 200 m/s lower bound of ST20", class = "siteDomainWarning")
  expect_equal(Low$muLnF, -0.2323697191, tolerance = 1e-9)
  expect_no_warning(evaluateSiteFactor(0.4, 0.2, 200, 760, "ST20"))
  expect_no_warning(evaluateSiteFactor(0.4, 0.2, 150, 760, "ST17"))
  # The refinement evaluates the factor at every period of three orders and reports its site condition once.
  Mixture <- data.frame(Tn = c(0, 0.2, 1), k = "oq", muLn = log(c(0.4, 0.6, 0.3)), sigmaLn = 0.5, w = 1)
  Messages <- capture_warnings(refineSiteMixture(Mixture, VS30 = 150, Vref = 760, model = "ST20", levels = 0.5,
                                                 orders = c(16L, 32L, 64L, 128L, 256L), tolerance = 2e-3))
  expect_identical(Messages,
                   "VS30 = 150 m/s is below the 200 m/s lower bound of ST20; the site factor is an extrapolation.")
  # An operation over several site profiles counts those below the bound.
  expect_warning(.warnSiteDomain(VS30 = c(150, 180, 217), Vref = 760, model = "ST20", operation = "buildDnTables"),
                 "^2 of the 3 site profiles have VS30 below the 200 m/s lower bound of ST20", class = "siteDomainWarning")
})

test_that("site factor inputs outside the models fail explicitly", {
  expect_error(evaluateSiteFactor(0.1, 0.2, 300, 760, "ST99"), "model must be")
  expect_error(evaluateSiteFactor(0.1, 0.2, 300, 500, "ST20"), "760 or 3000")
  expect_error(evaluateSiteFactor(-0.1, 0.2, 300, 760, "ST20"), "non-negative")
  expect_error(evaluateSiteFactor(0.1, c(0.2, 0.3), 300, 760, "ST20"), "one finite")
  expect_warning(evaluateSiteFactor(0.1, 12, 300, 760, "ST20"), "^Tn = 12 s exceeds .* clamped to 10 s[.]$", class = "moduleWarning")
  expect_warning(Above <- evaluateSiteFactor(0.1, 21, 300, 760, "ST17"), "^Tn = 21 s exceeds .* clamped to 20 s[.]$",
                 class = "moduleWarning")
  expect_no_warning(End <- evaluateSiteFactor(0.1, 20, 300, 760, "ST17"))
  expect_equal(Above, End)
  expect_error(evaluateSiteSa(c(0.1, 0.2), 0.1, 0.2, 300, 760, "ST20"), "equal length")
})
