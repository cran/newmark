# Oracle: the products of project AR-M2V4D (data/hazard/uhs/M2V4D/CFD/UHSRock.Rds,
# data/hazard/tables/MCETable.Rds, data/newmark/ShearTable.Rds and
# data/newmark/M2V4D/CFD/PGATable.csv, SHA-256 a8b697c529af8fdc...),
# restricted to the shear pairs S135/U1 and
# S135/U2, and the newmark 1.7.1 site response of the first pair
# (.fitSiteProducts at TR 100 and .fitSaFConverged for the MCE), stored in
# fixtures/siteResponse-reference.rds by the installed newmark 1.7.1 (build
# d57b64f) in its own R process, never together with newmark 5.
projectReference <- function() readRDS(test_path("fixtures", "siteResponse-reference.rds"))$project

test_that("buildPGATable reproduces stored CSV rows with tolerance only for PGA", {
  skip_on_cran()
  Project <- projectReference()
  # One of the two pairs of this project has a mean VS30 below the published range of ST20.
  expect_warning(Table <- buildPGATable(rock = Project$rock, MCE = Project$mce, shear = Project$shear,
                                        modelID = "M2V4D", siteID = "CFD", TR = Project$family),
                 "^1 of the 2 site profiles have VS30 below the 200 m/s lower bound of ST20", class = "siteDomainWarning")
  FILE <- tempfile(fileext = ".csv")
  on.exit(unlink(FILE), add = TRUE)
  data.table::fwrite(Table, FILE, na = "NA")
  expectReproducesLines(readLines(FILE), Project$csv)
  expect_identical(data.table::key(Table), c("siteID", "ID", "TR", "IDg", "IDm"))
  expect_identical(names(Table), c("IDg", "IDm", "ID", "TR", "PGA", "Vs30", "siteID", "units.PGA"))
})

test_that("the refined site demands of one pair are those of newmark 1.7.1", {
  Project <- projectReference()
  VS30 <- Project$shear[IDm == "U1", VS30]
  # The mean VS30 of this pair, 193 m/s, lies below the published range of ST20.
  expect_warning(Mixture <- refineSiteMixture(Project$rock[TR == 100, .(Tn, k, muLn, sigmaLn, w)], VS30 = VS30,
                                              Vref = 760, model = "ST20",
                                              levels = c(0.05, 0.10, 0.16, 0.50, 0.84, 0.90, 0.95),
                                              orders = c(16, 32, 64, 128, 256), tolerance = 2e-3),
                 "^VS30 = 193 m/s is below the 200 m/s lower bound of ST20", class = "siteDomainWarning")
  expectReproduces(as.list(Mixture$mixture), as.list(Project$mixtureTR100))
  expect_identical(Mixture$order, 64L)
  Rock <- Project$mce[, .(Tn, p, Sa)]
  expect_warning(Spectrum <- refineSiteSpectrum(Rock, VS30 = VS30, Vref = 760, model = "ST20",
                                                orders = c(32, 64, 128, 256), tolerance = 2e-3),
                 "^VS30 = 193 m/s is below the 200 m/s lower bound of ST20", class = "siteDomainWarning")
  expectReproduces(as.list(Spectrum$spectrum), as.list(Project$spectrumMCE[, .(Tn, p, Sa, SaF)]))
  expect_identical(Spectrum$order, attr(Project$spectrumMCE, "quadratureOrder"))
  expectReproduces(Spectrum$change, attr(Project$spectrumMCE, "convergence"))
})

test_that("inconsistent product inputs fail explicitly", {
  Project <- projectReference()
  expect_error(buildPGATable(Project$rock, Project$mce, Project$shear, "M2V4D", "CFD", c(100, 200)),
               "return periods of TR")
  expect_error(buildPGATable(Project$rock, Project$mce, Project$shear, "M2V4D", "XYZ", Project$family),
               "return periods of TR")
  expect_error(buildPGATable(Project$rock, Project$mce[, TR := 1], Project$shear, "M2V4D", "CFD", Project$family),
               "must not contain TR")
})

test_that("the mean PGA of a return period is the sum in double of its site components", {
  # The rock lognormal of the help example at TR 100; summed in long double,
  # the components of its refined site mixture give each PGA a few units away
  # in the last place.
  Rock <- data.table::data.table(ID = "TEST", siteID = "TST", TR = 100, Tn = c(0, 0.2, 1),
                                 Sa = c(0.3, 0.45, 0.24), Vs30 = 760, Vref = 760)
  Rock[, `:=`(k = "oq", muLn = log(Sa) - 0.4^2 / 2, sigmaLn = 0.4, w = 1)]
  Levels <- c(0.05, 0.10, 0.16, 0.50, 0.84, 0.90, 0.95)
  MCE <- Rock[, .(p = c(sprintf("%.2f", Levels), "mean"), Sa = c(exp(muLn + 0.4 * qnorm(Levels)), Sa)), by = Tn]
  MCE[, `:=`(ID = "MCE", siteID = "TST", Vs30 = 760, Vref = 760)]
  Shear <- data.table::data.table(IDg = c("G1", "G2"), IDm = c("U1", "U2"), VS30 = c(360, 560), Vref = 760,
                                  level = "mean")
  Table <- buildPGATable(Rock, MCE, Shear, modelID = "TEST", siteID = "TST", TR = 100)
  Expected <- vapply(Shear$VS30, function(v) {
    Mixture <- refineSiteMixture(Rock[, .(Tn, k, muLn, sigmaLn, w)], VS30 = v, Vref = 760, model = "ST20",
                                 levels = Levels, orders = c(16L, 32L, 64L, 128L, 256L), tolerance = 2e-3)$mixture
    Mixture[Tn == 0, Reduce(`+`, w * exp(muLn + sigmaLn^2 / 2))]
  }, numeric(1L))
  expectReproduces(Table[ID == "TEST", PGA], Expected)
})
