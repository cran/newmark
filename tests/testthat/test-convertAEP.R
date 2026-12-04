# Direct checks of the hazard-side calculations: definitions that hold
# exactly.
test_that("convertAEP applies the Poisson relations", {
  AUX <- convertAEP(AEP = c(1 / 475, 1 / 2475), IT = c(50, 1))
  expect_equal(AUX$TR, 1 / c(1 / 475, 1 / 2475))
  expect_equal(AUX$POE, -expm1(-c(50, 1) * c(1 / 475, 1 / 2475)))
  expect_error(convertAEP(AEP = 0.01, IT = 0), "finite and > 0")
})

test_that("convertAEP stops on a negative rate and keeps zero and missing rates", {
  expect_error(convertAEP(AEP = c(1 / 475, -1 / 475), IT = 50), "nonnegative annual exceedance rates")
  AUX <- convertAEP(AEP = c(0, NA), IT = 50)
  expect_equal(AUX$POE, c(0, NA))
  expect_equal(AUX$TR, c(Inf, NA))
})
