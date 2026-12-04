# A workbook whose two selected sheets hold periods only: each sheet is
# skipped with its warning and the empty result keeps the seven columns.
test_that("readHazardWorkbook keeps the seven columns when every selected sheet is skipped", {
  skip_if_not_installed("readxl")
  Messages <- capture_warnings(
    OUT <- readHazardWorkbook(file = test_path("fixtures", "hazard-workbook-periods-only.xlsx"), IT = 50)
  )
  expect_identical(Messages, paste0("No measure columns in sheet '", c("p=mean", "p=0.84"), "'. Skipping."))
  expect_identical(nrow(OUT), 0L)
  expect_identical(vapply(OUT, typeof, character(1L)),
                   c(Tn = "double", p = "character", IT = "double", Sa = "double", POE = "double", AEP = "double",
                     TR = "double"))
})
