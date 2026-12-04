# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of newmark: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Hazard curves from an Excel workbook
#'
#' @description
#' Reads annual exceedance rates from a local workbook, retaining the
#' oscillator period and sheet label for each rate. Each rate is paired with
#' the probability of exceedance over the investigation time and its return
#' period.
#'
#' @param file Character string giving the path to an \code{.xlsx} workbook.
#'   Sheet names start with \code{p=}, followed by the curve label. On each
#'   selected sheet, \code{Tn} holds oscillator periods \eqn{T_n} in seconds.
#'   The other column names are spectral accelerations \eqn{S_a} in g and their
#'   cells contain annual exceedance rates \eqn{\lambda} in inverse years.
#' @param IT One finite positive number giving the investigation time \eqn{IT} in years.
#' @returns A \code{data.table} with one row per retained cell, in these columns:
#'   \describe{
#'     \item{\code{Tn}}{Oscillator period in seconds. Its type comes from the workbook.}
#'     \item{\code{p}}{Character curve label from the sheet name. A numeric label such as \code{0.840} becomes \code{"0.84"}.}
#'     \item{\code{IT}}{Numeric investigation time in years.}
#'     \item{\code{Sa}}{Numeric spectral acceleration in g, from the column name.}
#'     \item{\code{POE}}{Numeric probability \eqn{P_{IT}} of at least one exceedance during \code{IT}.}
#'     \item{\code{AEP}}{Annual exceedance rate \eqn{\lambda} in inverse years, numeric for numeric cells.}
#'     \item{\code{TR}}{Numeric return period \eqn{T_R} in years.}
#'   }
#'
#' @details
#' Only cells with a positive rate contribute a row. Under Poisson occurrence,
#' the probability of exceedance during the investigation time and the return
#' period are
#' \deqn{P_{IT} = 1 - \exp(-\lambda\,IT), \qquad T_R = 1/\lambda.}{P_IT = 1 - exp(-lambda * IT), T_R = 1/lambda.}
#' The curves are taken as supplied: the workbook states which statistic of the hazard each sheet holds.
#' The sheet supplies the curve label \code{p}. The calculated probability is
#' returned separately in \code{POE}.
#'
#' @section Conditions:
#' Reading the workbook requires \pkg{readxl}. A missing file, an invalid
#' \code{IT}, no sheets starting with \code{p=}, or a selected sheet without
#' \code{Tn} stops the call. A sheet with only \code{Tn} is skipped with a
#' \code{moduleWarning} that identifies the sheet. If all selected sheets are
#' skipped, the result has zero rows and the seven columns, with a numeric \code{Tn}. A nonnumeric intensity
#' heading gives \code{NA} in \code{Sa} for retained cells in that column.
#'
#' @examples
#' if (requireNamespace("readxl", quietly = TRUE)) {
#'   Workbook <- system.file("extdata", "hazardWorkbook.xlsx", package = "newmark")
#'   Curves <- readHazardWorkbook(file = Workbook, IT = 50)
#'   # Read the tabulated point nearest 475 years on the mean PGA curve.
#'   Curve <- Curves[Curves$Tn == 0 & Curves$p == "mean", ]
#'   print(Curve[which.min(abs(Curve$TR - 475)), c("Sa", "AEP", "POE", "TR")])
#' }
#'
#' @seealso [convertAEP()] for the conversion of annual rates.
#'   [evaluateUniformHazard()] for spectral ordinates at selected return periods.
#' @references
#' Baker, J. W. (2008). \emph{An Introduction to Probabilistic Seismic Hazard
#' Analysis (PSHA)}, Section 2.3 (conversion of the tabulated rates to
#' exceedance probabilities and mean return periods).
#' @export
readHazardWorkbook <- function(file, IT) {
  if (!file.exists(file)) {
    stop("File not found: ", file)
  }
  if (!is.numeric(IT) || length(IT) != 1L || !is.finite(IT) || IT <= 0) {
    stop("IT must be one finite positive investigation time")
  }
  Sheets <- grep("^p=", readxl::excel_sheets(file), value = TRUE)
  if (!length(Sheets)) {
    stop("No sheets named 'p=...' found in: ", file)
  }
  OUT <- rbindlist(lapply(Sheets, function(Sheet) {
    DT <- as.data.table(readxl::read_xlsx(file, sheet = Sheet))
    if (!"Tn" %in% names(DT)) {
      stop("Missing column 'Tn' in sheet '", Sheet, "'.")
    }
    COLS <- setdiff(names(DT), "Tn")
    if (!length(COLS)) {
      .warn("No measure columns in sheet '", Sheet, "'. Skipping.", operation = "readHazardWorkbook", path = file)
      return(NULL)
    }
    DT <- melt(DT, id.vars = "Tn", measure.vars = COLS, variable.name = "Sa", value.name = "AEP",
               variable.factor = FALSE)[AEP > 0]
    Kind <- sub("p=", "", Sheet, fixed = TRUE)
    # Kinds such as "mean" are not numbers; the coercion warning carries no information.
    Number <- suppressWarnings(as.numeric(Kind))
    if (Kind != "mean" && !is.na(Number)) Kind <- as.character(Number)
    # Column names that are not numbers give NA levels, kept visible.
    DT[, `:=`(p = Kind, IT = IT, Sa = suppressWarnings(as.numeric(Sa)))]
    DT[, c("POE", "TR") := convertAEP(AEP, IT)]
    setcolorder(DT, c("Tn", "p", "IT", "Sa", "POE", "AEP", "TR"))
    DT
  }), use.names = TRUE, fill = TRUE)
  if (length(OUT)) return(OUT)
  # Every selected sheet was skipped: the empty result keeps the columns.
  data.table(Tn = numeric(), p = character(), IT = numeric(), Sa = numeric(), POE = numeric(), AEP = numeric(),
             TR = numeric())
}

# Names resolved by data.table inside the hazard-side functions.
utils::globalVariables("AEP")
