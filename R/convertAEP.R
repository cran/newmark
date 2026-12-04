# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of newmark: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Exceedance probabilities and return periods from annual rates
#'
#' @description
#' Converts each annual exceedance rate to the probability of at least one
#' exceedance during a specified investigation time and to a return period
#' in years.
#'
#' @param AEP Numeric vector of annual exceedance rates \eqn{\lambda} in
#'   inverse years. An exceedance rate is nonnegative.
#' @param IT Numeric investigation time \eqn{IT} in years. Supply one finite positive
#'   value for all rates or one finite positive value per rate.
#' @returns A \code{data.table} with one row per input rate, in input order.
#'   Both columns are numeric. \code{POE} is the probability \eqn{P_{IT}} of at
#'   least one exceedance during \code{IT}. \code{TR} is the return period
#'   \eqn{T_R} in years.
#'
#' @details
#' Under Poisson occurrence, the probability of at least one exceedance
#' during the investigation time and the mean return period are
#' \deqn{P_{IT} = 1 - \exp(-\lambda\,IT), \qquad T_R = 1/\lambda.}{P_IT = 1 - exp(-lambda * IT), T_R = 1/lambda.}
#'
#' @section Conditions:
#' Both arguments are converted to numeric values. The call stops if the
#' length of \code{IT} is neither one nor the number of rates, if any
#' investigation time is nonfinite or nonpositive, or if any rate is
#' negative. A zero rate gives \code{POE = 0} and \code{TR = Inf}. A missing
#' rate gives a missing value in both columns. The conversion runs in memory.
#'
#' @examples
#' Exceedance <- convertAEP(AEP = c(1 / 475, 1 / 2475), IT = 50)
#' # Percent chance of at least one exceedance in 50 years, for each return period.
#' data.frame(TR = Exceedance$TR, percent = round(100 * Exceedance$POE, 2))
#'
#' @seealso [readHazardWorkbook()] applies the conversion to rates in a workbook.
#' @references
#' Baker, J. W. (2008). \emph{An Introduction to Probabilistic Seismic Hazard
#' Analysis (PSHA)}, Section 2.3 (annual rates, probabilities and return periods).
#'
#' Cornell, C. A. (1968). Engineering Seismic Risk Analysis. \emph{Bulletin of
#' the Seismological Society of America}, 58, 1583--1606, equations 18--21
#' (Poisson occurrence and the probability of no exceedance).
#' @export
convertAEP <- function(AEP, IT) {
  AEP <- as.numeric(AEP)
  # A missing rate stays missing in both columns; only a negative one stops.
  if (any(AEP < 0, na.rm = TRUE)) stop("AEP must hold nonnegative annual exceedance rates")
  data.table(POE = -expm1(-.recycleIT(IT, length(AEP)) * AEP), TR = 1 / AEP)
}

# One finite positive investigation time per value.
.recycleIT <- function(IT, n) {
  IT <- as.numeric(IT)
  if (!(length(IT) %in% c(1L, n))) {
    stop("Investigation time must be scalar or match the data length.")
  }
  if (any(!is.finite(IT) | IT <= 0)) {
    stop("Investigation time must be finite and > 0.")
  }
  rep_len(IT, n)
}
