# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of newmark: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Uniform-hazard spectral accelerations at selected return periods
#'
#' @description
#' Evaluates each supplied hazard curve at the requested return periods. Group
#' the curves by oscillator period to obtain the spectral accelerations of a
#' uniform-hazard spectrum.
#'
#' @param curves A data frame or \code{data.table} with return periods
#'   \code{TR} (\eqn{T_R}) in years, spectral accelerations \code{Sa}
#'   (\eqn{S_a}) in g, and the
#'   columns named in \code{by}.
#' @param TR Nonempty numeric vector of finite positive target return periods \eqn{T_R}
#'   in years.
#' @param by Character vector of distinct column names that identify a curve,
#'   such as \code{"Tn"} or \code{c("Tn", "p")}. The names must differ from
#'   \code{TR} and \code{Sa}.
#' @returns A \code{data.table} with one row per curve and requested return
#'   period. The grouping columns retain their input values and types.
#'   \code{TR} is the requested numeric return period \eqn{T_R} in years and \code{Sa}
#'   is the interpolated numeric spectral acceleration \eqn{S_a(T_R)} in g. Curves appear
#'   in input order and return periods in request order within each curve.
#'
#' @details
#' For consecutive return periods \eqn{T_1,T_2} with spectral accelerations
#' \eqn{S_1,S_2}, interpolation is linear in both logarithms. At a target
#' return period \eqn{T_R} between the two points,
#' \deqn{S_a(T_R) = \exp\left[\ln S_1 +
#'   \frac{\ln(T_R/T_1)}{\ln(T_2/T_1)}\ln(S_2/S_1)\right].}{Sa(T_R) = exp(log(S1) + log(T_R/T1) * log(S2/S1) / log(T2/T1)).}
#' Outside the curve, the nearest endpoint supplies the ordinate within a
#' margin of \eqn{\max(0.5,10^{-4}T_{\max})}{max(0.5, 0.0001 * Tmax)}
#' years. Here \eqn{T_{\max}} is the largest return period among the retained
#' nodes of that curve and all requested periods.
#' The result evaluates the given curve (for OpenQuake, a statistic curve of
#' the logic tree) at the return period; the ordinate of a mean curve is not,
#' in general, the mean of the ordinates.
#'
#' @section Conditions:
#' The call stops if \code{curves} is not a data frame or lacks \code{TR},
#' \code{Sa}, or any column named in \code{by}. It also stops for an invalid
#' grouping column or an invalid target period.
#' Within each curve it discards nonfinite or nonpositive pairs of
#' \code{TR} and \code{Sa}. At a repeated return period it keeps the largest
#' \code{Sa} and emits a \code{moduleNote} if the accelerations differ when
#' rounded to 12 significant digits. Fewer than two distinct usable return
#' periods, a target beyond the endpoint margin, or a nonfinite interpolated
#' logarithm stops the call and identifies the curve. An out-of-range error
#' also reports the requested and available ranges. The calculation runs in memory.
#'
#' @examples
#' Spectrum <- evaluateUniformHazard(VancouverSpectra, TR = c(100, 2475), by = "Tn")
#' # Read the peak ground acceleration (g) for the two return periods.
#' Spectrum[Spectrum$Tn == 0, c("TR", "Sa")]
#'
#' @seealso [readHazardWorkbook()] supplies curves that can be grouped by
#'   oscillator period and sheet label.
#' @references
#' Baker, J. W. (2008). \emph{An Introduction to Probabilistic Seismic Hazard
#' Analysis (PSHA)}, Section 2.4 (construction of the uniform-hazard spectrum).
#'
#' GEM (2022). \emph{The OpenQuake-engine User Manual}, Section 2.3.3, p. 57
#' (statistical hazard curves across logic-tree realizations).
#' @export
evaluateUniformHazard <- function(curves, TR, by) {
  if (!is.character(by) || anyDuplicated(by) || any(by %in% c("TR", "Sa"))) {
    stop("by must name distinct columns other than TR and Sa")
  }
  if (!is.data.frame(curves) || !all(c("TR", "Sa", by) %in% names(curves))) {
    stop("curves must be a table with columns TR, Sa and ", paste(by, collapse = ", "))
  }
  if (!is.numeric(TR) || !length(TR) || any(!is.finite(TR) | TR <= 0)) {
    stop("TR must contain finite positive return periods")
  }
  Target <- TR
  as.data.table(curves)[, .evaluateCurve(TR, Sa, Target, .BY), by = by]
}

.evaluateCurve <- function(TR, Sa, Target, curve) {
  Label <- paste(vapply(names(curve), function(x) paste0(x, "=", as.character(curve[[x]])), character(1)),
                 collapse = ", ")
  DT <- data.table(TR = as.numeric(TR), Sa = as.numeric(Sa))[is.finite(TR) & TR > 0 & is.finite(Sa) & Sa > 0]
  if (nrow(DT) < 2L) {
    stop("Need at least two positive (TR, Sa) points for ", Label, ".")
  }
  setorder(DT, TR)
  if (anyDuplicated(DT$TR)) {
    DT <- DT[, .(Sa = max(Sa), nSa = uniqueN(signif(Sa, 12))), by = TR]
    if (any(DT$nSa > 1L)) {
      .inform("moduleNote", "Collapsing duplicate TR nodes by keeping max Sa in ", Label, ".", operation = "evaluateUniformHazard")
    }
    DT <- DT[, .(TR, Sa)]
    setorder(DT, TR)
  }
  if (nrow(DT) < 2L) {
    stop("Need at least two unique TR nodes for ", Label, ".")
  }
  Lower <- min(DT$TR)
  Upper <- max(DT$TR)
  Margin <- max(0.5, 1e-4 * max(c(abs(DT$TR), abs(Target))))
  if (min(Target) < Lower - Margin || max(Target) > Upper + Margin) {
    stop("Requested TR grid [", signif(min(Target), 8), ", ", signif(max(Target), 8),
         "] exceeds imported curve range [", signif(Lower, 8), ", ", signif(Upper, 8),
         "] for ", Label, ". Expand the imported POE grid or narrow the requested TR instead of extrapolating.")
  }
  LogSa <- stats::approx(x = log(DT$TR), y = log(DT$Sa), xout = log(pmin(pmax(Target, Lower), Upper)),
                         method = "linear", ties = "ordered")$y
  if (any(!is.finite(LogSa))) {
    stop("Interpolation failed for ", Label, ".")
  }
  data.table(TR = Target, Sa = exp(LogSa))
}
