# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of newmark: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' Calibration range of yield acceleration of each displacement model
#'
#' Tabulates the yield accelerations within which the regression of each
#' displacement model was calibrated. The rigid model `AM88` was regressed
#' on critical acceleration ratios between 0.1 and 0.9 (Ambraseys and Menu
#' 1988, p. 1001), so its bounds are 0.1 and 0.9 of the peak ground
#' acceleration of the scenario; the others have absolute bounds. Both
#' bounds belong to the range. The displacement products evaluate every
#' model on the common grid of [buildKyGrid()] and do not restrict it to
#' these ranges.
#'
#' @param PGA One finite positive peak ground acceleration in g, which
#'   scales the bounds of `AM88`.
#' @return A data.table with `IDn` and the bounds `kyMin` and `kyMax` in g.
#' @references Ambraseys, N. N. and Menu, J. M. (1988). Earthquake-induced
#'   ground displacements. *Earthquake Engineering & Structural Dynamics*,
#'   16(7), 985-1006. \doi{10.1002/eqe.4290160704}
#' @export
#' @examples
#' buildKyLimits(PGA = 0.5)
buildKyLimits <- function(PGA) {
  if (!is.numeric(PGA) || length(PGA) != 1L || !is.finite(PGA) || PGA <= 0) {
    stop("PGA must be one finite positive acceleration")
  }
  data.table(IDn = c("AM88", "JB07", "SR08", "BT07", "BM17", "BM19"),
             kyMin = c(0.1 * PGA, 0.05, 0.05, 0.02, 0.01, 0.01),
             kyMax = c(0.9 * PGA, 0.40, 0.30, 0.40, 0.80, 0.80))
}
