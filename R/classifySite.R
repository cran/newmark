# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of newmark: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
#' ASCE 7-22 site class of a shear-wave velocity
#'
#' Assigns the class names of ASCE/SEI 7-22 Table 20.2-1 to \eqn{V_{S30}}
#' by the cuts of the library in m/s: A at or above 1500 m/s, B from 910, BC
#' from 640, C from 440, CD from 300, D from 210, DE from 150 and E below
#' 150 m/s. The lower bound of each interval belongs to it, so a velocity
#' equal to a cut takes the stiffer class. The cuts are the rounded m/s
#' values of [SiteClass], whose ft/s column (500, 700, 1000, 1450, 2100,
#' 3000 and 5000 ft/s) converts to 152.4, 213.36, 304.8, 441.96, 640.08,
#' 914.4 and 1524 m/s: a velocity between a cut and that conversion, such
#' as 302.4 m/s, is CD here and D by the ft/s column. Class F requires
#' site-specific criteria and is not assigned from a velocity.
#'
#' @param VS30 Finite non-negative velocities in m/s.
#' @return A character vector of class identifiers aligned with `VS30`.
#' @export
#' @examples
#' classifySite(c(120, 150, 790, 910, 3000))
classifySite <- function(VS30) {
  if (!is.numeric(VS30) || any(!is.finite(VS30)) || any(VS30 < 0)) {
    stop("VS30 must be finite non-negative velocities")
  }
  c("E", "DE", "D", "CD", "C", "BC", "B", "A")[findInterval(VS30, c(0, 150, 210, 300, 440, 640, 910, 1500))]
}
