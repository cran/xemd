# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-FileCopyrightText: Hans W. Borchers
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# From pracma 2.4.6, .ml.spline and .ml.tridisolve (Hans W. Borchers).
# SPDX-License-Identifier: GPL-3.0-or-later
# IMEMD's iterated masks require the arithmetic of the unpivoted solver.
.interpolateIMEMDSpline <- function(position, value, at) {
    n <- length(position)
    if (n < 4L) return(.interpolateSpline(position, value = value, at = at))
    Width <- diff(position)
    Delta <- diff(value) / Width
    Slope <- .notAKnotSlopes(Width, delta = Delta, solveSlopes = .solveIMEMDSlopes)
    IDX <- seq_len(n - 1L)
    Quadratic <- (3 * Delta - 2 * Slope[IDX] - Slope[IDX + 1L]) / Width
    Cubic <- (Slope[IDX] - 2 * Delta + Slope[IDX + 1L]) / Width^2
    IDX <- findInterval(at, position, all.inside = TRUE)
    Offset <- at - position[IDX]
    OUT <- value[IDX] + Offset * (Slope[IDX] + Offset * (Quadratic[IDX] + Offset * Cubic[IDX]))
    IDX <- match(at, position)
    OUT[!is.na(IDX)] <- value[IDX[!is.na(IDX)]]
    unname(OUT)
}

.solveIMEMDSlopes <- function(a, b, cc, d) {
    n <- length(d)
    for (j in seq_len(n - 1L)) {
        m <- a[j] / b[j]
        b[j + 1L] <- b[j + 1L] - m * cc[j]
        d[j + 1L] <- d[j + 1L] - m * d[j]
    }
    d[n] <- d[n] / b[n]
    for (j in (n - 1L):1L) d[j] <- (d[j] - cc[j] * d[j + 1L]) / b[j]
    d
}
