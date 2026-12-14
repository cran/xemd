# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# libeemd uses zero-based positions and includes the two ends in both lists.
.findExtremaEemd <- function(signal) {
    n <- length(signal)
    interior <- function(position, value) {
        MASK <- position > 0 & position < n - 1L
        cbind(position = position[MASK] + 1, value = value[MASK])
    }
    Positive <- signal[signal != 0] > 0
    Crossings <- sum(Positive[-1L] != Positive[-length(Positive)])
    if (n < 3L) {
        Empty <- matrix(numeric(), ncol = 2L, dimnames = list(NULL, c("position", "value")))
        return(list(maxima = Empty, minima = Empty, crossings = Crossings))
    }
    LIST <- .Call(extremaPoints, as.double(signal))
    list(maxima = interior(LIST[[1L]], LIST[[2L]]), minima = interior(LIST[[3L]], LIST[[4L]]),
         crossings = Crossings)
}
