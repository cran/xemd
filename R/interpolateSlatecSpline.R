# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-FileCopyrightText: 2020 Marcelo A. Colominas
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Adapted from emd.m (G. Rilling, March 2007), distributed with CEEMDAN af9a0f83.
# SPDX-License-Identifier: MIT
# MIT License
# Copyright (c) 2020 Marcelo A. Colominas
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.
# Not-a-knot spline through the envelope nodes, with exact knot ordinates.
.interpolateSlatecSpline <- function(position, value, at) {
    k <- length(position)
    if (k < 2L || any(diff(position) <= 0) || any(at < position[1L] | at > position[k])) {
        stop("spline nodes must be at least two, strictly increasing and cover every evaluation position")
    }
    if (k == 2L) {
        OUT <- value[1L] + (at - position[1L]) * (value[2L] - value[1L]) / (position[2L] - position[1L])
    }
    if (k == 3L) {
        Slopes <- diff(value) / diff(position)
        Curvature <- (Slopes[2L] - Slopes[1L]) / (position[3L] - position[1L])
        OUT <- value[1L] + (at - position[1L]) * (Slopes[1L] + (at - position[2L]) * Curvature)
    }
    if (k >= 4L) {
        stopifnot(length(value) == k)
        if (!length(at)) return(numeric())
        Fit <- .Fortran(slatecspline, k, as.double(position), as.double(value), length(at),
                        as.double(at), value = double(length(at)), status = integer(1L))
        if (Fit$status != 0L) stop("SLATEC returned status ", Fit$status)
        OUT <- Fit$value
    }
    IDX <- match(at, position, nomatch = 0L)
    MASK <- IDX != 0L
    OUT[MASK] <- value[IDX[MASK]]
    unname(OUT)
}
