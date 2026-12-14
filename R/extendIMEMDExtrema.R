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
# Envelope nodes of each family of extrema (emd.model:228-240;
# eemd.model:283-295): the interior extrema of the family and the nodes that
# extend them to cover samples 1 to N, in strictly increasing position, as a
# matrix with exactly the columns position, value and source and no row names.
# source is the sample the node comes from: its own position for an interior
# extremum or a border node, tau for an extremum reflected to 2b - tau.
# The left minimum-first decision follows emd 0.8.1. The right
# extension follows _pad_extrema_rilling with pad_width=2, including the
# full-family slice at an endpoint and the coverage check. Reflection requires at least
# two maxima and two minima (emd 0.8.1, _sift_core.py:98-103).
.extendIMEMDExtrema <- function(signal, extrema, boundary) {
    if (boundary != "reflection") return(.extendExtrema(signal, extrema = extrema, boundary = boundary))
    n <- length(signal)
    buildNodes <- function(position, value) {
        matrix(c(position, value, position), ncol = 3L,
               dimnames = list(NULL, c("position", "value", "source")))
    }
    Maxima <- buildNodes(position = extrema$maxima[, "position"], value = extrema$maxima[, "value"])
    Minima <- buildNodes(position = extrema$minima[, "position"], value = extrema$minima[, "value"])
    if (nrow(Maxima) < 2L || nrow(Minima) < 2L) return(NULL)
    reflect <- function(x, axis) {
        x <- x[rev(seq_len(nrow(x))), , drop = FALSE]
        x[, "position"] <- 2 * axis - x[, "position"]
        x
    }
    reflectLeft <- function() {
        Sample <- signal[[1L]]
        Edge <- buildNodes(position = 1, value = Sample)
        pick <- function(x, rows) x[rows[rows <= nrow(x)], , drop = FALSE]
        MaximumFirst <- Maxima[1L, "position"] < Minima[1L, "position"]
        if (MaximumFirst && Sample > Minima[1L, "value"]) {
            Axis <- Maxima[1L, "position"]
            Upper <- pick(Maxima, 2:3)
            Lower <- pick(Minima, 1:2)
        }
        if (MaximumFirst && Sample <= Minima[1L, "value"]) {
            Axis <- 1
            Upper <- pick(Maxima, 1:2)
            Lower <- rbind(Edge, pick(Minima, 1L))
        }
        ReflectMinimum <- Sample > Maxima[1L, "value"]
        if (!MaximumFirst && ReflectMinimum) {
            Axis <- Minima[1L, "position"]
            Upper <- pick(Maxima, 1:2)
            Lower <- pick(Minima, 2:3)
        }
        if (!MaximumFirst && !ReflectMinimum) {
            Axis <- 1
            Upper <- rbind(Edge, pick(Maxima, 1L))
            Lower <- pick(Minima, 1:2)
        }
        if (nrow(Upper) == 0L || nrow(Lower) == 0L) {
            stop("reflection selected no extrema of a family with three or more extrema")
        }
        if (2 * Axis - max(Upper[, "position"]) >= 1 || 2 * Axis - max(Lower[, "position"]) >= 1) {
            FromMaximum <- Axis == Maxima[1L, "position"]
            if (FromMaximum) Upper <- pick(Maxima, 1:2)
            if (!FromMaximum) Lower <- pick(Minima, 1:2)
            # Each family contains an interior extremum, so 2 - max(position) < 1.
            Axis <- 1
        }
        list(upper = reflect(Upper, axis = Axis), lower = reflect(Lower, axis = Axis))
    }
    reflectRight <- function() {
        LastMax <- nrow(Maxima)
        LastMin <- nrow(Minima)
        Sample <- signal[[n]]
        Edge <- buildNodes(position = n, value = Sample)
        # Sources in ascending order. reflect() reverses them once.
        MaximumLast <- Maxima[LastMax, "position"] >= Minima[LastMin, "position"]
        if (!MaximumLast && Sample < Maxima[LastMax, "value"]) {
            Axis <- Minima[LastMin, "position"]
            Upper <- utils::tail(Maxima, 2L)
            Lower <- utils::tail(Minima[-LastMin, , drop = FALSE], 2L)
        }
        if (!MaximumLast && Sample >= Maxima[LastMax, "value"]) {
            Axis <- n
            # Python [-0:] selects the entire array.
            Upper <- rbind(Maxima, Edge)
            Lower <- utils::tail(Minima, 1L)
        }
        if (MaximumLast && Sample > Minima[LastMin, "value"]) {
            Axis <- Maxima[LastMax, "position"]
            Upper <- utils::tail(Maxima[-LastMax, , drop = FALSE], 2L)
            Lower <- utils::tail(Minima, 2L)
        }
        if (MaximumLast && Sample <= Minima[LastMin, "value"]) {
            Axis <- n
            Upper <- utils::tail(Maxima, 1L)
            Lower <- rbind(Minima, Edge)
        }
        if (2 * Axis - min(Upper[, "position"]) <= n || 2 * Axis - min(Lower[, "position"]) <= n) {
            FromMaximum <- Axis == Maxima[LastMax, "position"]
            if (FromMaximum) Upper <- utils::tail(Maxima[-LastMax, , drop = FALSE], 2L)
            if (!FromMaximum) Lower <- utils::tail(Minima[-LastMin, , drop = FALSE], 2L)
            # Python uses len(X) as the new zero-based axis.
            Axis <- n + 1L
        }
        list(upper = reflect(Upper, axis = Axis), lower = reflect(Lower, axis = Axis))
    }
    Left <- reflectLeft()
    Right <- reflectRight()
    return(list(upper = rbind(Left$upper, Maxima, Right$upper),
                lower = rbind(Left$lower, Minima, Right$lower)))
}
