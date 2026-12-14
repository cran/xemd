# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Adapted from LMD 1.2.1, revision ec11b721ec7b05f0137eeb67a619b28f62ef85a2.
# Author: Shubhra Prakash. Source license: Apache License (>= 2).
# Modified for xemd on 2026-10-11 and 2026-12-12.

# LMD 1.2.1 uses both boundary samples of each plateau extremum. It includes
# the signal endpoints only when every interior extremum has a single node.
.findLMDNodes <- function(signal) {
    n <- length(signal)
    Extrema <- .findExtremaEemd(signal)
    Centers <- sort(c(Extrema$maxima[, 1L], Extrema$minima[, 1L]))
    if (!length(Centers)) return(Centers)
    if (any(signal[Centers] == signal[Centers + 1L])) {
        # A change after sample j ends its constant run. Interior extrema
        # always have a change on both sides, including singleton extrema.
        RunEnds <- which(signal[-n] != signal[-1L])
        IDX <- findInterval(floor(Centers) - 1L, RunEnds)
        sort(unique(c(RunEnds[IDX] + 1L, RunEnds[IDX + 1L])))
    } else {
        c(1L, Centers, n)
    }
}

# For consecutive node values n_i and n_{i+1}, the local mean and magnitude
# are m_i = (n_i + n_{i+1}) / 2 and a_i = |n_i - n_{i+1}| / 2
# (eq-lmd-media-pareja, eq-lmd-amplitud-pareja, lmd.model:7-19).
# The nodes from .findLMDNodes are sample indices. Between nodes, samples
# take the levels of that pair. At an interior node, each level is the mean
# of the two adjacent pair levels. At and beyond the first and last nodes,
# the nearest pair supplies both levels.
# For the largest gap g between nodes, the one-third rule (lmd.model:49)
# gives K = max{3, floor(g / 3)} in LMD 1.2.1. Increase K by one if even.
# The smoothing half-width is h = (K - 1) / 2.
.buildLocalLevels <- function(signal, nodes) {
    Value <- as.double(signal[nodes])
    Last <- length(nodes)
    AUX.left <- Value[-Last]
    AUX.right <- Value[-1L]
    Mean <- (AUX.left + AUX.right) / 2
    Amplitude <- abs(AUX.left - AUX.right) / 2
    IDX.pair <- findInterval(seq_along(signal), nodes, all.inside = TRUE)
    OUT <- list(mean = Mean[IDX.pair], amplitude = Amplitude[IDX.pair])
    IDX <- seq_along(nodes)[-c(1L, Last)]
    IDX.sample <- nodes[IDX]
    IDX.left <- IDX - 1L
    OUT$mean[IDX.sample] <- (Mean[IDX.left] + Mean[IDX]) / 2
    OUT$amplitude[IDX.sample] <- (Amplitude[IDX.left] + Amplitude[IDX]) / 2
    Width <- max(3, floor(max(diff(nodes)) / 3))
    if (Width %% 2 == 0) Width <- Width + 1
    OUT$halfWidth <- as.integer((Width - 1) / 2)
    OUT
}
