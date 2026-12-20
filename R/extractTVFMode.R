# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-FileCopyrightText: 2022 Stefano Bianchi
# SPDX-FileCopyrightText: 2022 Alessandro Longo
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Adapted from pytvfemd 0.3.14 (Stefano Bianchi and Alessandro Longo), GPL-3;
# modified for xemd on 2026-10-11.
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2022-  Stefano Bianchi, Alessandro Longo

# rowsum handles intervals shorter than eight. For the rest preserve NumPy's
# groups of eight and its 128-value block limit: rounding can change theta > 0.1.
.tvfIntervalSum <- function(x) {
    n <- length(x)
    if (n > 128L) {
        k <- 8L * (n %/% 16L)
        return(.tvfIntervalSum(x[seq_len(k)]) + .tvfIntervalSum(x[(k + 1L):n]))
    }
    Lane <- seq_len(8L)
    Partial <- x[Lane]
    j <- 8L
    while (j + 8L <= n) {
        Partial <- Partial + x[j + Lane]
        j <- j + 8L
    }
    Pairs <- Partial[c(1L, 3L, 5L, 7L)] + Partial[c(2L, 4L, 6L, 8L)]
    s <- (Pairs[1L] + Pairs[2L]) + (Pairs[3L] + Pairs[4L])
    if (j < n) for (i in (j + 1L):n) s <- s + x[i]
    s
}

# Each endpoint belongs to both means; the interval on the right writes it last.
.tvfIntervalMeans <- function(values, nodes) {
    if (length(nodes) < 2L) return(values)
    Sizes <- as.integer(diff(nodes)) + 1L
    Sums <- numeric(length(Sizes))
    Short <- which(Sizes < 8L)
    if (length(Short)) {
        Counts <- Sizes[Short]
        IDX <- rep.int(nodes[Short], Counts) + sequence(Counts) - 1L
        Group <- rep.int(seq_along(Short), Counts)
        Sums[Short] <- base::rowsum(values[IDX], Group, reorder = FALSE)[, 1L]
    }
    # From eight values onwards NumPy uses pairwise summation.
    for (i in which(Sizes >= 8L)) {
        Sums[i] <- .tvfIntervalSum(values[nodes[i]:nodes[i + 1L]])
    }
    Repeats <- Sizes - 1L
    Repeats[length(Repeats)] <- Sizes[length(Sizes)]
    values[nodes[1L]:nodes[length(nodes)]] <- rep.int(Sums / Sizes, Repeats)
    values
}

.tvfLowAmplitude <- function(signal, amplitude, maxima) {
    Amplitude <- .tvfIntervalMeans(values = amplitude, nodes = maxima)
    Peak <- max(abs(signal))
    if (Peak == 0) return(rep(FALSE, length(signal)))
    abs(Amplitude) / Peak < 0.05
}

.tvfStoppingBandwidth <- function(signal, amplitude, bandwidth) {
    Extrema <- .findExtremaEemd(signal)
    # __extr rounds plateau centres on zero-based indices (ties to even).
    Maxima <- 1L + round(Extrema$maxima[, "position"] - 1L)
    Minima <- 1L + round(Extrema$minima[, "position"] - 1L)
    bandwidth[which(.tvfLowAmplitude(signal = signal, amplitude = amplitude, maxima = Maxima))] <- 0
    Nodes <- sort(c(Minima, Maxima))
    .tvfIntervalMeans(values = bandwidth, nodes = Nodes[seq_along(Nodes) %% 2L == 1L])
}

.extractTVFMode <- function(signal, bandwidthThreshold, splineOrder, intermittencyThreshold,
                            maxSift, first) {
    n <- length(signal)
    Padding <- round(n / 2)
    Record <- Padding + seq_len(n)
    Window <- round(0.05 * n):round(0.95 * n)
    Mode <- signal
    for (s in 0:maxSift) {
        Extended <- .tvfReflect(Mode, padding = Padding)
        Estimate <- .estimateCutoff(Extended)
        if (is.null(Estimate)) return(list(mode = Mode, iterations = s, converged = FALSE))
        Width <- .tvfStoppingBandwidth(signal = Extended, amplitude = Estimate$analyticAmplitude,
                                       bandwidth = .measureBandwidth(Estimate))
        Bandwidth <- Width[Record][Window]
        # A window without one defined bandwidth gives the stopping rule nothing to accept.
        if (all(is.na(Bandwidth))) return(list(mode = Mode, iterations = s, converged = FALSE))
        if (((s >= 1L || !first) &&
             isTRUE(mean(Bandwidth, na.rm = TRUE) < bandwidthThreshold * (1 + (s + 1) / 4))) ||
            sum(Bandwidth > bandwidthThreshold, na.rm = TRUE) / n < 0.2) {
            return(list(mode = Mode, iterations = s, converged = TRUE))
        }
        if (s == maxSift) return(list(mode = Mode, iterations = s, converged = FALSE))
        Cutoff <- .tvfPrepareCutoff(Estimate, bandwidth = Width, threshold = bandwidthThreshold)
        Cutoff <- .tvfRealignCutoff(Cutoff, signal = Extended, record = Record,
                                    padding = Padding, threshold = intermittencyThreshold)
        if (is.null(Cutoff)) return(list(mode = Mode, iterations = s, converged = FALSE))
        Knots <- .placeKnots(2 * pi * Cutoff)
        if (length(Knots) < 3L) return(list(mode = Mode, iterations = s, converged = FALSE))
        Mode <- Mode - .approximateSpline(Extended, knots = Knots, order = splineOrder)[Record]
    }
}
