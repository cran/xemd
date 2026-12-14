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

# TVF-specific amplitude endpoints and nonnegative instantaneous frequency.
.estimateCutoff <- function(signal) {
    OUT <- computeInstantaneousAttributes(matrix(signal), samplingInterval = 1)
    Amplitude <- OUT$amplitude[, 1L]
    n <- length(Amplitude)
    Amplitude[c(1L, n)] <- Amplitude[c(2L, n - 1L)]
    Frequency <- 2 * pi * pmax(OUT$frequency[, 1L], 0)
    Extrema <- .findExtremaEemd(Amplitude)
    if (nrow(Extrema$minima) < 2L || nrow(Extrema$maxima) < 2L) return(NULL)
    Product <- lapply(Extrema[c("minima", "maxima")], function(nodes) {
        Position <- nodes[, "position"]
        (Frequency[floor(Position)] + Frequency[ceiling(Position)]) / 2 * nodes[, "value"]^2
    })
    if (anyNA(unlist(Product, use.names = FALSE))) return(NULL)
    Sample <- seq_along(signal)
    Minima <- Extrema$minima[, "position"]
    Maxima <- Extrema$maxima[, "position"]
    Beta1 <- .tvfPchip(x = Minima, y = Extrema$minima[, "value"], at = Sample)
    Beta2 <- .tvfPchip(x = Maxima, y = Extrema$maxima[, "value"], at = Sample)
    Eta1 <- .tvfPchip(x = Minima, y = Product$minima, at = Sample)
    Eta2 <- .tvfPchip(x = Maxima, y = Product$maxima, at = Sample)
    Components <- cbind(Beta2 + Beta1, Beta2 - Beta1, deparse.level = 0) / 2
    Denominator <- 4 * Components[, 1L] * Components[, 2L]
    Cutoff <- (Eta2 - Eta1) / Denominator
    Cutoff[Denominator == 0] <- NA_real_
    list(cutoff = Cutoff, amplitude = Components,
         eta = cbind(Eta1, Eta2, deparse.level = 0), analyticAmplitude = Amplitude)
}

# Cubic interpolation adapted from pracma 2.4.6, Hans W. Borchers, GPL (>= 3):
# the evaluation of pchip and its slopes (.pchipslopes and .pchipend).
# Outside the knots use the first or last polynomial, as in pracma::pchip.
.tvfPchip <- function(x, y, at) {
    n <- length(x)
    if (n == 2L) return(y[1L] + (at - x[1L]) * diff(y) / diff(x))
    stopifnot(is.numeric(x), is.numeric(y), is.numeric(at))
    if (is.unsorted(x)) stop("Argument 'xi' must be a sorted vector of real numbers.")
    if (length(y) != n) stop("Arguments 'xi', 'yi' must be vectors of equal length.")
    if (n < 3L) stop("At least three points needed for cubic interpolation.")
    h <- diff(x)
    Secant <- diff(y) / h
    # Three-point slope at an end, limited so that the cubic keeps the shape
    # of the data; h and secant hold the end interval first.
    endSlope <- function(h, secant) {
        d <- ((2 * h[1L] + h[2L]) * secant[1L] - h[1L] * secant[2L]) / (h[1L] + h[2L])
        if (sign(d) != sign(secant[1L])) return(0)
        if (sign(secant[1L]) != sign(secant[2L]) && abs(d) > abs(3 * secant[1L])) {
            return(3 * secant[1L])
        }
        d
    }
    # Interior slopes: weighted harmonic mean of the two secants where they
    # share a sign, zero elsewhere.
    Slope <- numeric(n)
    IDX <- which(sign(Secant[-(n - 1L)]) * sign(Secant[-1L]) > 0) + 1L
    u <- 2 * h[IDX] + h[IDX - 1L]
    v <- h[IDX] + 2 * h[IDX - 1L]
    Slope[IDX] <- (u + v) / (u / Secant[IDX - 1L] + v / Secant[IDX])
    Slope[1L] <- endSlope(h[1:2], secant = Secant[1:2])
    Slope[n] <- endSlope(h[c(n - 1L, n - 2L)], secant = Secant[c(n - 1L, n - 2L)])
    Left <- Slope[-n]
    Right <- Slope[-1L]
    a <- (3 * Secant - 2 * Left - Right) / h
    b <- (Left - 2 * Secant + Right) / h^2
    IDX <- findInterval(at, x, all.inside = TRUE)
    s <- at - x[IDX]
    y[IDX] + s * (Slope[IDX] + s * (a[IDX] + s * b[IDX]))
}

.tvfCutoffEnvelope <- function(estimate) {
    # Realignment works in cycles per sample; the phase integrator uses radians.
    Cutoff <- estimate$cutoff / (2 * pi)
    Peaks <- .findExtremaEemd(estimate$amplitude[, 2L])$maxima[, "position"]
    if (length(Peaks) > 3L) {
        Peaks <- 1L + round(Peaks - 1L)
        Cutoff <- .tvfPchip(x = Peaks, y = Cutoff[Peaks], at = seq_along(Cutoff))
    }
    Cutoff
}

.tvfPrepareCutoff <- function(estimate, bandwidth, threshold) {
    Cutoff <- pmin(0.5, pmax(0, .tvfCutoffEnvelope(estimate)))
    Cutoff[which(bandwidth < threshold | Cutoff <= 0)] <- 1e-12
    Cutoff
}
