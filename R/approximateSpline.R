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

# Polynomial basis and branch selection follow pytvfemd 0.3.14.
.tvfBasis <- function(signal, knots, order) {
    Pieces <- length(knots) - 1L
    Position <- seq_along(signal)
    if (Position[1L] < knots[1L] - 0.01 * (knots[2L] - knots[1L]) ||
        utils::tail(Position, 1L) > utils::tail(knots, 1L) + 0.01 * diff(utils::tail(knots, 2L))) {
        Position <- (Position - knots[1L]) %% (knots[Pieces + 1L] - knots[1L]) + knots[1L]
        IDX <- order(Position, method = "radix")
        Position <- Position[IDX]
        signal <- signal[IDX]
    }
    Polynomials <- tvfPolynomials(breaks = knots, order = order)
    Interval <- findInterval(Position, knots, all.inside = TRUE)
    Values <- tvfHorner(Polynomials, interval = Interval, offset = Position - knots[Interval], dimension = order)
    Rows <- (rep(Interval - 1L, each = order) + seq.int(0L, order - 1L)) %% Pieces + 1L
    Transposed <- Matrix::sparseMatrix(i = Rows, j = rep(seq_along(Position), each = order),
                                       x = as.vector(Values), dims = c(Pieces, length(signal)))
    list(polynomials = Polynomials, transposed = Matrix::drop0(Transposed), signal = signal)
}

.tvfCoefficients <- function(transposed, signal, order) {
    if (nrow(transposed) < 20 * order / log(1.7 * order)) {
        return(tvfDenseSolve(as.matrix(Matrix::t(transposed)), signal))
    }
    System <- tvfNormalSystem(basis = transposed, transpose = Matrix::t(transposed), signal = signal)
    tvfSuperLU(System)
}

# From the first to the last knot the evaluation follows pytvfemd 0.3.14.
# Outside them the spline repeats with the period of its fit, where pytvfemd
# extrapolates the end polynomials.
.approximateSpline <- function(signal, knots, order) {
    Basis <- .tvfBasis(signal, knots = knots, order = order)
    Weights <- .tvfCoefficients(Basis$transposed, signal = Basis$signal, order = order)
    Polynomial <- tvfCombine(Basis$polynomials, weights = Weights)
    Position <- seq_along(signal)
    First <- knots[1L]
    Last <- knots[length(knots)]
    MASK <- Position < First | Position > Last
    Position[MASK] <- (Position[MASK] - First) %% (Last - First) + First
    Interval <- findInterval(Position, knots, all.inside = TRUE)
    as.vector(tvfHorner(Polynomial, interval = Interval, offset = Position - knots[Interval], dimension = 1L))
}

# One local polynomial per row, in descending powers of the interval offset.
tvfHorner <- function(polynomials, interval, offset, dimension) {
    IDX <- rep((interval - 1L) * dimension, each = dimension) + seq_len(dimension)
    Offset <- rep(offset, each = dimension)
    OUT <- polynomials[IDX, 1L]
    for (j in seq_len(ncol(polynomials) - 1L)) {
        OUT <- OUT * Offset + polynomials[IDX, j + 1L]
    }
    matrix(OUT, nrow = dimension)
}
