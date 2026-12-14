# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Direction vectors from the sequence and transforms in memd.m
# (set_value, hamm and stop_emd). Return each axis followed, in the second
# half of the matrix, by its antipode as required by xemd's envelope pairs.
.buildDirections <- function(directionCount, channelCount) {
    IDX <- seq_len(directionCount)
    Linear <- (IDX + 0.5) / directionCount
    radicalInverse <- function(base) {
        Quotient <- IDX
        Scale <- 1 / base
        OUT <- numeric(directionCount)
        while (any(Quotient > 0L)) {
            OUT <- OUT + (Quotient %% base) * Scale
            Quotient <- Quotient %/% base
            Scale <- Scale / base
        }
        OUT
    }
    if (channelCount == 3L) {
        Height <- pmax(-1, pmin(1, 2 * Linear - 1))
        Azimuth <- radicalInverse(2L) * 2 * pi
        Radius <- sqrt(1 - Height^2)
        Directions <- cbind(Radius * cos(Azimuth), Radius * sin(Azimuth), Height)
    } else {
        # Extend the same prime sequence for channel counts supported by xemd.
        Primes <- integer()
        k <- 2L
        while (length(Primes) < channelCount - 1L) {
            if (all(k %% Primes != 0L)) Primes <- c(Primes, k)
            k <- k + 1L
        }
        Points <- vapply(Primes, radicalInverse, numeric(directionCount))
        Points <- cbind(Linear, matrix(Points, nrow = directionCount))
        Directions <- t(apply(2 * Points - 1, 1L, function(b) {
            Angles <- atan2(sqrt(rev(cumsum(rev(b[-1L])^2))), b[-channelCount])
            Products <- c(1, cumprod(sin(Angles)))
            c(Products[-channelCount] * cos(Angles), Products[channelCount])
        }))
    }
    unname(rbind(Directions, -Directions))
}
