# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# First intrinsic mode function E_1 of a signal by sifting (emd.model:9-82,
# :104-226; ceemdan.model:9-15): h_0 is the signal and h_{j+1} = h_j - m_j,
# with m_j the mean of the envelopes of h_j. The extrema and envelopes of each
# state j are computed once and the state is examined in this order: the rule
# accepts it when the rule is defined at j (converged TRUE); j equals fixedSift
# under "fixed" (converged NA); j equals maxSift under an adaptive rule, or the
# envelopes of h_j do not exist (converged FALSE); otherwise one subtraction.
# Returns NULL when h_0 has at most one extremum or no envelopes. sifting is
# validated by the public entry that receives it, not here.
.extractIMF <- function(signal, sifting, findExtrema = .findExtrema, extrema = findExtrema(signal),
                        interpolateSpline = .interpolateSpline, extendExtrema = .extendExtrema) {
    Rule <- sifting$stopRule
    Current <- signal
    if (nrow(extrema$maxima) + nrow(extrema$minima) <= 1L) return(NULL)
    Envelopes <- .buildEnvelopes(Current, extrema = extrema, boundary = sifting$boundary,
                                interpolateSpline = interpolateSpline, extendExtrema = extendExtrema)
    if (is.null(Envelopes)) return(NULL)
    j <- 0L
    repeat {
        Counts <- c(nrow(extrema$maxima) + nrow(extrema$minima), extrema$crossings)
        Mean <- if (!is.null(Envelopes)) (Envelopes$upper + Envelopes$lower) / 2
        Accepted <- FALSE
        if (Rule == "SD" && j >= 1L) {
            SD <- .measureSD(previous = Previous, current = Current)
            Accepted <- is.finite(SD) && SD < sifting$tolerance
        }
        if (Rule == "Snumber" && j >= 1L) {
            Stable <- if (j >= 2L && identical(Counts, Counts.previous)) Stable + 1L else 1L
            Accepted <- Stable >= sifting$stableSift && abs(Counts[1L] - Counts[2L]) <= 1L
        }
        if (Rule == "doubleThreshold" && !is.null(Envelopes)) {
            Deviation <- .measureDeviation(mean = Mean,
                                           amplitude = (Envelopes$upper - Envelopes$lower) / 2)
            Accepted <- abs(Counts[1L] - Counts[2L]) <= 1L &&
                .meetsDoubleThreshold(Deviation, thresholds = sifting$thresholds,
                                      fraction = sifting$fraction)
        }
        if (Accepted) return(list(mode = Current, iterations = j, converged = TRUE))
        if (Rule == "fixed" && j == sifting$fixedSift) {
            return(list(mode = Current, iterations = j, converged = NA))
        }
        if ((Rule != "fixed" && j == sifting$maxSift) || is.null(Envelopes)) {
            return(list(mode = Current, iterations = j, converged = FALSE,
                        stopReason = if (is.null(Envelopes)) "insufficientExtrema" else "iterationLimit"))
        }
        Previous <- Current
        Counts.previous <- Counts
        Current <- Current - Mean
        j <- j + 1L
        extrema <- findExtrema(Current)
        Envelopes <- .buildEnvelopes(Current, extrema = extrema, boundary = sifting$boundary,
                                    interpolateSpline = interpolateSpline, extendExtrema = extendExtrema)
    }
}
