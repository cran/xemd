# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# A trajectory envelope uses all channels at the extrema of one projection.
# In the paired double-threshold rule, only axes with both envelopes contribute.
.extractVectorIMF <- function(mode, basis, envelope, sifting, state, threshold, interpolate,
                              findExtrema = .findExtrema) {
    Rule <- sifting$stopRule
    Paired <- !is.null(threshold)
    if (envelope == "projection") Directions <- t(basis)
    Run <- 0L
    s <- 0L
    repeat {
        if (envelope == "projection") {
            Projected <- .computeProjectedMean(mode, directions = Directions, boundary = sifting$boundary)
            Mean <- Projected$mean
            Direction <- Projected$direction
        }
        if (envelope == "trajectory") {
            Envelopes <- Map(function(p, e) {
                .buildVectorEnvelope(mode, projection = p, extrema = e, boundary = sifting$boundary,
                                     interpolate = interpolate)
            }, state$projections, state$extrema)
            MASK <- vapply(Envelopes, is.null, logical(1L))
            Direction <- NA_integer_
            if (any(MASK)) {
                Direction <- which(MASK)[1L]
                if (Paired) {
                    n <- length(MASK) %/% 2L
                    IDX <- seq_len(n)
                    IDX <- IDX[!MASK[IDX] & !MASK[n + IDX]]
                    Envelopes <- Envelopes[c(IDX, n + IDX)]
                } else Envelopes <- list()
            }
            Mean <- if (length(Envelopes)) Reduce(`+`, Envelopes) / length(Envelopes)
        }
        if (s == 0L && is.null(Mean)) {
            return(list(mode = NULL, iterations = s, converged = FALSE,
                        stopReason = "insufficientExtrema", direction = Direction))
        }
        if (Rule == "consecutive" && s > 0L) {
            Compatible <- all(vapply(state$extrema, function(e) {
                abs(nrow(e$maxima) + nrow(e$minima) - e$crossings) <= 1L
            }, logical(1L)))
            Run <- if (Compatible) Run + 1L else 0L
            if (Run >= sifting$consecutiveCount) return(list(mode = mode, iterations = s, converged = TRUE))
        }
        if (is.null(Mean)) {
            return(list(mode = mode, iterations = s, converged = Paired,
                        stopReason = "insufficientExtrema", direction = Direction))
        }
        if (Rule == "doubleThreshold") {
            Amplitude <- .measureVectorAmplitude(Envelopes, mean = Mean, amplitudeRule = sifting$amplitudeRule)
            if (.meetsVectorThreshold(Mean, amplitude = Amplitude, extrema = state$extrema,
                                      thresholds = sifting$thresholds, fraction = sifting$fraction)) {
                return(list(mode = mode, iterations = s, converged = TRUE))
            }
        }
        if (Rule != "fixed" && s == sifting$maxSift) return(list(mode = mode, iterations = s, converged = FALSE))
        mode <- mode - Mean
        s <- s + 1L
        # The fixed rule does not examine the state left by its last subtraction.
        if (Rule == "fixed" && s == sifting$fixedSift) return(list(mode = mode, iterations = s, converged = NA))
        if (envelope == "trajectory") {
            state <- .screenProjections(.projectSignal(mode, basis = basis), threshold = threshold,
                                        findExtrema = findExtrema)
        }
    }
}

# memd.m stop_sifting: divide only when every amplitude is nonzero.
.meetsVectorThreshold <- function(meanEnvelope, amplitude, extrema, thresholds, fraction) {
    Deviation <- sqrt(rowSums(meanEnvelope^2))
    if (all(amplitude != 0)) Deviation <- Deviation / amplitude
    Exceeds <- mean(Deviation > thresholds[1L]) > fraction || any(Deviation > thresholds[2L])
    !(Exceeds && any(vapply(extrema, function(e) nrow(e$maxima) + nrow(e$minima) > 2L, logical(1L))))
}
