# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# The Rilling criterion in emd.sift.stop_imf_rilling uses the two
# envelope thresholds. The masked phase returns its last available iterate.
.extractIMEMDMode <- function(signal, sifting) {
    if (sifting$stopRule != "doubleThreshold") {
        return(.extractIMF(signal, sifting = sifting, findExtrema = .findExtremaEemd,
                           interpolateSpline = .interpolateIMEMDSpline, extendExtrema = .extendIMEMDExtrema))
    }
    Current <- signal
    for (j in 0:sifting$maxSift) {
        Extrema <- .findExtremaEemd(Current)
        Envelopes <- .buildEnvelopes(Current, extrema = Extrema, boundary = sifting$boundary,
                                     interpolateSpline = .interpolateIMEMDSpline, extendExtrema = .extendIMEMDExtrema)
        if (is.null(Envelopes)) {
            if (j == 0L) return(NULL)
            return(list(mode = Current, iterations = j, converged = FALSE, stopReason = "insufficientExtrema"))
        }
        Mean <- (Envelopes$upper + Envelopes$lower) / 2
        Deviation <- .measureDeviation(mean = Mean, amplitude = (Envelopes$upper - Envelopes$lower) / 2)
        if (sum(Deviation > sifting$thresholds[1L], na.rm = TRUE) <= length(signal) * sifting$fraction &&
            !any(Deviation > sifting$thresholds[2L], na.rm = TRUE)) {
            return(list(mode = Current, iterations = j, converged = TRUE))
        }
        if (j < sifting$maxSift) Current <- Current - Mean
    }
    list(mode = Current, iterations = j, converged = FALSE, stopReason = "iterationLimit")
}
