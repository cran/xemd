# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
.checkAdaptiveEnsemble <- function(signal, noise, amplitudeRatio, sifting) {
    stopifnot(
        "signal must be a numeric vector of at least two finite values without dim" =
            is.numeric(signal) && is.null(dim(signal)) && length(signal) >= 2L && all(is.finite(signal)),
        "noise must be a finite numeric matrix with one row per sample of signal" =
            is.matrix(noise) && is.numeric(noise) && nrow(noise) == length(signal) &&
            ncol(noise) >= 1L && all(is.finite(noise)),
        "amplitudeRatio must be a finite number not below zero" =
            is.numeric(amplitudeRatio) && length(amplitudeRatio) == 1L &&
            is.finite(amplitudeRatio) && amplitudeRatio >= 0)
    .checkScalarSifting(sifting)
}

.adaptiveStopReason <- function(residue, count, sifting) {
    Extrema <- .findExtremaEemd(residue)
    if (nrow(Extrema$maxima) + nrow(Extrema$minima) <= 1L) return("terminalResidue")
    if (count == sifting$maxModes) return("modeLimit")
    Nodes <- .extendExtrema(residue, extrema = Extrema, boundary = sifting$boundary)
    if (is.null(Nodes)) return("insufficientExtrema")
    # Keep coverage and solver errors without sampling the full envelope.
    Ends <- c(1L, length(residue))
    for (AUX in Nodes) {
        .interpolateSlatecSpline(position = AUX[, "position"], value = AUX[, "value"], at = Ends)
    }
    NULL
}

.extractAdaptiveIMF <- function(signal, sifting) {
    .extractIMF(signal, sifting = sifting, findExtrema = .findExtremaEemd,
                interpolateSpline = .interpolateSlatecSpline)
}
