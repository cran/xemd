# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# emd 0.8.1, mask_sift, sift.py:1243-1282.
.decomposeIMEMDPass <- function(signal, frequencies, samplingInterval, amplitudeRatio, phases, sifting) {
    Sample <- seq_along(signal) - 1L
    Residue <- AmplitudeSource <- signal
    Modes <- list()
    Iterations <- integer()
    Converged <- logical()
    StopReason <- "modeLimit"
    for (k in seq_len(min(length(frequencies), sifting$maxModes))) {
        Amplitude <- .computeMaskAmplitude(AmplitudeSource, rule = "deviation", amplitudeRatio = amplitudeRatio)
        CyclesPerSample <- frequencies[k] * samplingInterval
        Masks <- Amplitude * cos(outer(CyclesPerSample * 2 * pi * Sample, phases, "+"))
        Extraction <- .averageIMEMDPhases(Residue, perturbations = Masks, sifting = sifting)
        AmplitudeSource <- Modes[[k]] <- Extraction$mode
        # Preserve the left-to-right addition of the extracted modes.
        ModeSum <- if (k == 1L) AmplitudeSource else ModeSum + AmplitudeSource
        Residue <- signal - ModeSum
        Iterations[k] <- Extraction$iterations
        Converged[k] <- Extraction$converged
        if (!Extraction$continue || sum(abs(AmplitudeSource)) < 1e-8) {
            StopReason <- "terminalResidue"
            break
        }
    }
    list(modes = matrix(unlist(Modes, use.names = FALSE), nrow = length(signal), ncol = length(Modes)),
         residue = Residue, iterations = Iterations, converged = Converged, stopReason = StopReason)
}
