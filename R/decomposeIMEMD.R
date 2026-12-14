# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# IMEMD with ratio_imf amplitudes and the normalized Hilbert update of emd 0.8.1.
decomposeIMEMD <- function(signal, samplingInterval, initialFrequencies,
                           phaseCount, amplitudeRatio, tolerance = 0.1,
                           maxIterations = 15, sifting) {
    if (!is.numeric(signal) || !is.null(dim(signal)) || !all(is.finite(signal))) {
        stop("signal must be a numeric vector of finite real values without dim")
    }
    isPositive <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0
    if (!isPositive(samplingInterval)) {
        stop("samplingInterval must be a finite number of seconds greater than zero")
    }
    if (!(is.numeric(initialFrequencies) && is.null(dim(initialFrequencies)) &&
          length(initialFrequencies) >= 1L && all(is.finite(initialFrequencies)) &&
          all(initialFrequencies > 0) && all(initialFrequencies <= 1 / (2 * samplingInterval)))) {
        stop("initialFrequencies must be frequencies in Hz in (0, 1 / (2 samplingInterval)]")
    }
    if (!(isPositive(phaseCount) && phaseCount >= 2 && phaseCount == round(phaseCount))) {
        stop("phaseCount must be a whole number of at least two")
    }
    if (!isPositive(amplitudeRatio)) {
        stop("amplitudeRatio must be a finite number greater than zero")
    }
    if (!isPositive(tolerance)) stop("tolerance must be a finite number greater than zero")
    if (!(isPositive(maxIterations) && maxIterations == round(maxIterations))) {
        stop("maxIterations must be a whole number of at least one")
    }
    sifting <- .checkScalarSifting(sifting)
    signal <- as.vector(signal)
    Phases <- 2 * pi * (seq_len(phaseCount) - 1) / phaseCount
    Frequencies <- as.double(initialFrequencies)
    Updates <- 0L
    repeat {
        Inner <- .decomposeIMEMDPass(signal, frequencies = Frequencies, samplingInterval = samplingInterval,
                                     amplitudeRatio = amplitudeRatio, phases = Phases, sifting = sifting)
        ModeCount <- ncol(Inner$modes)
        if (ModeCount == 0L) {
            stop(errorCondition(paste("the masked decomposition has", ModeCount,
                                      "modes for", length(Frequencies),
                                      "masks, so the mask update is undefined"),
                                class = c("xemdInsufficientModes", "moduleFailure")))
        }
        Frequencies <- Frequencies[seq_len(ModeCount)]
        UpdatedFrequencies <- .updateIMEMDFrequencies(Inner$modes, samplingInterval = samplingInterval)
        MASK <- is.finite(UpdatedFrequencies)
        Updates <- Updates + 1L
        if (all(abs(UpdatedFrequencies[MASK] - Frequencies[MASK]) / Frequencies[MASK] < tolerance)) {
            StopReason <- "tolerance"
            # N_avg = 1 selects this pass. emd also sifts the updated masks once.
            if (any(MASK)) {
                .decomposeIMEMDPass(signal, frequencies = UpdatedFrequencies[MASK],
                                    samplingInterval = samplingInterval, amplitudeRatio = amplitudeRatio,
                                    phases = Phases, sifting = sifting)
            }
            break
        }
        if (Updates == maxIterations) {
            StopReason <- "iterationLimit"
            break
        }
        Frequencies <- UpdatedFrequencies[MASK]
    }
    list(modes = Inner$modes, residue = Inner$residue, iterations = Inner$iterations,
         converged = Inner$converged, stopReason = StopReason, maskFrequencies = Frequencies,
         maskIterations = Updates, innerStopReason = Inner$stopReason)
}
