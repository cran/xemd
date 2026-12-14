# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# ICEEMDAN of Colominas et al. (February 2015). The last nonzero residue of
# each noise decomposition is available as the row after its extracted modes.
decomposeICEEMDAN <- function(signal, noise, amplitudeRatio = 0.2, normalizeNoise, sifting) {
    sifting <- .checkAdaptiveEnsemble(signal, noise = noise, amplitudeRatio = amplitudeRatio, sifting = sifting)
    stopifnot("normalizeNoise must be TRUE or FALSE" =
        is.logical(normalizeNoise) && length(normalizeNoise) == 1L && !is.na(normalizeNoise))
    Residue <- as.vector(signal)
    noise <- matrix(as.double(noise), nrow = nrow(noise))
    NoiseComponents <- .decomposeNoise(noise, sifting = sifting, includeResidue = TRUE)
    Modes <- list()
    Iterations <- integer()
    Converged <- logical()
    repeat {
        StopReason <- .adaptiveStopReason(Residue, count = length(Modes), sifting = sifting)
        if (!is.null(StopReason)) break
        k <- length(Modes) + 1L
        Scale <- amplitudeRatio * stats::sd(Residue)
        Perturbations <- vapply(NoiseComponents, function(x) {
            if (ncol(x) < k) return(numeric(length(Residue)))
            Mode <- x[, k]
            if (k > 1L && !normalizeNoise) return(Scale * Mode)
            .scaleNoiseMode(Mode, scale = Scale)
        }, numeric(length(Residue)))
        Sum <- numeric(length(Residue))
        StageIterations <- 0L
        AllAccepted <- TRUE
        for (m in seq_len(ncol(Perturbations))) {
            AUX <- .extractAdaptiveIMF(Residue + Perturbations[, m], sifting = sifting)
            if (is.null(AUX)) {
                AllAccepted <- FALSE
                next
            }
            Sum <- Sum + AUX$mode
            StageIterations <- StageIterations + AUX$iterations
            AllAccepted <- AllAccepted && AUX$converged
        }
        LocalMean <- Residue + rowMeans(Perturbations) - Sum / ncol(Perturbations)
        Modes[[k]] <- Residue - LocalMean
        Iterations[k] <- StageIterations
        Converged[k] <- AllAccepted
        Residue <- LocalMean
    }
    list(modes = matrix(as.double(unlist(Modes, use.names = FALSE)), nrow = length(Residue), ncol = length(Modes)),
         residue = Residue, iterations = Iterations, converged = Converged, stopReason = StopReason)
}
