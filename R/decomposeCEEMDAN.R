# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# CEEMDAN of Torres et al. (June 2011). The first stage uses the supplied noise;
# later stages scale individual noise modes by their sample standard deviation.
decomposeCEEMDAN <- function(signal, noise, amplitudeRatio = 0.2, sifting) {
    sifting <- .checkAdaptiveEnsemble(signal, noise = noise, amplitudeRatio = amplitudeRatio, sifting = sifting)
    Residue <- as.vector(signal)
    noise <- matrix(as.double(noise), nrow = nrow(noise))
    NoiseModes <- .decomposeNoise(noise, sifting = sifting, includeResidue = FALSE)
    NoiseModeCounts <- vapply(NoiseModes, ncol, integer(1L))
    Modes <- list()
    Iterations <- integer()
    Converged <- logical()
    repeat {
        StopReason <- .adaptiveStopReason(Residue, count = length(Modes), sifting = sifting)
        if (!is.null(StopReason)) break
        k <- length(Modes) + 1L
        Scale <- amplitudeRatio * stats::sd(Residue)
        Sum <- numeric(length(Residue))
        StageIterations <- 0L
        AllAccepted <- TRUE
        MASK <- NoiseModeCounts < k - 1L
        FirstWithoutMode <- match(TRUE, MASK)
        for (m in seq_len(ncol(noise))) {
            if (k == 1L) {
                AUX <- .extractAdaptiveIMF(Residue + Scale * noise[, m], sifting = sifting)
            } else if (!MASK[m]) {
                AUX <- Residue + .scaleNoiseMode(NoiseModes[[m]][, k - 1L], scale = Scale)
                # Only the noise-IMF branch of the 2011 algorithm recovers the common residue.
                AUX <- tryCatch(.extractAdaptiveIMF(AUX, sifting = sifting), error = function(e) NULL)
                if (is.null(AUX)) Sum <- Sum + Residue
            } else {
                if (m == FirstWithoutMode) CommonExtraction <- .extractAdaptiveIMF(Residue, sifting = sifting)
                AUX <- CommonExtraction
            }
            if (is.null(AUX)) {
                AllAccepted <- FALSE
                next
            }
            Sum <- Sum + AUX$mode
            StageIterations <- sum(StageIterations, AUX$iterations)
            AllAccepted <- AllAccepted && AUX$converged
        }
        Modes[[k]] <- Sum / ncol(noise)
        Iterations[k] <- StageIterations
        Converged[k] <- AllAccepted
        Residue <- Residue - Modes[[k]]
    }
    list(modes = matrix(as.double(unlist(Modes, use.names = FALSE)), nrow = length(Residue), ncol = length(Modes)),
         residue = Residue, iterations = Iterations, converged = Converged, stopReason = StopReason)
}
