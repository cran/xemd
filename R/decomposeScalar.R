# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Successive scalar extraction with validated inputs. A candidate that loses
# its envelopes after a subtraction, or that reaches the iteration limit, is
# kept as a mode with converged FALSE. With includeTermination the result
# also carries termination: the mode that was not extracted and the cause; no
# subtraction was made on it.
.decomposeScalar <- function(signal, sifting, includeTermination) {
    Residue <- signal
    Modes <- list()
    repeat {
        Extrema <- .findExtremaEemd(Residue)
        if (nrow(Extrema$maxima) + nrow(Extrema$minima) <= 1L) {
            StopReason <- "terminalResidue"
            break
        }
        if (length(Modes) == sifting$maxModes) {
            StopReason <- "modeLimit"
            break
        }
        Extraction <- .extractIMF(Residue, sifting = sifting, extrema = Extrema,
                                  findExtrema = .findExtremaEemd, interpolateSpline = .interpolateSlatecSpline)
        if (is.null(Extraction)) {
            StopReason <- "insufficientExtrema"
            break
        }
        Modes[[length(Modes) + 1L]] <- Extraction
        Residue <- Residue - Extraction$mode
    }
    OUT <- list(
        modes = matrix(as.double(unlist(lapply(Modes, `[[`, "mode"), use.names = FALSE)),
                       nrow = length(signal), ncol = length(Modes)),
        residue = Residue,
        iterations = vapply(Modes, `[[`, integer(1L), "iterations"),
        converged = vapply(Modes, `[[`, logical(1L), "converged"),
        stopReason = StopReason
    )
    # A retained mode and the next, unstarted extraction have distinct causes.
    IDX <- which(!OUT$converged)
    if (length(IDX)) {
        OUT$incompleteExtraction <- data.frame(mode = IDX, iterations = OUT$iterations[IDX],
            stopReason = vapply(Modes[IDX], `[[`, character(1L), "stopReason"))
    }
    if (includeTermination) {
        OUT$termination <- data.frame(mode = length(Modes) + 1L, iterations = 0L, stopReason = StopReason)
    }
    OUT
}
