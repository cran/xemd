# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Successive extraction of vector modes (memd.model:138-156): r_0 is the
# signal and r_k = r_{k-1} - c_k with c_k = E_1(r_{k-1}), one extraction for all
# the channels, so K is common to them. Before extraction k the decomposition
# ends with "terminalResidue" when every projection of r_{k-1} on the rows of
# directions has at most one extremum, with "modeLimit" when k - 1 equals
# maxModes, and with "insufficientExtrema" when E_1 is undefined on r_{k-1}
# because the sifting cannot form its envelope mean. modes is samples x modes x channels and
# the residue samples x channels. BEMD stops before adding an incomplete
# candidate and reports termination; MVEMD keeps it (acceptIncomplete).
.decomposeVector <- function(signal, directions, envelope, sifting, acceptIncomplete,
                             interpolate = .interpolateSpline, findExtrema = .findExtrema) {
    Basis <- t(directions)
    Projections <- .projectSignal(signal, basis = Basis)
    Threshold <- NULL
    if (sifting$stopRule == "doubleThreshold" && sifting$amplitudeRule == "envelopePairs") {
        # One fixed scale per oriented axis, in the units of the initial signal.
        IDX <- seq_len(length(Projections) %/% 2L)
        Threshold <- 1e-5 * vapply(Projections[IDX], function(x) max(x) - min(x), numeric(1L),
                                   USE.NAMES = FALSE)
    }
    Residue <- signal
    Modes <- list()
    repeat {
        Iterations <- 0L
        Direction <- NA_integer_
        State <- .screenProjections(Projections, threshold = Threshold, findExtrema = findExtrema)
        if (all(vapply(State$extrema, function(e) nrow(e$maxima) + nrow(e$minima) <= 1L, logical(1L)))) {
            StopReason <- "terminalResidue"
            break
        }
        if (length(Modes) == sifting$maxModes) {
            StopReason <- "modeLimit"
            break
        }
        Extraction <- .extractVectorIMF(Residue, basis = Basis, envelope = envelope, sifting = sifting,
                                        state = State, threshold = Threshold, interpolate = interpolate,
                                        findExtrema = findExtrema)
        if (is.null(Extraction$mode)) {
            StopReason <- "insufficientExtrema"
            Direction <- Extraction$direction
            break
        }
        if (!acceptIncomplete && identical(Extraction$stopReason, "insufficientExtrema")) {
            Iterations <- Extraction$iterations
            Direction <- Extraction$direction
            StopReason <- Extraction$stopReason
            break
        }
        Modes[[length(Modes) + 1L]] <- Extraction
        Residue <- Residue - Extraction$mode
        Projections <- .projectSignal(Residue, basis = Basis)
    }
    OUT <- list(
        modes = aperm(array(as.double(unlist(lapply(Modes, `[[`, "mode"), use.names = FALSE)),
                            dim = c(dim(signal), length(Modes))), c(1L, 3L, 2L)),
        residue = Residue,
        iterations = vapply(Modes, `[[`, integer(1L), "iterations"),
        converged = vapply(Modes, `[[`, logical(1L), "converged"),
        stopReason = StopReason
    )
    if (!acceptIncomplete) {
        OUT$termination <- data.frame(mode = length(Modes) + 1L, direction = Direction,
                                      iterations = Iterations, stopReason = StopReason)
    }
    OUT
}

.projectSignal <- function(signal, basis) {
    AUX <- signal %*% basis
    lapply(seq_len(ncol(AUX)), function(j) AUX[, j])
}

# Preserve the crossings for each projection. The filter suppresses only
# maxima and minima, on both signs of the same oriented axis.
.screenProjections <- function(projections, threshold, findExtrema = .findExtrema) {
    Extrema <- lapply(projections, findExtrema)
    if (!is.null(threshold)) {
        n <- length(projections) %/% 2L
        Maximum <- vapply(projections[seq_len(n)], max, numeric(1L))
        # For finite projections max(p) < t is equivalent to all(p < t).
        IDX <- which(Maximum < threshold)
        for (j in c(IDX, n + IDX)) {
            Extrema[[j]]$maxima <- Extrema[[j]]$maxima[integer(0), , drop = FALSE]
            Extrema[[j]]$minima <- Extrema[[j]]$minima[integer(0), , drop = FALSE]
        }
    }
    list(projections = projections, extrema = Extrema)
}
