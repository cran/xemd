# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# emd 0.8.1 imftools.amplitude_normalise, with the odd location extension
# and endpoint magnitudes from _sift_core._pad_extrema_numpy.
.normalizeIMEMDMode <- function(mode) {
    At <- seq_along(mode)
    for (j in 0:3) {
        Peaks <- .findExtremaEemd(abs(mode))$maxima
        Position <- Peaks[, "position"]
        Value <- Peaks[, "value"]
        if (length(Position) < 2L) break
        repeat {
            k <- length(Position)
            Gaps <- diff(Position)
            Left <- rep_len(Gaps, 2L)
            Right <- rep_len(rev(Gaps), 2L)
            Position <- c(Position[1L] - c(sum(Left), Left[1L]), Position,
                          Position[k] + c(Right[1L], sum(Right)))
            Value <- c(rep(Value[1L], 2L), Value, rep(Value[k], 2L))
            if (Position[1L] < 1L && utils::tail(Position, 1L) > length(mode)) break
        }
        Envelope <- pracma::pchip(Position, Value, At)
        if (j == 3L || (j > 0L && abs(sum(Envelope) - length(mode)) < 1e-10)) break
        mode <- mode / Envelope
    }
    mode
}

# spectra.frequency_transform('nht'): unwrapped Hilbert phase, zero-padded
# median of five, and a linear Savitzky-Golay derivative over three samples.
.updateIMEMDFrequencies <- function(modes, samplingInterval) {
    vapply(seq_len(ncol(modes)), function(k) {
        Mode <- modes[, k]
        Nodes <- .extendIMEMDExtrema(Mode, extrema = .findExtremaEemd(Mode), boundary = "reflection")
        if (is.null(Nodes)) return(NA_real_)
        Upper <- Nodes$upper
        Power <- .interpolateIMEMDSpline(Upper[, "position"], value = Upper[, "value"], at = seq_along(Mode))^2
        Phase <- as.vector(Arg(.buildAnalytic(as.matrix(.normalizeIMEMDMode(Mode)))))
        Delta <- diff(Phase)
        Phase <- Phase + c(0, cumsum(ifelse(Delta > pi, -2*pi, ifelse(Delta < -pi, 2*pi, 0))))
        Phase <- stats::runmed(c(0, 0, Phase, 0, 0), 5L, endrule = "keep")[seq_along(Phase) + 2L] + pi/2
        Slope <- diff(Phase, lag = 2L) / 2
        Frequency <- c(Slope[1L], Slope, utils::tail(Slope, 1L)) / (2 * pi * samplingInterval)
        sum(Power * Frequency) / sum(Power)
    }, numeric(1L))
}
