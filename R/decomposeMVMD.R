# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Multivariate variational mode decomposition (vmd.extensiones.es.qmd:1-153)
# of the N x C matrix signal, sampled every samplingInterval seconds, into
# length(initialCenters) modes whose C coordinates share one center. Frequencies
# are in Hz at the interface and in rad/s inside, where alpha has units of s^2
# (eq-vmd-escala-alpha). tau > 0 solves the constrained problem and tau = 0 the
# penalized one with zero multipliers (vmd.extensiones.es.qmd:143);
# fixedZeroCenter keeps the first center at 0 while its coordinates are still
# updated, as DC = true in MVMD.m 1.0.1 of ur Rehman and Aftab (File Exchange
# 72814). As in that code, sweeps start from zero modes and multipliers, run
# on the bins from DC to the last positive one, and stop when the authors'
# change between sweeps falls to tolerance or after maxIterations sweeps; the
# last sweep is returned. The default 499 is the limit of MVMD.m 1.0.1 (500
# states). With one channel this is the computation of decomposeVMD.
decomposeMVMD <- function(signal, samplingInterval, initialCenters, alpha, tau,
                          fixedZeroCenter, tolerance, maxIterations = 499) {
    stopifnot(
        "signal must be a numeric matrix of finite values with at least one row and one column" =
            is.numeric(signal) && is.matrix(signal) && nrow(signal) >= 1L &&
            ncol(signal) >= 1L && all(is.finite(signal)),
        "samplingInterval must be a finite number greater than zero" =
            is.numeric(samplingInterval) && length(samplingInterval) == 1L &&
            is.finite(samplingInterval) && samplingInterval > 0,
        "initialCenters must be finite frequencies from 0 to 1 / (2 * samplingInterval)" =
            is.numeric(initialCenters) && is.null(dim(initialCenters)) &&
            length(initialCenters) >= 1L && all(is.finite(initialCenters)) &&
            all(initialCenters >= 0) &&
            all(initialCenters <= 1 / (2 * samplingInterval)),
        "alpha must be a finite number greater than zero" =
            is.numeric(alpha) && length(alpha) == 1L && is.finite(alpha) &&
            alpha > 0,
        "tau must be a finite number not below zero" =
            is.numeric(tau) && length(tau) == 1L && is.finite(tau) && tau >= 0,
        "fixedZeroCenter must be TRUE or FALSE" =
            is.logical(fixedZeroCenter) && length(fixedZeroCenter) == 1L &&
            !is.na(fixedZeroCenter),
        "fixedZeroCenter requires initialCenters[1] == 0" =
            !fixedZeroCenter || initialCenters[1L] == 0,
        "tolerance must be a finite number greater than zero" =
            is.numeric(tolerance) && length(tolerance) == 1L &&
            is.finite(tolerance) && tolerance > 0,
        "maxIterations must be a whole number not below one" =
            is.numeric(maxIterations) && length(maxIterations) == 1L &&
            is.finite(maxIterations) && maxIterations >= 1 &&
            maxIterations == floor(maxIterations))
    # The outputs inherit no attribute of signal other than its dimensions.
    signal <- matrix(as.vector(signal), nrow = nrow(signal))
    Transform <- .transformReflection(signal = signal,
                                      samplingInterval = samplingInterval)
    n <- nrow(signal)
    IDX <- seq_len(n)
    Spectrum <- Transform$spectrum[IDX, , drop = FALSE]
    AngularFrequency <- Transform$angularFrequency[IDX]
    ModeCount <- length(initialCenters)
    State <- list(modeSpectra = array(0i, dim = c(n, ModeCount, ncol(signal))),
                  angularCenters = 2 * pi * initialCenters,
                  multiplier = matrix(0i, nrow = n, ncol = ncol(signal)))
    for (Iteration in seq_len(maxIterations)) {
        Previous <- State$modeSpectra
        State <- .sweepVMD(spectrum = Spectrum, modeSpectra = Previous,
                           angularCenters = State$angularCenters,
                           multiplier = State$multiplier,
                           angularFrequency = AngularFrequency,
                           alpha = alpha, tau = tau,
                           fixedZeroCenter = fixedZeroCenter)
        # MVMD.m:199-205 and VMD.m:136-140. The conjugate transpose of
        # conj(delta) gives delta. The omitted negative bins are zero
        # throughout the authors' iteration.
        Change <- colSums((State$modeSpectra - Previous)^2) / (2 * n)
        Converged <- Mod(.Machine$double.eps + sum(Change)) <= tolerance
        if (Converged) break
    }
    # MVMD.m:213-219 and VMD.m:149-165 in unshifted FFT order. Nyquist copies
    # the conjugate of the last positive bin, followed by the mirrored non-DC
    # bins. The T x (K C) matrix of the mode spectra restores to samples x
    # modes x channels.
    AUX <- matrix(State$modeSpectra, nrow = n)
    IDX <- c(n, rev(seq_len(n)[-1L]))
    Modes <- array(.restoreObserved(
        spectrum = rbind(AUX, Conj(AUX[IDX, , drop = FALSE])),
        observed = Transform$observed), dim = c(n, ModeCount, ncol(signal)))
    list(modes = Modes,
         fitResidual = signal - rowSums(aperm(Modes, c(1L, 3L, 2L)),
                                        dims = 2L),
         centers = State$angularCenters / (2 * pi),
         iterations = rep(Iteration, times = ModeCount),
         converged = rep(Converged, times = ModeCount),
         stopReason = if (Converged) "tolerance" else "iterationLimit")
}
