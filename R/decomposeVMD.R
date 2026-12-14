# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Variational mode decomposition (vmd.model.es.qmd) of a signal sampled every
# samplingInterval seconds into length(initialCenters) modes. Frequencies are
# in Hz at the interface and in rad/s inside, where alpha has units of s^2
# (eq-vmd-escala-alpha). tau > 0 solves the constrained problem and tau = 0
# the penalized one with a zero multiplier (vmd.model.es.qmd:233);
# fixedZeroCenter keeps the first center at 0 (vmd.model.es.qmd:271). As in
# VMD.m 1.0.0.0 of Dragomiretskiy and Zosso (File Exchange 44765), sweeps
# start from zero modes and multiplier, run on the bins from DC to the last
# positive one, and stop when the authors' change between sweeps falls to
# tolerance or after maxIterations sweeps; the last sweep is returned. The
# computation is decomposeMVMD on one channel, which validates the other
# arguments; maxIterations has no default here.
decomposeVMD <- function(signal, samplingInterval, initialCenters, alpha, tau,
                         fixedZeroCenter, tolerance, maxIterations) {
    stopifnot(
        "signal must be a non-empty numeric vector of finite values" =
            is.numeric(signal) && is.null(dim(signal)) && length(signal) >= 1L &&
            all(is.finite(signal)))
    # The outputs inherit no attribute of signal (names, tsp, class).
    OUT <- decomposeMVMD(signal = matrix(as.vector(signal)),
                         samplingInterval = samplingInterval,
                         initialCenters = initialCenters, alpha = alpha,
                         tau = tau, fixedZeroCenter = fixedZeroCenter,
                         tolerance = tolerance, maxIterations = maxIterations)
    OUT$modes <- matrix(OUT$modes, nrow = length(signal))
    OUT$fitResidual <- as.vector(OUT$fitResidual)
    OUT
}
