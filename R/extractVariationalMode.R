# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Extraction of one mode of SVMD as svmd.m 1.1.1 of Nazari and Sakhaei does it
# (lines 195-262), on the bins from DC to the last positive one in rad/s: the
# spectrum of x, the penalty of the modes already stored, an initial center in
# rad/s and the sequence alphas of penalties in s^2. Each alpha continues from
# the spectrum and center reached, with a zero multiplier, and updates the mode
# (svmd.m:201-204) and its center (svmd.m:208) until the authors' change falls
# to tolerance or after maxIterations updates. With tau > 0 the dual ascent is
# eq-svmd-dual with the rest at the new center (vmd.extensiones.es.qmd:257-314),
# not the one of svmd.m:212-216, and has no control against that code. center
# is the one the last update started from, which svmd.m:275 stores; iterations
# adds the updates of all the alphas; converged requires every alpha to meet
# the change test.
.extractVariationalMode <- function(spectrum, angularFrequency, penalty,
                                    initialCenter, alphas, tau, tolerance,
                                    maxIterations) {
    ModeSpectrum <- complex(length(spectrum))
    Center <- initialCenter
    Iterations <- 0L
    Converged <- TRUE
    for (Alpha in alphas) {
        # Shifted is x + lambda / 2, which tau = 0 leaves at x.
        Shifted <- spectrum
        for (Iteration in seq_len(maxIterations)) {
            Previous <- ModeSpectrum
            PreviousCenter <- Center
            Distance <- (angularFrequency - Center)^2
            Factor <- (Alpha * Distance)^2
            ModeSpectrum <- (Shifted + Factor * Previous) /
                (1 + Factor * (1 + 2 * Alpha * Distance) + penalty)
            Center <- .computeCenter(power = Mod(ModeSpectrum)^2,
                                     angularFrequency = angularFrequency)
            if (tau > 0) {
                Factor <- (Alpha * (angularFrequency - Center)^2)^2
                Shifted <- Shifted + tau / 2 *
                    (spectrum - ModeSpectrum -
                     Factor / (1 + Factor) * (Shifted - ModeSpectrum))
            }
            # svmd.m:222-225. The conjugate transpose of conj(v) gives v, so
            # the squares are of complex numbers, and the two 1 / T cancel.
            # The zero spectrum a mode starts from has no reference.
            AUX <- ModeSpectrum - Previous
            Reference <- sum(Previous * Previous)
            Change <- if (Reference == 0) Inf else
                Mod(.Machine$double.eps + sum(AUX * AUX) / Reference)
            if (Change <= tolerance) break
        }
        Iterations <- Iterations + Iteration
        Converged <- Converged && Change <= tolerance
    }
    list(modeSpectrum = ModeSpectrum, center = PreviousCenter,
         iterations = Iterations, converged = Converged)
}
