# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Power-weighted centroid of eq-vmd-centro and eq-mvmd-centro on the bins of
# angularFrequency, in rad/s. On the full grid, summing over the T bins with
# |omega| equals the half-line integrals with half weight at the zero and
# Nyquist bins; decomposeMVMD and decomposeSVMD pass the bins from DC to the
# last positive one.
# A mode without energy leaves the centroid undefined (vmd.model.es.qmd:209).
.computeCenter <- function(power, angularFrequency, sumMoment = sum) {
    Energy <- sum(power)
    if (Energy == 0) {
        stop(errorCondition(
            "zero spectral energy: the center frequency is undefined",
            class = c("xemdZeroEnergy", "moduleFailure")))
    }
    sumMoment(angularFrequency * power) / Energy
}
