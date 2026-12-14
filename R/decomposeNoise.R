# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# ICEEMDAN uses the terminal residue as the last noise component, as in emd.m.
.decomposeNoise <- function(noise, sifting, includeResidue = FALSE) {
    lapply(seq_len(ncol(noise)), function(m) {
        Decomposition <- .decomposeScalar(noise[, m], sifting = sifting, includeTermination = FALSE)
        if (includeResidue && any(Decomposition$residue != 0)) {
            return(cbind(Decomposition$modes, Decomposition$residue))
        }
        Decomposition$modes
    })
}

.scaleNoiseMode <- function(mode, scale) {
    Deviation <- stats::sd(mode)
    if (Deviation == 0) {
        stop(errorCondition("a noise mode has zero standard deviation: its scale is undefined",
                            class = c("xemdZeroEnergy", "moduleFailure")))
    }
    scale * mode / Deviation
}
