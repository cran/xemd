# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# emd 0.8.1, sift.py:133-141, 179-183, 1046-1058.
.averageIMEMDPhases <- function(residue, perturbations, sifting) {
    ModeSum <- numeric(length(residue))
    Continue <- Converged <- logical(ncol(perturbations))
    Iterations <- 0L
    for (m in seq_len(ncol(perturbations))) {
        Mask <- perturbations[, m]
        Current <- residue + Mask
        Extraction <- .extractIMEMDMode(Current, sifting = sifting)
        if (!is.null(Extraction)) {
            Current <- Extraction$mode
            Iterations <- Iterations + Extraction$iterations
            Converged[m] <- Extraction$converged
            Continue[m] <- !identical(Extraction$stopReason, "insufficientExtrema")
        }
        ModeSum <- ModeSum + (Current - Mask)
    }
    list(mode = ModeSum / ncol(perturbations), iterations = Iterations,
         converged = all(Converged), continue = any(Continue))
}
