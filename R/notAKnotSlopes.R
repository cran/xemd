# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-FileCopyrightText: Hans W. Borchers
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Adapted from .ml.splineslopes in pracma 2.4.6, Hans W. Borchers.
# SPDX-License-Identifier: GPL-3.0-or-later
.notAKnotSlopes <- function(width, delta, solveSlopes) {
    k <- length(width)
    IDX <- seq_len(k - 1L)
    Lower <- c(width[IDX + 1L], width[k - 1L] + width[k])
    Diagonal <- c(width[2L], 2 * (width[IDX + 1L] + width[IDX]), width[k - 1L])
    Upper <- c(width[1L] + width[2L], width[IDX])
    RHS <- c(((width[1L] + 2 * Upper[1L]) * width[2L] * delta[1L] + width[1L]^2 * delta[2L]) / Upper[1L],
             3 * (width[IDX + 1L] * delta[IDX] + width[IDX] * delta[IDX + 1L]),
             (width[k]^2 * delta[k - 1L] + (2 * Lower[k] + width[k]) * width[k - 1L] * delta[k]) / Lower[k])
    solveSlopes(a = Lower, b = Diagonal, cc = Upper, d = RHS)
}
