# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Triangular moving average of LMD 1.2.1 with renormalized edge windows.
# Each column holds one truncated triangular window in sample order.
.smoothLocalLevels <- function(levels, halfWidth, maxSmoothPasses) {
    n <- length(levels)
    IDX.left <- seq_len(halfWidth)
    IDX.right <- n - halfWidth + IDX.left
    IDX.interior <- seq.int(from = halfWidth + 1L, to = n - halfWidth)
    IDX.center <- IDX.interior + halfWidth
    Weights <- c(seq_len(halfWidth + 1L), rev(IDX.left))
    WeightSum <- sum(Weights)

    IDX.span <- seq_len(2L * halfWidth)
    IDX.tail <- n - 2L * halfWidth + IDX.span
    LeftWeights <- pmax(halfWidth + 1 - abs(outer(IDX.span, IDX.left, "-")), 0)
    RightWeights <- LeftWeights[rev(IDX.span), rev(IDX.left), drop = FALSE]
    LeftSums <- cumsum(as.double(Weights))[halfWidth + IDX.left]
    RightSums <- rev(LeftSums)

    OUT <- numeric(n)
    for (i in seq_len(maxSmoothPasses)) {
        OUT[IDX.interior] <- stats::convolve(levels, y = Weights, type = "open")[IDX.center] / WeightSum
        OUT[IDX.left] <- base::colSums(LeftWeights * levels[IDX.span]) / LeftSums
        OUT[IDX.right] <- base::colSums(RightWeights * levels[IDX.tail]) / RightSums
        levels <- round(OUT, digits = 7L)
        if (levels[1L] != levels[n] && all(diff(levels) != 0)) break
    }
    levels
}
