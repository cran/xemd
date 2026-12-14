# SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
# SPDX-FileCopyrightText: 2022 Stefano Bianchi
# SPDX-FileCopyrightText: 2022 Alessandro Longo
# SPDX-License-Identifier: AGPL-3.0-or-later
# Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
# Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
# Adapted from pytvfemd 0.3.14 (Stefano Bianchi and Alessandro Longo), GPL-3;
# modified for xemd on 2026-10-11.
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2022-  Stefano Bianchi, Alessandro Longo

# Relative bandwidth of pytvfemd 0.3.14, __divide_y, lines 326-343.
.measureBandwidth <- function(estimate) {
    Components <- estimate$amplitude
    n <- nrow(Components)
    A1 <- Components[, 1L]
    A2 <- Components[, 2L]
    Energy <- A1^2 + A2^2
    Cosine <- (estimate$analyticAmplitude^2 - A1^2 - A2^2) / (2 * A1 * A2)
    if (anyNA(Cosine)) return(rep(NA_real_, n))
    Cosine[Cosine > 1.2] <- 1
    Cosine[Cosine < -1.2] <- -1
    Separation <- pmax(0, computeInstantaneousAttributes(matrix(Cosine), samplingInterval = 1)$frequency[, 1L])

    Slope <- (Components[-c(1L, 2L), , drop = FALSE] - Components[-c(n - 1L, n), , drop = FALSE]) / 2
    Slope <- Slope[c(1L, seq_len(n - 2L), n - 2L), , drop = FALSE]
    Width <- sqrt(rowSums(Slope^2) / Energy + A1^2 * A2^2 * Separation^2 / Energy^2)
    # The estimate carries eta in radians per sample; __divide_y uses cycles.
    Mean <- rowSums(estimate$eta) / (2 * Energy) / (2 * pi)
    OUT <- abs(Width / Mean)
    OUT[which(A2 / A1 < 5e-3 | Mean < 1e-7)] <- 0
    pmin(1, OUT)
}
