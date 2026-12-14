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

.tvfReflect <- function(record, padding) {
    n <- length(record)
    Side <- seq_len(min(padding, n - 1L))
    c(rev(record[1L + Side]), record, record[n - Side])
}

.tvfRealignPass <- function(cutoff, peaks, record, padding, threshold) {
    # pytvfemd.py:180-211. Zero all spans identified on the untouched input
    # before detecting changes between consecutive maxima.
    Original <- cutoff
    intermittent <- function(values) {
        Low <- min(values)
        isTRUE((max(values) - Low) / Low > threshold)
    }
    if (length(peaks) >= 3L) {
        for (i in 2L:(length(peaks) - 1L)) {
            Span <- peaks[i - 1L]:peaks[i + 1L]
            if (intermittent(Original[Span])) cutoff[Span] <- 0
        }
    }
    Left <- seq_len(max(0L, length(peaks) - 1L))
    Events <- Left[vapply(Left, function(i) intermittent(cutoff[peaks[i]:peaks[i + 1L]]), logical(1))]
    Edges <- cutoff[peaks[Events + 1L]] - cutoff[peaks[Events]]
    Nodes <- peaks[Events]
    if (length(Nodes) >= 3L) {
        for (i in 2L:(length(Nodes) - 1L)) {
            if (Edges[i] > 0) cutoff[Nodes[i - 1L]:Nodes[i]] <- 0
            if (Edges[i] < 0) cutoff[Nodes[i]:Nodes[i + 1L]] <- 0
        }
    }

    # The original reflects the trimmed record and interpolates its shorter
    # support over the full extended grid.
    n <- length(record)
    Inner <- record[(round(0.1 * n) + 1L):(round(0.9 * n) - 1L)]
    Short <- cutoff[Inner]
    Short[Short < 1e-9] <- 0
    Padded <- .tvfReflect(Short, padding = padding)
    Support <- which(cutoff > 1e-9)
    Ends <- c(1L, length(Padded))
    Padded[Ends] <- if (any(Padded > 1e-9) && length(Support)) {
        cutoff[range(Support)]
    } else cutoff[c(1L, length(cutoff))]
    FitNodes <- which(Padded != 0)
    if (length(FitNodes) < 2L) return(NULL)
    Grid <- seq_along(cutoff)
    Fit <- .tvfPchip(x = FitNodes, y = Padded[FitNodes], at = Grid)
    if (!(any(Nodes %in% Inner) && any(Padded[Inner] > 1e-9, na.rm = TRUE))) {
        Original[Original < 1e-9] <- 0
        Original[c(1L, length(Original))] <- Fit[c(1L, length(Fit))]
        Keep <- which(Original != 0)
        if (length(Keep) < 2L) return(NULL)
        Fit <- .tvfPchip(x = Keep, y = Original[Keep], at = Grid)
    }
    pmin(0.45, pmax(0, Fit))
}

.tvfRealignCutoff <- function(cutoff, signal, record, padding, threshold) {
    if (any(!is.finite(cutoff))) return(NULL)
    Peaks <- 1L + round(.findExtremaEemd(signal)$maxima[, "position"] - 1L)
    for (i in 1:2) {
        cutoff <- .tvfRealignPass(cutoff, peaks = Peaks, record = record, padding = padding, threshold = threshold)
        if (is.null(cutoff)) return(NULL)
        cutoff <- .tvfReflect(cutoff[record], padding = padding)
    }
    cutoff
}
