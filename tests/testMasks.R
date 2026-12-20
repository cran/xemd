library(xemd)

# Contract of the masked decompositions and of TVF-EMD on a toy case.
rejects <- function(expr) inherits(tryCatch(expr, error = identity), "error")
isClose <- function(value, reference) {
    all(abs(value - reference) <= 1e-10 * (1 + max(abs(reference))))
}
Time <- seq(0, 9, length.out = 500)
Signal <- sin(pi * Time) + sin(2 * pi * Time) + sin(6 * pi * Time) + 0.5 * Time
Sifting <- list(stopRule = "doubleThreshold", maxModes = 3)
Fields <- c("modes", "residue", "iterations", "converged", "stopReason")

# estimateMaskFrequency: a frequency in the units of the sampling interval.
Frequency <- estimateMaskFrequency(Signal, samplingInterval = 1, sifting = Sifting)
stopifnot(is.numeric(Frequency), length(Frequency) == 1L, Frequency > 0, Frequency < 0.5,
          isClose(estimateMaskFrequency(Signal, samplingInterval = 9 / 499, sifting = Sifting),
                  Frequency * 499 / 9),
          # An estimate outside the domain of the rule pair stops in the estimator.
          rejects(estimateMaskFrequency(c(-1, 1, 0, 1, -1), samplingInterval = 1,
                                        sifting = list(stopRule = "fixed", fixedSift = 1, maxModes = 1,
                                                       boundary = "extrapolation"))))

# decomposeMEMD: the uniform-phase rule and the pair rule, each with one
# mask frequency per mode; an unknown rule is rejected.
OUT <- decomposeMEMD(Signal, samplingInterval = 1,
                          masking = list(rule = "uniformPhase", amplitudeRatio = 1, phaseCount = 4),
                          sifting = Sifting)
stopifnot(identical(names(OUT), c(Fields, "maskFrequencies", "termination")),
          nrow(OUT$modes) == length(Signal), ncol(OUT$modes) <= 3L,
          length(OUT$maskFrequencies) == ncol(OUT$modes),
          OUT$stopReason %in% c("terminalResidue", "modeLimit", "insufficientExtrema", "incompleteExtraction"),
          isClose(rowSums(OUT$modes) + OUT$residue, Signal))
stopifnot(identical(names(OUT$termination), c("mode", "phase", "iterations", "stopReason")),
          nrow(OUT$termination) >= 1L)
Pair <- decomposeMEMD(Signal, samplingInterval = 1,
                           masking = list(rule = "pair", frequency = Frequency,
                                          amplitude = sqrt(mean((Signal - mean(Signal))^2))),
                           sifting = Sifting)
stopifnot(identical(names(Pair), names(OUT)), isClose(rowSums(Pair$modes) + Pair$residue, Signal),
          rejects(decomposeMEMD(Signal, samplingInterval = 1, masking = list(rule = "random"),
                                     sifting = Sifting)))

# decomposeIMEMD: the last masked decomposition with the
# frequencies that produced it and the outer termination.
OUT <- decomposeIMEMD(Signal, samplingInterval = 1,
                      initialFrequencies = 55 / 500 / 2 / 2^(0:2), phaseCount = 4,
                      amplitudeRatio = 1, tolerance = 0.1, maxIterations = 15,
                      sifting = Sifting)
stopifnot(identical(names(OUT), c("modes", "residue", "iterations", "converged", "stopReason",
                                  "maskFrequencies", "maskIterations", "innerStopReason")),
          nrow(OUT$modes) == length(Signal), OUT$stopReason %in% c("tolerance", "iterationLimit"),
          length(OUT$maskFrequencies) == ncol(OUT$modes), is.integer(OUT$maskIterations),
          OUT$maskIterations >= 1L, OUT$maskIterations <= 15L,
          OUT$innerStopReason %in% c("terminalResidue", "modeLimit", "insufficientExtrema"),
          isClose(rowSums(OUT$modes) + OUT$residue, Signal),
          rejects(decomposeIMEMD(Signal, samplingInterval = 1, initialFrequencies = -1,
                                 phaseCount = 4, amplitudeRatio = 1, sifting = Sifting)))

# A shorter inner pass supplies the next masks and still reconstructs the signal.
Limited <- decomposeIMEMD(Signal, samplingInterval = 1,
                          initialFrequencies = 55 / 500 / 2 / 2^(0:2), phaseCount = 4,
                          amplitudeRatio = 1, sifting = list(stopRule = "doubleThreshold", maxModes = 1))
stopifnot(ncol(Limited$modes) == 1L, length(Limited$maskFrequencies) == 1L,
          isClose(rowSums(Limited$modes) + Limited$residue, Signal))

# decomposeTVFEMD: components and residue reconstruct the signal.
OUT <- decomposeTVFEMD(Signal, bandwidthThreshold = 0.1, splineOrder = 28,
                       intermittencyThreshold = 0.25, maxSift = 5, maxModes = 3)
stopifnot(identical(names(OUT), Fields), nrow(OUT$modes) == length(Signal), ncol(OUT$modes) <= 3L,
          length(OUT$iterations) == ncol(OUT$modes), OUT$stopReason %in% c("terminalResidue", "modeLimit"),
          isClose(rowSums(OUT$modes) + OUT$residue, Signal),
          rejects(decomposeTVFEMD(Signal, bandwidthThreshold = -0.1, splineOrder = 28,
                                  intermittencyThreshold = 0.25, maxSift = 5)))

# A stopping window without one defined bandwidth returns the component unconverged.
Wave <- cos(2 * pi * (0:31) / 4) + 0.3 * cos(2 * pi * (0:31) / 9)
OUT <- decomposeTVFEMD(Wave, bandwidthThreshold = 0.1, splineOrder = 28,
                       intermittencyThreshold = 0.25, maxSift = 5, maxModes = 1)
Tiny <- decomposeTVFEMD(1e-200 * Wave, bandwidthThreshold = 0.1, splineOrder = 28,
                        intermittencyThreshold = 0.25, maxSift = 5, maxModes = 1)
stopifnot(identical(OUT$converged, TRUE), identical(OUT$iterations, 1L),
          identical(Tiny$converged, FALSE), identical(Tiny$iterations, 0L),
          identical(Tiny$modes[, 1L], 1e-200 * Wave), all(Tiny$residue == 0))

# Outside its knots the spline of the local mean repeats with the period of its fit.
Mean <- xemd:::.approximateSpline(Signal, knots = seq(101, 401, by = 50), order = 28)
stopifnot(identical(Mean[1:100], Mean[301:400]), identical(Mean[402:500], Mean[102:200]))
