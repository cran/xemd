library(xemd)

# Exact internal inputs from the six RSN245 cases, without changed sifting,
# phases or directions.
Fixtures <- readRDS("fixtures/extractionFailures.rds")
isClose <- function(value, reference) {
    all(abs(value - reference) <= Fixtures$tolerance * (1 + max(abs(reference))))
}
# With no mode extracted the residue is the input itself, copied, and the
# phase is the one given: exact comparisons by rule, not results in double
# precision, which compare with tolerance (all.equal).
for (Case in Fixtures$scalar) {
    # The cause belongs to the retained mode, independently of the outer stop.
    Legacy <- decomposeEMD(Case$signal, sifting = Case$sifting)
    stopifnot(isFALSE(Legacy$converged[1L]), isTRUE(all.equal(Legacy$modes[, 1L], Case$mode)),
              identical(Legacy$incompleteExtraction$mode[1L], 1L),
              identical(Legacy$incompleteExtraction$stopReason[1L], "insufficientExtrema"),
              isClose(rowSums(Legacy$modes) + Legacy$residue, Case$signal))
    # One unperturbed realization exposes the retained mode through public EEMD.
    Ensemble <- decomposeEEMD(Case$signal, noise = matrix(0, nrow = length(Case$signal), ncol = 1L),
                              divisor = "realizations", sifting = Case$sifting)
    stopifnot(ncol(Ensemble$modes) > 0L, isClose(Ensemble$modes[, 1L], Case$mode),
              isFALSE(Ensemble$converged[1L]),
              identical(Ensemble$incompleteExtraction$realization[1L], 1L),
              identical(Ensemble$incompleteExtraction$stopReason[1L], "insufficientExtrema"),
              Ensemble$iterations[1L] == Case$iterations,
              isClose(rowSums(Ensemble$modes) + Ensemble$residue, Case$signal))
}
Case <- Fixtures$initial
OUT <- xemd:::.decomposeScalar(Case$signal, sifting = Case$sifting, includeTermination = TRUE)
stopifnot(ncol(OUT$modes) == 0L, identical(OUT$residue, Case$signal),
          OUT$termination$iterations == 0L, OUT$termination$stopReason == "insufficientExtrema")
Ensemble <- decomposeEEMD(Case$signal, noise = matrix(0, nrow = length(Case$signal), ncol = 1L),
                          divisor = "realizations", sifting = Case$sifting)
stopifnot(ncol(Ensemble$modes) == 0L, isClose(Ensemble$residue, Case$signal),
          is.null(Ensemble$incompleteExtraction),
          Ensemble$termination$iterations == 0L, Ensemble$termination$stopReason == "insufficientExtrema")

for (Case in Fixtures$masked) {
    OUT <- xemd:::.decomposeMasked(Case$signal, schedule = function(k, residue) Case$stage,
                                   phases = Case$phases, sifting = Case$sifting)
    stopifnot(ncol(OUT$modes) == 0L, identical(OUT$residue, Case$signal),
              OUT$stopReason == "incompleteExtraction", all(OUT$termination$mode == 1L),
              identical(OUT$termination$phase, Case$phase), all(OUT$termination$iterations == 0L))
}
stopifnot(identical(OUT$termination$stopReason, c("insufficientExtrema", "terminalResidue")))

Case <- Fixtures$vector
OUT <- xemd:::.decomposeVector(Case$signal, directions = Case$directions, envelope = Case$envelope,
                               sifting = Case$sifting, acceptIncomplete = FALSE)
stopifnot(dim(OUT$modes)[2L] == 0L, identical(OUT$residue, Case$signal),
          OUT$termination$mode == 1L, OUT$termination$iterations == 1L,
          OUT$termination$direction == 12L, OUT$termination$stopReason == "insufficientExtrema")
# The failed candidate itself has no envelope at its initial state.
OUT <- xemd:::.decomposeVector(Case$mode, directions = Case$directions, envelope = Case$envelope,
                               sifting = Case$sifting, acceptIncomplete = FALSE)
stopifnot(dim(OUT$modes)[2L] == 0L, identical(OUT$residue, Case$mode),
          OUT$termination$iterations == 0L, OUT$termination$direction == 12L,
          OUT$termination$stopReason == "insufficientExtrema")

# A candidate that reaches the iteration limit is kept, flagged FALSE, and the
# extraction continues.
Time <- seq(0, 9, length.out = 500)
Signal <- sin(pi * Time) + sin(2 * pi * Time) + sin(6 * pi * Time) + 0.5 * Time
Limit <- list(stopRule = "SD", tolerance = 1e-12, maxSift = 1, boundary = "reflection")
Strict <- xemd:::.decomposeScalar(Signal, sifting = xemd:::.checkSifting(Limit), includeTermination = TRUE)
Legacy <- xemd:::.decomposeScalar(Signal, sifting = xemd:::.checkSifting(Limit), includeTermination = FALSE)
stopifnot(ncol(Strict$modes) >= 1L, all(Strict$converged %in% FALSE), all(Strict$iterations == 1L),
          Strict$termination$stopReason != "iterationLimit", isTRUE(all.equal(Strict$modes, Legacy$modes)))
set.seed(628)
Noise <- matrix(rnorm(500 * 3), 500, 3)
OUT <- decomposeEEMD(Signal, noise = Noise, amplitudeRatio = 0.2, divisor = "realizations", sifting = Limit)
stopifnot(ncol(OUT$modes) >= 1L, all(OUT$converged %in% FALSE),
          all(OUT$termination$stopReason != "iterationLimit"))
# Replay the same draws through TSL. The count for a realization precedes aggregation.
set.seed(628)
Record <- decomposeTSL(data.table::data.table(t = Time, s = Signal, ID = "series", OCID = "series"),
    method = "decomposeEEMD", by = character(),
    control = list(realizationCount = ncol(Noise), amplitudeRatio = 0.2,
                   divisor = "realizations", sifting = Limit))
Detail <- Record$incompleteExtraction
stopifnot(data.table::is.data.table(Detail),
          identical(names(Detail), c("OCID", "ID", "realization", "mode", "iterations", "stopReason")),
          identical(Detail$realization[Detail$mode == 1L], seq_len(ncol(Noise))),
          all(Detail$iterations == 1L), all(Detail$stopReason[Detail$mode == 1L] == "iterationLimit"),
          identical(Record$diagnostics$iterations, OUT$iterations),
          nrow(Record$termination) == ncol(Noise))
OUT <- decomposeMEMD(Signal, samplingInterval = 1,
                          masking = list(rule = "uniformPhase", amplitudeRatio = 1, phaseCount = 4),
                          sifting = Limit)
stopifnot(ncol(OUT$modes) >= 1L, all(OUT$converged %in% FALSE))
