\name{decomposeIMEMD}
\alias{decomposeIMEMD}
\encoding{UTF-8}
\title{Iterated Masking Empirical Mode Decomposition (IMEMD)}
\description{
Iterates a uniform-phase masked decomposition, updating each mask frequency
to the power-weighted mean instantaneous frequency of its mode until a
relative-change test passes or the iteration limit is reached.
}
\usage{
decomposeIMEMD(signal, samplingInterval, initialFrequencies,
               phaseCount, amplitudeRatio, tolerance = 0.1,
               maxIterations = 15, sifting)
}
\arguments{
\item{signal}{Numeric vector of finite real values without \code{dim}, in
the units of the quantity.}
\item{samplingInterval}{Sampling interval in seconds, a finite number
greater than zero, without default.}
\item{initialFrequencies}{Numeric vector of \eqn{K \ge 1} initial mask
frequencies in Hz, each in \eqn{(0, 1/(2\Delta t)]}, without default; its
length is the number of masks.}
\item{phaseCount}{Whole number \eqn{P \ge 2} of mask phases, without
default; the package tests use 4.}
\item{amplitudeRatio}{Dimensionless \eqn{\varepsilon_0 > 0}{epsilon_0 > 0}, without
default. The first mask of each pass uses this ratio times the standard
deviation of the input signal. Later masks use the standard deviation of the
preceding mode from the same pass. Both use divisor \eqn{N}.}
\item{tolerance}{Threshold of the largest relative change of the mask
frequencies, a finite number greater than zero; default \code{0.1}.}
\item{maxIterations}{Whole number \eqn{\ge 1} of frequency updates;
default \code{15}. The defaults of \code{tolerance} and
\code{maxIterations} are those of \code{iterated_mask_sift} in emd 0.8.1,
the code of a coauthor of iterated masking EMD (itEMD).}
\item{sifting}{Named list of sifting controls, as in
\code{\link{decomposeEMD}}; the rule \code{"consecutive"} is rejected.}
}
\details{
Each pass starts from the input signal and extracts modes with phases
\eqn{2 \pi p / P} for \eqn{p=0,\ldots,P-1}. Extraction can finish before
all mask frequencies have been used. With \code{stopRule = "doubleThreshold"}
the two Rilling envelope thresholds determine when a phase is accepted.
Reflection requires at least two maxima and two minima. When a phase runs
out of envelopes, its last iterate contributes to the phase average after
subtracting its mask.

Each available mode supplies a frequency for the next pass,
\deqn{f_j^{(q+1)} = \frac{\sum_n A_j[n]^2 \, \nu_j[n]}{\sum_n A_j[n]^2},}{f_j^(q+1) = sum(A_j^2 nu_j) / sum(A_j^2),}
where \eqn{A_j} is its upper spline envelope. The instantaneous frequency
\eqn{\nu_j} comes from the Hilbert phase of the amplitude-normalized mode.
Only finite frequency updates supply masks for another pass.
The iteration stops with \code{"tolerance"} when every finite update has a relative change
\eqn{|f_j^{(q+1)} - f_j^{(q)}| / f_j^{(q)}} is below \code{tolerance}, or with
\code{"iterationLimit"} after \code{maxIterations} updates. On convergence
the result is the pass that satisfied the tolerance, with the frequencies
that produced it. A confirmation pass with the updated masks does not count
as another frequency update. At the iteration limit the last pass is returned.
}
\value{
A list with the fields of \code{\link{decomposeMEMD}} for the selected
decomposition (\code{modes}, \code{residue}, \code{iterations},
\code{converged}) and
\item{stopReason}{\code{"tolerance"} or \code{"iterationLimit"}.}
\item{maskFrequencies}{The applied frequencies in Hz, one per returned mode.}
\item{maskIterations}{Integer, the number of frequency updates.}
\item{innerStopReason}{\code{"modeLimit"} when the available masks or
\code{sifting$maxModes} are exhausted. \code{"terminalResidue"} when no
phase can continue or the sum of absolute values of the extracted mode is
below \code{1e-8}.}
}
\references{
Fabus, M. S., Quinn, A. J., Warnaby, C. E. and Woolrich, M. W. (2021).
Automatic decomposition of electrophysiological data into distinct
nonsinusoidal oscillatory modes. \emph{Journal of Neurophysiology},
126(5), 1670--1684. \doi{10.1152/jn.00315.2021}

The mask update and reflected envelopes follow \code{iterated_mask_sift}
in Python package emd 0.8.1. See the NOTICE file of the installed package.
}
\seealso{
\code{\link{decomposeMEMD}}, \code{\link{computeInstantaneousAttributes}}
}
\examples{
Time <- seq(0, 9, length.out = 3000)
Signal <- sin(pi * Time) + sin(2 * pi * Time) + sin(6 * pi * Time) +
    0.5 * Time
Sifting <- list(stopRule = "doubleThreshold", thresholds = c(0.05, 0.5),
                fraction = 0.05, maxSift = 2000, boundary = "reflection",
                maxModes = 3)
# Three dyadic initial frequencies, with one sample per second.
OUT <- decomposeIMEMD(Signal, samplingInterval = 1,
                      initialFrequencies = 55 / 3000 / 2 / 2^(0:2),
                      phaseCount = 4, amplitudeRatio = 1,
                      tolerance = 0.1, maxIterations = 15,
                      sifting = Sifting)
OUT$maskFrequencies
OUT$maskIterations
OUT$stopReason
}
