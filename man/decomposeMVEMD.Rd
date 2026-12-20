\name{decomposeMVEMD}
\alias{decomposeMVEMD}
\encoding{UTF-8}
\title{Multivariate Empirical Mode Decomposition}
\description{
Decomposes a signal of two or more channels by successive extraction of
vector modes, with vector envelopes built at the maxima of its projections
onto directions of the channel space.
}
\usage{
decomposeMVEMD(signal, directionCount = 64, sifting)
}
\arguments{
\item{signal}{Numeric matrix of finite real values, samples by channels,
with two or more columns, as composed by the caller and without
standardization.}
\item{directionCount}{Whole number \eqn{D \ge 1} of Hammersley points;
default \code{64}, as in \code{memd.m}. The projections use the
\eqn{2D} unit vectors formed by those points and their antipodes.}
\item{sifting}{Named list of sifting controls, as in
\code{\link{decomposeEMD}}, with the rules \code{"fixed"},
\code{"consecutive"} and \code{"doubleThreshold"} and
\code{boundary = "reflection"} only. A missing \code{stopRule} is
\code{"doubleThreshold"}, whose \code{thresholds}, \code{fraction} and
\code{maxSift} take the defaults of \code{\link{decomposeEMD}}; its extra
field \code{amplitudeRule}, \code{"globalMean"} or \code{"envelopePairs"}
(default), selects the amplitude of the ratio. Under \code{"consecutive"},
\code{consecutiveCount} (a count, default 2) and \code{maxSift} (default
1000, at least \code{consecutiveCount}) apply. The default rule, the
default amplitude and the defaults of \code{"consecutive"} are those of
memd.m by Rehman and Mandic.}
}
\details{
The directions follow the Hammersley construction of Rehman and Mandic's
\code{memd.m}. Three channels use the height and azimuth of a point on the
sphere. Other channel counts use hyperspherical angles. Each direction is
paired with its antipode. The vector envelope interpolates every channel
through the samples at the reflected maxima of the projection. With four or
more nodes, SLATEC computes and evaluates the not-a-knot cubic spline.

With \code{"doubleThreshold"} and \code{"envelopePairs"}, each axis has
a fixed threshold equal to \eqn{10^{-5}} times the range of its initial
signal projection. If the signed maximum of its current projection is
below that threshold, both directions of the pair are excluded. This
relative threshold scales with the input units. Only axes with both
envelopes contribute to the vector mean and to the amplitude (the mean
half-distance between paired envelopes). With \code{"globalMean"}, the
amplitude is the mean distance of all envelopes from their vector mean.

The double threshold applies to the norm of the mean envelope, divided
by the local amplitude if all amplitudes are nonzero. Sifting continues
while the smaller threshold is exceeded on more than the allowed fraction
of samples or the larger threshold is exceeded anywhere, provided an axis
still has more than two extrema. The separate \code{"consecutive"} rule
requires \eqn{|E - Z| \le 1} for every projection on the requested number
of successive states after a subtraction.

Before each extraction, \code{"terminalResidue"} means that every
projection has at most one retained extremum; \code{"modeLimit"} means
that \code{sifting$maxModes} modes have already been extracted.
\code{"insufficientExtrema"} means that no initial envelope mean could
be formed. One extraction serves all channels, so they share the number
of modes.
}
\value{
A list with
\item{modes}{Double array, samples by modes by channels, in the order of
the columns of \code{signal}.}
\item{residue}{Numeric matrix, samples by channels.}
\item{iterations}{Integer vector, the subtractions of each mode.}
\item{converged}{Logical vector by mode. An accepted adaptive extraction
returns \code{TRUE}. Reaching \code{maxSift} before acceptance returns
\code{FALSE}. A completed fixed count returns \code{NA}. If a mean
envelope becomes unavailable after a subtraction, the retained mode
has \code{TRUE} under the paired double threshold and \code{FALSE}
under the other rules, unless a count rule has already accepted it.}
\item{stopReason}{\code{"terminalResidue"}, \code{"modeLimit"} or
\code{"insufficientExtrema"}.}
}
\references{
Rehman, N. and Mandic, D. P. (2010). Multivariate empirical mode
decomposition. \emph{Proceedings of the Royal Society A}, 466,
1291--1302. \doi{10.1098/rspa.2009.0502}

The selection of the reflected extrema and the spline interpolation of the
envelope nodes are adapted from emd.m (G. Rilling, March 2007), distributed
with CEEMDAN revision af9a0f83, copyright (c) 2020 Marcelo A. Colominas, MIT
License; see the NOTICE file of the installed package.
}
\seealso{
\code{\link{decomposeNAMEMD}}, \code{\link{decomposeBEMD}},
\code{\link{decomposeMVMD}}, \code{\link{decomposeEMD}}
}
\examples{
Time <- 2 * pi * (0:255) / 256
z <- cos(0.3 * Time) * exp(2i * Time) +
    0.3 * abs(sin(2.3 * Time)) * exp(17i * Time)
Signal <- cbind(Re(z), Im(z))
OUT <- decomposeMVEMD(Signal, directionCount = 64,
                     sifting = list(stopRule = "fixed", fixedSift = 10,
                                    boundary = "reflection", maxModes = 3))
dim(OUT$modes)
OUT$stopReason
}
