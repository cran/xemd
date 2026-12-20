\name{decomposeSVMD}
\alias{decomposeSVMD}
\encoding{UTF-8}
\title{Successive Variational Mode Decomposition}
\description{
Extracts variational modes one at a time from the whole signal, keeping the
centers of the modes already extracted fixed, and stops after a known
number of modes or when the residual power meets a known noise power.
}
\usage{
decomposeSVMD(signal, samplingInterval, initialCenter = 0, alpha, maxAlpha,
              tau, tolerance, maxIterations = 299, stopping)
}
\arguments{
\item{signal}{Non-empty numeric vector of finite values without \code{dim},
in the units of the quantity.}
\item{samplingInterval}{Sampling interval \eqn{\Delta t} in seconds, a
finite number greater than zero.}
\item{initialCenter}{Initial center of every mode in Hz, in
\eqn{[0, 1/(2\Delta t)]}; default \code{0}.}
\item{alpha}{First penalty \eqn{\alpha > 0} of every mode, in \eqn{s^2}.
No default; the authors' \code{svmd.m} fixes it at 10 in its unit.}
\item{maxAlpha}{Limit of the penalties of a mode, at least \code{alpha}, in
\eqn{s^2}; equal to \code{alpha} gives a fixed penalty. No default.
\code{svmd.m} takes the penalty on cycles per sample \eqn{\nu}, and so
does PySDKit, which uses 10 and 20000 for its denominator
\eqn{1 + 2 \alpha_\nu (\nu - \nu_L)^2}; a value \eqn{\alpha_\nu} there
corresponds to \eqn{\alpha_\nu \Delta t^2 / (4 \pi^2)}.}
\item{tau}{Dual ascent step \eqn{\tau \ge 0}. No default; PySDKit uses 0.}
\item{tolerance}{Threshold \eqn{\epsilon_1 > 0} of the change of the mode
spectrum between updates relative to the previous spectrum, the measure of
\code{svmd.m} given in Details. No default; PySDKit uses \code{1e-6}.}
\item{maxIterations}{Whole number \eqn{\ge 1} of updates for each value of
the penalty; default \code{299}. The defaults of \code{initialCenter} and
\code{maxIterations} are those of the authors' \code{svmd.m} 1.1.1.}
\item{stopping}{Named list with the field \code{stopRule} and exactly the
fields of that rule:
\describe{
\item{\code{"modeCount"}}{\code{modeCount}, the whole number of modes to
extract, without default.}
\item{\code{"noisePower"}}{\code{noisePower}, the noise power
\eqn{\sigma^2 > 0} in squared units of the signal; \code{noiseTolerance},
the dimensionless \eqn{\epsilon_2 > 0}; \code{maxModes}, a whole number
\eqn{\ge 1} or \code{Inf}, default \code{Inf}.}
}}
}
\details{
The signal is extended and transformed as in \code{\link{decomposeVMD}},
and each mode is extracted as \code{svmd.m} 1.1.1 of the authors does, on
the \eqn{N} bins from zero frequency to the last positive one. Mode
\eqn{L} starts from a zero spectrum and \code{initialCenter}, with the
stored centers and penalties of the previous modes fixed. In the unit of
\code{svmd.m}, \eqn{\Delta t^2 / (4 \pi^2)}, its penalties are
\code{alpha}, then \eqn{e^1, \ldots, e^M}{e^1, ..., e^M} with \eqn{M} the
first whole number within 1 of the logarithm of \code{maxAlpha}, then
\code{maxAlpha} minus 1; the sequence ends at its first value above
\code{maxAlpha} minus 1. Each penalty continues from the spectrum and
center reached, with a zero multiplier. With
\eqn{A = \alpha^2 (\omega - \omega_L)^4}, the update is
\deqn{\hat u_L \leftarrow \frac{\hat x + A \hat u_L + \hat\lambda / 2}{1 + A \left(1 + 2 \alpha (\omega - \omega_L)^2\right) + H_{L-1}},}{u_L <- (x + A u_L + lambda / 2) / (1 + A (1 + 2 alpha (omega - omega_L)^2) + H_{L-1}),}
followed by the new center, the power-weighted mean of \eqn{\omega} on
those bins, and it stops when
\deqn{\left| \varepsilon + \frac{\sum_\omega \left( \hat u_L^{(n+1)}(\omega) - \hat u_L^{(n)}(\omega) \right)^2}{\sum_\omega \hat u_L^{(n)}(\omega)^2} \right| \le \epsilon_1,}{| eps + sum_omega (u_L^{(n+1)}(omega) - u_L^{(n)}(omega))^2 / sum_omega u_L^{(n)}(omega)^2 | <= epsilon_1,}
where the squares are of complex numbers, not of their moduli, and
\eqn{\varepsilon}{eps} is the machine epsilon, or after
\code{maxIterations} updates. The mode is stored with the center
\eqn{\omega_L}{omega_L} its last update started from and with the penalty
\eqn{\alpha_L}{alpha_L}, its last one plus 1 in that unit, and plus 1 again
when that is below \code{maxAlpha} plus 1; the later modes carry
\eqn{H_L(\omega) = \sum_{i \le L} 1 / (\alpha_i^2 (\omega - \omega_i)^4)}{H_L(omega) = sum_{i <= L} 1 / (alpha_i^2 (omega - omega_i)^4)}.
The Nyquist bin of each mode takes the conjugate of the last positive bin
and the negative bins mirror the positive ones; the modes are the real
parts of the inverse transforms, restricted to the record. A record of odd
length keeps its last sample, which \code{svmd.m} drops.
With \code{tau > 0}, the multiplier follows \code{svmd.m} 1.1.1. After
each update of the mode and its center, the dual ascent is
\deqn{\hat\lambda \leftarrow \hat\lambda + \tau \left(\hat x - \hat u_L - \frac{A}{1 + A} \left(\hat x - \hat u_L + \hat\lambda/2\right)\right),}{lambda <- lambda + tau (x - u_L - A / (1 + A) (x - u_L + lambda / 2)),}
with \eqn{A} evaluated at the center where the update started.
Algorithm 2 of the reference uses the new center for this step.

Extraction stops with \code{"modeCount"} after
\code{modeCount} modes; with \code{"noisePower"} when
\eqn{|\sigma^2 - P_L| / \sigma^2 < \epsilon_2}, \eqn{P_L} the mean square of
the residual on the record; or with \code{"modeLimit"} after
\code{maxModes} modes without meeting it. With \code{maxModes = Inf} the
extraction under \code{"noisePower"} continues until the condition holds.
The record interface \code{\link{decomposeTSL}} accepts only
\code{"modeCount"} because noise power depends on the signal units.
Reaching the requested count can leave individual modes with
\code{converged = FALSE}. The modes keep extraction order. The bandwidth
objective does not impose the geometrical IMF conditions of EMD.
}
\value{
A list with
\item{modes}{Double matrix, samples by modes, in extraction order.}
\item{fitResidual}{Numeric vector \eqn{x - \sum_L u_L}.}
\item{centers}{Numeric vector of the stored centers in Hz.}
\item{iterations}{Integer vector by mode, the updates of all its
penalties.}
\item{converged}{Logical vector by mode, \code{TRUE} when every penalty of
the mode met the change test.}
\item{stopReason}{\code{"modeCount"}, \code{"noisePower"} or
\code{"modeLimit"}.}
}
\section{Conditions}{
A mode without spectral energy leaves its center undefined and stops the
function with an error of class \code{xemdZeroEnergy}.
}
\references{
Nazari, M. and Sakhaei, S. M. (2020). Successive variational mode
decomposition. \emph{Signal Processing}, 107610.
\doi{10.1016/j.sigpro.2020.107610}
}
\seealso{
\code{\link{decomposeVMD}}, \code{\link{decomposeMVMD}}
}
\examples{
SamplingInterval <- 1 / 1000
Time <- seq_len(1000) * SamplingInterval
Signal <- cos(2 * pi * 2 * Time) + 0.25 * cos(2 * pi * 24 * Time) +
    0.0625 * cos(2 * pi * 288 * Time)
OUT <- decomposeSVMD(Signal, samplingInterval = SamplingInterval,
                     initialCenter = 0,
                     alpha = 10 * SamplingInterval^2 / (4 * pi^2),
                     maxAlpha = 20000 * SamplingInterval^2 / (4 * pi^2),
                     tau = 0, tolerance = 1e-6, maxIterations = 299,
                     stopping = list(stopRule = "modeCount", modeCount = 5))
OUT$centers
OUT$converged
OUT$stopReason
}
