\name{normalizer_ratio}
\alias{normalizer_ratio}
\title{Evaluate the normalizing-constant ratio for one symCER model}
\usage{
normalizer_ratio(model, S, n, delta, D, log = FALSE)
}
\arguments{
  \item{model}{A model prepared by \code{\link{symcer_model}}.}
  \item{S}{A symmetric positive semidefinite matrix equal to
  \code{crossprod(Z) / n}, where the rows of \code{Z} are observations with
  known mean zero. A singular matrix is allowed.}
  \item{n}{The positive integer number of observations.}
  \item{delta}{A positive prior shape parameter for which the normalizing
  constant of the given model is finite.}
  \item{D}{A symmetric positive definite prior scale matrix. Both \code{S}
  and \code{D} must use the vertex order supplied to the constructor.}
  \item{log}{A logical scalar. Set to \code{TRUE} to return the natural
  logarithm of the ratio.}
}
\description{
Computes \eqn{I_{g,c}(\delta+n,D+nS)/I_{g,c}(\delta,D)}, the ratio in
equation (1) of Chojecki et al. (2026). For models with equal prior
probability it is proportional to the posterior model probability.
}
\details{
The convergence condition in Theorem 4.14 requires
\eqn{\mu_{i,\alpha}(\delta-2)+m_{i,\alpha}+2>0} for each component of the
prepared model. Evaluation is performed on the log scale. Use
\code{log = TRUE} to retain results beyond the range of ordinary ratios.
The determinant factors in Algorithm 3 are obtained by QR factorization
of the weighted basis columns. The final diagonal factor gives the Schur
complement without subtraction of nearly equal terms.
}
\value{One numeric value, on the scale selected by \code{log}.}
\seealso{\code{\link{symcer_model}}}
\examples{
# Appendix B, equations (35) and (36)
edge_colors <- rbind(
  c(0, 1, 2, 1, 3),
  c(1, 0, 1, 2, 3),
  c(2, 1, 0, 1, 3),
  c(1, 2, 1, 0, 3),
  c(3, 3, 3, 3, 0)
)
model <- symcer_model(c(1, 1, 1, 1, 2), edge_colors)
Z <- rbind(c(1, 1, 1, 1, 1), c(1, -1, 1, -1, 0))
n <- nrow(Z)
S <- crossprod(Z) / n
normalizer_ratio(model, S, n, delta = 3, D = diag(5))             # 5^(-5/2)
normalizer_ratio(model, S, n, delta = 3, D = diag(5), log = TRUE) # -2.5 * log(5)
}
