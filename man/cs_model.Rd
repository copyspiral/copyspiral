\name{cs_model}
\alias{cs_model}
\alias{print.cs_model}
\alias{logLik.cs_model}
\alias{coef.cs_model}
\title{Two-Component Distractor Model}
\description{Fits a multinomial logit model for the choice among incorrect options with a class component and a class-by-booklet component.}
\usage{
cs_model(data, degree = 2, booklet_effects = TRUE, quad = 5,
         adjust = TRUE, ridge = 0.05, tol = 1e-4, maxit = 100)

\method{print}{cs_model}(x, digits = 3, ...)

\method{logLik}{cs_model}(object, ...)

\method{coef}{cs_model}(object, ...)
}
\arguments{
  \item{data}{A \code{\link{cs_data}} object.}
  \item{degree}{Degree of the polynomial in ability.}
  \item{booklet_effects}{Include item-by-booklet effects, so that position and context effects common to all classes do not enter the class-by-booklet component.}
  \item{quad}{Gauss-Hermite nodes per dimension.}
  \item{adjust}{Apply the Cox-Reid adjustment for the estimated item coefficients (see Details).}
  \item{ridge}{Ridge penalty on the item coefficients.}
  \item{tol}{Convergence tolerance for the penalized log-likelihood.}
  \item{maxit}{Maximum number of iterations.}
  \item{x, object}{A \code{cs_model} object.}
  \item{digits}{Digits to print.}
  \item{...}{Ignored.}
}
\details{For examinee \eqn{i} in class \eqn{c} with booklet \eqn{b} who answers item \eqn{j} incorrectly, the logit of distractor \eqn{k} is
\deqn{\eta_{ijk} = x_i'\beta_{jk} + \delta_{bjk} + u_{cjk} + v_{cbjk},}
with \eqn{u \sim N(0, \sigma_u^2)}{u ~ N(0, s_u^2)} and \eqn{v \sim N(0, \sigma_v^2)}{v ~ N(0, s_v^2)}. The first component is shared by all classmates; the second only by classmates with the same booklet. Only contrasts among distractors enter the likelihood, so an item with \eqn{D} distractors needs integrals of dimension \eqn{D-1}, nested over booklets within class. All parameters are estimated jointly by scoring steps based on the outer product of cell scores.

A test has many item coefficients, and plain maximum likelihood then underestimates the variances, which makes the test of the booklet component conservative. With \code{adjust = TRUE} the profile likelihood is penalized by \eqn{-\frac{1}{2}\log|I_j|}{-0.5 log|I_j|} summed over items (Cox and Reid, 1987), the analogue of restricted maximum likelihood. The information \eqn{I_j} is a working information for population-averaged coefficients, because these, unlike the conditional ones, are close to orthogonal to the variances.

The hypothesis \eqn{\sigma_v^2 = 0}{s_v^2 = 0} is on the boundary, so its likelihood-ratio statistic is referred to a 50:50 mixture of chi-square distributions with 0 and 1 degrees of freedom. In simulations without copying this test rejected in 1 to 9 percent of samples at the 5 percent level, somewhat too often with strong position effects or small same-booklet groups. Treat p-values near the level as inconclusive and rely on \code{\link{cs_concord}} for the primary test; \code{\link{cs_power}} shows the behaviour of both on a given design. Copying does not follow a normal distribution: \eqn{\sigma_v^2}{s_v^2} is a summary of booklet-specific dependence, not a copying rate. Copying between different booklets enters \eqn{\sigma_u^2}{s_u^2}. The mean of the plausible values is used as the ability covariate. The result describes a population of classes and must not be used as evidence against an individual.}
\value{An object of class \code{cs_model}. \code{components} holds the variances, cluster-robust standard errors (missing when the estimate is on the boundary), likelihood-ratio statistics and p-values.}
\references{Cox, D. R., & Reid, N. (1987). Parameter orthogonality and approximate conditional inference. \emph{Journal of the Royal Statistical Society: Series B, 49}, 1--39.

Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum likelihood estimators and likelihood ratio tests under nonstandard conditions. \emph{Journal of the American Statistical Association, 82}, 605--610.}
\examples{
d <- with(spiraldemo, cs_data(responses, key, class, booklet, ability))
m <- cs_model(d)
m
logLik(m)
}
