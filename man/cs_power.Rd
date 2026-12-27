\name{cs_power}
\alias{cs_power}
\alias{print.cs_power}
\title{Power on an Observed Booklet Design}
\description{Simulates data from a fitted model on the observed classes, booklets and missing-data pattern, injects copying, and reports rejection rates.}
\usage{
cs_power(model, copy_prev = c(0, 0.05, 0.1), copy_share = 0.2, reps = 200,
         alpha = 0.05, sd_shared = NULL, ability_error = 0,
         test = c("concord", "model"))

\method{print}{cs_power}(x, digits = 3, ...)
}
\arguments{
  \item{model}{A \code{\link{cs_model}} object.}
  \item{copy_prev}{Proportions of examinees who copy.}
  \item{copy_share}{Proportions of items copied by a copier.}
  \item{reps}{Replications per condition.}
  \item{alpha}{Significance level.}
  \item{sd_shared}{Standard deviation of the class component; the estimate if \code{NULL}.}
  \item{ability_error}{Standard deviation of error added to ability before analysis.}
  \item{test}{Concordance or likelihood-ratio test.}
  \item{x}{A \code{cs_power} object.}
  \item{digits}{Digits to print.}
  \item{...}{Ignored.}
}
\details{A copier takes one random same-booklet classmate as source and reproduces a random subset of that classmate's responses, correct or not. Copiers without such a classmate do not copy. Real data can vary more than the simulated data, so the result is best read as an upper guide. Use \code{\link[base]{set.seed}} for reproducibility.}
\value{A data frame with the mean estimate, its standard deviation, the rejection rate and its Monte Carlo standard error.}
\examples{
d <- with(spiraldemo, cs_data(responses, key, class, booklet, ability))
\donttest{
m <- cs_model(d)
set.seed(1)
cs_power(m, copy_prev = c(0, 0.1), reps = 20)
}
}
