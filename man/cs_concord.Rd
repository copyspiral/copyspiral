\name{cs_concord}
\alias{cs_concord}
\alias{print.cs_concord}
\alias{plot.cs_concord}
\title{Pairwise Concordance of Incorrect Options}
\description{Estimates by how much classmates agree on incorrect options beyond expectation, separately for same-booklet and different-booklet pairs.}
\usage{
cs_concord(data, degree = 2, ridge = 0.05, conf_level = 0.95)

\method{print}{cs_concord}(x, digits = 4, ...)

\method{plot}{cs_concord}(x, main = "Excess agreement among classmates", ...)
}
\arguments{
  \item{data}{A \code{\link{cs_data}} object.}
  \item{degree}{Degree of the polynomial in ability.}
  \item{ridge}{Ridge penalty for the item regressions.}
  \item{conf_level}{Confidence level.}
  \item{x}{A \code{cs_concord} object.}
  \item{digits}{Digits to print.}
  \item{main}{Plot title.}
  \item{...}{Passed to \code{plot}, otherwise ignored.}
}
\details{Expected agreement comes from item-wise multinomial logits on ability. For each kind of pair the agreement of examinees from different classes is subtracted, which removes position effects common to all classes. Standard errors are cluster-robust; the sampling error of the between-class baseline is ignored. With plausible values, estimates are combined by the rules of Rubin with the degrees of freedom of Barnard and Rubin (1999). The estimator makes no distributional assumption about the two components and complements \code{\link{cs_model}}. In simulations its false-alarm rate rose above the nominal level when strong position effects and strong class differences occurred together; compare both procedures.}
\value{An object of class \code{cs_concord}. \code{table} holds the total, shared and copying-consistent estimates with one-sided p-values; \code{kappa} rescales the last to the agreement still possible beyond chance and shared instruction.}
\references{Barnard, J., & Rubin, D. B. (1999). Small-sample degrees of freedom with multiple imputation. \emph{Biometrika, 86}, 948--955.}
\examples{
d <- with(spiraldemo, cs_data(responses, key, class, booklet, ability))
cc <- cs_concord(d)
cc
plot(cc)
}
