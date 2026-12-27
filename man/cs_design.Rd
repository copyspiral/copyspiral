\name{cs_design}
\alias{cs_design}
\alias{print.cs_design}
\title{Check Whether a Booklet Design Separates the Components}
\description{Counts the within-class pairs of jointly incorrect responses that identify shared instruction (different booklets) and copying (same booklet).}
\usage{
cs_design(data)

\method{print}{cs_design}(x, ...)
}
\arguments{
  \item{data}{A \code{\link{cs_data}} object.}
  \item{x}{A \code{cs_design} object.}
  \item{...}{Ignored.}
}
\details{Both kinds of pairs must be present. A single-form test, or booklets assigned to intact classes, does not separate the components.}
\value{A list with counts per class, totals, booklets per item, the effective number of classes (Kish) for the same-booklet information, and the flag \code{identified}.}
\examples{
d <- with(spiraldemo, cs_data(responses, key, class, booklet, ability))
cs_design(d)
}
