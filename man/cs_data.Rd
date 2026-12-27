\name{cs_data}
\alias{cs_data}
\alias{print.cs_data}
\title{Prepare Responses from a Spiraled Test}
\description{Codes incorrect options, checks identifiers and keeps items that link booklets.}
\usage{
cs_data(responses, key, class, booklet, ability = NULL, cluster = class,
        min_count = 5, linked_only = TRUE)

\method{print}{cs_data}(x, ...)
}
\arguments{
  \item{responses}{Matrix or data frame of selected options, examinees in rows. Items that were not administered, omitted or not reached are \code{NA}.}
  \item{key}{Correct option of each item.}
  \item{class}{Class of each examinee; the unit within which instruction is shared and copying is possible. Labels must be unique across schools.}
  \item{booklet}{Booklet taken by each examinee.}
  \item{ability}{Numeric vector, or matrix whose columns are plausible values. If \code{NULL}, the logit number-correct score standardized within booklet is used, which assumes that booklets were assigned at random.}
  \item{cluster}{Cluster for robust standard errors, for example the school.}
  \item{min_count}{Distractors chosen fewer times than this are treated as missing.}
  \item{linked_only}{Keep only items administered in at least two booklets.}
  \item{x}{A \code{cs_data} object.}
  \item{...}{Ignored.}
}
\details{Ability is standardized over all supplied values. Items in a single booklet carry no information about shared instruction that is free of copying and are dropped by default.}
\value{An object of class \code{cs_data}. Element \code{dropped} lists the excluded items and why.}
\examples{
d <- with(spiraldemo, cs_data(responses, key, class, booklet, ability))
d
}
