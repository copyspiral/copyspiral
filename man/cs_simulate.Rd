\name{cs_simulate}
\alias{cs_simulate}
\title{Simulate a Spiraled Multiple-Choice Test}
\description{Generates responses with class-level shared misconceptions, position effects and copying.}
\usage{
cs_simulate(n_class = 100, class_size = 30, n_blocks = 6, items_per_block = 8,
            n_options = 4, sd_shared = 0.35, sd_position = 0, copy_prev = 0,
            copy_share = 0, ability_error = 0.4, sd_class = 0.4,
            shared_dist = c("normal", "sparse"))
}
\arguments{
  \item{n_class, class_size}{Number of classes and examinees per class.}
  \item{n_blocks, items_per_block}{Item blocks and items per block. There are as many booklets as blocks; each booklet holds two adjacent blocks and each block appears in both positions.}
  \item{n_options}{Options per item.}
  \item{sd_shared}{Standard deviation of class-specific distractor shifts.}
  \item{sd_position}{Standard deviation of distractor shifts in the second position, common to all classes.}
  \item{copy_prev, copy_share}{Proportion of copiers and proportion of items copied.}
  \item{ability_error}{Standard deviation of error in the returned ability.}
  \item{sd_class}{Between-class standard deviation of ability (total 1).}
  \item{shared_dist}{Normal shifts, or strong shifts toward one distractor in 15 percent of classes with the same average variance.}
}
\value{A list with \code{responses}, \code{key}, \code{class}, \code{booklet}, \code{ability}, the true \code{theta} and the \code{source} of each copier.}
\examples{
set.seed(1)
s <- cs_simulate(n_class = 20, copy_prev = 0.1, copy_share = 0.3)
table(is.na(s$source))
}
