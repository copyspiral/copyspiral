# copyspiral

Classmates often choose the same wrong options. They may have copied, or they may
have been taught together. `copyspiral` separates the two when test booklets are
spiraled within classes:

- classmates with **different** booklets agree beyond chance because of shared instruction;
- classmates with the **same** booklet agree because of shared instruction *and* copying.

## Installation

```r
# from the source file
install.packages("copyspiral_0.1.0.tar.gz", repos = NULL, type = "source")
# from GitHub
remotes::install_github("copyspiral/copyspiral")
```

The package contains C code, so Windows users need Rtools.

## Example

```r
library(copyspiral)
d <- with(spiraldemo, cs_data(responses, key, class, booklet, ability))
cs_design(d)            # can this design separate the components?
m <- cs_model(d); m     # two-component distractor model, boundary LR test
cs_concord(d)           # cluster-robust pairwise version, plausible values allowed
cs_power(m, copy_prev = c(0, .05, .10), copy_share = .20)
```

## Which test?

Use `cs_concord()` as the primary test and `cs_model()` for the size of the two components.
Rejection rates at the 5% level (see `inst/results`):

| Setting | Concordance | Model |
|---|---|---|
| No copying, eight simulated settings | .025 to .130 | .010 to .090 |
| No copying, PIRLS 2011 booklet design | .040 | .088 |
| 5% of students copy 20% of items, 100 classes | .40 | .48 |
| 10% of students copy 20% of items, 100 classes | .85 | .87 |

The value .130 occurred when strong position effects and strong class differences were combined.

## Limits

- Booklets must be spiraled within classes and share items; `cs_design()` checks this.
- Results describe a population of classes. They are not evidence against a student.
- The booklet component is *consistent with* copying. Other causes that act only on
  classmates with the same booklet would also enter it. Copying across booklets is
  attributed to shared instruction.

Reproduction scripts are in `inst/scripts`. The PIRLS 2011 file is not redistributed.
