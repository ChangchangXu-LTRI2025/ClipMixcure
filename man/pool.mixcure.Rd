\name{pool.mixcure}
\alias{pool.mixcure}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
Combine estimates by pooling via Rubin's Rule
}
\description{
The pool.mixcure() function combines the estimates from m repeated complete data analyses. The typical sequence of steps to perform a multiple imputation analysis is:
}
\usage{
pool.mixcure(object)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{object}{
An object of class mira (produced by with.mids() or as.mira()), or a list with model fits.
}
}
\details{
The pool.mixcure() function averages the estimates of the complete data model, computes the total variance over the repeated analyses by Rubin's rules (Rubin, 1987, p. 76), and computes the following diagnostic statistics per estimate:

1. Relative increase in variance due to nonresponse r;

2. Residual degrees of freedom for hypothesis testing df;

3. Proportion of total variance due to missingness lambda;

4. Fraction of missing information fmi.

The details please refer to pool() under 'mice' package.

For component-specific fits, pooling matches coefficients by their retained
component names across completed datasets.
}
\value{
An object of class mipo, which stands for 'multiple imputation pooled outcome'.
}
\references{
Rubin, D.B. (1987). Multiple Imputation for Nonresponse in Surveys. New York: John Wiley and Sons.
Xu C, Briollais L, Andrulis I, Bull S. Accommodating the Analysis Model in Multiple Imputation for the Weibull Mixture Cure Model: Performance under Penalized Likelihood. 2025.  arXiv:2507.16690
}
\author{
Changchang Xu
}
\note{
%%  ~~further notes~~
}

%% ~Make other sections like Warning with \section{Warning }{....} ~

\seealso{
%% ~~objects to See Also as \code{\link{help}}, ~~~
}
\examples{
data(Simdata_6var_miss, package = "ClipMixcure")

# Impute Subtype_1 for a model with one subtype indicator.
simdata <- Simdata_6var_miss[c("Time", "CENS", "Subtype_1", "Clinical_factor_2")]
imp <- mice::mice(simdata, m = 3, maxit = 5, seed = 24415, printFlag = FALSE)

fit_ml <- with(
  imp,
  mixcure.penal.mi(survival::Surv(Time, CENS == 1) ~ Subtype_1 + Clinical_factor_2,
                  pl = FALSE, latency_only = "Clinical_factor_2")
)
fit_ple <- with(
  imp,
  mixcure.penal.mi(survival::Surv(Time, CENS == 1) ~ Subtype_1 + Clinical_factor_2,
                  pl = TRUE, latency_only = "Clinical_factor_2")
)

# Pool the estimates from the completed data sets using Rubin's rules.
as.data.frame(pool.mixcure(fit_ml))
as.data.frame(pool.mixcure(fit_ple))
}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory (show via RShowDoc("KEYWORDS")):
% \keyword{ ~kwd1 }
% \keyword{ ~kwd2 }
% Use only one keyword per line.
% For non-standard keywords, use \concept instead of \keyword:
% \concept{ ~cpt1 }
% \concept{ ~cpt2 }
% Use only one concept per line.

