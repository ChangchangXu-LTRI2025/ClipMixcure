\name{mixcure.clip.pdf}
\alias{mixcure.clip.pdf}
\title{
Profile cumulative probability for mixture cure models
}
\description{
Evaluates the signed likelihood-ratio cumulative distribution at a fixed
coefficient value. The CLIP procedure averages these cumulative probabilities
over the completed datasets.
}
\usage{
mixcure.clip.pdf(formula, data, pl, iterlim = 200, pos, b, beta = NULL,
  loglik = NULL, cure_only = NULL, latency_only = NULL)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{formula}{
A shared right-censored \code{Surv()} formula.
}
  \item{data}{
  a data object in the form of dataframe.
  }
  \item{pos}{Coefficient position. When the unrestricted fit is estimated
  automatically or component assignments are supplied, a retained coefficient
  name such as \code{"cure.age10"} can also be used.}
  \item{b}{Fixed value at which to evaluate the profile.}
  \item{beta}{Estimated coefficients and Weibull shape from the corresponding
  unrestricted fit, in incidence, latency and shape order. If supplied without
  \code{loglik}, these are used as starting values for the unrestricted fit.}
  \item{loglik}{Maximized log likelihood from that fit. The unrestricted model
  is estimated automatically if \code{beta} or \code{loglik} is omitted.}
  \item{pl}{
  if TRUE, uses FT-PL; otherwise uses the usual likelihood for the model.
  }
  \item{iterlim}{
  specifies the number of maximum iterations for model parameter optimization. DEFAULT set to 200.
  }
  \item{cure_only, latency_only}{Formula terms to include only in the cure
  component or the latency component, respectively. Use the same assignments
  as in the fit that produced \code{beta} and \code{loglik}.}
}
\details{
%%  ~~ If necessary, more details than the description above ~~
}
\value{
A list containing the evaluation point \code{beta}, the likelihood-ratio
statistic \code{chisq}, and the cumulative probability \code{pdf}.
}
\references{
%% ~put references to the literature/web site here ~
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
simdata <- transform(Simdata_6var_miss, age10 = (AGE - 55) / 10)
simdata$AGE <- NULL

# Use two imputations and two iterations to illustrate the workflow.
method <- mice::make.method(simdata)
method[c("Subtype_1", "Subtype_2", "Subtype_3")] <- "cart"
imp <- mice::mice(simdata, method = method, m = 2, maxit = 2,
                  seed = 24415, printFlag = FALSE)

form <- survival::Surv(Time, CENS == 1) ~
  Subtype_1 + Subtype_2 + Subtype_3 +
  Clinical_factor_1 + Clinical_factor_2 + age10
completed <- mice::complete(imp, action = 1L)
mixcure.clip.pdf(form, completed, pl = FALSE, pos = "cure.Subtype_11", b = 0)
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
