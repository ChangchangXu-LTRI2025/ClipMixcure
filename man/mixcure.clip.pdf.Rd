\name{mixcure.clip.pdf}
\alias{mixcure.clip.pdf}
\title{
Probability density calculation for mixture cure model for CLIP method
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
  \item{pos}{Coefficient position. For component-specific fits, a retained
  coefficient name such as \code{"cure.age"} can also be supplied.}
  \item{b}{Fixed value at which to evaluate the profile.}
  \item{beta}{Estimated coefficients and Weibull shape from the corresponding
  unrestricted fit, in incidence, latency and shape order.}
  \item{loglik}{Maximized log likelihood from that fit. For a
  component-specific fit, the function fits the model if \code{beta} or
  \code{loglik} is omitted.}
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
##---- Should be DIRECTLY executable !! ----
##-- ==>  Define data, use random,
##--	or standard data sets, see data().

## The function is currently defined as
function (x)
{
  }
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
