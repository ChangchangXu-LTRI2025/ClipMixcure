\name{mixcure.penal.mi}
\alias{mixcure.penal.mi}
\title{
Parameter estimation of mixture cure model for multiply imputed data
}
\description{
Parameter estimation of MC model for mids object, via a nonlinear minimization function ('nlm'), which utilizes a newton-type algorithm for optimization of all parameters. Optimization is based on either the usual likelihood or the Firth-type penalized likelihood (FT-PL).
}
\usage{
mixcure.penal.mi(formula, data, init, pl, iterlim = 200,
  cure_only = NULL, latency_only = NULL)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{formula}{A shared right-censored \code{Surv()} formula.}
  \item{data}{A completed data frame. It can be omitted inside \code{with(mids, ...)}.}
  \item{init}{Initial values for the incidence coefficients, latency coefficients,
  and Weibull shape, in that order. Component-specific fits accept either the
  full shared-model vector or the vector of retained parameters, and use
  defaults when omitted.}
  \item{pl}{Use the Firth-type penalized likelihood if \code{TRUE}.}
  \item{iterlim}{Maximum number of iterations per optimization.}
  \item{cure_only, latency_only}{Character vectors of formula terms to retain
  only in the log odds of cure or only in the log hazard among susceptible
  individuals, respectively. Other terms occur in both components. A factor or
  interaction term selects all its design-matrix columns.}
}
\details{
For component-specific fits, each likelihood-ratio test sets one retained
regression coefficient to zero and refits the other parameters. The penalty,
when requested, uses the information matrix of the specified model in both
fits.
}
\value{
A \code{mixcure} object with coefficients, covariance, Wald bounds, and
full and reduced log likelihoods. Component-specific fits include the named
coefficient tests in \code{lrt} and retain the model for CLIP pooling.
}
\references{
Xu C, Bull SB. Penalized maximum likelihood inference under the mixture cure model in sparse data. Statistics in Medicine 2023; 42: 2134–2161.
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

data(ANNbcBMdat5_miss)
library(mice)

  imp20 <- mice(ANNbcBMdat5_miss, m=20, maxit = 20, seed = 24415, print=FALSE) #20 times imputation
  data20 <- complete(imp20, action = "long", include = TRUE)
  #note labER 0-positive
  data20$TN<-factor(with(data20,
                         ifelse((Her2=="1" & ER == 2 & PR == 2),"2","1")))
  data20$LuminalA<-factor(with(data20,
                               ifelse((Her2=="1" & (ER == 1 | PR == 1) & KI67 == 1),"2","1")))
  data20$LuminalB<-factor(with(data20,
                               ifelse((Her2=="1" & (ER == 1 | PR == 1) & KI67 == 2),"2","1")))
  imp20sub <- as.mids(data20)

 # CLIP inference for maximum likelihood estimation

 mixcure.all20<- with(data=imp20sub, mixcure.penal.mi(Surv(Time,CENS==1)~ Her2 + LuminalA + TN + MENS0 + TUMCT, init=c(2, rep(0.1,5),-10,rep(0.1,5),1), pl=F))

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

