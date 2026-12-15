\name{dantzig.selector}
\alias{dantzig.selector}

\title{
Dantzig selector
}

\description{
Function used to select the solution path for a given lambda
}

\usage{
dantzig.selector(object, lambda)
}

\arguments{
  \item{object}{
An object with S3 class \code{"dantzig"} returned by \code{\link{dantzig}}.
}
  \item{lambda}{
\code{lambda} is the lambda solution value the user wishes to estimate a regression coefficient vector with.
}
}

\details{
Finds the estimated regression coefficient vector associated with a given \code{lambda}
}

\value{
Numeric regression coefficient vector for the given \code{lambda}.
}

\author{
Di Qi, Haotian Pang \cr
Maintainer: Di Qi <dqi@princeton.edu>
}

\seealso{
\code{\link{dantzig}}
}

\examples{
# generate data
sim_obj <- dantzig.generator(n = 200, d = 100, sparsity = 0.1)

# regression coefficient estimation
dantzig_obj <- dantzig(sim_obj$X0, sim_obj$y, lambda = 0.1, nlambda = 100)

# estimated regression coefficient vector
beta_hat <- dantzig.selector(dantzig_obj, 15)
}
