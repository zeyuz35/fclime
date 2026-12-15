\name{fastclime.selector}
\alias{fastclime.selector}

\title{
A precision matrix and path selector function for fastclime
}

\description{
Select the precision matrix and solution path for a given parameter lambda
}

\usage{
fastclime.selector(object, lambda, adj = TRUE)
}

\arguments{
  \item{object}{
An object with S3 class \code{"fastclime"} returned by \code{\link{fastclime}}.
}
  \item{lambda}{
The user specified parameter lambda. The function will return the solution path corresponding to this value.
}
  \item{adj}{
Logical flag indicating whether to construct the sparse adjacency matrix \code{adj} and compute \code{sparsity}. Defaults to \code{TRUE}. Set to \code{FALSE} to skip sparse matrix construction (returning \code{adj = NULL} and \code{sparsity = NULL}).
}
}

\details{
The output from \code{\link{fastclime}} stores a list of precision matrices and a matrix of parameters. This program selects and min-magnitude symmetrizes the precision matrix for a given parameter \code{lambda}.
}

\note{
The function warns if any column did not reach the requested \code{lambda}. Decreasing \code{lambda_min} or increasing \code{max_steps} in \code{\link{fastclime}} extends the path.
}

\value{
An object with S3 class "fastclime.selector" is returned:
 \item{icov}{
The estimated precision matrix corresponding to \code{lambda}.
}
  \item{adj}{
The estimated sparse adjacency matrix corresponding to \code{lambda} (or \code{NULL} when \code{adj = FALSE}).
}
  \item{sparsity}{
The sparsity level of this estimated graph for this value of lambda (or \code{NULL} when \code{adj = FALSE}).
}

}

\author{
Haotian Pang, Han Liu and Robert Vanderbei \cr
Maintainer: Haotan Pang<hpang@princeton.edu>
}

\seealso{
\code{\link{fastclime}} and \code{\link{fastclime-package}}
}

\examples{
# generate data
L <- fastclime.generator(n = 100, d = 20)

# graph path estimation
out1 <- fastclime(L$data, lambda_min = 0.1)
out2 <- fastclime.selector(out1, lambda = 0.2)
plot(out2)
}
