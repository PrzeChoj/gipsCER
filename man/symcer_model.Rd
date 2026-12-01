\name{symcer_model}
\alias{symcer_model}
\title{Prepare an ordered symmetric CER model}
\usage{
symcer_model(vertex_colors, edge_colors)
}
\arguments{
  \item{vertex_colors}{A numeric vector of positive integer vertex-color labels.
  Labels start at 1, use consecutive integers, and occur in nondecreasing order.
  Each entry corresponds to one vertex.}
  \item{edge_colors}{A symmetric numeric matrix of nonnegative integer labels,
  with one row and column per vertex and zeros on its diagonal. Zero off the
  diagonal means no edge. Each positive label denotes one edge color across
  the whole graph. Vertex and edge colors have separate labels.}
}
\description{
Precomputes the model-specific quantities needed by
\code{\link{normalizer_ratio}}. The order of the vertex-color classes must be
a color perfect elimination ordering satisfying (M1) and (M2) in
Chojecki et al. (2026).
}
\details{
Supply the graph in a known valid order. The constructor checks the input
representation and assumes the supplied order certifies symmetric CER.
Use \code{\link{check_symcer}} to find a valid ordering for an arbitrary
colored graph.
Vertex positions determine the row and column order to use for the data and
prior scale matrices in subsequent calls.

For blocks with internal edges, the constructor uses random linear
combinations of the intersection matrices to recover their joint eigenspaces
(Algorithm 2). A direct simultaneous decomposition is used if the random
combinations have numerically unresolved eigenvalues. Set the R seed before
construction to reproduce the random draws. Different valid bases yield the
same normalizing-constant ratio up to numerical precision.
}
\value{
An object of class \code{"symcer_model"} that can be reused with different
data sets and prior hyperparameters.
}
\references{
Chojecki, A., Graczyk, P., Ishi, H. and Kołodziejek, B. (2026).
A new class of colored Gaussian graphical models with explicit normalizing
constants. \doi{10.48550/arXiv.2601.16945}.
}
\examples{
# A three-vertex path. The two leaves share a vertex color.
edges <- rbind(c(0, 0, 1), c(0, 0, 1), c(1, 1, 0))
model <- symcer_model(c(1, 1, 2), edges)
}
