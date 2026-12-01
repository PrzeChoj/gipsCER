\name{enumerate_symcer_colorings}
\alias{enumerate_symcer_colorings}
\alias{enumerate_symcer_models}
\title{Enumerate and score symmetric CER models}
\usage{
enumerate_symcer_colorings(adjacency, S, n, delta, D)

enumerate_symcer_models(S, n, delta, D)
}
\arguments{
  \item{adjacency}{A symmetric logical or binary numeric adjacency matrix
  with a zero diagonal, in the same vertex order as \code{S} and \code{D}.}
  \item{S}{A symmetric positive semidefinite matrix equal to
  \code{crossprod(Z) / n} for observations with known mean zero.}
  \item{n}{The positive integer number of observations.}
  \item{delta}{A positive prior shape parameter.}
  \item{D}{A symmetric positive definite prior scale matrix.}
}
\description{
\code{enumerate_symcer_colorings} evaluates all symmetric CER colorings of
one graph. \code{enumerate_symcer_models} evaluates the same family over all
simple undirected graphs on the \code{nrow(S)} labelled vertices, including
the empty and complete graphs.
}
\details{
Colorings are partitions of vertices and of present edges. Changing only
the names of colors or the valid elimination order gives the same row.
Vertices retain their identities as variables in the data. Two models
related by a relabelling of vertices may therefore occur as separate rows.

The search is intended for small graphs. For a graph with \eqn{p} vertices
and \eqn{m} edges, there are \eqn{B_p B_m} candidate colorings before the
symmetry and elimination conditions are applied, where \eqn{B_j} is a Bell
number. Across all graphs, there are 13,155 candidates for four vertices
and 35,285,640 for five.
}
\value{
A data frame with one row per symmetric CER model, or zero rows if no such
coloring exists. Its columns are:
\describe{
  \item{\code{vertex_colors}, \code{edge_colors}}{List columns containing
  the vertex color vector and edge color matrix in the original vertex order.
  Positive entries of the matrix specify the underlying graph.}
  \item{\code{vertex_order}}{A list column containing one valid vertex
  permutation per model. The same permutation is applied to both data
  matrices when scoring.}
  \item{\code{ratio}, \code{log_ratio}}{The value and natural logarithm of
  the ratio returned by \code{\link{normalizer_ratio}}. Use the logarithm
  for comparison if exponentiation overflows or underflows.}
  \item{\code{status}}{\code{"ok"} if the ratio is defined. A model with an
  improper prior has status \code{"improper_prior"} and \code{NA} in both
  numeric columns.}
}
}
\seealso{\code{\link{check_symcer}}, \code{\link{normalizer_ratio}}}
\examples{
Z <- rbind(c(1, 2, 0), c(0, 1, -1))
S <- crossprod(Z) / nrow(Z)
path <- rbind(c(0, 1, 0), c(1, 0, 1), c(0, 1, 0))
fixed <- enumerate_symcer_colorings(path, S, nrow(Z), 3, diag(3))
nrow(fixed)  # 3

all_models <- enumerate_symcer_models(S, nrow(Z), 3, diag(3))
nrow(all_models)  # 37
best <- which.max(all_models$log_ratio)
all_models$edge_colors[[best]]
}
