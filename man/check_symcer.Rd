\name{check_symcer}
\alias{check_symcer}
\title{Check whether a colored graph is symmetric CER}
\usage{
check_symcer(vertex_colors, edge_colors)
}
\arguments{
  \item{vertex_colors}{A positive integer-valued color label for each vertex.
  Vertices can be supplied in any order. Members of the same class may
  be separated, and labels need not be consecutive.}
  \item{edge_colors}{A symmetric, nonnegative integer-valued matrix, in
  the same vertex order, with zeros on its diagonal. Zero off the diagonal
  means no edge. Each positive label denotes one edge color throughout the
  graph. Vertex and edge colors are labelled independently.}
}
\description{
Determines whether an ordering of the vertex-color classes is simultaneously
a color perfect elimination ordering and satisfies the two path-count
conditions (M1) and (M2) of Definition 3.7 in Chojecki et al. (2026).
}
\value{
A list with \code{is_symcer}, a single logical value, and \code{vertex_order},
a permutation of the original vertex positions if the coloring is symmetric
CER, or \code{NULL} otherwise. Invalid input raises an error.
}
\details{
When several orderings are valid, one is returned. To prepare a model for
\code{\link{normalizer_ratio}}, permute the vertices and renumber the vertex
classes in order of appearance, as illustrated below. Apply the same
permutation to the rows and columns of \code{S} and \code{D}.
}
\seealso{\code{\link{symcer_model}}, \code{\link{enumerate_symcer_colorings}}}
\examples{
# The two leaves of the path share a color, and the middle vertex comes first.
v <- c(20, 7, 7)
E <- rbind(c(0, 1, 1), c(1, 0, 0), c(1, 0, 0))
checked <- check_symcer(v, E)
checked$is_symcer
o <- checked$vertex_order
model <- symcer_model(match(v[o], unique(v[o])), E[o, o, drop = FALSE])
}
