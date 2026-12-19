\name{ComponentGeneblock}
\alias{ComponentGeneblock}
\title{ComponentGeneblock Identity in GA and Xega Mixture Encodings}
\description{
A ComponentGeneblock is the logical group of genotype coordinates and fixed
layout information associated with one potential mixture component. It is not
an entire individual, an island, or necessarily a contiguous vector segment.
}
\details{
GA stores all weights before its physical parameter segments. Xega stores
optional expression coordinates, weight scores, and normalized free parameters.
Both associate each potential component with a stable ComponentGeneblock index.
The two encodings are not interchangeable; use \code{expressPhenotype_GA} or
\code{expressPhenotype_Xega} with its matching input contract.

\code{NrComponentGeneblocks} counts the full encoded pool, including dormant
or pruned blocks. \code{KeptComponentGeneblockIndices[j]} identifies the original
block that produced \code{DistParams[[j]]}. The index is permuted with the
phenotype when it is sorted, but the genotype itself is never reordered.
The phenotype's active-component counts \code{MinComponents},
\code{MaxComponents} and \code{NrComponents} retain their existing names and roles.

The Xega layout also reports \code{NrRequiredComponentGeneblocks},
\code{NrOptionalComponentGeneblocks} and
\code{ParameterComponentGeneblockIndices}: the last vector maps each flattened
physical parameter to its owning ComponentGeneblock. Required blocks are the
prefix of the full encoding. The \code{IsRequiredComponentGeneblock} flag in
\code{StartConfig} and the component table is aligned with the returned phenotype,
not necessarily with full-genotype order.

In Xega's \code{Components} table, \code{PhenotypeComponentID} is the current
row number after model ordering; \code{ComponentGeneblockID} identifies the
original genotype block. Optional \code{StartConfig$ComponentGeneblockIDs}
metadata is reordered alongside bounds and the other component-aligned fields.
\code{PrunedComponentGeneblockIndices} lists offered blocks removed by the
weight threshold, not blocks that were already silent.

The previous slot-based field names and mapping aliases are replaced, not
emitted in parallel. Saved layouts/configurations and downstream code using the
old fields must be migrated to the documented names before reuse. This naming
change does not alter encoding, reflection, repair, pruning or fitness formulas.
}
\seealso{\code{\link{expressPhenotype_GA}}, \code{\link{expressPhenotype_Xega}},
\code{\link{DistParams}}, \code{\link{checkStartConfig}},
\code{\link{fitnessMixture}}}
\keyword{models}
