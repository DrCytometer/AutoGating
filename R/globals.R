# globals.R
#
# Package-level declarations.
#
# Names used as unbound symbols in ggplot2 aesthetics are declared so that
# R CMD check does not report "no visible binding for global variable".  No
# runtime state is stored here; pipeline state flows through the 'ap'
# parameter object and function arguments.

utils::globalVariables( c(
    # statistics figures
    "group", "logFC", "neglog10p", "significance", "display", "comparison",
    "value", "group.position", "star",
    "x", "position",
    # trend figures
    "slope", "shape", "pattern", "feature", "panel", "low", "high", "part", "width",
    # coherence figures
    "y", "xend", "yend", "differs", "lineage", "turn", "side",
    # sample analysis figures
    "PC1", "PC2", "label.x", "label.y", "label", "false.positive", "true.positive", "model", "direction", "n.features", "AUC",
    "actual", "predicted", "how", "selection",
    # enrichment figures
    "immune_state", "NES", "leading.share", "ringed", "signed", "colour",
    # marker combinations
    "n.positive",
    # discovered groups of cells
    "marker", "cut", "text"
) )

# Null default: a unless it is NULL, else b (the same as base R 4.4.0 and
# later, defined here for earlier versions of R).
`%||%` <- function( a, b ) if ( is.null( a ) ) b else a
