# gating_plan.R
#
# The gating plan of AutoGating for this panel, from marker names only.  The panel has no
# CD8 marker, so CD4 T cells are named by CD4+ and CD8 T cells by CD4-, as in the drawn
# gates; the plan is therefore written here and not made by plan.populations().

gating.plan <- function() {
    row <- function( path, markers, type )
        data.frame( path = path, population = sub( "^.* > ", "", path ), gate_markers = markers, cell_type = type, note = "" )
    viable <- "Cells > Single cells > Viable cells"
    t.cell <- paste0( viable, " > T cell" )
    memory <- function( parent, name, types ) rbind(
        row( paste0( parent, " > Naive ", name ),  "CD44-;CD62L+", types[ 1L ] ),
        row( paste0( parent, " > Memory ", name ), "CD44+;CD62L+", types[ 2L ] ),
        row( paste0( parent, " > Act ", name ),    "CD44+;CD62L-", types[ 3L ] ) )
    rbind(
        row( "Cells", "scatter:cells", "Cells" ),
        row( "Cells > Single cells", "scatter:singlets", "Single cells" ),
        row( viable, "Viability-", "Viable cells" ),
        row( t.cell, "CD3+", "T cell" ),
        row( paste0( viable, " > NK" ), "CD3-;NK1.1+", "NK" ),
        row( paste0( t.cell, " > CD4" ), "CD4+", "CD4" ),
        row( paste0( t.cell, " > CD8" ), "CD4-", "CD8" ),
        row( paste0( t.cell, " > CD4 > CD4 Treg" ), "FoxP3+", "CD4 Treg" ),
        row( paste0( t.cell, " > CD4 > CD4 Tconv" ), "not CD4 Treg", "CD4 Tconv" ),
        memory( paste0( t.cell, " > CD4 > CD4 Tconv" ), "CD4", c( "Na\u00efve CD4 Tconv", "Memory CD4 Tconv", "Act CD4 Tconv" ) ),
        memory( paste0( t.cell, " > CD8" ), "CD8", c( "Na\u00efve CD8", "Memory CD8", "Act CD8" ) ) )
}
