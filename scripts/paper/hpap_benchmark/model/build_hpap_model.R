# build_hpap_model.R
#
# AutoGating model of the HPAP lineage flow cytometry panel (Golden et al.,
# Nat Commun 2025, Supplementary Fig. 1; Zenodo 10.5281/zenodo.15001886).
#
# The hierarchy follows the authors' FlowJo gating strategy, and population
# names follow the columns of Lineage_MasterV3.csv, so that AutoGating
# frequencies can be compared with the authors' frequencies column by column.
# Gates the authors drew as polygons or ellipses are expressed as calculated
# threshold gates: CD45+, granulocytes, NK-other, Tregs, CD11c+ B cells and
# plasmablasts become quadrants, monocytes are gated on CD14 alone, and the
# time gate is omitted.
#
# The model is written untrained (no boundaries): define.gates() calculates
# every threshold on the training samples.
#
# Run in R from this folder:
#   source( "build_hpap_model.R" )
# Writes hpap_lineage.agmodel next to this script.

library( AutoGating )

out.dir <- if ( exists( "out.dir" ) ) out.dir else getwd()
panel   <- utils::read.csv( file.path( out.dir, "hpap_panel.csv" ),
                            stringsAsFactors = FALSE, check.names = FALSE )

pop <- function( region, label = NULL ) list( label = label, label.pos = 1L, region = region )

gates <- list()
add <- function( name, type, x = NULL, y = NULL, parent, popul, populations,
                 algorithm = "mixture", param = list(), stats = list(),
                 origin = NULL, sep.axis = NULL ) {
    for ( p in names( populations ) )
        if ( is.null( populations[[ p ]]$label ) ) populations[[ p ]]$label <- p
    g <- list( gate.name = name, gate.number = length( gates ) + 1L, gate.type = type,
               gate.marker.x = x, gate.marker.y = y, sep.axis = sep.axis,
               parent.gate = parent, parent.popul = popul,
               populations = populations, algorithm = algorithm,
               gate.param = param, stats.parent = stats, origin.gate = origin )
    gates[[ length( gates ) + 1L ]] <<- g
}

pct.cd45 <- "cd45/CD45+"


# ---- Cleanup -------------------------------------------------------------------

add( "singlets", "singlets", "FSC-A", "FSC-H", NULL, "root",
     list( `Single Cells` = pop( "inside" ) ), algorithm = "singlets" )

add( "cd45", "2dsep", "CD45", "LiveDead", "singlets", "Single Cells",
     list( `CD45+` = pop( "x+y-" ) ) )

add( "granulocytes", "2dsep", "CD16", "CD15", "cd45", "CD45+",
     list( Eosinophils = pop( "x-y+" ), Neutrophils = pop( "x+y+" ),
           PBMCs = pop( "x-y-|x+y-" ) ),
     stats = list( PBMCs = pct.cd45 ) )

add( "lineage", "2dsep", "CD3", "CD19", "granulocytes", "PBMCs",
     list( `B cells` = pop( "x-y+" ), `T cells` = pop( "x+y-" ),
           `CD3-CD19-` = pop( "x-y-" ) ),
     stats = list( `B cells` = pct.cd45, `T cells` = pct.cd45, `CD3-CD19-` = pct.cd45 ) )


# ---- CD3-CD19- -----------------------------------------------------------------

add( "monocytes", "1dsep", "CD14", "SSC-A", "lineage", "CD3-CD19-",
     list( `Non-Monocytes` = pop( "below" ), Monocytes = pop( "above" ) ),
     sep.axis = "x", stats = list( Monocytes = pct.cd45 ) )

add( "nk", "2dsep", "CD16", "CD56", "monocytes", "Non-Monocytes",
     list( `NK-other` = pop( "x+y-|x-y+|x+y+" ), `non-NK` = pop( "x-y-" ) ) )

add( "nk.scatter", "free", "FSC-A", "SSC-A", "nk", "NK-other",
     list( `NK cells` = pop( "inside" ) ), algorithm = "cells",
     stats = list( `NK cells` = pct.cd45 ) )

add( "nk.subsets", "2dsep", "CD16", "CD56", "nk.scatter", "NK cells",
     list( `CD56briCD16-` = pop( "x-y+" ), `CD56briCD16+` = pop( "x+y+" ),
           `CD56dimCD16+` = pop( "x+y-" ), `CD56dimCD16-` = pop( "x-y-" ) ) )

add( "dc", "2dsep", "HLA-DR", "CD14", "nk", "non-NK",
     list( `CD14-DR-` = pop( "x-y-" ), DCs = pop( "x+y-" ) ),
     stats = list( DCs = pct.cd45 ) )

add( "dc.subsets", "2dsep", "CD11c", "CD123", "dc", "DCs",
     list( plasmacytoid = pop( "x-y+" ), conventional = pop( "x+y-" ) ),
     param = list( algorithm.y = "tail" ) )

add( "ilc", "1dsep", "CD127", "CD38", "dc", "CD14-DR-",
     list( `Imm. Granulocytes` = pop( "below" ), ILCs = pop( "above" ) ),
     algorithm = "tail", sep.axis = "x",
     stats = list( `Imm. Granulocytes` = pct.cd45, ILCs = pct.cd45 ) )

add( "hsc", "1dsep", "CD34", "CD38", "ilc", "Imm. Granulocytes",
     list( HSCs = pop( "above" ) ), algorithm = "tail", sep.axis = "x",
     stats = list( HSCs = pct.cd45 ) )


# ---- B cells -------------------------------------------------------------------

add( "b.cxcr5", "1dsep", "CXCR5", "CD27", "lineage", "B cells",
     list( `CXCR5+` = pop( "above" ) ), sep.axis = "x" )

add( "b.cd21", "2dsep", "CD21", "CD27", "lineage", "B cells",
     list( `CD27+ CD21hi` = pop( "x+y+" ) ) )

add( "b.cd69", "2dsep", "CD69", "CD27", "lineage", "B cells",
     list( `CD27+` = pop( "x-y+|x+y+" ), `CD69+` = pop( "x+y-|x+y+" ),
           `CD27+ CD69+` = pop( "x+y+" ) ),
     param = list( algorithm.x = "tail" ) )

add( "b.plasmablasts", "2dsep", "CD27", "CD38", "lineage", "B cells",
     list( plasmablasts = pop( "x+y+" ), `non-plasmablast` = pop( "x-y-|x+y-|x-y+" ) ),
     param = list( algorithm.y = "tail" ) )

add( "b.cd11c", "2dsep", "CD11c", "CD21", "lineage", "B cells",
     list( `CD11c+` = pop( "x+y-" ) ),
     param = list( algorithm.x = "tail" ) )


# ---- T cells -------------------------------------------------------------------

add( "t.cd4cd8", "2dsep", "CD4", "CD8", "lineage", "T cells",
     list( `CD8+` = pop( "x-y+" ), `CD4+` = pop( "x+y-" ) ) )

memory.pops <- list( Tcm = pop( "x-y+" ), Tnaive = pop( "x+y+" ), Tem = pop( "x-y-" ),
                     Temra = pop( "x+y-" ), Mem = pop( "x-y+|x-y-|x+y-" ) )

# Activation gates are calculated once per lineage and copied onto every
# memory subset, as the authors copied them between subsets in FlowJo.
activation.gates <- function( lin, parent.popul ) {
    add( paste0( lin, ".cd127cd27" ), "2dsep", "CD127", "CD27", "t.cd4cd8", parent.popul,
         list( `CD127-CD27-` = pop( "x-y-" ), `CD127-CD27+` = pop( "x-y+" ),
               `CD127+CD27-` = pop( "x+y-" ), `CD127+CD27+` = pop( "x+y+" ),
               `CD27+` = pop( "x-y+|x+y+" ), `CD127+` = pop( "x+y-|x+y+" ) ) )
    add( paste0( lin, ".pd1cxcr5" ), "2dsep", "CXCR5", "PD1", "t.cd4cd8", parent.popul,
         list( `PD1+` = pop( "x-y+|x+y+" ), `CXCR5+` = pop( "x+y-|x+y+" ) ),
         algorithm = "tail" )
    add( paste0( lin, ".cd25cd69" ), "2dsep", "CD25", "CD69", "t.cd4cd8", parent.popul,
         list( `CD69+` = pop( "x-y+|x+y+" ), `CD25+` = pop( "x+y-|x+y+" ) ),
         algorithm = "tail" )
    add( paste0( lin, ".hladrcd38" ), "2dsep", "HLA-DR", "CD38", "t.cd4cd8", parent.popul,
         list( `CD38+` = pop( "x-y+|x+y+" ), `HLA-DR+` = pop( "x+y-|x+y+" ),
               `HLA-DR+ CD38+` = pop( "x+y+" ) ),
         algorithm = "tail", param = list( algorithm.y = "mixture" ) )
}

copy.activation <- function( lin, subset.gate, subset.popul ) {
    for ( a in c( "cd127cd27", "pd1cxcr5", "cd25cd69", "hladrcd38" ) )
        add( paste0( subset.gate, ".", tolower( subset.popul ), ".", a ), "replicate",
             parent = subset.gate, popul = subset.popul, populations = list(),
             algorithm = NULL, origin = paste0( lin, ".", a ) )
}

for ( lin in c( "cd8", "cd4" ) ) {
    lin.popul <- if ( lin == "cd8" ) "CD8+" else "CD4+"
    activation.gates( lin, lin.popul )

    mem.gate <- paste0( lin, ".memory" )
    add( mem.gate, "2dsep", "CD45RA", "CCR7", "t.cd4cd8", lin.popul, memory.pops,
         param = list( algorithm.x = "kde_min" ) )

    # Tn: CD127+CD27+ naive T cells; Tnaive1- are the naive-like rest.
    tn.gate <- paste0( lin, ".tn" )
    add( tn.gate, "2dsep", "CD127", "CD27", mem.gate, "Tnaive",
         list( Tnaive1 = pop( "x+y+" ), `Tnaive1-` = pop( "x-y-|x-y+|x+y-" ) ),
         algorithm = "replicate",
         param = list( replicate.x = list( gate = paste0( lin, ".cd127cd27" ) ),
                       replicate.y = list( gate = paste0( lin, ".cd127cd27" ) ) ),
         stats = list( Tnaive1 = paste0( "t.cd4cd8/", lin.popul ),
                       `Tnaive1-` = paste0( "t.cd4cd8/", lin.popul ) ) )

    for ( s in c( "Mem", "Tcm", "Tem", "Temra", "Tnaive" ) )
        copy.activation( lin, mem.gate, s )
    for ( s in c( "Tnaive1", "Tnaive1-" ) )
        copy.activation( lin, tn.gate, s )
}

add( "cd4.treg", "2dsep", "CD25", "CD127", "cd4.memory", "Mem",
     list( Tregs = pop( "x+y-" ) ) )

add( "cd4.tfh", "2dsep", "CXCR5", "PD1", "cd4.memory", "Mem",
     list( gcTfh = pop( "x+y+" ), mTfh = pop( "x+y-" ) ),
     param = list( mixture.components.y = 3L ) )


# ---- Model ---------------------------------------------------------------------

model <- new.agmodel( gates,
                      metadata = list( source = paste(
                          "Golden et al. 2025 Nat Commun 16:4621, Supplementary Fig. 1;",
                          "population names from Lineage_MasterV3.csv" ) ) )
write.agmodel( model, file.path( out.dir, "hpap_lineage.agmodel" ), panel )
message( sprintf( "%d gates, %d populations written to hpap_lineage.agmodel",
                  length( gates ), model$metadata$n_populations ) )
