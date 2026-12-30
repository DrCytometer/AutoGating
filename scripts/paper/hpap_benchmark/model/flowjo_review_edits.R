# flowjo_review_edits.R
#
# Review edits to the HPAP gates converted from the FlowJo workspace, applied
# in convert_flowjo_model.R after convert.imported.gates() and before
# training, as a user reviewing the converted gates would make them.  Gates
# the converter already places as wanted are left as converted.
#
# Scatter and lineage gates:
#   CD15+ granulocytes & PBMC   not-debris curve on SSC-A x CD15 with PBMC
#                               as the corner population (debris.majority):
#                               CD15+ granulocytes above the curve, PBMC
#                               below it; curve moved out from the corner by
#                               threshold factor 1.25
#   CD3                         new gate on PBMC: CD3 by mixture (CD3-, CD3+)
#   B cells & CD3-CD19-         CD19 on CD3- by mixture (B cells above)
#   T cells                     CD19 on CD3+ by tail (T cells below)
#                               B cells, CD3-CD19- and T cells are reported
#                               as fractions of PBMC
#   CD4+ & CD8+                 sloped boundaries on both axes
#   CD11c+ B cells              CD11c threshold x 1.5; CD21 calculated by
#                               mixture on CD45+
#   CD27+CD21hi                 CD21 calculated by mixture on CD45+
#   non-plasmablasts & Plasmablasts
#                               CD38 by a 4-component mixture, cut below the
#                               highest component
#   Monocytes                   CD14 on CD3-CD19- (tail): Monocytes above,
#                               Non-Monocytes below; the scatter gates
#                               Monocytes-other and Non-Monocytes are dropped
#                               and the children of Non-Monocytes follow the
#                               CD14- population
#   NK cells                    scatter gate dropped: NK cells are NK-other,
#                               and the NK subsets follow it
#   CD14-DR- & DCs              CD14 threshold of the Monocytes gate
#   NK-other & non-NK           CD16 by mixture
#   CD56briCD16+ & CD56briCD16- & CD56dimCD16+
#                               CD16 by mixture; CD56 by a 3-component
#                               mixture, straight, cut between the upper two
#                               components (bright above)
#   conventional & plasmacytoid CD11c by mixture
#
# T cells, separately for CD4+ and CD8+:
#   Memory-Exp & Tcm & Tem & Temra & Tnaive
#                               CD45RA and CCR7 by mixture on all CD4+ (or
#                               CD8+) T cells: their naive and central memory
#                               cells are the larger population, so a tail
#                               threshold can take the positive peak as the
#                               negative one
#   CD25, CD69, CXCR5, PD1      tail, calculated once on all CD4+ (or CD8+)
#                               T cells and used in every subset
#   HLA-DR, CD38                mixture, calculated once on live CD45+ cells
#                               and used in every subset
#   CD127, CD27                 mixture, straight, calculated once on all
#                               CD4+ (or CD8+) T cells (CD127/CD27 gates and
#                               Tnaive1)
#   Tregs                       CD25 as above; CD127 by mixture on all CD4+,
#                               sloped against CD25
#   CXCR5+ & gcTfh & mTfh       CXCR5 as above; PD1 as converted
#                               (3-component mixture, upper cut)
#   CD127/CD27 gates under Tnaive1 and Tnaive1-
#                               dropped: Tnaive1 is CD127+CD27+ and Tnaive1-
#                               the rest, on the same thresholds, so their
#                               populations are populations of Tnaive1 or of
#                               the Tnaive CD127/CD27 gate, or empty
#
# key.map gives the population keys of the dropped gates and the keys they
# now correspond to, for the population map (Monocytes-other has none).
# Monocytes-other, Non-Monocytes and NK cells are scatter polygons in the
# workspace; a straight scatter threshold cannot follow their sloped edges,
# and the marker gates around them separate these populations.

#' Review edits to the converted HPAP gates
#'
#' @param gate.defs Gate definitions returned by convert.imported.gates().
#'
#' @return List with gate.definitions, log (data.frame of gate and change)
#'   and key.map (named list: old population key -> new key).
review.flowjo.gates <- function( gate.defs ) {
    gate.names <- function() vapply( gate.defs, function( g ) g$gate.name, character( 1 ) )
    log <- list()
    key.map <- list()
    note <- function( gate, change )
        log[[ length( log ) + 1L ]] <<- data.frame( gate = gate, change = change, stringsAsFactors = FALSE )
    get.gate <- function( name ) {
        i <- match( name, gate.names() )
        if ( is.na( i ) ) stop( sprintf( "Gate '%s' not found.", name ) )
        gate.defs[[ i ]]
    }
    put.gate <- function( g, change ) {
        gate.defs[[ match( g$gate.name, gate.names() ) ]] <<- g
        note( g$gate.name, change )
    }
    check.axes <- function( g, x, y ) {
        if ( !identical( g$gate.marker.x, x ) || !identical( g$gate.marker.y, y ) )
            stop( sprintf( "Gate '%s' is drawn on %s / %s, not %s / %s.", g$gate.name,
                           g$gate.marker.x, g$gate.marker.y, x, y ) )
    }
    check.pops <- function( g, pops ) {
        if ( !setequal( names( g$populations ), pops ) )
            stop( sprintf( "Gate '%s' has populations %s.", g$gate.name,
                           paste( names( g$populations ), collapse = ", " ) ) )
    }
    pbmc <- "CD15+ granulocytes & PBMC/PBMC"
    cd45 <- "CD45+/CD45+"

    # Scatter and lineage gates.
    g <- get.gate( "CD15+ granulocytes & PBMC" )
    check.axes( g, "SSC-A", "CD15" )
    check.pops( g, c( "CD15+ granulocytes", "PBMC" ) )
    g$gate.type <- "free"
    g$algorithm <- "not_debris"
    g$populations$`CD15+ granulocytes`$region <- "inside"
    g$populations$PBMC$region <- "outside"
    g$gate.param <- list( debris.majority = TRUE, threshold.factor = 1.25 )
    put.gate( g, "not-debris curve, PBMC as the corner population (debris.majority), threshold factor 1.25: granulocytes inside, PBMC outside" )

    pop <- function( label, region ) list( label = label, label.pos = if ( region == "above" ) 2L else 1L,
                                            region = region )
    b <- get.gate( "B cells & CD3-CD19-" )
    t <- get.gate( "T cells" )
    for ( d in list( b, t ) ) {
        check.axes( d, "CD3", "CD19" )
        if ( !identical( paste0( d$parent.gate, "/", d$parent.popul ), pbmc ) )
            stop( sprintf( "Gate '%s' is expected under PBMC.", d$gate.name ) )
    }
    check.pops( b, c( "B cells", "CD3-CD19-" ) )
    check.pops( t, "T cells" )
    numbers <- vapply( gate.defs, function( d ) as.numeric( d$gate.number ), numeric( 1 ) )
    cd3 <- list( gate.name = "CD3", gate.number = max( numbers ) + 1, gate.type = "1dsep",
                 gate.marker.x = "CD3", gate.marker.y = "CD19", sep.axis = "x",
                 parent.gate = b$parent.gate, parent.popul = b$parent.popul, algorithm = "mixture",
                 gate.param = list( mixture.components = 2L ),
                 populations = list( `CD3-` = pop( "CD3-", "below" ), `CD3+` = pop( "CD3+", "above" ) ),
                 stats.parent = list() )
    gate.defs <- c( gate.defs, list( cd3 ) )
    note( "CD3", "new gate on PBMC: CD3 by mixture" )
    to.pbmc <- function( d ) stats::setNames( as.list( rep( pbmc, length( d$populations ) ) ), names( d$populations ) )
    b$gate.type <- "1dsep"; b$gate.marker.x <- "CD19"; b$gate.marker.y <- "CD3"; b$sep.axis <- "y"
    b$parent.gate <- "CD3"; b$parent.popul <- "CD3-"; b$algorithm <- "mixture"
    b$populations$`B cells`$region <- "above"; b$populations$`B cells`$label.pos <- 2L
    b$populations$`CD3-CD19-`$region <- "below"; b$populations$`CD3-CD19-`$label.pos <- 1L
    b$gate.param <- list( mixture.components = 2L )
    b$stats.parent <- to.pbmc( b )
    put.gate( b, "CD19 on CD3- by mixture; fractions of PBMC" )
    t$gate.type <- "1dsep"; t$gate.marker.x <- "CD19"; t$gate.marker.y <- "CD3"; t$sep.axis <- "y"
    t$parent.gate <- "CD3"; t$parent.popul <- "CD3+"; t$algorithm <- "tail"
    t$populations$`T cells`$region <- "below"; t$populations$`T cells`$label.pos <- 1L
    t$gate.param <- list()
    t$stats.parent <- to.pbmc( t )
    put.gate( t, "CD19 on CD3+ by tail (T cells below); fraction of PBMC" )

    g <- get.gate( "CD4+ & CD8+" )
    check.axes( g, "CD4", "CD8" )
    g$gate.param$boundary.shape.x <- "sloped"
    g$gate.param$boundary.shape.y <- "sloped"
    put.gate( g, "sloped boundaries on both axes" )

    g <- get.gate( "CD11c+ B cells" )
    check.axes( g, "CD11c", "CD21" )
    g$gate.param$threshold.factor.x <- 1.5
    g$gate.param$algorithm.y <- "replicate"
    g$gate.param$replicate.y <- list( population = cd45, algorithm = "mixture" )
    g$gate.param$mixture.components.y <- 2L
    put.gate( g, "CD11c threshold factor 1.5; CD21 calculated by mixture on CD45+" )

    g <- get.gate( "CD27+CD21hi" )
    check.axes( g, "CD21", "CD27" )
    g$gate.param$algorithm.x <- "replicate"
    g$gate.param$replicate.x <- list( population = cd45, algorithm = "mixture" )
    g$gate.param$mixture.components.x <- 2L
    put.gate( g, "CD21 calculated by mixture on CD45+" )

    g <- get.gate( "non-plasmablasts & Plasmablasts" )
    check.axes( g, "CD27", "CD38" )
    g$gate.param$algorithm.y <- "mixture"
    g$gate.param$mixture.components.y <- 4L
    g$gate.param$mixture.cut.y <- "upper"
    put.gate( g, "CD38 by 4-component mixture, cut below the highest component" )

    g <- get.gate( "Monocytes" )
    check.pops( g, "Monocytes" )
    if ( !identical( g$gate.marker.x, "CD14" ) ) stop( "Monocytes is expected to separate on CD14." )
    cd3.cd19 <- get.gate( "Monocytes-other" )
    g$parent.gate <- cd3.cd19$parent.gate
    g$parent.popul <- cd3.cd19$parent.popul
    g$populations$Monocytes$region <- "above"
    g$populations$`Non-Monocytes` <- list( label = "Non-Monocytes", label.pos = 1L, region = "below" )
    put.gate( g, "CD14 on CD3-CD19- (tail): Monocytes above, Non-Monocytes below" )
    for ( name in c( "Monocytes-other", "Non-Monocytes" ) ) {
        gate.defs[[ match( name, gate.names() ) ]] <- NULL
        note( name, "dropped (scatter gate; Monocytes and Non-Monocytes split on CD14)" )
    }
    key.map[[ "Non-Monocytes/Non-Monocytes" ]] <- "Monocytes/Non-Monocytes"
    for ( i in seq_along( gate.defs ) )
        if ( identical( gate.defs[[ i ]]$parent.gate, "Non-Monocytes" ) ) gate.defs[[ i ]]$parent.gate <- "Monocytes"

    g <- get.gate( "NK cells" )
    check.pops( g, "NK cells" )
    nk.parent <- c( g$parent.gate, g$parent.popul )
    gate.defs[[ match( "NK cells", gate.names() ) ]] <- NULL
    note( "NK cells", "dropped (scatter gate; NK cells are NK-other)" )
    key.map[[ "NK cells/NK cells" ]] <- paste( nk.parent, collapse = "/" )
    for ( i in seq_along( gate.defs ) )
        if ( identical( gate.defs[[ i ]]$parent.gate, "NK cells" ) ) {
            gate.defs[[ i ]]$parent.gate <- nk.parent[ 1L ]
            gate.defs[[ i ]]$parent.popul <- nk.parent[ 2L ]
        }

    g <- get.gate( "CD14-DR- & DCs" )
    check.axes( g, "HLA-DR", "CD14" )
    g$gate.param$algorithm.y <- "replicate"
    g$gate.param$replicate.y <- list( gate = "Monocytes" )
    put.gate( g, "CD14 threshold of the Monocytes gate" )

    g <- get.gate( "NK-other & non-NK" )
    check.axes( g, "CD16", "CD56" )
    g$gate.param$algorithm.x <- "mixture"
    g$gate.param$mixture.components.x <- 2L
    put.gate( g, "CD16 by mixture" )

    g <- get.gate( "conventional & plasmacytoid" )
    check.axes( g, "CD11c", "CD123" )
    g$gate.param$algorithm.x <- "mixture"
    g$gate.param$mixture.components.x <- 2L
    put.gate( g, "CD11c by mixture" )

    g <- get.gate( "CD56briCD16+ & CD56briCD16- & CD56dimCD16+" )
    check.axes( g, "CD16", "CD56" )
    g$gate.param$algorithm.x <- "mixture"
    g$gate.param$mixture.components.x <- 2L
    g$gate.param$algorithm.y <- "mixture"
    g$gate.param$boundary.shape.y <- NULL
    g$gate.param$mixture.components.y <- 3L
    g$gate.param$mixture.cut.y <- "upper"
    put.gate( g, "CD16 by mixture; CD56 by 3-component mixture, upper cut, straight" )

    # Naive and memory subsets.
    for ( lin in c( "CD4+", "CD8+" ) ) {
        g <- get.gate( sprintf( "Memory-Exp & Tcm & Tem & Temra & Tnaive (%s)", lin ) )
        check.axes( g, "CD45RA", "CCR7" )
        g$gate.param$algorithm.x <- "mixture"
        g$gate.param$algorithm.y <- "mixture"
        g$gate.param$mixture.components.x <- 2L
        g$gate.param$mixture.components.y <- 2L
        put.gate( g, sprintf( "CD45RA and CCR7 by mixture on %s", lin ) )
    }

    # T cells.
    lineage.of <- function( g ) {
        while ( !is.null( g$parent.gate ) && nzchar( g$parent.gate ) ) {
            if ( identical( g$parent.gate, "CD4+ & CD8+" ) ) return( g$parent.popul )
            g <- get.gate( g$parent.gate )
        }
        NULL
    }
    cd127.cd27.pops <- c( "CD27+", "CD127+", "CD127+CD27+", "CD127+CD27-", "CD127-CD27+", "CD127-CD27-" )
    dropped <- character( 0 )
    for ( name in gate.names() ) {
        g <- get.gate( name )
        lin <- lineage.of( g )
        if ( is.null( lin ) || grepl( "^Memory-Exp & Tcm & Tem & Temra & Tnaive \\(", name ) )
            next
        ref <- paste0( "CD4+ & CD8+/", lin )
        tail.src <- list( population = ref, algorithm = "tail" )
        mix.src  <- list( population = ref, algorithm = "mixture" )
        cd127.cd27 <- list( algorithm.x = "replicate", algorithm.y = "replicate",
                            replicate.x = mix.src, replicate.y = mix.src,
                            mixture.components.x = 2L, mixture.components.y = 2L )
        pops <- names( g$populations )
        if ( g$parent.popul %in% c( "Tnaive1", "Tnaive1-" ) && setequal( pops, cd127.cd27.pops ) ) {
            check.axes( g, "CD127", "CD27" )
            same <- if ( g$parent.popul == "Tnaive1" )
                c( `CD27+` = "Tnaive1", `CD127+` = "Tnaive1", `CD127+CD27+` = "Tnaive1" ) else
                c( `CD27+` = "CD127-CD27+", `CD127+` = "CD127+CD27-", `CD127-CD27+` = "CD127-CD27+",
                   `CD127+CD27-` = "CD127+CD27-", `CD127-CD27-` = "CD127-CD27-" )
            for ( p in names( same ) )
                key.map[[ paste0( name, "/", p ) ]] <- paste0( g$parent.gate, "/", same[[ p ]] )
            dropped <- c( dropped, name )
            next
        }
        if ( setequal( pops, c( "CD25+", "CD69+" ) ) ) {
            check.axes( g, "CD25", "CD69" )
            g$gate.param <- list( algorithm.x = "replicate", algorithm.y = "replicate",
                                  replicate.x = tail.src, replicate.y = tail.src )
            change <- sprintf( "CD25, CD69 by tail on %s", lin )
        } else if ( setequal( pops, c( "CD38+", "HLA-DR+", "HLA-DR+ CD38+" ) ) ) {
            check.axes( g, "HLA-DR", "CD38" )
            g$gate.param <- list( algorithm.x = "replicate", algorithm.y = "replicate",
                                  replicate.x = list( population = cd45, algorithm = "mixture" ),
                                  replicate.y = list( population = cd45, algorithm = "mixture" ),
                                  mixture.components.x = 2L, mixture.components.y = 2L )
            change <- "HLA-DR and CD38 by mixture on CD45+"
        } else if ( setequal( pops, c( "CXCR5+", "PD1+" ) ) ) {
            check.axes( g, "CXCR5", "PD1" )
            g$gate.param <- list( algorithm.x = "replicate", algorithm.y = "replicate",
                                  replicate.x = tail.src, replicate.y = tail.src )
            change <- sprintf( "CXCR5, PD1 by tail on %s", lin )
        } else if ( setequal( pops, c( "CXCR5+", "gcTfh", "mTfh" ) ) ) {
            check.axes( g, "CXCR5", "PD1" )
            g$gate.param$algorithm.x <- "replicate"
            g$gate.param$replicate.x <- tail.src
            change <- sprintf( "CXCR5 by tail on %s; PD1 as converted", lin )
        } else if ( setequal( pops, "PD1+" ) ) {
            if ( !identical( g$gate.marker.x, "PD1" ) ) stop( sprintf( "Gate '%s' is expected on PD1.", name ) )
            g$algorithm <- "replicate"
            g$gate.param <- list( replicate.x = tail.src )
            change <- sprintf( "PD1 by tail on %s", lin )
        } else if ( setequal( pops, cd127.cd27.pops ) || setequal( pops, c( cd127.cd27.pops, "Tnaive1-" ) ) ||
                    setequal( pops, "Tnaive1" ) ) {
            check.axes( g, "CD127", "CD27" )
            g$gate.param <- cd127.cd27
            change <- sprintf( "CD127, CD27 by mixture on %s", lin )
        } else if ( setequal( pops, "Tregs" ) ) {
            check.axes( g, "CD25", "CD127" )
            g$gate.param <- list( algorithm.x = "replicate", algorithm.y = "replicate",
                                  replicate.x = tail.src, replicate.y = mix.src,
                                  mixture.components.y = 2L, boundary.shape.y = "sloped" )
            change <- sprintf( "CD25 by tail, CD127 by mixture (sloped) on %s", lin )
        } else {
            stop( sprintf( "T-cell gate '%s' (%s) has no review rule.", name, paste( pops, collapse = ", " ) ) )
        }
        put.gate( g, change )
    }
    for ( name in dropped ) {
        gate.defs[[ match( name, gate.names() ) ]] <- NULL
        note( name, "dropped (populations of Tnaive1 or of the Tnaive CD127/CD27 gate)" )
    }

    list( gate.definitions = gate.defs, log = do.call( rbind, log ), key.map = key.map )
}
