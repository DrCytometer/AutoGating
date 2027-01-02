# result_report.R
#
# Report of a run as one HTML file that holds its figures and tables, so it
# can be sent on its own, opened in any browser and printed to PDF.
#
#   Samples       events, share removed and viable, flags; share of each
#                 population
#   Gates         every gate on the events pooled over all samples
#   Statistics    each test's volcano plot, significant results and figures
#   Populations   chosen populations: pooled biplots of each group and the
#                 value of every sample
#   Discovery     cells without a name, when they were explored
#   Explore       map of the samples, prediction of a group, immune age model
#   Enrichment    immune states, their coherence and network


report.sections <- c( "Samples", "Gates", "Statistics", "Populations", "Discovery", "Explore", "Enrichment" )


html.escape <- function( x ) {
    x <- gsub( "&", "&amp;", as.character( x ), fixed = TRUE )
    gsub( "\"", "&quot;", gsub( ">", "&gt;", gsub( "<", "&lt;", x, fixed = TRUE ), fixed = TRUE ), fixed = TRUE )
}


#' Figure of a report
#' @title Report Figure
#' @param draw Figure with a \code{print} method, or a function that draws.
#' @param width,height Inches.
#' @param caption Text below the figure.
#' @param resolution Dots per inch.
#' @return HTML text with the figure inside it; "" for \code{NULL}.
#' @keywords internal
report.figure <- function( draw, width = 8, height = 5, caption = NULL, resolution = 110 ) {
    if ( is.null( draw ) ) return( "" )
    file <- tempfile( fileext = ".png" )
    on.exit( unlink( file ) )
    ragg::agg_png( file, width, height, units = "in", res = resolution )
    tryCatch( if ( is.function( draw ) ) draw() else print( draw ), finally = grDevices::dev.off() )
    data <- gsub( "[\r\n]", "", jsonlite::base64_enc( readBin( file, "raw", file.size( file ) ) ) )
    sprintf( "<figure><img style=\"max-width: %.0fpx\" src=\"data:image/png;base64,%s\" alt=\"%s\">%s</figure>", 96 * width, data,
             html.escape( caption %||% "" ), if ( is.null( caption ) ) "" else sprintf( "<figcaption>%s</figcaption>", html.escape( caption ) ) )
}


#' Table of a report
#' @title Report Table
#' @param x \code{data.frame}.
#' @param max.rows Rows shown; a line says how many there are in all.
#' @return HTML text.
#' @keywords internal
report.table <- function( x, max.rows = 60L ) {
    if ( is.null( x ) || nrow( x ) == 0L ) return( "<p class=\"note\">Nothing to show.</p>" )
    number <- vapply( x, is.numeric, logical( 1 ) )
    shown <- utils::head( x, max.rows )
    cells <- lapply( shown, function( v ) if ( is.numeric( v ) ) ifelse( is.na( v ), "", vapply( signif( v, 3 ), format, "" ) ) else
        ifelse( is.na( v ), "", html.escape( if ( is.logical( v ) ) ifelse( v, "yes", "no" ) else v ) ) )
    row <- do.call( paste0, Map( function( v, n ) sprintf( "<td%s>%s</td>", if ( n ) " class=\"n\"" else "", v ), cells, number ) )
    paste0( "<div class=\"table\"><table><thead><tr>", paste0( sprintf( "<th>%s</th>", html.escape( names( x ) ) ), collapse = "" ), "</tr></thead><tbody>",
            paste0( "<tr>", row, "</tr>", collapse = "\n" ), "</tbody></table></div>",
            if ( nrow( x ) > max.rows ) sprintf( "<p class=\"note\">The first %d of %d rows; all are in the CSV files of the run.</p>", max.rows, nrow( x ) ) else "" )
}


#' Write a report of a run
#'
#' @title Write Result Report
#'
#' @description
#' One HTML file with the figures and tables of a run and of the analyses
#' made on it.  Sections without results are left out.
#'
#' @param file HTML file to write.
#' @param gating Result of \code{\link{run.autogating}}.
#' @param sample.qc Result of \code{\link{sample.qc}}, or \code{NULL}.
#' @param statistics Result of \code{\link{differential.statistics}} or
#'   \code{\link{trend.statistics}}, or \code{NULL}.
#' @param populations Keys of the populations drawn in the Populations
#'   section.
#' @param pca \code{\link{sample.pca}} drawn as a figure, or \code{NULL}.
#' @param prediction Result of \code{\link{group.prediction}}, or \code{NULL}.
#' @param age.model Result of \code{\link{immune.age.model}}, or \code{NULL}.
#' @param age.variable,age.unit Name and unit of the number it predicts.
#' @param enrichment Result of \code{\link{immune.state.enrichment}} or
#'   \code{\link{trend.enrichment}}, or \code{NULL}.
#' @param coherence Result of \code{\link{state.coherence}}, or \code{NULL}.
#' @param sections Sections included, from Samples, Gates, Statistics,
#'   Populations, Discovery, Explore and Enrichment.
#' @param title Title of the report.
#' @param dir Statistics directory of the run (default: where the run wrote
#'   it), for the events of the gate figures.
#' @param progress Function of a fraction and a text, or \code{NULL}.
#'
#' @return \code{file}, invisibly.
#'
#' @export
write.result.report <- function(
    file, gating, sample.qc = NULL, statistics = NULL, populations = character( 0 ), pca = NULL, prediction = NULL, age.model = NULL,
    age.variable = "age", age.unit = "", enrichment = NULL, coherence = NULL, sections = report.sections, title = "AutoGating report",
    dir = NULL, progress = NULL ) {

    says <- function( fraction, text ) if ( !is.null( progress ) ) progress( fraction, text )
    pt <- gating$population.table
    keys <- unique( pt$key )
    label <- stats::setNames( pt$label[ match( keys, pt$key ) ], keys )
    samples <- unique( pt$sample )
    trend <- !is.null( statistics$settings$variable )
    groups <- statistics$groups %||% stats::setNames( rep( "all samples", length( samples ) ), samples )
    levels <- statistics$group.levels %||% statistics$settings$group.levels %||% "all samples"
    head2 <- function( text ) sprintf( "<h3>%s</h3>", html.escape( text ) )
    note <- function( text ) if ( length( text ) ) paste0( sprintf( "<p class=\"note\">%s</p>", html.escape( text ) ), collapse = "" ) else ""
    body <- list()

    if ( "Samples" %in% sections ) {
        says( 0.02, "Samples" )
        share <- matrix( round( 100 * pt$fraction.of.parent[ match( outer( keys, samples, paste, sep = "\r" ), paste( pt$key, pt$sample, sep = "\r" ) ) ], 2 ),
                         length( keys ), dimnames = list( NULL, samples ) )
        qc <- if ( !is.null( sample.qc ) ) data.frame( sample = sample.qc$sample, events = sample.qc$n.events, `% removed by time QC` = 100 * sample.qc$fraction.removed,
            `% viable` = 100 * sample.qc$fraction.viable, flag = sample.qc$flag, check.names = FALSE )
        flagged <- gating$status[ !is.na( gating$status$flag ), c( "sample", "gate", "flag", "message" ), drop = FALSE ]
        body$Samples <- c( if ( !is.null( qc ) ) report.table( qc, 200L ), head2( sprintf( "Flagged gates (%d)", nrow( flagged ) ) ), if ( nrow( flagged ) ) report.table( flagged ),
                           head2( "Populations, % of parent" ), report.table( data.frame( population = unname( label ), share, check.names = FALSE ), 400L ) )
    }

    if ( "Gates" %in% sections && has.display.events( gating, dir ) ) {
        first <- pt[ !duplicated( pt$gate ), ]
        pooled <- pooled.populations( gating, first$key, samples, dir, progress = function( fraction ) says( 0.05 + 0.2 * fraction, "Pooling the events" ) )
        figures <- vapply( seq_len( nrow( first ) ), function( i ) {
            says( 0.25 + 0.2 * i / nrow( first ), sprintf( "Gate %d of %d", i, nrow( first ) ) )
            report.figure( pooled.gate.figure( gating, first$key[ i ], samples, first$gate[ i ], pooled = pooled[[ i ]] ), 4.4, 4.6, resolution = 90 )
        }, "" )
        body$Gates <- c( note( "Each gate as stored in the model, on events pooled over all samples, an equal share of each." ), "<div class=\"grid\">", figures, "</div>" )
    }

    if ( "Statistics" %in% sections && !is.null( statistics ) ) {
        says( 0.5, "Statistics" )
        kinds <- c( frequencies = "Population frequencies", counts = "Counts", markers = "Marker medians" )
        words <- list( frequencies = c( "Difference (log2 odds ratio)", "log2 odds\nratio" ), counts = c( "Difference (log2 ratio)", "log2\nratio" ),
                       markers = c( "Difference in median (display scale)", "Difference" ) )
        out <- c( if ( trend ) sprintf( "<p>Trend with %s, %d samples.</p>", html.escape( variable.label( statistics$settings ) ), length( statistics$settings$samples ) ) else
                      sprintf( "<p>%s. Samples: %s.</p>", html.escape( paste( statistics$comparisons, collapse = "; " ) ),
                               html.escape( paste( levels, table( factor( groups, levels = levels ) ), collapse = ", " ) ) ), note( statistics$notes ) )
        for ( kind in names( kinds ) ) {
            test <- statistics[[ kind ]]
            if ( is.null( test ) ) next
            tests <- if ( trend ) test$table else test
            hit <- tests[ tests$significant %in% TRUE, , drop = FALSE ]
            hit <- hit[ order( hit$P.Value ), , drop = FALSE ]
            columns <- intersect( if ( trend ) c( "label", "channel", "direction", "pattern", "slope", "slope.adj.P.Val", "P.Value", "adj.P.Val", "R2" ) else
                c( "comparison", "label", "channel", "logFC", "SE", "P.Value", "adj.P.Val.global" ), names( hit ) )
            table <- hit[ , columns, drop = FALSE ]
            named <- c( label = "population", channel = "marker", logFC = "difference", P.Value = "p", adj.P.Val.global = "FDR", adj.P.Val = "FDR (curve)",
                                 slope.adj.P.Val = "FDR (slope)", R2 = "R-squared" )[ columns ]
            names( table ) <- unname( ifelse( is.na( named ), columns, named ) )
            map <- if ( trend ) trajectory.figure( test ) else effect.map( tests, words[[ kind ]][ 2L ] )
            rows <- length( attr( map, "features" ) )
            k <- if ( trend ) 1L else length( statistics$comparisons )
            out <- c( out, head2( sprintf( "%s: %d of %d significant", kinds[[ kind ]], nrow( hit ), nrow( tests ) ) ),
                      report.figure( if ( trend ) trend.volcano.figure( test ) else volcano.figure( tests, words[[ kind ]][ 1L ] ), 8, 4.4 * max( 1, ceiling( k / 3 ) ) ),
                      if ( rows ) report.figure( map, 8, max( 2.2, 1.7 + 0.2 * rows ) ), if ( trend ) report.figure( pattern.figure( test ), 8, 4.5 ), report.table( table ) )
        }
        if ( !is.null( statistics$variance$frequencies ) )
            out <- c( out, head2( "ANOVA: what explains the variation of the population frequencies" ), report.table( variance.wide( statistics$variance$frequencies )[ , -1L ] ) )
        body$Statistics <- out
    }

    populations <- intersect( populations, keys )
    if ( "Populations" %in% sections && length( populations ) ) {
        body$Populations <- unlist( lapply( seq_along( populations ), function( i ) {
            says( 0.6 + 0.2 * i / length( populations ), sprintf( "Population %d of %d", i, length( populations ) ) )
            fig <- population.figure( gating, populations[ i ], groups, levels, statistics, dir = dir )
            composition <- if ( trend ) tryCatch( trend.composition( gating, statistics, populations[ i ] ), error = function( e ) NULL )
            c( head2( fig$title ), report.figure( fig, 4.2 * ( length( fig$biplots ) + 1 ), 4.6 ),
               if ( !is.null( composition ) ) report.figure( composition.figure( composition, statistics$settings, "Make-up of the gate" ), 8, 5 ) )
        } ) )
    }

    found <- gating$discovery
    if ( "Discovery" %in% sections && !is.null( found ) ) {
        says( 0.82, "Discovery" )
        out <- note( c( "Exploratory. Markers that divide cells without a gated subset into two clear groups, looked for in each group of samples by itself. The groups of cells are defined by their markers; they are not cell types.",
                        sprintf( "Explored: %s.", paste( found$starts, collapse = ", " ) ) ) )
        if ( NROW( found$splits ) == 0L ) out <- c( out, "<p>No marker divides these cells into two clear groups.</p>" )
        rows <- length( unique( stats::na.omit( found$groups ) ) )
        for ( start in unique( found$splits$start ) ) {
            p <- found$populations[ found$populations$start == start, , drop = FALSE ]
            markers <- unique( found$splits$marker[ found$splits$start == start ] )
            out <- c( out, head2( start ),
                      tryCatch( report.figure( discovery.split.figure( gating, start, markers, dir ), 1.5 + 2.2 * length( markers ), 1 + 1.6 * rows,
                                               "Every marker that divides these cells, in the order of the splits, drawn on all of them: one line per sample, with the cut. The text says whether the marker divides all of these cells." ), error = function( e ) "" ),
                      report.figure( if ( is.null( statistics$groups ) ) discovery.figure( gating, found$groups, start, sort( unique( stats::na.omit( unname( found$groups ) ) ) ) ) else
                          discovery.figure( gating, groups, start, levels ), 8, 1.6 + 0.32 * nrow( p ),
                                     "Share of these cells in each group. Read the top panel first: each level below divides the groups above it again." ),
                      report.table( data.frame( level = p$level, `group of cells` = p$population, `found in` = p$found.in, `check for` = p$flags, check.names = FALSE ) ) )
        }
        body$Discovery <- out
    }

    if ( "Explore" %in% sections && !( is.null( pca ) && is.null( prediction ) && is.null( age.model ) ) ) {
        says( 0.85, "Explore" )
        out <- if ( !is.null( pca ) ) c( head2( "Map of the samples" ), report.figure( pca, 8, 5 ) )
        if ( !is.null( prediction ) ) {
            f <- prediction.figures( prediction )
            s <- prediction$summary
            out <- c( out, head2( sprintf( "What separates %s from %s", s$positive, s$negative ) ), note( s$note[ nzchar( s$note ) ] ), report.table( prediction$performance ),
                      "<div class=\"grid wide\">", report.figure( f$roc, 5, 5 ), report.figure( f$panel, 5, 4.4 ), "</div>", report.figure( f$importance, 9, 5.5 ) )
        }
        if ( !is.null( age.model ) ) {
            f <- age.model.figures( age.model, age.variable, age.unit, levels )
            out <- c( out, head2( sprintf( "Model that predicts %s", age.variable ) ), note( age.model$summary$note[ nzchar( age.model$summary$note ) ] ),
                      report.table( age.model$performance ), "<div class=\"grid wide\">", vapply( f, report.figure, "", width = 5.4, height = 4.6 ), "</div>", report.table( age.model$by.group ) )
        }
        body$Explore <- out
    }

    if ( "Enrichment" %in% sections && !is.null( enrichment ) ) {
        says( 0.92, "Enrichment" )
        s <- enrichment$states
        table <- s[ , intersect( c( "comparison", "immune_state", "direction", "NES", "P.Value", "adj.P.Val", "any.adj.P.Val", "n.tested", "leading.edge", "note" ), names( s ) ) ]
        names( table ) <- c( immune_state = "immune state", P.Value = "p", adj.P.Val = "FDR", any.adj.P.Val = "FDR (any direction)", n.tested = "features",
                             leading.edge = "leading edge", comparison = "comparison", direction = "direction", NES = "NES", note = "note" )[ names( table ) ]
        out <- c( note( enrichment$notes ), report.figure( enrichment.dot.plot( enrichment ), 8, enrichment.dot.height( enrichment ) ),
                  report.table( table, 120L ) )
        called <- s[ is.finite( s$adj.P.Val ) & s$adj.P.Val < 0.05, , drop = FALSE ]
        for ( i in seq_len( nrow( called ) ) ) {
            state <- called$immune_state[ i ]
            comparison <- called$comparison[ i ]
            n <- sum( enrichment$members$immune_state == state & enrichment$members$comparison == comparison )
            out <- c( out, "<div class=\"grid wide\">", report.figure( function() running.sum.figure( enrichment, state, comparison ), 5.8, 4.4 ),
                      report.figure( state.members.figure( enrichment, state, comparison ), 6.4, 1.4 + 0.26 * n ), "</div>" )
        }
        if ( !is.null( enrichment$pattern.states ) ) out <- c( out, head2( "Immune states among the shape patterns" ), report.table( enrichment$pattern.states ) )
        if ( !is.null( coherence ) ) for ( comparison in coherence$comparisons ) {
            d <- coherence$coherence
            n <- sum( d$comparison == comparison & is.finite( d$coherence.group ) & is.finite( d$coherence.baseline ) )
            out <- c( out, head2( paste( "Coherence of the states,", comparison ) ), note( coherence$notes ), report.figure( coherence.figure( coherence, comparison ), 8, 1.8 + 0.3 * n ),
                      report.figure( state.network.figure( coherence, comparison ), 11, 7 ) )
        }
        body$Enrichment <- out
    }

    style <- paste( "body{font:15px/1.5 system-ui,sans-serif;color:#1d2b38;max-width:1180px;margin:32px auto;padding:0 24px}h1{font-size:26px}h2{font-size:20px;border-bottom:2px solid #00b4d8;padding-bottom:4px;margin-top:44px}",
                    "h3{font-size:16px;margin-top:28px}nav a{margin-right:14px}.note{color:#5a6b7a;font-size:13px;margin:4px 0}figure{margin:14px 0}img{width:100%;height:auto}",
                    "figcaption{font-size:13px;color:#5a6b7a}.grid{display:flex;flex-wrap:wrap;gap:10px}.grid figure{flex:0 1 360px;margin:4px 0}.grid.wide figure{flex:0 1 560px}.table{overflow-x:auto;max-height:520px;margin:10px 0}",
                    "table{border-collapse:collapse;font-size:12.5px}th,td{padding:3px 9px;border-bottom:1px solid #e3e9ef;text-align:left}td.n{text-align:right;font-variant-numeric:tabular-nums}",
                    "th{position:sticky;top:0;background:#eef4f8}@media print{.table{max-height:none}h3{break-after:avoid}figure{break-inside:avoid}}", sep = "\n" )
    parts <- vapply( names( body ), function( n ) paste0( sprintf( "<section id=\"%s\"><h2>%s</h2>\n", tolower( n ), n ), paste( body[[ n ]], collapse = "\n" ), "</section>" ), "" )
    text <- paste0( "<!DOCTYPE html>\n<html lang=\"en\"><head><meta charset=\"utf-8\"><title>", html.escape( title ), "</title><style>", style, "</style></head><body>\n<h1>",
                    html.escape( title ), "</h1>\n<p class=\"note\">", sprintf( "%d samples, %d populations. Made with AutoGating %s on %s.", length( samples ), length( keys ),
                    utils::packageVersion( "AutoGating" ), format( Sys.Date() ) ), "</p>\n<nav>", paste0( sprintf( "<a href=\"#%s\">%s</a>", tolower( names( body ) ), names( body ) ), collapse = "" ),
                    "</nav>\n", paste( parts, collapse = "\n" ), "\n</body></html>\n" )
    con <- file( file, open = "wb" )
    on.exit( close( con ) )
    writeLines( enc2utf8( text ), con, useBytes = TRUE )
    says( 1, "Done" )
    invisible( file )
}
