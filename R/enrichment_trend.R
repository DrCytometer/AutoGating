# enrichment_trend.R
#
# Which immune states change with a numeric variable such as age: the
# enrichment analysis of enrichment.R with the model of trend_statistics.R in
# place of the comparison of groups.
#
#   gained or lost   features are ranked by the statistic of their slope, and
#                    each state is scored as in a comparison of groups.
#   any direction    the mean over the state's features of the evidence that
#                    their curve changes (the p-value of the curve as a
#                    normal score), so that a state that rises and falls
#                    again is found although its slopes are near zero.
#
# Null distributions come from permuting the residuals of the model without
# the variable (Freedman and Lane 1983) among samples that could change
# places if the variable had no effect: within groups; within individuals
# sampled at several values; whole individuals when all samples of one share
# their value.


#' Permutation of samples under no trend
#' @title Trend Permutation
#' @param design Result of \code{\link{trend.design}}.
#' @return Integer vector, one per sample used.
#' @keywords internal
trend.permutation <- function( design ) {
    n <- length( design$rows )
    out <- seq_len( n )
    shuffle <- function( v ) v[ sample.int( length( v ) ) ]
    if ( !is.null( design$pairing ) && design$absorbed ) {
        members <- lapply( split( out, design$pairing ), function( i ) i[ order( design$group[ i ] ) ] )
        makeup <- vapply( members, function( i ) paste( design$group[ i ], collapse = "\r" ), "" )
        for ( same in split( members, makeup ) )
            out[ unlist( same ) ] <- unlist( same[ sample.int( length( same ) ) ] )
        return( out )
    }
    for ( i in split( seq_len( n ), design$pairing %||% design$group ) ) out[ i ] <- shuffle( i )
    out
}


#' Ranking statistics of a trend
#' @title Trend Rank Statistics
#' @param y Matrix features x samples.
#' @param design Result of \code{\link{trend.design}}.
#' @param statistic See \code{\link{moderate.statistics}}.
#' @return As \code{\link{moderate.statistics}} for the slope, with
#'   curve.p (p-value of the curve) and curve.z (its normal score).
#' @keywords internal
trend.rank.statistics <- function( y, design, statistic = "signed.log10p" ) {
    out <- coefficient.statistics( y, design$line$X, design$line$columns, statistic )
    full <- model.fit( y, design$curve$X )
    null <- model.fit( y, design$curve$X[ , -design$curve$columns, drop = FALSE ] )
    df1 <- null$df - full$df
    prior <- variance.prior( matrix( full$s2 ), matrix( full$df ) )
    s2 <- ifelse( is.finite( full$s2 ), full$s2, 0 )
    post <- if ( is.infinite( prior$d0 ) ) prior$s0 else ( prior$d0 * prior$s0 + full$df * s2 ) / ( prior$d0 + full$df )
    total <- pmin( prior$d0 + full$df, sum( full$df ) )
    f <- ifelse( df1 > 0 & full$df > 0, pmax( null$s2 * null$df - full$s2 * full$df, 0 ) / df1 / post, NA_real_ )
    out$curve.p <- stats::pf( f, df1, total, lower.tail = FALSE )
    out$curve.z <- stats::qnorm( pmin( pmax( out$curve.p, 1e-300 ), 1 - 1e-12 ), lower.tail = FALSE )
    out
}


#' Immune states over-represented in a shape pattern
#'
#' @title Pattern States
#'
#' @param patterns Shape pattern of each tested population (named by key; ""
#'   when not called).
#' @param matching Result of \code{\link{match.immune.states}}.
#' @param min.overlap Fewest populations shared by a pattern and a state.
#'
#' @return \code{data.frame} with pattern, immune_state, n.pattern, n.state,
#'   overlap, fold (overlap over the overlap expected by chance), P.Value
#'   (hypergeometric, more than expected), adj.P.Val and populations.
#'
#' @keywords internal
pattern.states <- function( patterns, matching, min.overlap = 2L ) {
    key.of <- stats::setNames( matching$features$key, matching$features$feature )
    rows <- list()
    for ( name in setdiff( unique( patterns ), "" ) ) for ( s in names( matching$sets ) ) {
        if ( !matching$sets[[ s ]]$testable ) next
        inside <- names( patterns )[ patterns == name ]
        members <- intersect( key.of[ names( matching$sets[[ s ]]$sign ) ], names( patterns ) )
        both <- intersect( members, inside )
        if ( length( both ) < min.overlap ) next
        rows[[ length( rows ) + 1L ]] <- data.frame(
            pattern = name, immune_state = s, n.pattern = length( inside ), n.state = length( members ), overlap = length( both ),
            fold = length( both ) * length( patterns ) / ( length( members ) * length( inside ) ),
            P.Value = stats::phyper( length( both ) - 1, length( members ), length( patterns ) - length( members ), length( inside ), lower.tail = FALSE ),
            populations = paste( sort( both ), collapse = "; " ), stringsAsFactors = FALSE )
    }
    if ( length( rows ) == 0L ) return( NULL )
    out <- do.call( rbind, rows )
    out$adj.P.Val <- stats::p.adjust( out$P.Value, "BH" )
    out[ order( out$P.Value ), ]
}


#' Immune states that change with a numeric variable
#'
#' @title Trend Enrichment
#'
#' @description
#' Tests which immune states of a library are gained or lost, or change in
#' any direction, with a numeric variable; the method is described in the
#' file header of \code{enrichment_trend.R}.
#'
#' @param patterns Shape pattern of each population (named by key), e.g. from
#'   the frequencies of \code{\link{trend.statistics}}, to look for immune
#'   states over-represented in a pattern.
#' @param min.samples Fewest samples with a value of the variable.
#' @inheritParams trend.statistics
#' @inheritParams immune.state.enrichment
#'
#' @return As \code{\link{immune.state.enrichment}}, with the variable as
#'   the only comparison, any.P.Value and any.adj.P.Val for a change in any
#'   direction, and pattern.states.
#'
#' @seealso \code{\link{immune.state.enrichment}},
#'   \code{\link{trend.statistics}}
#'
#' @export
trend.enrichment <- function(
    gating, sample.table, variable, unit = "", group.column = NULL, groups = NULL, interaction = FALSE, reference = NULL,
    pairing.column = NULL, covariates = character( 0 ), scale = "linear", shape = NULL, df = trend.defaults$df, patterns = NULL,
    species = "human", library = enrichment.library( species ), anchor = NULL, cell.types = NULL,
    feature.types = enrichment.feature.types, marker.readout = "positivity", statistic = "signed.log10p",
    permutations = enrichment.defaults$permutations, seed = 42L, min.set.size = enrichment.defaults$min.set.size,
    min.samples = enrichment.defaults$min.samples, use.stats.parent = TRUE, min.parent.events = 0L,
    min.marker.events = ds.defaults$min.marker.events, exclude.gating.markers = TRUE, output.dir = NULL, progress = NULL ) {

    statistic <- match.arg( statistic, c( "signed.log10p", "moderated.t" ) )
    permutations <- max( as.integer( permutations ), 100L )
    says <- function( fraction, text ) if ( !is.null( progress ) ) progress( fraction, text )
    from <- trend.samples( gating, sample.table, variable, group.column, groups, pairing.column, covariates )
    have <- is.finite( from$time )
    if ( sum( have ) < min.samples )
        stop( sprintf( "Only %d sample(s) have a value for '%s'; the enrichment needs at least %d.", sum( have ), variable, as.integer( min.samples ) ), call. = FALSE )
    says( 0, "Matching the library" )
    samples <- from$table$sample[ have ]
    matching <- match.immune.states( gating, library, samples, anchor, cell.types, feature.types, marker.readout, min.set.size,
                                     use.stats.parent, min.parent.events, min.marker.events, exclude.gating.markers )
    testable <- Filter( function( s ) s$testable, matching$sets )
    if ( length( testable ) == 0L )
        stop( sprintf( "No immune state has %d or more features in these results.", as.integer( min.set.size ) ), call. = FALSE )
    design <- trend.design( from$time[ have ], from$group[ have ], variable, scale, shape %||% suggest.shape( from$time[ have ] ), df,
                            interaction = interaction, baseline = reference, pairing = if ( !is.null( from$pairing ) ) from$pairing[ have ],
                            covariates = if ( length( covariates ) ) from$table[ have, covariates, drop = FALSE ] )
    comparison <- if ( !interaction ) variable else
        sprintf( "%s: %s vs %s", variable, design$group.levels[ 2L ], design$group.levels[ 1L ] )

    y <- t( matching$values[ samples[ design$rows ], , drop = FALSE ] )
    all <- trend.rank.statistics( y, design, statistic )
    use <- is.finite( all$r[ , 1L ] ) & is.finite( all$curve.z ) &
        rowSums( is.finite( y ) ) >= ncol( design$curve$X ) + enrichment.defaults$min.observed
    y <- y[ use, , drop = FALSE ]
    label <- stats::setNames( matching$features$label, matching$features$feature )
    ranks <- data.frame( comparison = comparison, feature = rownames( y ), label = unname( label[ rownames( y ) ] ), logFC = all$b[ use, 1L ],
                         t = all$t[ use, 1L ], df = all$df[ use, 1L ], statistic = all$r[ use, 1L ], curve.P.Value = all$curve.p[ use ],
                         stringsAsFactors = FALSE )
    sets <- lapply( testable, function( s ) {
        sign <- s$sign[ names( s$sign ) %in% ranks$feature ]
        list( at = match( names( sign ), ranks$feature ), sign = unname( sign ) )
    } )
    sets <- sets[ lengths( lapply( sets, `[[`, "at" ) ) >= min.set.size ]
    if ( length( sets ) == 0L ) stop( "No immune state has enough measured features.", call. = FALSE )
    unsigned <- lapply( sets, function( s ) list( at = s$at, sign = rep( 1, length( s$at ) ) ) )
    es <- as.vector( enrichment.scores( matrix( ranks$statistic ), sets ) )
    mean.t <- as.vector( set.means( matrix( ranks$t ), sets ) )
    curve <- as.vector( set.means( matrix( all$curve.z[ use ] ), unsigned ) )

    zero <- function( v ) { v[ is.na( v ) ] <- 0; v }
    null.x <- design$curve$X[ , -design$curve$columns, drop = FALSE ]
    fitted <- zero( model.fit( y, null.x )$coefficients ) %*% t( null.x )
    residual <- y - fitted
    null <- seeded.call( seed, function() {
        out <- list( r = matrix( 0, nrow( y ), permutations ), t = matrix( 0, nrow( y ), permutations ), z = matrix( 0, nrow( y ), permutations ) )
        for ( i in seq_len( permutations ) ) {
            now <- trend.rank.statistics( fitted + residual[ , trend.permutation( design ), drop = FALSE ], design, statistic )
            out$r[ , i ] <- zero( now$r )
            out$t[ , i ] <- now$t
            out$z[ , i ] <- now$curve.z
            if ( i %% 50L == 0L || i == permutations ) says( i / permutations, sprintf( "%s: %d of %d permutations", comparison, i, permutations ) )
        }
        out
    } )
    null.es <- enrichment.scores( null$r, sets )
    share <- function( exceeds ) ( 1 + colSums( exceeds, na.rm = TRUE ) ) / ( 1 + permutations )
    each <- function( v ) rep( v, each = permutations )
    sums <- lapply( sets, function( s ) running.sum( ranks$statistic, s$at, s$sign ) )
    lead <- lapply( names( sets ), function( s ) ranks$label[ sets[[ s ]]$at[ sums[[ s ]]$leading ] ] )
    states <- data.frame( comparison = comparison, immune_state = names( sets ), n.tested = lengths( lapply( sets, `[[`, "at" ) ), ES = es,
                          null.summary( es, null.es ), mean.t = mean.t,
                          self.P.Value = share( abs( set.means( null$t, sets ) ) >= each( abs( mean.t ) ) ), curve.score = curve,
                          any.P.Value = share( set.means( null$z, unsigned ) >= each( curve ) ),
                          set.camera.scores( y, design$line$X, ranks$t, ranks$df, sets ), direction = ifelse( es >= 0, "gained", "lost" ),
                          n.leading = lengths( lead ), leading.edge = vapply( lead, paste, "", collapse = "; " ), stringsAsFactors = FALSE )
    for ( stem in c( "", "self.", "any.", "camera." ) )
        states[[ paste0( stem, "adj.P.Val" ) ]] <- stats::p.adjust( states[[ paste0( stem, "P.Value" ) ]], "BH" )
    states <- states[ match( names( matching$sets ), states$immune_state ), ]
    states$comparison <- comparison
    states$immune_state <- names( matching$sets )
    states$n.tested[ is.na( states$n.tested ) ] <- 0L
    states$n.library <- vapply( matching$sets, `[[`, numeric( 1 ), "rows" )
    states$note <- vapply( matching$sets, `[[`, "", "note" )
    states$note[ is.na( states$ES ) & !nzchar( states$note ) ] <- "not tested: too few of its features are measured"
    states <- states[ order( states$P.Value ), c( "comparison", "immune_state", "direction", "n.library", "n.tested", "ES", "NES", "P.Value",
        "adj.P.Val", "FWER", "mean.t", "self.P.Value", "self.adj.P.Val", "curve.score", "any.P.Value", "any.adj.P.Val", "camera.t", "camera.cor",
        "camera.P.Value", "camera.adj.P.Val", "n.leading", "leading.edge", "note" ) ]
    rownames( states ) <- NULL
    members <- do.call( rbind, lapply( names( sets ), function( s ) {
        at <- sets[[ s ]]$at
        data.frame( comparison = comparison, immune_state = s, ranks[ at, c( "feature", "label", "logFC", "t", "statistic", "curve.P.Value" ) ],
                    sign = sets[[ s ]]$sign, rank = sums[[ s ]]$position, leading = sums[[ s ]]$leading, stringsAsFactors = FALSE )
    } ) )
    rownames( members ) <- NULL
    out <- list( states = states, members = members, ranks = ranks, matching = matching, blocked = character( 0 ), comparisons = comparison,
                 samples = samples[ design$rows ], groups = stats::setNames( design$group, samples[ design$rows ] ),
                 pattern.states = if ( any( nzchar( patterns ) ) ) pattern.states( patterns, matching ),
                 settings = list( kind = "trend", variable = variable, unit = unit, scale = scale, shape = design$shape, interaction = interaction,
                                  species = species, statistic = statistic, permutations = permutations, seed = seed, min.set.size = min.set.size,
                                  anchor = matching$anchor, feature.types = feature.types, marker.readout = marker.readout ),
                 notes = c( design$notes, matching$notes ) )
    for ( msg in out$notes ) message( msg )
    if ( !is.null( output.dir ) ) write.enrichment( out, output.dir )
    says( 1, "Done" )
    out
}
