# enrichment.R
#
# Which immune states differ between groups of samples: gene set enrichment
# analysis (Subramanian et al. 2005) of the gated results, with an immune
# state library (enrichment_library.R) in place of gene sets, as in
# Honeychrome Automated Gating (Flow Set Enrichment Analysis).
#
# Features, one value per sample:
#   positivity  log2 odds of a positivity population ("PD1+") within its
#               parent
#   subset      log2 odds of a phenotype population within its parent
#   abundance   log2 odds of a phenotype population within the anchor
#               population (viable cells by default), so that samples with
#               different numbers of events, debris or dead cells compare
#   marker      median of a marker in a phenotype population; those inside
#               positivity gates repeat their parent and are not used
# Features equal in every sample, or the mirror of one another, count once.
#
# Statistics of a comparison:
#   Each feature has a moderated t statistic (Smyth 2004, as limma's eBayes)
#   from a linear model with the groups, pairing and covariates.  The ranking
#   statistic is sign(logFC) * -log10 p, or the t statistic.
#   The enrichment score ES of a state is the largest deviation from zero of
#   a running sum over the ranked features, which rises at the state's
#   features by their share of |statistic| and falls at the others.  Features
#   the library expects to go down are negated first, so ES > 0 means that
#   the state is gained in the group compared with the baseline and ES < 0
#   that it is lost.
#   The null distribution comes from permuting the group labels of the two
#   groups compared and calculating everything again, which keeps the
#   correlation between features.  With pairing or covariates the residuals
#   of the model without the groups are permuted (Freedman and Lane 1983),
#   within individuals when paired.  When individuals gave several samples
#   and each is in one group, the correlation between their samples is part
#   of the model and labels move individual by individual.
#   NES is ES over the mean null ES of the same sign.  P-values are
#   (1 + null values as extreme) / (1 + permutations) and never zero (Phipson
#   and Smyth 2010).  FDR is Benjamini-Hochberg over the states of a
#   comparison; FWER the share of permutations in which any state reaches
#   the NES.
# ES depends on ranks only and saturates when much differs between the
# groups.  Two statistics that use effect sizes are given beside it:
#   self-contained  did the state's features change?  Their mean signed t,
#                   with a p-value from the same permutations
#   competitive     did they change more than the other features?  CAMERA (Wu
#                   and Smyth 2012), which allows for their correlation
#
# Permuting needs enough samples: a comparison is tested with at least 30
# samples in its two groups and 10 in each.
#
# Subramanian A et al. (2005) PNAS 102:15545. doi:10.1073/pnas.0506580102
# Smyth GK (2004) Stat Appl Genet Mol Biol 3:3. doi:10.2202/1544-6115.1027
# Freedman D, Lane D (1983) J Bus Econ Stat 1:292. doi:10.2307/1391660
# Phipson B, Smyth GK (2010) Stat Appl Genet Mol Biol 9:39.
#   doi:10.2202/1544-6115.1585
# Wu D, Smyth GK (2012) Nucleic Acids Res 40:e133. doi:10.1093/nar/gks461


enrichment.defaults <- list( min.samples = 30L, min.group.samples = 10L, min.set.size = 5L, permutations = 2000L,
                             min.relabellings = 100L, min.observed = 3L, chunk = 250L )
enrichment.feature.types <- c( "positivity", "subset", "abundance", "marker" )


# ==============================================================================
# Features
# ==============================================================================

#' Features of the enrichment analysis
#'
#' @title Enrichment Features
#'
#' @param gating Result of \code{\link{run.autogating}}.
#' @param samples Samples to include.
#' @param kinds Table of \code{\link{population.kinds}}.
#' @param anchor Key of the population that abundances are a share of, or
#'   "root" for all events.
#' @param feature.types Any of "positivity", "subset", "abundance" and
#'   "marker".
#' @inheritParams differential.statistics
#'
#' @return List with values (samples x features), meta (feature, type, key,
#'   parent, label, marker, channel, depth) and notes.
#'
#' @keywords internal
enrichment.features <- function( gating, samples, kinds, anchor, feature.types = enrichment.feature.types,
                                 use.stats.parent = TRUE, min.parent.events = 0L,
                                 min.marker.events = ds.defaults$min.marker.events, exclude.gating.markers = TRUE ) {
    values <- list()
    meta <- list()
    notes <- character( 0 )
    put <- function( type, v, keys, label, marker = "", channel = "" ) {
        features <- paste0( type, ":", colnames( v ) )
        colnames( v ) <- features
        values[[ type ]] <<- v
        meta[[ type ]] <<- data.frame( feature = features, type = type, key = keys, parent = kinds[ keys, "parent" ],
                                       label = label, marker = marker, channel = channel, depth = kinds[ keys, "depth" ],
                                       stringsAsFactors = FALSE )
    }
    label.of <- function( keys ) ifelse( keys %in% kinds$key, kinds[ keys, "label" ], "all events" )
    phenotype <- kinds$key[ kinds$kind == "phenotype" ]
    pt <- gating$population.table[ gating$population.table$sample %in% samples, , drop = FALSE ]

    ft <- population.frequency.tables( pt, samples, use.stats.parent, min.parent.events )
    if ( length( ft$dropped ) )
        notes <- c( notes, sprintf( "%d population(s) measurable, or with events, in fewer than %d samples were left out.",
                                    length( ft$dropped ), ds.defaults$min.measured.samples ) )
    for ( type in intersect( c( "positivity", "subset" ), feature.types ) ) {
        kind <- if ( type == "subset" ) "phenotype" else type
        keys <- intersect( colnames( ft$counts ), kinds$key[ kinds$kind == kind & kinds$parent != "root" ] )
        if ( length( keys ) == 0L ) next
        parent <- label.of( kinds[ keys, "parent" ] )
        put( type, population.log2.odds( ft$counts[ , keys, drop = FALSE ], ft$denominators[ , keys, drop = FALSE ] ), keys,
             sprintf( if ( type == "positivity" ) "%s in %s" else "%s (%% of %s)", kinds[ keys, "label" ], parent ),
             kinds[ keys, "marker" ], kinds[ keys, "channel" ] )
    }

    if ( "abundance" %in% feature.types ) {
        keys <- if ( anchor == "root" ) phenotype else intersect( phenotype, descendant.keys( kinds, anchor ) )
        total <- pt[ if ( anchor == "root" ) pt$parent.key == "root" else pt$key == anchor, , drop = FALSE ]
        total <- ( if ( anchor == "root" ) total$n.parent else total$n.events )[ match( samples, total$sample ) ]
        total[ !( total > 0 ) ] <- NA
        n <- matrix( 0, length( samples ), length( keys ), dimnames = list( samples, keys ) )
        at <- pt[ pt$key %in% keys, , drop = FALSE ]
        n[ cbind( match( at$sample, samples ), match( at$key, keys ) ) ] <- at$n.events
        n[ is.na( total ), ] <- NA
        sparse <- colSums( n > 0, na.rm = TRUE ) < ds.defaults$min.nonzero.samples
        if ( any( sparse ) )
            notes <- c( notes, sprintf( "%d population(s) with events in fewer than %d samples have no abundance feature.",
                                        sum( sparse ), ds.defaults$min.nonzero.samples ) )
        keys <- keys[ !sparse ]
        if ( length( keys ) )
            put( "abundance", population.log2.odds( n[ , keys, drop = FALSE ],
                                                    matrix( total, length( samples ), length( keys ), dimnames = list( samples, keys ) ) ),
                 keys, sprintf( "%s (%% of %s)", kinds[ keys, "label" ], label.of( anchor ) ) )
    }

    if ( "marker" %in% feature.types && NROW( gating$medians ) ) {
        mt <- marker.median.table( gating$medians[ gating$medians$key %in% phenotype, , drop = FALSE ], pt, samples,
                                   gating$model$gate.definitions, exclude.gating.markers, min.marker.events )
        if ( ncol( mt$values ) ) {
            marker <- channel.markers( kinds, mt$meta$population, mt$meta$channel, gating$model$channel.map )
            put( "marker", mt$values, mt$meta$population,
                 sprintf( "%s median in %s", ifelse( nzchar( marker ), marker, mt$meta$channel ), kinds[ mt$meta$population, "label" ] ),
                 marker, mt$meta$channel )
            if ( any( !nzchar( marker ) ) )
                notes <- c( notes, sprintf( paste( "%d marker median(s) are on channels shared by several markers and the gates do not",
                                                   "tell which one: they are ranked but match no library row." ), sum( !nzchar( marker ) ) ) )
        }
    }
    if ( length( values ) == 0L )
        stop( "The gated results have no features of the chosen types." )
    meta <- do.call( rbind, unname( meta ) )
    rownames( meta ) <- meta$feature
    list( values = do.call( cbind, unname( values ) ), meta = meta, notes = notes )
}


#' Features that repeat another
#'
#' @title Collapse Features
#'
#' @param values Matrix samples x features.
#'
#' @return Data frame with, for each feature, kept (the feature that
#'   represents it: itself, an earlier one with the same values, or an earlier
#'   one with the values negated; "" when it is constant) and orientation (-1
#'   when negated, else 1).
#'
#' @keywords internal
collapse.features <- function( values ) {
    constant <- apply( values, 2L, function( v ) { v <- v[ is.finite( v ) ]; length( v ) == 0L || diff( range( v ) ) <= 1e-12 } )
    key <- function( m ) apply( round( m, 9 ) + 0, 2L, function( v ) paste( v, collapse = " " ) )
    same <- key( values )
    first <- match( same, same )
    mirror <- match( key( -values ), same )
    at <- ifelse( is.na( mirror ), first, pmin( first, mirror ) )
    data.frame( kept = ifelse( constant, "", colnames( values )[ at ] ),
                orientation = ifelse( !constant & at < first, -1L, 1L ), stringsAsFactors = FALSE )
}


#' Population that abundances are a share of
#'
#' @title Abundance Anchor
#'
#' @param gate.defs List of gate definitions.
#' @param kinds Table of \code{\link{population.kinds}}.
#' @param cell.types Table of \code{\link{map.cell.types}}.
#'
#' @return Key of the model's anchor (\code{\link{anchor.population}}), or of
#'   the viable cells when they are gated below it under a name that says so;
#'   "root" when there is neither.
#'
#' @keywords internal
abundance.anchor <- function( gate.defs, kinds, cell.types ) {
    anchor <- anchor.population( gate.defs ) %||% "root"
    below <- if ( anchor == "root" ) kinds$key else descendant.keys( kinds, anchor )
    viable <- intersect( cell.types$key[ cell.types$cell_type %in% "Viable cells" ], below )
    c( viable, anchor )[ 1L ]
}


#' Match the immune states to a gating model
#'
#' @title Match Immune States
#'
#' @description
#' Shows, before anything is tested, which cell type each population is taken
#' for and which features of the gated results the rows of the library use.
#'
#' @param gating Result of \code{\link{run.autogating}}.
#' @param library Library (\code{\link{enrichment.library}}).
#' @param samples Samples to include.
#' @param anchor Key of the population that abundances are a share of
#'   ("root": all events); by default the model's anchor
#'   (\code{\link{anchor.population}}).
#' @param cell.types Named character vector, population key to cell type
#'   (\code{\link{enrichment.cell.types}}; "" for none), for populations whose
#'   name is not recognised or is misread.
#' @param feature.types Features ranked: "positivity" (the share of a
#'   population positive for a marker), "subset" (a population's share of its
#'   parent), "abundance" (its share of the anchor) and "marker" (medians).
#' @param marker.readout How a marker of the library is read: "positivity"
#'   (the share positive where there is a gate for it, else the median) or
#'   "median" (the other way round).
#' @param min.set.size Fewest features of a state that is tested.
#' @inheritParams differential.statistics
#'
#' @return List with values (samples x features), features, cell.types,
#'   matches (one row per row of the library), sets, anchor and notes.
#'
#' @seealso \code{\link{immune.state.enrichment}}
#'
#' @export
match.immune.states <- function( gating, library = enrichment.library(), samples = unique( gating$population.table$sample ),
                                 anchor = NULL, cell.types = NULL, feature.types = enrichment.feature.types,
                                 marker.readout = "positivity", min.set.size = enrichment.defaults$min.set.size,
                                 use.stats.parent = TRUE, min.parent.events = 0L,
                                 min.marker.events = ds.defaults$min.marker.events, exclude.gating.markers = TRUE ) {
    marker.readout <- match.arg( marker.readout, c( "positivity", "median" ) )
    feature.types <- match.arg( feature.types, enrichment.feature.types, several.ok = TRUE )
    kinds <- population.kinds( gating$model$gate.definitions )
    mapped <- map.cell.types( kinds, cell.types )
    anchor <- anchor %||% abundance.anchor( gating$model$gate.definitions, kinds, mapped )
    if ( !( anchor %in% kinds$key[ kinds$kind == "phenotype" ] ) ) anchor <- "root"
    f <- enrichment.features( gating, samples, kinds, anchor, feature.types, use.stats.parent, min.parent.events,
                              min.marker.events, exclude.gating.markers )
    same <- collapse.features( f$values )
    meta <- cbind( f$meta, same )
    meta$cell_type <- mapped[ meta$key, "cell_type" ]
    matches <- match.library( library, meta, mapped, marker.readout )
    repeated <- sum( nzchar( same$kept ) & same$kept != meta$feature )
    list( values = f$values[ , same$kept == meta$feature, drop = FALSE ], features = meta, cell.types = mapped,
          matches = matches, sets = state.sets( matches, min.set.size ), anchor = anchor,
          notes = c( f$notes, if ( repeated ) sprintf( "%d feature(s) that repeat or mirror another count once.", repeated ) ) )
}


# ==============================================================================
# Moderated statistics
# ==============================================================================

#' Prior variance of moderated statistics
#'
#' @title Variance Prior
#'
#' @description
#' The scaled inverse chi-squared prior of Smyth (2004), fitted to each column
#' on its own.
#'
#' @param s2,df Matrices features x fits of residual variances and degrees of
#'   freedom.
#'
#' @return List with d0 and s0, one per column.
#'
#' @keywords internal
variance.prior <- function( s2, df ) {
    use <- is.finite( s2 ) & s2 > 0 & df > 0
    half <- ifelse( use, df, 2 ) / 2
    e <- ifelse( use, log( ifelse( use, s2, 1 ) ) - digamma( half ) + log( half ), NA )
    n <- colSums( use )
    centre <- colMeans( e, na.rm = TRUE )
    spread <- colSums( sweep( e, 2L, centre )^2, na.rm = TRUE ) / pmax( n - 1, 1 )
    excess <- spread - colMeans( ifelse( use, trigamma( half ), NA ), na.rm = TRUE )
    d0 <- rep( Inf, ncol( s2 ) )
    s0 <- colMeans( ifelse( use, s2, NA ), na.rm = TRUE )
    fit <- n >= 2L & excess > 0
    d0[ fit ] <- 2 * limma::trigammaInverse( excess[ fit ] )
    s0[ fit ] <- exp( centre[ fit ] + digamma( d0[ fit ] / 2 ) - log( d0[ fit ] / 2 ) )
    list( d0 = d0, s0 = s0 )
}


#' Moderated t statistics
#'
#' @title Moderate Statistics
#'
#' @param b,u Matrices features x fits of the coefficient and its unscaled
#'   standard error.
#' @param s2,df Residual variances and degrees of freedom, as b.
#' @param statistic Ranking statistic, "signed.log10p" or "moderated.t".
#'
#' @return List of matrices b, t, df (total) and r (ranking statistic).
#'
#' @keywords internal
moderate.statistics <- function( b, u, s2, df, statistic = "signed.log10p" ) {
    prior <- variance.prior( s2, df )
    each <- function( v ) rep( v, each = nrow( s2 ) )
    d0 <- each( prior$d0 )
    s0 <- each( prior$s0 )
    known <- ifelse( is.finite( s2 ), s2, 0 )
    post <- ifelse( is.infinite( d0 ), s0, ( d0 * s0 + df * known ) / ( d0 + df ) )
    pooled <- colSums( df, na.rm = TRUE )
    total <- pmin( d0 + df, each( pooled ) )
    t <- b / ( u * sqrt( post ) )
    r <- if ( statistic == "moderated.t" ) t else
        sign( b ) * pmin( pmax( -( log( 2 ) + stats::pt( -abs( t ), total, log.p = TRUE ) ) / log( 10 ), 0 ), 300 )
    shape <- function( x ) matrix( x, nrow( s2 ), ncol( s2 ) )
    list( b = b, t = shape( t ), df = shape( total ), r = shape( r ) )
}


#' Statistics for many labellings of the samples
#'
#' @title Group Statistics
#'
#' @description
#' For a model of the groups alone, the moderated statistics of one group
#' against the first for many labellings at once, from the groups' sums.
#'
#' @param y Matrix features x samples; \code{NA} where not measured.
#' @param codes Matrix samples x labellings of group codes, 0 for the
#'   baseline.
#' @param k Code of the group read out.
#' @param statistic See \code{\link{moderate.statistics}}.
#'
#' @return As \code{\link{moderate.statistics}}, one column per labelling.
#'
#' @keywords internal
group.statistics <- function( y, codes, k, statistic = "signed.log10p" ) {
    measured <- is.finite( y )
    centre <- rowMeans( ifelse( measured, y, NA ), na.rm = TRUE )
    y <- ifelse( measured, y - centre, 0 )
    measured <- measured + 0
    squares <- y^2
    n.all <- present <- rss <- 0
    for ( g in 0:max( codes ) ) {
        member <- ( codes == g ) + 0
        n <- measured %*% member
        total <- y %*% member
        rss <- rss + squares %*% member - ifelse( n > 0, total^2 / pmax( n, 1 ), 0 )
        n.all <- n.all + n
        present <- present + ( n > 0 )
        if ( g == 0L ) { n0 <- n; mean0 <- total / pmax( n, 1 ) }
        if ( g == k ) { nk <- n; meank <- total / pmax( n, 1 ) }
    }
    usable <- n0 > 0
    df <- ifelse( usable, n.all - present, 0 )
    s2 <- ifelse( usable & df > 0, pmax( rss, 0 ) / pmax( df, 1 ), NA )
    b <- ifelse( usable & nk > 0, meank - mean0, NA )
    moderate.statistics( b, sqrt( 1 / nk + 1 / n0 ), s2, df, statistic )
}


#' Statistics of one linear model
#'
#' @title Model Statistics
#'
#' @description
#' Least squares fit of every feature on the samples where it is measured;
#' with \code{covariance}, generalised least squares.
#'
#' @param y Matrix features x samples.
#' @param x Design matrix.
#' @param covariance Correlation matrix of the samples, or \code{NULL}.
#'
#' @return List with coefficients, unscaled standard errors u (features x
#'   columns of \code{x}; \code{NA} where not estimable), s2 and df.
#'
#' @keywords internal
model.fit <- function( y, x, covariance = NULL ) {
    n <- ncol( y )
    measured <- is.finite( y )
    bits <- vapply( split( seq_len( n ), ( seq_len( n ) - 1L ) %/% 50L ), function( i )
        drop( measured[ , i, drop = FALSE ] %*% 2^( seq_along( i ) - 1 ) ), numeric( nrow( y ) ) )
    pattern <- if ( all( measured ) ) rep( "", nrow( y ) ) else do.call( paste, as.data.frame( matrix( bits, nrow( y ) ) ) )
    b <- u <- matrix( NA_real_, nrow( y ), ncol( x ) )
    s2 <- rep( NA_real_, nrow( y ) )
    df <- numeric( nrow( y ) )
    for ( rows in split( seq_len( nrow( y ) ), pattern ) ) {
        s <- which( measured[ rows[ 1L ], ] )
        if ( length( s ) == 0L ) next
        xs <- x[ s, , drop = FALSE ]
        ys <- t( y[ rows, s, drop = FALSE ] )
        if ( !is.null( covariance ) ) {
            root <- chol( covariance[ s, s ] )
            xs <- backsolve( root, xs, transpose = TRUE )
            ys <- backsolve( root, ys, transpose = TRUE )
        }
        q <- qr( xs )
        rank <- q$rank
        used <- seq_len( rank )
        effects <- qr.qty( q, ys )
        r <- qr.R( q )[ used, used, drop = FALSE ]
        b[ rows, q$pivot[ used ] ] <- t( backsolve( r, effects[ used, , drop = FALSE ] ) )
        u[ rows, q$pivot[ used ] ] <- rep( sqrt( diag( chol2inv( r ) ) ), each = length( rows ) )
        df[ rows ] <- length( s ) - rank
        if ( length( s ) > rank )
            s2[ rows ] <- colSums( effects[ -used, , drop = FALSE ]^2 ) / ( length( s ) - rank )
    }
    list( coefficients = b, u = u, s2 = s2, df = df )
}


#' Statistics of one coefficient of a linear model
#'
#' @title Coefficient Statistics
#'
#' @param y,x,covariance See \code{\link{model.fit}}.
#' @param column Column of \code{x}.
#' @param statistic See \code{\link{moderate.statistics}}.
#'
#' @return As \code{\link{moderate.statistics}}, with one column.
#'
#' @keywords internal
coefficient.statistics <- function( y, x, column, statistic = "signed.log10p", covariance = NULL ) {
    f <- model.fit( y, x, covariance )
    moderate.statistics( f$coefficients[ , column, drop = FALSE ], f$u[ , column, drop = FALSE ],
                         matrix( f$s2 ), matrix( f$df ), statistic )
}


# ==============================================================================
# Enrichment scores
# ==============================================================================

#' Running sums from the ranks of a set's features
#'
#' @title Set Scores
#'
#' @param x Matrix rankings x features of the set, their signed statistics.
#' @param above Matrix as \code{x}: features outside the set that rank above
#'   each.
#' @param outside Number of features outside the set.
#'
#' @return List with es, order (features by rank, as \code{x}) and peak (rank
#'   within the set where the running sum is furthest from zero).
#'
#' @keywords internal
set.scores <- function( x, above, outside ) {
    m <- ncol( x )
    row <- rep( seq_len( nrow( x ) ), m )
    ranked <- order( row, -as.vector( x ) )
    by.rank <- function( v ) matrix( v[ ranked ], nrow( x ), m, byrow = TRUE )
    weight <- by.rank( abs( as.vector( x ) ) )
    all <- rowSums( weight )
    weight[ all == 0, ] <- 1
    weight <- weight / ifelse( all == 0, m, all )
    risen <- weight
    for ( j in seq_len( m )[ -1L ] ) risen[ , j ] <- risen[ , j - 1L ] + weight[ , j ]
    fallen <- by.rank( as.vector( above ) ) / max( outside, 1L )
    high <- risen - fallen
    low <- high - weight
    top <- pmax( do.call( pmax, as.data.frame( high ) ), 0 )
    bottom <- pmin( do.call( pmin, as.data.frame( low ) ), 0 )
    up <- top >= -bottom
    list( es = ifelse( up, top, bottom ), order = by.rank( rep( seq_len( m ), each = nrow( x ) ) ),
          peak = ifelse( up, max.col( high, "first" ), max.col( -low, "first" ) ) )
}


#' Enrichment scores of sets of features
#'
#' @title Enrichment Scores
#'
#' @param r Matrix features x rankings of the ranking statistic.
#' @param sets List of sets, each a list with at (rows of \code{r}) and sign.
#'
#' @return Matrix rankings x sets.
#'
#' @keywords internal
enrichment.scores <- function( r, sets ) {
    at <- unlist( lapply( sets, `[[`, "at" ) )
    x <- r[ at, , drop = FALSE ] * unlist( lapply( sets, `[[`, "sign" ) )
    above <- nrow( r ) - vapply( seq_len( ncol( r ) ), function( j )
        as.numeric( findInterval( x[ , j ], sort( r[ , j ] ) ) ), numeric( length( at ) ) )
    above <- matrix( above, length( at ) )
    last <- cumsum( lengths( lapply( sets, `[[`, "at" ) ) )
    vapply( seq_along( sets ), function( s ) {
        rows <- seq( last[ s ] - length( sets[[ s ]]$at ) + 1L, last[ s ] )
        xs <- x[ rows, , drop = FALSE ]
        members <- above[ rows, , drop = FALSE ]
        for ( i in sets[[ s ]]$at ) members <- members - ( rep( r[ i, ], each = length( rows ) ) > xs )
        set.scores( t( xs ), t( members ), nrow( r ) - length( rows ) )$es
    }, numeric( ncol( r ) ) )
}


#' Running sum of one set over one ranking
#'
#' @title Running Sum
#'
#' @param r Ranking statistic of every feature.
#' @param at,sign Features of the set and their signs.
#'
#' @return List with curve (from 0, one value more than features), position
#'   (rank of each feature of the set), ranked (the statistics in order, the
#'   set's multiplied by their signs), es and leading (whether each feature is
#'   in the leading edge: those up to the furthest point of the curve).
#'
#' @keywords internal
running.sum <- function( r, at, sign ) {
    x <- r[ at ] * sign
    m <- length( at )
    above <- vapply( x, function( v ) sum( r[ -at ] > v ), numeric( 1 ) )
    s <- set.scores( matrix( x, 1L ), matrix( above, 1L ), length( r ) - m )
    position <- integer( m )
    position[ s$order ] <- above[ s$order ] + seq_len( m )
    step <- rep( -1 / max( length( r ) - m, 1L ), length( r ) )
    step[ position ] <- if ( sum( abs( x ) ) > 0 ) abs( x ) / sum( abs( x ) ) else 1 / m
    leading <- rep( FALSE, m )
    leading[ s$order[ if ( s$es >= 0 ) seq_len( s$peak ) else seq( s$peak, m ) ] ] <- TRUE
    list( curve = c( 0, cumsum( step ) ), position = position, ranked = sort( c( r[ -at ], x ), decreasing = TRUE ),
          es = s$es, leading = leading )
}


#' Enrichment scores against their null distribution
#'
#' @title Null Summary
#'
#' @param es Observed scores, one per set.
#' @param null Matrix permutations x sets.
#'
#' @return Data frame with NES, P.Value and FWER.
#'
#' @keywords internal
null.summary <- function( es, null ) {
    up <- null >= 0
    mean.up <- colSums( null * up ) / colSums( up )
    mean.down <- -colSums( null * !up ) / colSums( !up )
    scaled <- null / ifelse( up, rep( mean.up, each = nrow( null ) ), rep( mean.down, each = nrow( null ) ) )
    nes <- es / ifelse( es >= 0, mean.up, mean.down )
    nes[ !is.finite( nes ) ] <- NA
    extreme <- sweep( null, 2L, es, function( n, e ) ifelse( e >= 0, n >= e, n <= e ) )
    same <- sweep( up, 2L, es >= 0, "==" )
    highest <- apply( ifelse( up, scaled, -Inf ), 1L, max, na.rm = TRUE )
    lowest <- apply( ifelse( up, Inf, scaled ), 1L, min, na.rm = TRUE )
    fwer <- vapply( nes, function( v ) if ( is.na( v ) ) NA_real_ else
        ( 1 + if ( v >= 0 ) sum( highest >= v ) else sum( lowest <= v ) ) / ( 1 + nrow( null ) ), numeric( 1 ) )
    data.frame( NES = nes, P.Value = ( 1 + colSums( extreme & same ) ) / ( 1 + colSums( same ) ), FWER = fwer )
}


#' Mean signed statistic of sets of features
#'
#' @title Set Means
#'
#' @param t Matrix features x rankings.
#' @param sets See \code{\link{enrichment.scores}}.
#'
#' @return Matrix rankings x sets.
#'
#' @keywords internal
set.means <- function( t, sets )
    matrix( vapply( sets, function( s ) colMeans( t[ s$at, , drop = FALSE ] * s$sign, na.rm = TRUE ), numeric( ncol( t ) ) ), ncol( t ) )


#' Competitive test of sets of features
#'
#' @title Camera Scores
#'
#' @description
#' CAMERA (Wu and Smyth 2012): the signed z-scores of a set against those of
#' all other features, with the variance inflated for the mean correlation
#' between the residuals of the set's features (not below zero).
#'
#' @param y Matrix features x samples.
#' @param x Design matrix.
#' @param t,df Moderated t statistics and their degrees of freedom.
#' @param sets See \code{\link{enrichment.scores}}.
#'
#' @return Data frame with camera.t, camera.cor and camera.P.Value.
#'
#' @keywords internal
set.camera.scores <- function( y, x, t, df, sets ) {
    fit <- model.fit( y, x )
    b <- fit$coefficients
    b[ is.na( b ) ] <- 0
    residual <- y - b %*% t( x )
    z <- sign( t ) * -stats::qnorm( pmax( stats::pt( -abs( t ), df, log.p = TRUE ), -700 ), log.p = TRUE )
    n <- length( z )
    free <- max( min( nrow( x ) - qr( x )$rank, n - 2L ), 1L )
    rows <- lapply( sets, function( s ) {
        m <- length( s$at )
        if ( m < 2L || n - m < 2L ) return( c( NA, NA, NA ) )
        own <- z[ s$at ] * s$sign
        rest <- z[ -s$at ]
        r <- t( residual[ s$at, , drop = FALSE ] * s$sign )
        shared <- crossprod( is.finite( r ) + 0 )
        r <- suppressWarnings( stats::cor( r, use = "pairwise.complete.obs" ) )
        r <- r[ upper.tri( r ) & shared >= 3L ]
        between <- if ( any( is.finite( r ) ) ) max( mean( r, na.rm = TRUE ), 0 ) else 0
        pooled <- ( ( m - 1 ) * stats::var( own ) + ( n - m - 1 ) * stats::var( rest ) ) / ( n - 2 )
        value <- ( mean( own ) - mean( rest ) ) / sqrt( pooled * ( ( 1 + ( m - 1 ) * between ) / m + 1 / ( n - m ) ) )
        c( value, between, 2 * stats::pt( -abs( value ), free ) )
    } )
    out <- as.data.frame( do.call( rbind, rows ) )
    names( out ) <- c( "camera.t", "camera.cor", "camera.P.Value" )
    out
}


# ==============================================================================
# Permutations
# ==============================================================================

#' Labellings that move individuals as a whole
#'
#' @title Individual Relabellings
#'
#' @param codes Group code of each sample.
#' @param block Individual of each sample; each is in one group.
#' @param compared Which samples are of the two groups compared.
#' @param n Most labellings; 0 to only count them.
#'
#' @return List with codes (samples x labellings, the observed one left out)
#'   and total (the number of distinct labellings, the observed one
#'   included); every other labelling when there are no more than \code{n},
#'   else \code{n} at random.
#'
#' @keywords internal
individual.relabellings <- function( codes, block, compared, n ) {
    individuals <- unique( block[ compared ] )
    of <- codes[ compared ][ match( individuals, block[ compared ] ) ]
    group <- max( of )
    total <- choose( length( of ), sum( of == group ) )
    if ( n == 0L ) return( list( codes = NULL, total = total ) )
    chosen <- if ( total - 1 <= n ) {
        sets <- utils::combn( length( of ), sum( of == group ) )
        observed <- apply( sets, 2L, identical, which( of == group ) )
        sets[ , !observed, drop = FALSE ]
    } else replicate( n, sample.int( length( of ), sum( of == group ) ) )
    chosen <- matrix( chosen, sum( of == group ) )
    out <- matrix( codes, length( codes ), ncol( chosen ) )
    for ( j in seq_len( ncol( chosen ) ) )
        out[ compared, j ] <- ifelse( block[ compared ] %in% individuals[ chosen[ , j ] ], group, min( of ) )
    list( codes = out, total = total )
}


#' Null distribution of a comparison
#'
#' @title Enrichment Null
#'
#' @param y Matrix features x samples.
#' @param plan Model of the comparison (\code{\link{enrichment.plans}}).
#' @param other Group compared with the baseline.
#' @param sets See \code{\link{enrichment.scores}}.
#' @param permutations Number of permutations.
#' @param statistic See \code{\link{moderate.statistics}}.
#' @param progress Function of the number of permutations done and their
#'   total.
#'
#' @return List with es and mean.t (permutations x sets).
#'
#' @keywords internal
enrichment.null <- function( y, plan, other, sets, permutations, statistic, progress ) {
    k <- match( other, plan$groups ) - 1L
    compared <- which( plan$codes %in% c( 0L, k ) )
    column <- plan$columns[[ other ]]
    zero <- function( r ) { r[ is.na( r ) ] <- 0; r }
    n <- permutations
    if ( !is.null( plan$block ) ) {
        labels <- individual.relabellings( plan$codes, plan$block, seq_along( plan$codes ) %in% compared, permutations )$codes
        n <- ncol( labels )
    } else if ( !plan$groups.only ) {
        fit <- model.fit( y, plan$x[ , -plan$columns, drop = FALSE ] )
        fitted <- zero( fit$coefficients ) %*% t( plan$x[ , -plan$columns, drop = FALSE ] )
        residual <- y - fitted
        within <- if ( is.null( plan$pairing ) ) list( compared ) else split( compared, plan$pairing[ compared ] )
    }
    es <- mean.t <- matrix( 0, n, length( sets ) )
    size <- if ( plan$groups.only ) enrichment.defaults$chunk else 25L
    for ( first in seq( 1L, n, by = size ) ) {
        done <- seq( first, min( first + size - 1L, n ) )
        if ( plan$groups.only ) {
            codes <- matrix( plan$codes, length( plan$codes ), length( done ) )
            codes[ compared, ] <- apply( codes[ compared, , drop = FALSE ], 2L, sample )
            stats <- group.statistics( y, codes, k, statistic )
        } else {
            each <- lapply( done, function( i ) {
                if ( !is.null( plan$block ) ) {
                    x <- plan$x
                    x[ , plan$columns ] <- outer( labels[ , i ], match( names( plan$columns ), plan$groups ) - 1L, "==" ) + 0
                    return( coefficient.statistics( y, x, column, statistic, plan$covariance ) )
                }
                at <- seq_len( ncol( y ) )
                for ( w in within ) at[ w ] <- w[ sample.int( length( w ) ) ]
                coefficient.statistics( fitted + residual[ , at, drop = FALSE ], plan$x, column, statistic )
            } )
            stats <- list( r = do.call( cbind, lapply( each, `[[`, "r" ) ), t = do.call( cbind, lapply( each, `[[`, "t" ) ) )
        }
        es[ done, ] <- enrichment.scores( zero( stats$r ), sets )
        mean.t[ done, ] <- set.means( stats$t, sets )
        progress( max( done ), n )
    }
    list( es = es, mean.t = mean.t )
}


# ==============================================================================
# Analysis
# ==============================================================================

#' Models of the comparisons
#'
#' @title Enrichment Plans
#'
#' @param design Samples, groups and contrasts (\code{\link{comparison.design}}).
#' @param min.samples,min.group.samples Fewest samples of a comparison and of
#'   each of its groups.
#' @param min.relabellings Fewest distinct labellings of a comparison whose
#'   labels move individual by individual.
#'
#' @return List with plans and blocked (why comparisons are not tested, named
#'   by comparison).  A plan has samples, x (design matrix), columns (group to
#'   column), codes, groups, others (groups compared with the first),
#'   pairing, block and groups.only.
#'
#' @keywords internal
enrichment.plans <- function( design, min.samples, min.group.samples, min.relabellings ) {
    blocked <- character( 0 )
    parts <- if ( design$contrast.mode == "reference" ) list( design$contrasts ) else lapply( design$contrasts, list )
    plans <- lapply( parts, function( contrasts ) {
        base <- contrasts[[ 1L ]][ 1L ]
        keep <- if ( design$contrast.mode == "reference" ) rep( TRUE, length( design$group ) ) else
            design$group %in% contrasts[[ 1L ]]
        group <- design$group[ keep ]
        block <- design$block[ keep ]
        groups <- c( base, setdiff( unique( group ), base ) )
        codes <- match( group, groups ) - 1L
        others <- character( 0 )
        for ( cn in contrasts ) {
            n <- c( sum( group == cn[ 2L ] ), sum( group == base ) )
            name <- sprintf( "%s vs %s", cn[ 2L ], base )
            total <- if ( !is.null( block ) )
                individual.relabellings( codes, block, group %in% cn, 0L )$total
            blocked[ name ] <<- if ( sum( n ) < min.samples || min( n ) < min.group.samples )
                sprintf( "%d and %d samples; the enrichment needs %d in the two groups and %d in each", n[ 1L ], n[ 2L ],
                         as.integer( min.samples ), as.integer( min.group.samples ) ) else
                if ( !is.null( total ) && total < min.relabellings )
                    sprintf( "its individuals can be labelled in only %d ways; %d are needed", as.integer( total ), as.integer( min.relabellings ) ) else NA
            if ( is.na( blocked[[ name ]] ) ) others <- c( others, cn[ 2L ] )
        }
        if ( length( others ) == 0L ) return( NULL )
        pairing <- design$pairing[ keep ]
        covariates <- if ( !is.null( design$covariates ) ) design$covariates[ keep, , drop = FALSE ]
        x <- tryCatch( design.matrix( group, base, pairing, covariates ), error = function( e ) conditionMessage( e ) )
        if ( is.character( x ) ) {
            blocked[ sprintf( "%s vs %s", others, base ) ] <<- x
            return( NULL )
        }
        columns <- attr( x, "group.columns" )
        list( samples = design$samples[ keep ], x = x, columns = columns, codes = codes, groups = groups, others = others,
              pairing = pairing, block = block, groups.only = ncol( x ) == length( groups ) && is.null( block ) )
    } )
    list( plans = Filter( Negate( is.null ), plans ), blocked = blocked[ !is.na( blocked ) ] )
}


#' Immune states that differ between groups of samples
#'
#' @title Immune State Enrichment
#'
#' @description
#' Tests whether the features of each immune state of a library (the abundance
#' of cell types and the markers on them) shift together between groups of
#' samples, by gene set enrichment analysis with permuted sample labels.  The
#' method, the features and the references are described in the file header of
#' \code{enrichment.R}.
#'
#' A comparison needs at least \code{min.samples} samples in its two groups
#' and \code{min.group.samples} in each: with fewer, permuting the labels does
#' not give reliable p-values.
#'
#' @param gating Result of \code{\link{run.autogating}}.
#' @param species Species of the samples, "human" or "mouse", which chooses
#'   the rows of the library.
#' @param library Library (\code{\link{enrichment.library}}).
#' @param statistic What the features are ranked by: "signed.log10p" (the sign
#'   of the difference times -log10 of its p-value) or "moderated.t".
#' @param permutations Number of permutations.
#' @param seed Seed of the permutations.
#' @param min.samples,min.group.samples Fewest samples of a comparison and of
#'   each of its groups.
#' @param min.relabellings When individuals gave several samples and each is in
#'   one group, the fewest distinct ways to label them.
#' @param output.dir Optional directory; the tables are written there as CSV
#'   files and the figures as PNG files.
#' @param progress Optional function called with the fraction done and a
#'   message.
#' @inheritParams differential.statistics
#' @inheritParams match.immune.states
#'
#' @return List with states (one row per state and comparison: n.library rows
#'   of the library, n.tested features, ES, NES, P.Value, adj.P.Val (FDR),
#'   FWER, mean.t with self.P.Value and self.adj.P.Val, camera.t with
#'   camera.P.Value and camera.adj.P.Val, direction "gained" or "lost" in the
#'   group compared with the baseline, leading.edge and note), members (the features of each
#'   state), ranks (the statistics of every feature), matching
#'   (\code{\link{match.immune.states}}), blocked (comparisons not tested),
#'   settings and notes.
#'
#' @seealso \code{\link{match.immune.states}}, \code{\link{enrichment.library}},
#'   \code{\link{differential.statistics}}
#'
#' @export
immune.state.enrichment <- function(
    gating, sample.table, group.column = "group", group.order = NULL, contrast.mode = "reference", reference = NULL,
    pairing.column = NULL, pairing.mode = "auto", covariates = character( 0 ), species = "human",
    library = enrichment.library( species ), anchor = NULL, cell.types = NULL, feature.types = enrichment.feature.types,
    marker.readout = "positivity", statistic = "signed.log10p", permutations = enrichment.defaults$permutations, seed = 42L,
    min.set.size = enrichment.defaults$min.set.size, min.samples = enrichment.defaults$min.samples,
    min.group.samples = enrichment.defaults$min.group.samples, min.relabellings = enrichment.defaults$min.relabellings,
    use.stats.parent = TRUE, min.parent.events = 0L, min.marker.events = ds.defaults$min.marker.events,
    exclude.gating.markers = TRUE, output.dir = NULL, progress = NULL ) {

    statistic <- match.arg( statistic, c( "signed.log10p", "moderated.t" ) )
    permutations <- max( as.integer( permutations ), 100L )
    says <- function( fraction, text ) if ( !is.null( progress ) ) progress( fraction, text )
    design <- comparison.design( gating, sample.table, group.column, group.order, contrast.mode, reference, pairing.column,
                                 pairing.mode, covariates )
    p <- enrichment.plans( design, min.samples, min.group.samples, min.relabellings )
    if ( length( p$plans ) == 0L )
        stop( paste( c( "No comparison can be tested.", sprintf( "%s: %s.", names( p$blocked ), p$blocked ) ), collapse = " " ) )

    says( 0, "Matching the library" )
    matching <- match.immune.states( gating, library, design$samples, anchor, cell.types, feature.types, marker.readout,
                                     min.set.size, use.stats.parent, min.parent.events, min.marker.events, exclude.gating.markers )
    testable <- Filter( function( s ) s$testable, matching$sets )
    if ( length( testable ) == 0L )
        stop( sprintf( "No immune state has %d or more features in these results.", as.integer( min.set.size ) ) )

    label <- stats::setNames( matching$features$label, matching$features$feature )
    states <- members <- ranks <- list()
    n.tests <- sum( lengths( lapply( p$plans, `[[`, "others" ) ) )
    done <- 0L
    test <- function() for ( plan in p$plans ) {
        y <- t( matching$values[ plan$samples, , drop = FALSE ] )
        if ( !is.null( plan$block ) ) {
            rho <- limma::duplicateCorrelation( y, plan$x, block = plan$block )$consensus.correlation
            rho <- if ( is.finite( rho ) ) rho else 0
            plan$covariance <- ifelse( outer( plan$block, plan$block, "==" ), rho, 0 )
            diag( plan$covariance ) <- 1
        }
        for ( other in plan$others ) {
            comparison <- sprintf( "%s vs %s", other, plan$groups[ 1L ] )
            k <- match( other, plan$groups ) - 1L
            all <- coefficient.statistics( y, plan$x, plan$columns[[ other ]], statistic, plan$covariance )
            enough <- function( code ) rowSums( is.finite( y[ , plan$codes == code, drop = FALSE ] ) ) >= enrichment.defaults$min.observed
            use <- enough( 0L ) & enough( k ) & is.finite( all$r[ , 1L ] )
            yu <- y[ use, , drop = FALSE ]
            now <- data.frame( comparison = comparison, feature = rownames( yu ), label = unname( label[ rownames( yu ) ] ),
                               logFC = all$b[ use, 1L ], t = all$t[ use, 1L ], df = all$df[ use, 1L ],
                               statistic = all$r[ use, 1L ], stringsAsFactors = FALSE )
            sets <- lapply( testable, function( s ) {
                s$sign <- s$sign[ names( s$sign ) %in% now$feature ]
                list( at = match( names( s$sign ), now$feature ), sign = unname( s$sign ) )
            } )
            sets <- sets[ lengths( lapply( sets, `[[`, "at" ) ) >= min.set.size ]
            if ( length( sets ) ) {
                r <- matrix( now$statistic )
                es <- as.vector( enrichment.scores( r, sets ) )
                mean.t <- as.vector( set.means( matrix( now$t ), sets ) )
                null <- enrichment.null( yu, plan, other, sets, permutations, statistic, function( i, n )
                    says( ( done + i / n ) / n.tests, sprintf( "%s: %d of %d permutations", comparison, i, n ) ) )
                sums <- lapply( sets, function( s ) running.sum( now$statistic, s$at, s$sign ) )
                lead <- lapply( names( sets ), function( s ) now$label[ sets[[ s ]]$at[ sums[[ s ]]$leading ] ] )
                self <- ( 1 + colSums( abs( null$mean.t ) >= rep( abs( mean.t ), each = nrow( null$mean.t ) ) ) ) / ( 1 + nrow( null$mean.t ) )
                tested <- data.frame( comparison = comparison, immune_state = names( sets ), n.tested = lengths( lapply( sets, `[[`, "at" ) ),
                                      ES = es, null.summary( es, null$es ), mean.t = mean.t, self.P.Value = self,
                                      set.camera.scores( yu, plan$x, now$t, now$df, sets ), direction = ifelse( es >= 0, "gained", "lost" ),
                                      n.leading = lengths( lead ), leading.edge = vapply( lead, paste, "", collapse = "; " ),
                                      stringsAsFactors = FALSE )
                for ( stem in c( "", "self.", "camera." ) )
                    tested[[ paste0( stem, "adj.P.Val" ) ]] <- stats::p.adjust( tested[[ paste0( stem, "P.Value" ) ]], "BH" )
                states[[ comparison ]] <<- tested
                members[[ comparison ]] <<- do.call( rbind, lapply( names( sets ), function( s ) {
                    at <- sets[[ s ]]$at
                    data.frame( comparison = comparison, immune_state = s, now[ at, c( "feature", "label", "logFC", "t", "statistic" ) ],
                                sign = sets[[ s ]]$sign, rank = sums[[ s ]]$position, leading = sums[[ s ]]$leading, stringsAsFactors = FALSE )
                } ) )
            }
            ranks[[ comparison ]] <<- now
            done <<- done + 1L
        }
    }
    seeded.call( seed, test )
    if ( length( states ) == 0L )
        stop( "In no comparison has an immune state enough measured features." )

    # Every state of the library is listed for every comparison.
    states <- do.call( rbind, unname( states ) )
    listed <- expand.grid( immune_state = names( matching$sets ), comparison = names( ranks ), stringsAsFactors = FALSE )
    states <- states[ match( paste( listed$comparison, listed$immune_state ), paste( states$comparison, states$immune_state ) ), ]
    states[ c( "comparison", "immune_state" ) ] <- listed[ c( "comparison", "immune_state" ) ]
    states$n.tested[ is.na( states$n.tested ) ] <- 0L
    states$n.library <- vapply( matching$sets, `[[`, numeric( 1 ), "rows" )[ listed$immune_state ]
    states$note <- vapply( matching$sets, `[[`, "", "note" )[ listed$immune_state ]
    unmeasured <- is.na( states$ES ) & !nzchar( states$note )
    states$note[ unmeasured ] <- "not tested: too few of its features are measured in both groups"
    states <- states[ order( match( states$comparison, names( ranks ) ), states$P.Value ), c( "comparison", "immune_state", "direction",
        "n.library", "n.tested", "ES", "NES", "P.Value", "adj.P.Val", "FWER", "mean.t", "self.P.Value", "self.adj.P.Val",
        "camera.t", "camera.cor", "camera.P.Value", "camera.adj.P.Val", "n.leading", "leading.edge", "note" ) ]
    rownames( states ) <- NULL
    stacked <- function( x ) { x <- do.call( rbind, unname( x ) ); rownames( x ) <- NULL; x }
    out <- list( states = states, members = stacked( members ), ranks = stacked( ranks ), matching = matching, blocked = p$blocked,
                 comparisons = names( ranks ), samples = design$samples, groups = stats::setNames( design$group, design$samples ),
                 settings = list( species = species, statistic = statistic, permutations = permutations, seed = seed,
                                  min.set.size = min.set.size, anchor = matching$anchor, feature.types = feature.types,
                                  marker.readout = marker.readout, pairing.mode = design$pairing.mode ),
                 notes = c( design$notes, matching$notes, if ( length( p$blocked ) )
                     sprintf( "Not tested: %s (%s).", names( p$blocked ), p$blocked ) ) )
    for ( msg in out$notes ) message( msg )
    if ( !is.null( output.dir ) ) write.enrichment( out, output.dir )
    says( 1, "Done" )
    out
}


#' Write the results of an enrichment analysis
#' @title Write Enrichment
#' @param enrichment Result of \code{\link{immune.state.enrichment}} or
#'   \code{\link{trend.enrichment}}.
#' @param dir Output directory (created when missing).
#' @return \code{NULL}, invisibly.
#' @keywords internal
write.enrichment <- function( enrichment, dir ) {
    dir.create( dir, recursive = TRUE, showWarnings = FALSE )
    save <- function( x, name ) utils::write.csv( x, file.path( dir, sprintf( "enrichment_%s.csv", name ) ), row.names = FALSE )
    for ( name in c( "states", "members", "ranks" ) ) save( enrichment[[ name ]], name )
    save( enrichment$matching$matches, "matches" )
    save( enrichment$matching$cell.types, "cell_types" )
    if ( !is.null( enrichment$pattern.states ) ) save( enrichment$pattern.states, "pattern_states" )
    write.enrichment.figures( enrichment, dir )
    invisible( NULL )
}
