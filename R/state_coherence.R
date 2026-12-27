# state_coherence.R
#
# Coherence of immune states and the network of states.  The enrichment asks
# whether a state shifted between two groups; coherence asks whether its
# features move together from donor to donor within a group, in the directions
# the library expects.  If a programme is active to different degrees in
# different donors, a donor with more of one of its features should have more
# (or, where expected, less) of the others.  The network correlates one score
# per donor and state: which programmes rise and fall together.
#
# In each group with at least 20 samples:
#
#   residuals     each feature (log2 odds) is regressed on the covariates
#                 within the group and standardised, so group differences and
#                 covariates cannot make features correlate.
#   background    optional: a sample stained brighter overall crosses every
#                 fixed positivity gate more often.  A marker's background is
#                 the mean of its medians in the populations negative for it
#                 (median share positive below 5%, at least 3 populations);
#                 positivity features of the marker are regressed on it.
#   reliability   the share of a feature's variation between donors that is
#                 not counting noise.  Features below the minimum in either
#                 group of a comparison are left out of it.
#   coherence     the mean over pairs of a state's features of the rank
#                 correlation, signed by the expected directions, without
#                 pairs that the gate tree forces to correlate; the 95%
#                 interval comes from resampling donors.
#   network       a donor's score for a state is the mean of its signed
#                 standardised residuals; an edge is the rank correlation of
#                 two states' scores, without the features they share.
#
# Two groups are compared by relabelling their samples (within pairs when
# paired): the difference in coherence, and for each edge the difference of
# the correlations on Fisher's z scale.


coherence.defaults <- list( min.group.samples = 20L, few.samples = 40L, min.reliability = 0.3, negative.share = 0.05,
                            min.negative = 3L, min.joint = 20L, min.pairs = 3L, min.background = 10L, bootstrap = 1000L,
                            relabellings = 2000L, max.relabellings = 20000L, edge.fdr = 0.05 )


#' Standardised ranks of the columns of a matrix
#' @title Rank Columns
#' @param x Matrix with missing values.
#' @return Matrix with mean 0 and variance 1 per column (divisor n), 0 where
#'   missing.
#' @keywords internal
rank.columns <- function( x ) {
    r <- apply( x, 2L, function( v ) {
        ok <- !is.na( v )
        n <- sum( ok )
        out <- numeric( length( v ) )
        if ( n > 1L ) out[ ok ] <- ( rank( v[ ok ] ) - ( n + 1 ) / 2 ) / sqrt( ( n^2 - 1 ) / 12 )
        out
    } )
    matrix( r, nrow( x ) )
}


#' Rank correlation over the samples two features share
#' @title Rank Correlation
#' @param x Matrix samples x features with missing values.
#' @param min.joint Fewest shared samples.
#' @return List with r and n (features x features).
#' @keywords internal
rank.correlation <- function( x, min.joint = coherence.defaults$min.joint ) {
    a <- rank.columns( x )
    m <- !is.na( x ) + 0
    s <- crossprod( a^2, m )
    n <- crossprod( m )
    r <- crossprod( a ) / sqrt( s * t( s ) )
    r[ n < min.joint ] <- NA_real_
    diag( r ) <- 1
    list( r = r, n = n )
}


#' Pairs of features that the gate tree makes correlate
#'
#' @title Structural Pairs
#'
#' @description
#' Abundances of a population and one it is gated from; one population as two
#' kinds of feature; shares or abundances of populations of one gate, which
#' are forced apart; and positivity for one marker in the same or nested
#' populations.
#'
#' @param meta Features (type, key, parent, marker).
#' @param kinds Table of \code{\link{population.kinds}}.
#'
#' @return Logical matrix features x features.
#'
#' @keywords internal
structural.pairs <- function( meta, kinds ) {
    n <- nrow( meta )
    gate <- vapply( strsplit( kinds$key, "/", fixed = TRUE ), `[[`, "", 1L )
    family <- stats::setNames( paste( gate, kinds$parent, sep = "\r" ), kinds$key )
    several <- names( which( table( family ) > 1L ) )
    above <- lapply( stats::setNames( nm = unique( c( meta$key, setdiff( meta$parent, "root" ) ) ) ), function( k ) ancestor.keys( kinds, k ) )
    is.above <- function( a, b ) a != "root" && b != "root" && a %in% above[[ b ]]
    out <- matrix( FALSE, n, n )
    for ( i in seq_len( n ) ) for ( j in seq_len( i - 1L ) ) {
        a <- meta[ i, ]
        b <- meta[ j, ]
        linked <- if ( a$key == b$key && a$type != b$type ) TRUE else
            if ( a$type == "positivity" && b$type == "positivity" )
                nzchar( a$marker ) && a$marker == b$marker && ( a$parent == b$parent || is.above( a$parent, b$parent ) || is.above( b$parent, a$parent ) )
            else if ( a$type == b$type )
                ( a$type == "abundance" && ( is.above( a$key, b$key ) || is.above( b$key, a$key ) ) ) ||
                    ( family[[ a$key ]] == family[[ b$key ]] && family[[ a$key ]] %in% several )
            else FALSE
        out[ i, j ] <- out[ j, i ] <- linked
    }
    out
}


#' Events and denominators behind the enrichment's proportions
#' @title Feature Counts
#' @param gating Result of \code{\link{run.autogating}}.
#' @param samples Samples.
#' @param meta Features (feature, type, key).
#' @param anchor Anchor population of the abundances.
#' @param use.stats.parent,min.parent.events See
#'   \code{\link{population.frequency.tables}}.
#' @return List with counts and denominators (samples x features).
#' @keywords internal
feature.counts <- function( gating, samples, meta, anchor, use.stats.parent = TRUE, min.parent.events = 0L ) {
    share <- population.frequency.tables( gating$population.table, samples, use.stats.parent, min.parent.events )
    total <- population.anchor.tables( gating$population.table, samples, anchor )
    take <- function( what ) vapply( seq_len( nrow( meta ) ), function( i ) {
        from <- if ( meta$type[ i ] == "abundance" ) total else share
        if ( meta$key[ i ] %in% colnames( from$counts ) ) unname( from[[ what ]][ , meta$key[ i ] ] ) else rep( NA_real_, length( samples ) )
    }, numeric( length( samples ) ) )
    shape <- function( m ) matrix( m, length( samples ), dimnames = list( samples, meta$feature ) )
    list( counts = shape( take( "counts" ) ), denominators = shape( take( "denominators" ) ) )
}


#' Coherence and network of immune states in one group
#'
#' @title State Relations
#'
#' @param z Matrix samples x features of standardised residuals.
#' @param plan List made by \code{\link{state.coherence}}: w (features x
#'   states, the signs), pairs (list of matrices of allowed pairs with their
#'   sign), shared (state pairs with shared features and their weights).
#' @param network Also correlate the states.
#'
#' @return List with coherence, pairs (used), r and n (states x states).
#'
#' @keywords internal
state.relations <- function( z, plan, network = TRUE ) {
    r <- rank.correlation( z )$r
    values <- r[ plan$at ] * plan$sign
    ok <- !is.na( values )
    n.pairs <- tabulate( plan$state[ ok ], ncol( plan$w ) )
    total <- vapply( split( values[ ok ], factor( plan$state[ ok ], levels = seq_len( ncol( plan$w ) ) ) ), sum, numeric( 1 ) )
    coherence <- unname( ifelse( n.pairs >= coherence.defaults$min.pairs, total / n.pairs, NA_real_ ) )
    if ( !network ) return( list( coherence = coherence, pairs = n.pairs ) )
    zero <- z
    zero[ is.na( zero ) ] <- 0
    seen <- !is.na( z ) + 0
    score <- function( w ) {
        s <- ( zero %*% w ) / ( seen %*% abs( w ) )
        s[ !is.finite( s ) ] <- NA_real_
        s
    }
    net <- rank.correlation( score( plan$w ), 3L )
    if ( nrow( plan$shared ) ) {
        one <- score( plan$w.first )
        two <- score( plan$w.second )
        a <- rank.columns( one )
        b <- rank.columns( two )
        m <- !is.na( one ) & !is.na( two )
        both <- colSums( a * b ) / sqrt( colSums( a^2 * m ) * colSums( b^2 * m ) )
        both[ colSums( m ) < 3L | !is.finite( both ) ] <- NA_real_
        net$r[ plan$shared ] <- net$r[ plan$shared[ , 2:1, drop = FALSE ] ] <- both
        net$n[ plan$shared ] <- net$n[ plan$shared[ , 2:1, drop = FALSE ] ] <- colSums( m )
    }
    list( coherence = coherence, pairs = n.pairs, r = net$r, n = net$n )
}


#' Coherence of immune states and their network
#'
#' @title State Coherence
#'
#' @description
#' Whether the features of each immune state move together from donor to donor
#' within a group, whether that differs between groups, and which states rise
#' and fall together; see the file header of \code{state_coherence.R}.
#'
#' @param enrichment Result of \code{\link{immune.state.enrichment}}, whose
#'   samples, groups, library matching and settings are used.
#' @param variable Optional numeric column taken out of the features within
#'   each group, e.g. age.
#' @param background Adjust positivity features for the marker's background.
#' @param min.reliability Smallest reliability of a feature in both groups.
#' @param min.group.samples Fewest samples of a group.
#' @param relabellings Relabellings of the comparisons; raised when needed
#'   for an edge of the network to reach an FDR of 0.05.
#' @param bootstrap Resamplings of the donors for the intervals.
#' @inheritParams immune.state.enrichment
#'
#' @return List with coherence (one row per comparison and state), edges (one
#'   per comparison and pair of states), members (features of each state,
#'   whether they were used and why not), residuals (samples x features),
#'   groups, comparisons, blocked, settings and notes.
#'
#' @seealso \code{\link{immune.state.enrichment}}
#'
#' @export
state.coherence <- function(
    gating, sample.table, enrichment, group.column = "group", group.order = NULL, contrast.mode = "reference", reference = NULL,
    pairing.column = NULL, pairing.mode = "auto", covariates = character( 0 ), variable = NULL, background = TRUE,
    min.reliability = coherence.defaults$min.reliability, min.group.samples = coherence.defaults$min.group.samples,
    relabellings = coherence.defaults$relabellings, bootstrap = coherence.defaults$bootstrap, use.stats.parent = TRUE,
    min.parent.events = 0L, min.marker.events = ds.defaults$min.marker.events, exclude.gating.markers = TRUE, seed = 42L,
    output.dir = NULL, progress = NULL ) {

    says <- function( fraction, text ) if ( !is.null( progress ) ) progress( fraction, text )
    st <- if ( is.character( sample.table ) )
        utils::read.csv( sample.table, stringsAsFactors = FALSE, check.names = FALSE ) else sample.table
    design <- comparison.design( gating, st, group.column, group.order, contrast.mode, reference, pairing.column, pairing.mode,
                                 union( covariates, variable ) )
    notes <- design$notes
    size <- table( factor( design$group, levels = design$group.levels ) )
    large <- names( size )[ size >= min.group.samples ]
    name.of <- function( cn ) sprintf( "%s vs %s", cn[ 2L ], cn[ 1L ] )
    fits <- vapply( design$contrasts, function( cn ) all( cn %in% large ), logical( 1 ) )
    blocked <- vapply( design$contrasts[ !fits ], function( cn ) sprintf( "%s: coherence needs at least %d samples in each group (%s)", name.of( cn ),
        as.integer( min.group.samples ), paste( cn, size[ cn ], collapse = ", " ) ), "" )
    if ( !any( fits ) ) stop( paste( blocked, collapse = ". " ), call. = FALSE )
    contrasts <- design$contrasts[ fits ]
    for ( g in large[ size[ large ] < coherence.defaults$few.samples ] )
        notes <- c( notes, sprintf( "%s: %d samples; below %d only large differences in coherence can be detected.", g, size[[ g ]], coherence.defaults$few.samples ) )

    # ---- Features ----
    says( 0, "Building features" )
    own <- design$group %in% large
    samples <- design$samples[ own ]
    group <- design$group[ own ]
    kinds <- population.kinds( gating$model$gate.definitions )
    anchor <- enrichment$settings$anchor
    f <- enrichment.features( gating, samples, kinds, anchor, enrichment.feature.types, use.stats.parent, min.parent.events,
                              min.marker.events, exclude.gating.markers )
    kept <- collapse.features( f$values )$kept == f$meta$feature
    values <- f$values[ , kept, drop = FALSE ]
    meta <- f$meta[ kept, , drop = FALSE ]
    rownames( meta ) <- meta$feature
    sets <- lapply( Filter( function( s ) s$testable, enrichment$matching$sets ), `[[`, "sign" )
    medians <- lapply( sets, function( s ) s[ startsWith( names( s ), "marker:" ) ] )
    sets <- lapply( sets, function( s ) s[ names( s ) %in% colnames( values ) & !startsWith( names( s ), "marker:" ) ] )
    members <- unique( unlist( lapply( sets, names ) ) )
    if ( length( members ) < 3L ) stop( "Fewer than three features of the immune states are proportions.", call. = FALSE )
    n.states <- length( sets )
    counted <- feature.counts( gating, samples, meta[ members, ], anchor, use.stats.parent, min.parent.events )
    negative <- list()
    if ( background ) {
        positive <- meta[ meta$type == "positivity", , drop = FALSE ]
        pc <- feature.counts( gating, samples, positive, anchor, use.stats.parent, min.parent.events )
        share <- apply( pc$counts / pc$denominators, 2L, stats::median, na.rm = TRUE )
        for ( m in setdiff( unique( meta[ members, "marker" ][ meta[ members, "type" ] == "positivity" ] ), "" ) ) {
            parents <- positive$parent[ positive$marker == m & share[ positive$feature ] %in% share[ is.finite( share ) & share < coherence.defaults$negative.share ] ]
            at <- meta$feature[ meta$type == "marker" & meta$marker == m & meta$key %in% parents ]
            if ( length( at ) >= coherence.defaults$min.negative ) negative[[ m ]] <- at
        }
    }

    # ---- Residuals and reliability ----
    residuals.of <- function( y, X ) apply( y, 2L, function( v ) {
        ok <- is.finite( v )
        out <- rep( NA_real_, length( v ) )
        if ( sum( ok ) > ncol( X ) + 1L ) out[ ok ] <- qr.resid( qr( X[ ok, , drop = FALSE ] ), v[ ok ] )
        out
    } )
    standard <- function( r ) sweep( sweep( r, 2L, colMeans( r, na.rm = TRUE ) ), 2L, apply( r, 2L, stats::sd, na.rm = TRUE ), "/" )
    z <- matrix( NA_real_, length( samples ), length( members ), dimnames = list( samples, members ) )
    reliability <- matrix( 0, length( members ), length( large ), dimnames = list( members, large ) )
    adjusted <- character( 0 )
    for ( g in large ) {
        rows <- which( group == g )
        X <- unclass( design.matrix( group[ rows ], g, NULL, if ( !is.null( design$covariates ) ) design$covariates[ which( own )[ rows ], , drop = FALSE ] ) )
        r <- residuals.of( values[ rows, members, drop = FALSE ], X )
        for ( m in names( negative ) ) {
            level <- rowMeans( standard( residuals.of( values[ rows, negative[[ m ]], drop = FALSE ], X ) ), na.rm = TRUE )
            for ( j in which( meta[ members, "type" ] == "positivity" & meta[ members, "marker" ] == m ) ) {
                ok <- is.finite( r[ , j ] ) & is.finite( level )
                if ( sum( ok ) < coherence.defaults$min.background ) next
                r[ ok, j ] <- qr.resid( qr( cbind( 1, level[ ok ] ) ), r[ ok, j ] )
                adjusted <- union( adjusted, members[ j ] )
            }
        }
        n <- counted$counts[ rows, , drop = FALSE ]
        d <- counted$denominators[ rows, , drop = FALSE ]
        d[ is.na( n ) | !is.na( d ) & d <= 0 ] <- NA_real_
        events <- colSums( d, na.rm = TRUE )
        p <- pmin( pmax( colSums( ifelse( is.na( d ), 0, n ) ) / events, 0.5 / pmax( events, 1 ) ), 1 - 1e-12 )
        noise <- 1 / sweep( d, 2L, p * ( 1 - p ), "*" ) / log( 2 )^2
        noise[ is.na( r ) ] <- NA_real_
        rel <- 1 - colMeans( noise, na.rm = TRUE ) / apply( r, 2L, stats::var, na.rm = TRUE )
        reliability[ , g ] <- ifelse( is.finite( rel ), pmax( rel, 0 ), 0 )
        z[ rows, ] <- standard( r )
    }

    # ---- Comparisons ----
    allowed <- !structural.pairs( meta[ members, ], kinds )
    n.pairs <- n.states * ( n.states - 1 ) / 2
    n.relabel <- as.integer( min( max( relabellings, ceiling( n.pairs / coherence.defaults$edge.fdr ) ), coherence.defaults$max.relabellings ) )
    if ( n.relabel > relabellings )
        notes <- c( notes, sprintf( "%d relabellings were made, so that an edge of the network can reach an FDR of %g among the %d pairs of states.",
                                    n.relabel, coherence.defaults$edge.fdr, as.integer( n.pairs ) ) )
    lineage <- vapply( sets, function( s ) {
        k <- ifelse( meta[ names( s ), "type" ] == "positivity", meta[ names( s ), "parent" ], meta[ names( s ), "key" ] )
        l <- enrichment$matching$cell.types[ k, "lineage" ]
        l <- table( l[ !is.na( l ) & nzchar( l ) ] )
        if ( length( l ) ) names( l )[ which.max( l ) ] else ""
    }, "" )
    steps <- length( contrasts )
    compare <- function( i ) {
        cn <- contrasts[[ i ]]
        comparison <- name.of( cn )
        use <- members[ reliability[ , cn[ 1L ] ] >= min.reliability & reliability[ , cn[ 2L ] ] >= min.reliability ]
        w <- vapply( sets, function( s ) { v <- numeric( length( members ) ); s <- s[ names( s ) %in% use ]; v[ match( names( s ), members ) ] <- s; v },
                     numeric( length( members ) ) )
        pairs <- do.call( rbind, lapply( seq_len( n.states ), function( s ) {
            at <- which( w[ , s ] != 0 )
            if ( length( at ) < 2L ) return( NULL )
            p <- t( utils::combn( at, 2L ) )
            p <- p[ allowed[ p ], , drop = FALSE ]
            if ( nrow( p ) ) cbind( p, s, w[ p[ , 1L ], s ] * w[ p[ , 2L ], s ] )
        } ) )
        if ( is.null( pairs ) ) pairs <- matrix( 0, 0L, 4L )
        common <- crossprod( w != 0 )
        shared <- which( upper.tri( common ) & common > 0, arr.ind = TRUE )
        plan <- list( w = w, at = pairs[ , 1:2, drop = FALSE ], state = pairs[ , 3L ], sign = pairs[ , 4L ], shared = unname( shared ),
                      w.first = w[ , shared[ , 1L ], drop = FALSE ] * ( w[ , shared[ , 2L ], drop = FALSE ] == 0 ),
                      w.second = w[ , shared[ , 2L ], drop = FALSE ] * ( w[ , shared[ , 1L ], drop = FALSE ] == 0 ) )
        any.value <- rowSums( is.finite( z ) ) > 0
        a <- which( group == cn[ 2L ] & any.value )
        b <- which( group == cn[ 1L ] & any.value )
        individual <- if ( !is.null( pairing.column ) ) as.character( st[[ pairing.column ]] )[ match( samples, st$sample ) ]
        partner <- if ( is.null( individual ) ) integer( 0 ) else vapply( a, function( r ) {
            same <- b[ individual[ b ] %in% individual[ r ] ]
            if ( !is.na( individual[ r ] ) && nzchar( individual[ r ] ) && length( same ) == 1L ) same else NA_integer_
        }, integer( 1 ) )
        paired <- any( !is.na( partner ) )
        both <- function( ra, rb ) {
            one <- state.relations( z[ ra, , drop = FALSE ], plan )
            two <- state.relations( z[ rb, , drop = FALSE ], plan )
            fisher <- function( r ) atanh( pmin( pmax( r, -0.999 ), 0.999 ) )
            list( a = one, b = two, difference = one$coherence - two$coherence, dz = ( fisher( one$r ) - fisher( two$r ) )[ upper.tri( one$r ) ] )
        }
        seen <- both( a, b )
        beyond.c <- numeric( n.states )
        beyond.z <- numeric( n.pairs )
        count <- function( null, now ) { x <- abs( null ) >= abs( now ) - 1e-12; x[ is.na( x ) ] <- FALSE; x }
        for ( k in seq_len( n.relabel ) ) {
            if ( paired ) {
                flip <- !is.na( partner ) & stats::runif( length( a ) ) < 0.5
                ra <- ifelse( flip, partner, a )
                rb <- b
                rb[ match( partner[ flip ], b ) ] <- a[ flip ]
            } else {
                mixed <- sample( c( a, b ) )
                ra <- mixed[ seq_along( a ) ]
                rb <- mixed[ -seq_along( a ) ]
            }
            null <- both( ra, rb )
            beyond.c <- beyond.c + count( null$difference, seen$difference )
            beyond.z <- beyond.z + count( null$dz, seen$dz )
            if ( k %% 50L == 0L ) says( ( i - 1 + 0.8 * k / n.relabel ) / steps, sprintf( "%s: %d of %d relabellings", comparison, k, n.relabel ) )
        }
        interval <- function( rows ) {
            draws <- vapply( seq_len( bootstrap ), function( k )
                state.relations( z[ sample( rows, replace = TRUE ), , drop = FALSE ], plan, network = FALSE )$coherence, numeric( n.states ) )
            apply( matrix( draws, n.states ), 1L, stats::quantile, c( 0.025, 0.975 ), na.rm = TRUE )
        }
        says( ( i - 0.2 ) / steps, sprintf( "%s: intervals", comparison ) )
        ia <- interval( a )
        ib <- interval( b )
        p <- ifelse( is.finite( seen$difference ), ( 1 + beyond.c ) / ( 1 + n.relabel ), NA_real_ )
        coherence <- data.frame( comparison = comparison, immune_state = names( sets ), lineage = unname( lineage ), group = cn[ 2L ], baseline = cn[ 1L ],
            n.group = length( a ), n.baseline = length( b ), n.features = lengths( sets ), n.used = unname( colSums( w != 0 ) ),
            n.pairs = pmin( seen$a$pairs, seen$b$pairs ), coherence.group = seen$a$coherence, low.group = ia[ 1L, ], high.group = ia[ 2L, ],
            coherence.baseline = seen$b$coherence, low.baseline = ib[ 1L, ], high.baseline = ib[ 2L, ], difference = seen$difference,
            P.Value = p, adj.P.Val = stats::p.adjust( p, "BH" ), paired = paired, stringsAsFactors = FALSE )
        rownames( coherence ) <- NULL
        up <- which( upper.tri( common ), arr.ind = TRUE )
        r.test <- function( g ) {
            r <- g$r[ up ]
            n <- g$n[ up ]
            2 * stats::pt( -abs( r * sqrt( pmax( n - 2, 0 ) / pmax( 1 - r^2, 1e-12 ) ) ), pmax( n - 2, 1 ) )
        }
        pz <- ifelse( is.finite( seen$dz ), ( 1 + beyond.z ) / ( 1 + n.relabel ), NA_real_ )
        edges <- data.frame( comparison = comparison, state.1 = names( sets )[ up[ , 1L ] ], state.2 = names( sets )[ up[ , 2L ] ],
            n.shared = common[ up ], r.group = seen$a$r[ up ], adj.P.Val.group = stats::p.adjust( r.test( seen$a ), "BH" ), r.baseline = seen$b$r[ up ],
            adj.P.Val.baseline = stats::p.adjust( r.test( seen$b ), "BH" ), dz = seen$dz, P.Value = pz, adj.P.Val = stats::p.adjust( pz, "BH" ),
            stringsAsFactors = FALSE )
        list( coherence = coherence, edges = edges, members = do.call( rbind, lapply( names( sets ), function( s ) {
            features <- names( sets[[ s ]] )
            left <- names( medians[[ s ]] )
            rows <- c( features, left )
            if ( length( rows ) == 0L ) return( NULL )
            data.frame( comparison = comparison, immune_state = s, feature = rows, label = enrichment$matching$features[ rows, "label" ],
                sign = c( sets[[ s ]], medians[[ s ]] ), reliability.group = c( reliability[ features, cn[ 2L ] ], rep( NA, length( left ) ) ),
                reliability.baseline = c( reliability[ features, cn[ 1L ] ], rep( NA, length( left ) ) ),
                background.adjusted = rows %in% adjusted, used = rows %in% use,
                reason = c( ifelse( features %in% use, "", sprintf( "reliability below %g", min.reliability ) ),
                            rep( "marker medians are not used for coherence", length( left ) ) ), row.names = NULL, stringsAsFactors = FALSE )
        } ) ) )
    }
    if ( is.null( rownames( enrichment$matching$features ) ) || !all( members %in% rownames( enrichment$matching$features ) ) )
        rownames( enrichment$matching$features ) <- enrichment$matching$features$feature
    each <- suppressWarnings( seeded.call( seed, function() lapply( seq_along( contrasts ), compare ) ) )
    stacked <- function( what ) do.call( rbind, lapply( each, `[[`, what ) )
    out <- list( coherence = stacked( "coherence" ), edges = stacked( "edges" ), members = stacked( "members" ), residuals = z,
                 groups = stats::setNames( group, samples ), comparisons = vapply( contrasts, name.of, "" ), blocked = blocked,
                 settings = list( background = background, markers.with.background = length( negative ), min.reliability = min.reliability,
                                  relabellings = n.relabel, bootstrap = bootstrap, seed = seed, covariates = union( covariates, variable ) ),
                 notes = c( notes, blocked ) )
    for ( msg in out$notes ) message( msg )
    if ( !is.null( output.dir ) ) {
        dir.create( output.dir, recursive = TRUE, showWarnings = FALSE )
        for ( name in c( "coherence", "edges", "members" ) )
            utils::write.csv( out[[ name ]], file.path( output.dir, sprintf( "coherence_%s.csv", c( coherence = "states", edges = "network", members = "members" )[[ name ]] ) ),
                              row.names = FALSE )
        write.coherence.figures( out, output.dir )
    }
    says( 1, "Done" )
    out
}
