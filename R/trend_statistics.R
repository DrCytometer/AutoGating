# trend_statistics.R
#
# Trends of gated populations with a numeric variable (age, days after
# vaccination, any number), as Honeychrome Automated Gating tests them.
#
# Each feature (the log2 odds of a population within its parent, its log2
# odds within an anchor population, or a marker median) is modelled against
# the variable in two ways with limma's moderated linear model:
#
#   curve   does the feature change at all, whatever the shape?  One
#           moderated F test of all columns of the shape: a natural cubic
#           spline (default 2 degrees of freedom, one bend; at least 10
#           samples per degree of freedom), a straight line, or one level per
#           distinct value for designed time courses ("points").  The outer
#           knots of the spline are at the 5th and 95th percentiles, beyond
#           which it is straight, so that a single sample at either end cannot
#           bend it.
#   slope   the direction and rate: the moderated t test of a straight line,
#           in log2 units per unit of the variable, or per doubling when the
#           variable is taken on the log2( t + 1 ) scale.
#
# A feature is called when the curve or the slope passes the false discovery
# rate, each at half the level so the two together keep it, and that test's
# partial R-squared (the share of the variation left by the other terms that
# the variable explains) reaches a minimum.
#
# Groups are adjusted for: the trend is common to them.  With interaction
# and exactly two groups the question is whether the trend differs between
# the groups, and the slope is the difference in slope.  Pairing is kept when
# the variable changes within individuals.  When every individual has a
# single value, pairing would absorb a common trend, so that trend is fitted
# without it, while the interaction keeps it.
#
# Shape patterns.  The curves of the called features, each scaled to mean 0
# and standard deviation 1, are grouped by Ward's hierarchical clustering, so
# features group by the shape of their change whatever its size, and each
# group is named from its mean curve ("rises", "peaks at 27 weeks").  Unless
# given, the number of patterns is the largest one that is reproduced when
# the test is repeated on subsamples of 80% of the samples (mean adjusted
# Rand index, the agreement of two groupings, of at least 0.75).


trend.defaults <- list( df = 2L, boundary = 0.05, min.r2 = 0.1, samples.per.df = 10L, min.samples = 6L,
                        max.point.levels = 6L, min.samples.per.point = 3L, related = 0.5,
                        pattern.range = c( 2L, 8L ), pattern.stability = 0.75, pattern.subsamples = 20L,
                        pattern.fraction = 0.8, composition.pseudocount = 0.5 )


#' Variable on the scale tested
#' @title Trend Scale
#' @param t Values.
#' @param scale "linear" or "log2" (\code{log2( t + 1 )}).
#' @return Numeric vector.
#' @keywords internal
trend.scale <- function( t, scale ) if ( identical( scale, "log2" ) ) log2( t + 1 ) else t


#' Columns of the shape of a trend
#'
#' @title Trend Basis
#'
#' @description
#' Natural cubic spline basis (Hastie, Tibshirani and Friedman, The Elements
#' of Statistical Learning, equations 5.4 and 5.5), centred and
#' orthonormalised on the fitting values; a straight line; or an indicator
#' per distinct value.
#'
#' @param x Fitting values.
#' @param shape "curve", "line" or "points".
#' @param df Degrees of freedom of the curve.
#' @param boundary Quantile of the outer knots.
#'
#' @return List with at (function giving the columns at any values), df and
#'   knots.
#'
#' @keywords internal
trend.basis <- function( x, shape, df = trend.defaults$df, boundary = trend.defaults$boundary ) {
    if ( shape == "points" ) {
        levels <- sort( unique( x ) )
        if ( length( levels ) < 2L ) stop( "The variable has a single value over these samples.", call. = FALSE )
        return( list( df = length( levels ) - 1L, knots = numeric( 0 ), at = function( v )
            matrix( vapply( levels[ -1L ], function( l ) as.numeric( abs( v - l ) <= 1e-8 + 1e-5 * abs( l ) ), numeric( length( v ) ) ),
                    length( v ) ) ) )
    }
    k <- if ( shape == "line" ) 1L else max( 1L, as.integer( df ) )
    b <- if ( shape == "line" ) 0 else boundary
    knots <- unique( unname( stats::quantile( x, seq( b, 1 - b, length.out = k + 1L ) ) ) )
    if ( length( knots ) < 2L ) knots <- unique( range( x ) )
    if ( length( knots ) < 2L ) stop( "The variable has a single value over these samples.", call. = FALSE )
    k <- length( knots ) - 1L
    lo <- knots[ 1L ]
    hi <- knots[ k + 1L ]
    cube <- function( v, knot ) pmax( pmin( pmax( v, lo ), hi ) - knot, 0 )^3 + 3 * max( hi - knot, 0 )^2 * pmax( v - hi, 0 )
    ratio <- function( v, j ) ( cube( v, knots[ j ] ) - cube( v, hi ) ) / ( hi - knots[ j ] )
    raw <- function( v ) {
        if ( k == 1L ) return( matrix( v ) )
        unname( cbind( v, matrix( vapply( seq_len( k - 1L ), function( j ) ratio( v, j ) - ratio( v, k ), numeric( length( v ) ) ), length( v ) ) ) )
    }
    m <- raw( x )
    centre <- colMeans( m )
    r.inv <- solve( qr.R( qr( sweep( m, 2L, centre ) ) ) ) * sqrt( length( x ) )
    list( df = k, knots = knots, at = function( v ) unname( sweep( raw( v ), 2L, centre ) %*% r.inv ) )
}


#' Shape suited to a variable
#' @title Suggested Shape
#' @param values Values of the variable.
#' @return "points" for a designed time course (at most 6 distinct values with
#'   3 or more samples each), else "curve".
#' @keywords internal
suggest.shape <- function( values ) {
    n <- table( values[ is.finite( values ) ] )
    if ( length( n ) >= 2L && length( n ) <= trend.defaults$max.point.levels && min( n ) >= trend.defaults$min.samples.per.point )
        "points" else "curve"
}


#' Model of a trend test
#'
#' @title Trend Design
#'
#' @param time Value of the variable for each sample.
#' @param group Group of each sample.
#' @param variable Name of the variable.
#' @param scale,shape,df,boundary See \code{\link{trend.statistics}} and
#'   \code{\link{trend.basis}}.
#' @param interaction Test whether the trend differs between the two groups.
#' @param baseline Reference group (default: the first).
#' @param pairing Individual of each sample, or \code{NULL}.
#' @param covariates \code{data.frame} of covariates, or \code{NULL}.
#'
#' @return List with rows (samples used), t, x, group, group.levels, pairing,
#'   absorbed (the variable is constant within individuals), basis, S (shape
#'   columns), curve and line (each a list with X and columns), group.columns
#'   and notes.
#'
#' @keywords internal
trend.design <- function( time, group = rep( "all", length( time ) ), variable = "time", scale = "linear", shape = "curve",
                          df = trend.defaults$df, boundary = trend.defaults$boundary, interaction = FALSE, baseline = NULL,
                          pairing = NULL, covariates = NULL ) {
    notes <- character( 0 )
    keep <- is.finite( time ) & ( scale != "log2" | time > -1 )
    if ( any( !keep ) )
        notes <- c( notes, sprintf( "%d sample(s) without a usable value for '%s' were left out.", sum( !keep ), variable ) )
    covariates <- covariates[ setdiff( names( covariates ), variable ) ]
    if ( length( covariates ) ) {
        gone <- keep & !stats::complete.cases( covariates )
        if ( any( gone ) ) notes <- c( notes, sprintf( "%d sample(s) without a value for a covariate were left out.", sum( gone ) ) )
        keep <- keep & !gone
    } else covariates <- NULL
    rows <- which( keep )
    n <- length( rows )
    if ( n < trend.defaults$min.samples )
        stop( sprintf( "Only %d sample(s) have a value for '%s'; a trend needs at least %d.", n, variable, trend.defaults$min.samples ), call. = FALSE )
    t <- time[ rows ]
    x <- trend.scale( t, scale )
    group <- group[ rows ]
    levels <- unique( group )
    if ( !is.null( baseline ) && baseline %in% levels ) levels <- c( baseline, setdiff( levels, baseline ) )
    if ( interaction && length( levels ) != 2L )
        stop( sprintf( "Comparing the trend between groups needs exactly two groups; these samples have %d.", length( levels ) ), call. = FALSE )
    single <- function( p ) all( vapply( split( t, p ), function( v ) length( unique( v ) ) == 1L, logical( 1 ) ) )
    if ( !is.null( pairing ) ) {
        pairing <- pairing[ rows ]
        if ( max( table( pairing ) ) < 2L ) {
            pairing <- NULL
        } else if ( !interaction && single( pairing ) ) {
            notes <- c( notes, sprintf( "Each individual has a single value of '%s', so pairing would absorb the trend; it was fitted without pairing.", variable ) )
            pairing <- NULL
        }
    }
    absorbed <- !is.null( pairing ) && single( pairing )
    X0 <- design.matrix( group, levels[ 1L ], pairing, if ( !is.null( covariates ) ) covariates[ rows, , drop = FALSE ] )
    group.columns <- attr( X0, "group.columns" )
    df.used <- if ( shape == "curve" ) max( 1L, min( as.integer( df ), n %/% trend.defaults$samples.per.df ) ) else df
    if ( shape == "curve" && df.used < df )
        notes <- c( notes, sprintf( "The curve was given %d degree(s) of freedom instead of %d: %d samples allow %d samples for each.",
                                    df.used, as.integer( df ), n, trend.defaults$samples.per.df ) )
    basis <- trend.basis( x, shape, df.used, boundary )
    S <- basis$at( x )
    with.term <- function( columns ) {
        X <- if ( !interaction ) cbind( X0, columns ) else
            cbind( X0, if ( !absorbed ) columns, X0[ , group.columns[[ levels[ 2L ] ]] ] * columns )
        list( X = unname( X ), columns = seq( ncol( X ) - ncol( columns ) + 1L, ncol( X ) ) )
    }
    list( rows = rows, t = t, x = x, group = group, group.levels = levels, pairing = pairing, absorbed = absorbed, basis = basis,
          S = S, curve = with.term( S ), line = with.term( matrix( x - mean( x ) ) ), group.columns = group.columns,
          interaction = interaction, shape = shape, scale = scale, notes = notes )
}


#' Moderated F test of several columns
#' @title Moderated F Test
#' @param values Matrix samples x features.
#' @param X Design matrix.
#' @param columns Columns tested.
#' @return List with fit (\code{limma::eBayes}), F, df1, df2, P.Value and R2
#'   (partial R-squared).
#' @keywords internal
moderated.f.test <- function( values, X, columns ) {
    expr <- t( values )
    rss <- function( f ) ifelse( f$df.residual > 0, f$sigma^2 * f$df.residual, NA_real_ )
    fit <- limma::eBayes( suppressWarnings( limma::lmFit( expr, X ) ) )
    reduced <- suppressWarnings( limma::lmFit( expr, X[ , -columns, drop = FALSE ] ) )
    df1 <- reduced$df.residual - fit$df.residual
    drop <- pmax( rss( reduced ) - rss( fit ), 0 )
    f <- ifelse( df1 > 0 & fit$df.residual > 0, drop / df1 / fit$s2.post, NA_real_ )
    list( fit = fit, F = unname( f ), df1 = unname( ifelse( is.finite( f ), df1, NA_real_ ) ), df2 = unname( fit$df.total ),
          P.Value = unname( stats::pf( f, df1, fit$df.total, lower.tail = FALSE ) ),
          R2 = unname( ifelse( is.finite( f ), drop / rss( reduced ), NA_real_ ) ) )
}


#' Standard error of fitted curves
#' @title Curve Standard Errors
#' @param values Matrix samples x features.
#' @param X Design matrix.
#' @param contrasts Function giving, for the samples a feature was measured
#'   in, a list with columns (of X), C (grid x columns) and extra (variance
#'   added, in units of the residual variance).
#' @param s2 Moderated variance of each feature.
#' @return Matrix features x grid.
#' @keywords internal
curve.errors <- function( values, X, contrasts, s2 ) {
    observed <- is.finite( values )
    pattern <- apply( observed, 2L, function( o ) paste( which( o ), collapse = "," ) )
    out <- NULL
    for ( p in unique( pattern ) ) {
        cols <- which( pattern == p )
        ok <- observed[ , cols[ 1L ] ]
        cn <- contrasts( ok )
        if ( is.null( out ) ) out <- matrix( NA_real_, ncol( values ), nrow( cn$C ) )
        if ( !is.finite( cn$extra ) ) next
        s <- svd( X[ ok, , drop = FALSE ] )
        keep <- s$d > max( s$d ) * 1e-10
        V <- s$v[ , keep, drop = FALSE ] %*% ( t( s$v[ , keep, drop = FALSE ] ) / s$d[ keep ]^2 )
        v <- rowSums( ( cn$C %*% V[ cn$columns, cn$columns, drop = FALSE ] ) * cn$C ) + cn$extra
        out[ cols, ] <- outer( sqrt( s2[ cols ] ), sqrt( pmax( v, 0 ) ) )
    }
    out
}


#' Trend of every feature with a numeric variable
#'
#' @title Trend Test
#'
#' @param values Matrix samples x features on the scale tested.
#' @param time Value of the variable for each sample.
#' @param variable,unit Names for notes and figures.
#' @param ... Design arguments (\code{\link{trend.design}}).
#' @param pval.threshold,min.r2,call See \code{\link{trend.calls}}.
#' @param meta Optional \code{data.frame} merged onto the table by feature.
#' @param grid.points Points the curves are given on.
#'
#' @return List with table (one row per feature), grid (values of the
#'   variable), curves and curve.se (features x grid; the difference between
#'   the groups with an interaction), group.curves and group.curve.se (per
#'   group, for an interaction without pairing), notes and settings.
#'
#' @keywords internal
trend.test <- function( values, time, variable = "time", unit = "", ..., pval.threshold = 0.05,
                        min.r2 = trend.defaults$min.r2, call = "either", meta = NULL, grid.points = 50L ) {
    if ( ncol( values ) < 3L ) stop( "A trend test needs at least three features.", call. = FALSE )
    d <- trend.design( time, variable = variable, ... )
    Y <- values[ d$rows, , drop = FALSE ]
    curve <- moderated.f.test( Y, d$curve$X, d$curve$columns )
    line <- moderated.f.test( Y, d$line$X, d$line$columns )
    j <- d$line$columns
    grid <- if ( d$shape == "points" ) sort( unique( d$t ) ) else seq( min( d$t ), max( d$t ), length.out = grid.points )
    G <- d$basis$at( trend.scale( grid, d$scale ) )
    beta <- unname( curve$fit$coefficients )
    b <- beta[ , d$curve$columns, drop = FALSE ]
    b[ !is.finite( b ) ] <- 0
    s2 <- unname( curve$fit$s2.post )
    second <- d$group == d$group.levels[ min( 2L, length( d$group.levels ) ) ]
    if ( d$interaction ) {
        g <- d$group.columns[[ d$group.levels[ 2L ] ]]
        offset <- beta[ , g ]
        contrasts <- function( ok ) list( columns = c( g, d$curve$columns ), C = cbind( 1, G ), extra = 0 )
    } else {
        offset <- colMeans( Y - d$S %*% t( b ), na.rm = TRUE )
        contrasts <- function( ok ) list( columns = d$curve$columns, C = G, extra = 1 / max( sum( ok ), 1L ) )
    }
    curves <- offset + b %*% t( G )
    curve.se <- curve.errors( Y, d$curve$X, contrasts, s2 )
    failed <- !is.finite( curve$F )
    curves[ failed, ] <- NA_real_
    curve.se[ failed, ] <- NA_real_
    group.curves <- group.curve.se <- NULL
    if ( d$interaction && is.null( d$pairing ) ) {
        k <- length( d$curve$columns )
        main <- d$curve$columns - k
        b.main <- beta[ , main, drop = FALSE ]
        b.main[ !is.finite( b.main ) ] <- 0
        group.curves <- group.curve.se <- list()
        for ( name in d$group.levels ) {
            is.second <- name == d$group.levels[ 2L ]
            inside <- if ( is.second ) second else !second
            bg <- if ( is.second ) b.main + b else b.main
            level <- colMeans( Y[ inside, , drop = FALSE ] - d$S[ inside, , drop = FALSE ] %*% t( bg ), na.rm = TRUE )
            group.curves[[ name ]] <- level + bg %*% t( G )
            group.curve.se[[ name ]] <- curve.errors( Y, d$curve$X, function( ok ) {
                mine <- ok & inside
                C <- sweep( G, 2L, if ( any( mine ) ) colMeans( d$S[ mine, , drop = FALSE ] ) else rep( 0, ncol( G ) ) )
                list( columns = c( main, if ( is.second ) d$curve$columns ), C = if ( is.second ) cbind( C, C ) else C, extra = 1 / sum( mine ) )
            }, s2 )
            group.curves[[ name ]][ failed, ] <- NA_real_
            group.curve.se[[ name ]][ failed, ] <- NA_real_
        }
    }
    at <- function( pick ) apply( curves, 1L, function( v ) if ( all( is.finite( v ) ) ) grid[ pick( v ) ] else NA_real_ )
    span <- function( f ) apply( curves, 1L, f )
    table <- data.frame(
        feature = colnames( values ), n.samples = unname( colSums( is.finite( Y ) ) ), AveExpr = unname( curve$fit$Amean ),
        slope = unname( line$fit$coefficients[ , j ] ), slope.SE = unname( line$fit$stdev.unscaled[ , j ] * sqrt( line$fit$s2.post ) ),
        slope.t = unname( line$fit$t[ , j ] ), slope.P.Value = unname( line$fit$p.value[ , j ] ), R2.line = line$R2,
        F = curve$F, df1 = curve$df1, df2 = curve$df2, P.Value = curve$P.Value, R2 = curve$R2,
        range = span( max ) - span( min ), net.change = curves[ , ncol( curves ) ] - curves[ , 1L ],
        at.max = at( which.max ), at.min = at( which.min ), stringsAsFactors = FALSE )
    if ( !is.null( meta ) ) {
        extra <- setdiff( names( meta ), "feature" )
        table[ extra ] <- meta[ match( table$feature, meta$feature ), extra ]
    }
    list( table = trend.calls( table, pval.threshold, min.r2, call ), grid = grid, curves = curves, curve.se = curve.se,
          group.curves = group.curves, group.curve.se = group.curve.se, notes = d$notes,
          settings = list( variable = variable, unit = unit, scale = d$scale, shape = d$shape, df = d$basis$df, knots = d$basis$knots,
                           boundary = if ( d$shape == "curve" ) list( ... )$boundary %||% trend.defaults$boundary else 0,
                           group.levels = d$group.levels, interaction = d$interaction, paired = !is.null( d$pairing ),
                           samples = rownames( values )[ d$rows ], pval.threshold = pval.threshold, min.r2 = min.r2, call = call ) )
}


#' Which features change with the variable
#'
#' @title Trend Calls
#'
#' @param table Table of \code{\link{trend.test}}.
#' @param pval.threshold FDR level.
#' @param min.r2 Smallest partial R-squared of the test that calls.
#' @param call "either" (curve or slope, each at half the FDR level),
#'   "curve" or "slope".
#'
#' @return \code{table} with adj.P.Val, slope.adj.P.Val, called.by,
#'   significant, curve.only (the curve changes but the straight line does
#'   not) and direction ("up" or "down" from the first value to the last).
#'
#' @keywords internal
trend.calls <- function( table, pval.threshold = 0.05, min.r2 = trend.defaults$min.r2, call = "either" ) {
    table$adj.P.Val <- stats::p.adjust( table$P.Value, "BH" )
    table$slope.adj.P.Val <- stats::p.adjust( table$slope.P.Value, "BH" )
    alpha <- if ( call == "either" ) pval.threshold / 2 else pval.threshold
    yes <- function( v ) !is.na( v ) & v
    curve.hit <- yes( table$adj.P.Val <= alpha & table$R2 >= min.r2 )
    slope.low <- yes( table$slope.adj.P.Val <= alpha )
    slope.hit <- slope.low & yes( table$R2.line >= min.r2 ) & call != "curve"
    table$curve.only <- curve.hit & !slope.low
    if ( call == "slope" ) curve.hit[] <- FALSE
    table$called.by <- ifelse( curve.hit & slope.hit, "both", ifelse( curve.hit, "curve", ifelse( slope.hit, "slope", "" ) ) )
    table$significant <- curve.hit | slope.hit
    change <- ifelse( yes( table$net.change != 0 ), table$net.change, table$slope )
    table$direction <- ifelse( yes( change > 0 ), "up", ifelse( yes( change < 0 ), "down", "" ) )
    table
}


# ---- Shape patterns ----

#' Curves scaled to mean 0 and standard deviation 1
#' @title Scaled Curves
#' @param curves Matrix features x grid.
#' @return Matrix; a flat curve becomes zeros.
#' @keywords internal
scaled.curves <- function( curves ) {
    centred <- curves - rowMeans( curves )
    s <- sqrt( rowMeans( centred^2 ) )
    centred / ifelse( s > 0, s, 1 )
}


#' Group curves by shape
#' @title Cluster Curves
#' @param curves Matrix features x grid.
#' @param k Number of groups.
#' @return Integer vector.
#' @keywords internal
cluster.curves <- function( curves, k ) {
    k <- max( 1L, min( as.integer( k ), nrow( curves ) ) )
    if ( nrow( curves ) < 2L || k == 1L ) return( rep( 1L, nrow( curves ) ) )
    unname( stats::cutree( stats::hclust( stats::dist( scaled.curves( curves ) ), "ward.D2" ), k ) )
}


#' Plain name of a shape
#' @title Pattern Name
#' @param curve Mean scaled curve.
#' @param grid Values of the variable.
#' @param unit Unit of the variable.
#' @return Text such as "rises then levels off" or "peaks at 27 weeks".
#' @keywords internal
pattern.name <- function( curve, grid, unit = "" ) {
    span <- diff( range( curve ) )
    if ( !is.finite( span ) || span <= 0 ) return( "flat" )
    n <- length( curve )
    edge <- max( 1L, round( 0.15 * ( n - 1L ) ) )
    hi <- which.max( curve )
    lo <- which.min( curve )
    ends <- range( curve[ c( 1L, n ) ] )
    inside <- function( i ) i - 1L >= edge && i <= n - edge
    where <- function( i ) trimws( sprintf( "%s %s", format( signif( grid[ i ], 3 ) ), unit ) )
    if ( inside( hi ) && curve[ hi ] - ends[ 2L ] >= 0.35 * span ) return( paste( "peaks at", where( hi ) ) )
    if ( inside( lo ) && ends[ 1L ] - curve[ lo ] >= 0.35 * span ) return( paste( "lowest at", where( lo ) ) )
    net <- curve[ n ] - curve[ 1L ]
    word <- if ( net >= 0 ) "rises" else "falls"
    if ( net == 0 ) return( word )
    early <- ( curve[ n %/% 2L + 1L ] - curve[ 1L ] ) / net
    if ( early >= 0.75 ) paste( word, "then levels off" ) else if ( early <= 0.25 ) paste( word, "late" ) else word
}


#' Give the called features their shape pattern
#' @title Assign Patterns
#' @param test Result of \code{\link{trend.test}}.
#' @param k Number of patterns.
#' @return \code{test} with a pattern column in its table and
#'   settings$patterns (name, n and mean curve of each).
#' @keywords internal
assign.patterns <- function( test, k ) {
    test$table$pattern <- ""
    test$settings$pattern.k <- as.integer( k )
    test$settings$patterns <- list()
    called <- which( test$table$significant & rowSums( !is.finite( test$curves ) ) == 0 )
    if ( length( called ) < 2L ) return( test )
    z <- scaled.curves( test$curves[ called, , drop = FALSE ] )
    group <- cluster.curves( test$curves[ called, , drop = FALSE ], k )
    means <- lapply( sort( unique( group ) ), function( g ) colMeans( z[ group == g, , drop = FALSE ] ) )
    order <- order( vapply( means, which.max, 1L ), vapply( means, which.min, 1L ) )
    names <- vapply( means[ order ], pattern.name, "", grid = test$grid, unit = test$settings$unit )
    repeated <- stats::ave( seq_along( names ), names, FUN = seq_along )
    names <- ifelse( repeated > 1L, sprintf( "%s (%d)", names, repeated ), names )
    for ( i in seq_along( order ) ) {
        members <- called[ group == order[ i ] ]
        test$table$pattern[ members ] <- names[ i ]
        test$settings$patterns[[ i ]] <- list( name = names[ i ], n = length( members ), mean = means[[ order[ i ] ]] )
    }
    test
}


#' Agreement of two groupings
#' @title Adjusted Rand Index
#' @param a,b Group of each element in either grouping.
#' @return 1 for identical groupings, about 0 for no more than chance.
#' @keywords internal
adjusted.rand <- function( a, b ) {
    m <- table( a, b )
    cells <- sum( choose( m, 2 ) )
    rows <- sum( choose( rowSums( m ), 2 ) )
    cols <- sum( choose( colSums( m ), 2 ) )
    expected <- rows * cols / choose( length( a ), 2 )
    top <- ( rows + cols ) / 2 - expected
    if ( top > 0 ) ( cells - expected ) / top else 1
}


#' Number of shape patterns that subsamples reproduce
#' @title Stable Pattern Number
#' @param test Result of \code{\link{trend.test}} on all samples.
#' @param values,time,args What it was made from; \code{args} the other
#'   arguments of \code{\link{trend.test}}.
#' @param seed Seed of the subsamples.
#' @return Number of patterns.
#' @keywords internal
stable.pattern.number <- function( test, values, time, args, seed = 0L ) {
    k.range <- trend.defaults$pattern.range
    called <- which( test$table$significant & rowSums( !is.finite( test$curves ) ) == 0 )
    if ( length( called ) <= k.range[ 1L ] + 1L ) return( k.range[ 1L ] )
    ks <- seq( k.range[ 1L ], min( k.range[ 2L ], length( called ) - 1L ) )
    unit <- as.character( args$pairing %||% rownames( values ) )
    units <- unique( unit )
    size <- max( 2L, round( trend.defaults$pattern.fraction * length( units ) ) )
    chosen <- seeded.call( seed, function() lapply( seq_len( trend.defaults$pattern.subsamples ), function( i ) sample( units, size ) ) )
    agreement <- vapply( chosen, function( u ) {
        keep <- unit %in% u
        part.args <- args
        part.args$meta <- NULL
        for ( a in c( "group", "pairing" ) ) if ( !is.null( args[[ a ]] ) ) part.args[[ a ]] <- args[[ a ]][ keep ]
        if ( !is.null( args$covariates ) ) part.args$covariates <- args$covariates[ keep, , drop = FALSE ]
        part <- tryCatch( do.call( trend.test, c( list( values[ keep, , drop = FALSE ], time[ keep ] ), part.args ) ), error = function( e ) NULL )
        if ( is.null( part ) ) return( rep( NA_real_, length( ks ) ) )
        both <- called[ part$table$significant[ called ] & rowSums( !is.finite( part$curves[ called, , drop = FALSE ] ) ) == 0 ]
        vapply( ks, function( k ) if ( length( both ) <= k ) NA_real_ else
            adjusted.rand( cluster.curves( test$curves[ both, , drop = FALSE ], k ), cluster.curves( part$curves[ both, , drop = FALSE ], k ) ), numeric( 1 ) )
    }, numeric( length( ks ) ) )
    mean.agreement <- rowMeans( matrix( agreement, length( ks ) ), na.rm = TRUE )
    good <- ks[ is.finite( mean.agreement ) & mean.agreement >= trend.defaults$pattern.stability ]
    if ( length( good ) ) max( good ) else ks[ 1L ]
}


# ---- Related variables ----

#' How closely the variable follows other variables
#'
#' @title Related Covariates
#'
#' @description
#' A trend with age may really be one of batch or sample quality when these
#' follow age.  Numeric columns are compared by Pearson's correlation, the
#' others by the square root of the share of the variable's variance that
#' lies between their categories.
#'
#' @param time Value of the variable for each sample.
#' @param columns \code{data.frame} of other variables, or \code{NULL}.
#'
#' @return \code{data.frame} with name, value (0 unrelated, 1 or -1 fixed by
#'   the other) and related (at least 0.5 in size).
#'
#' @keywords internal
related.variables <- function( time, columns ) {
    out <- lapply( names( columns ), function( name ) {
        v <- columns[[ name ]]
        ok <- is.finite( time ) & !is.na( v ) & nzchar( as.character( v ) )
        if ( sum( ok ) < 3L || length( unique( v[ ok ] ) ) < 2L || length( unique( time[ ok ] ) ) < 2L ) return( NULL )
        value <- if ( is.numeric( v ) ) stats::cor( time[ ok ], v[ ok ] ) else {
            centre <- stats::ave( time[ ok ], as.character( v[ ok ] ) )
            sqrt( sum( ( centre - mean( time[ ok ] ) )^2 ) / sum( ( time[ ok ] - mean( time[ ok ] ) )^2 ) )
        }
        data.frame( name = name, value = value, related = abs( value ) >= trend.defaults$related, stringsAsFactors = FALSE )
    } )
    do.call( rbind, out )
}


# ---- Make-up of a gate ----

#' How the make-up of a gate changes with the variable
#'
#' @title Trend Composition
#'
#' @description
#' The populations of one gate and the rest of their parent are fitted
#' together, so that their shares add up to 100% at every value of the
#' variable.  Each part is compared with the average of all parts on a log
#' scale (the centred log-ratio transform of the event counts, half an event
#' added; Aitchison 1986), the trend's shape is fitted to each, and the
#' fitted values are turned back into shares.
#'
#' @param gating Result of \code{\link{run.autogating}}.
#' @param trend Result of \code{\link{trend.statistics}}.
#' @param key Key of a population of the gate.
#'
#' @return List with one element per group (interaction) or one for all
#'   samples: parts, grid, shares (parts x grid), samples, time and observed
#'   (samples x parts).  \code{NULL} when the gate has a single population.
#'
#' @keywords internal
trend.composition <- function( gating, trend, key ) {
    pt <- gating$population.table
    own <- pt[ match( key, pt$key ), ]
    same <- pt[ pt$gate == own$gate & pt$parent.key == own$parent.key & pt$sample %in% trend$settings$samples, , drop = FALSE ]
    keys <- unique( same$key )
    if ( length( keys ) < 2L ) return( NULL )
    samples <- trend$settings$samples
    counts <- matrix( NA_real_, length( samples ), length( keys ), dimnames = list( samples, make.unique( same$label[ match( keys, same$key ) ] ) ) )
    counts[ cbind( match( same$sample, samples ), match( same$key, keys ) ) ] <- same$n.events
    rest <- pmax( same$n.parent[ match( samples, same$sample ) ] - rowSums( counts ), 0 )
    if ( any( rest > 0, na.rm = TRUE ) ) counts <- cbind( counts, Other = rest )
    counts <- counts[ stats::complete.cases( counts ) & rowSums( counts ) > 0, , drop = FALSE ]
    s <- trend$settings
    fit <- function( rows, group ) {
        n <- counts[ rows, , drop = FALSE ]
        lc <- log( n + trend.defaults$composition.pseudocount )
        clr <- lc - rowMeans( lc )
        d <- trend.design( trend$time[ rownames( n ) ], group, s$variable, s$scale, s$shape, s$df, s$boundary )
        Y <- clr[ d$rows, , drop = FALSE ]
        b <- qr.coef( qr( d$curve$X ), Y )[ d$curve$columns, , drop = FALSE ]
        grid <- if ( s$shape == "points" ) sort( unique( d$t ) ) else seq( min( d$t ), max( d$t ), length.out = 50L )
        level <- colMeans( Y - d$S %*% b )
        fitted <- sweep( d$basis$at( trend.scale( grid, s$scale ) ) %*% b, 2L, level, "+" )
        e <- exp( fitted - apply( fitted, 1L, max ) )
        list( parts = colnames( n ), grid = grid, shares = t( e / rowSums( e ) ), samples = rownames( n )[ d$rows ], time = d$t,
              observed = ( n / rowSums( n ) )[ d$rows, , drop = FALSE ] )
    }
    group <- unname( trend$groups[ rownames( counts ) ] )
    if ( s$interaction )
        return( lapply( stats::setNames( nm = s$group.levels ), function( g ) fit( group == g, group[ group == g ] ) ) )
    stats::setNames( list( fit( rep( TRUE, nrow( counts ) ), group ) ), paste( s$group.levels, collapse = ", " ) )
}


# ---- Trend statistics ----

#' Samples of a trend
#'
#' @title Trend Samples
#'
#' @inheritParams trend.statistics
#'
#' @return List with table (rows of the sample table of the gated samples with
#'   a group), group ("all" without groups), time and pairing (\code{NULL}
#'   without a pairing column).
#'
#' @keywords internal
trend.samples <- function( gating, sample.table, variable, group.column = NULL, groups = NULL, pairing.column = NULL,
                           covariates = character( 0 ) ) {
    st <- if ( is.character( sample.table ) )
        utils::read.csv( sample.table, stringsAsFactors = FALSE, check.names = FALSE ) else sample.table
    for ( col in c( "sample", variable, group.column, pairing.column, covariates ) )
        if ( !( col %in% names( st ) ) ) stop( sprintf( "The sample table has no column '%s'.", col ), call. = FALSE )
    st <- st[ st$sample %in% gating$population.table$sample, , drop = FALSE ]
    if ( !is.null( group.column ) ) {
        g <- trimws( as.character( st[[ group.column ]] ) )
        st <- st[ !is.na( g ) & nzchar( g ) & ( is.null( groups ) | g %in% groups ), , drop = FALSE ]
    }
    if ( nrow( st ) == 0L ) stop( "No gated sample has a group.", call. = FALSE )
    list( table = st, group = if ( is.null( group.column ) ) rep( "all", nrow( st ) ) else trimws( as.character( st[[ group.column ]] ) ),
          time = suppressWarnings( as.numeric( st[[ variable ]] ) ),
          pairing = if ( !is.null( pairing.column ) ) as.character( st[[ pairing.column ]] ) )
}


#' Trends of gated populations with a numeric variable
#'
#' @title Trend Statistics
#'
#' @description
#' Tests whether population frequencies (log2 odds within the parent),
#' counts relative to an anchor population and marker medians change with a
#' numeric variable such as age or time after vaccination; the method is
#' described in the file header of \code{trend_statistics.R}.
#'
#' @param variable Numeric column of the sample table.
#' @param unit Unit of the variable, for texts and figures (e.g. "weeks").
#' @param group.column Column holding each sample's group, adjusted for;
#'   \code{NULL} for no groups.
#' @param groups Groups included (default all).
#' @param interaction Test whether the trend differs between the two groups
#'   instead of the trend common to them.
#' @param reference Reference group of the interaction.
#' @param scale "linear", or "log2" for time courses sampled on a doubling
#'   schedule.
#' @param shape "curve", "line" or "points" (each distinct value is a level);
#'   \code{NULL} chooses "points" for a designed time course and "curve"
#'   otherwise.
#' @param df Degrees of freedom of the curve.
#' @param min.r2,call See \code{\link{trend.calls}}.
#' @param run.frequencies Test the frequencies.
#' @param patterns Number of shape patterns the called features are grouped
#'   into; 0 chooses it.
#' @param figures Also write the figures to \code{output.dir}
#'   (\code{\link{write.trend.figures}}).
#' @inheritParams differential.statistics
#'
#' @return List with frequencies, counts and markers (each \code{NULL} or a
#'   list with table, grid, curves, curve.se, group.curves, group.curve.se
#'   and settings), frequency.values (% of the denominator),
#'   frequency.data (log2 odds), count.values, count.data, marker.values,
#'   samples, groups and time (named by sample), pairing, related (other
#'   columns the variable follows), settings and notes.
#'
#' @seealso \code{\link{differential.statistics}}
#'
#' @export
trend.statistics <- function(
    gating, sample.table, variable, unit = "", group.column = NULL, groups = NULL, interaction = FALSE, reference = NULL,
    pairing.column = NULL, covariates = character( 0 ), scale = "linear", shape = NULL, df = trend.defaults$df,
    pval.threshold = ds.defaults$pval.threshold, min.r2 = trend.defaults$min.r2, call = "either",
    run.frequencies = TRUE, use.stats.parent = TRUE, min.parent.events = ds.defaults$min.parent.events,
    run.counts = FALSE, counts.anchor = NULL, run.markers = TRUE, exclude.gating.markers = TRUE,
    min.marker.events = ds.defaults$min.marker.events, patterns = 0L, output.dir = NULL, figures = TRUE ) {

    scale <- match.arg( scale, c( "linear", "log2" ) )
    call <- match.arg( call, c( "either", "curve", "slope" ) )
    if ( !is.null( shape ) ) shape <- match.arg( shape, c( "curve", "line", "points" ) )
    from <- trend.samples( gating, sample.table, variable, group.column, groups, pairing.column, covariates )
    st <- from$table
    group <- from$group
    time <- from$time
    pairing <- from$pairing
    samples <- st$sample
    shape <- shape %||% suggest.shape( time )
    args <- list( variable = variable, unit = unit, group = group, scale = scale, shape = shape, df = df, interaction = interaction,
                  baseline = reference, pairing = pairing,
                  covariates = if ( length( covariates ) ) st[ , covariates, drop = FALSE ], pval.threshold = pval.threshold,
                  min.r2 = min.r2, call = call )
    labels <- unique( gating$population.table[ , c( "key", "label" ) ] )
    names( labels )[ 1L ] <- "feature"
    notes <- character( 0 )
    test <- function( values, meta ) {
        if ( ncol( values ) < 3L ) return( NULL )
        t <- do.call( trend.test, c( list( values, time, meta = meta ), args ) )
        k <- if ( patterns >= 1L ) patterns else stable.pattern.number( t, values, time, args )
        t <- assign.patterns( t, k )
        t$settings$pattern.auto <- patterns < 1L
        notes <<- union( notes, t$notes )
        t
    }

    ft <- if ( run.frequencies || ( run.counts && identical( counts.anchor, "parent" ) ) )
        population.frequency.tables( gating$population.table, samples, use.stats.parent, min.parent.events )
    frequency.data <- if ( run.frequencies ) population.log2.odds( ft$counts, ft$denominators )
    frequencies <- if ( run.frequencies ) test( frequency.data, labels )
    counts <- ct <- count.data <- NULL
    if ( run.counts ) {
        if ( is.null( counts.anchor ) ) counts.anchor <- anchor.population( gating$model$gate.definitions ) %||% "root"
        ct <- if ( counts.anchor == "parent" ) ft else population.anchor.tables( gating$population.table, samples, counts.anchor )
        count.data <- population.log2.odds( ct$counts, ct$denominators )
        counts <- test( count.data, labels )
        notes <- c( notes, if ( is.null( counts ) ) "Fewer than three populations could be tested for counts." else
            sprintf( "Counts are tested as log2 odds within %s.", switch( counts.anchor, root = "all events", parent = "the parent",
                                                                         labels$label[ match( counts.anchor, labels$feature ) ] ) ) )
    }
    markers <- mt <- NULL
    if ( run.markers ) {
        mt <- marker.median.table( gating$medians, gating$population.table, samples, gating$model$gate.definitions,
                                   exclude.gating.markers, min.marker.events )
        markers <- test( mt$values, mt$meta )
        if ( is.null( markers ) ) notes <- c( notes, "Fewer than three marker medians could be tested." )
    }
    first <- frequencies %||% counts %||% markers
    if ( is.null( first ) ) stop( "Nothing could be tested for a trend.", call. = FALSE )
    others <- setdiff( names( st ), c( "filename", "sample", "gate.calculation", variable ) )
    related <- related.variables( time, st[ others ] )
    if ( any( related$related ) )
        notes <- c( notes, sprintf( "'%s' goes together with %s, so a trend may be theirs.", variable,
                                    paste( sprintf( "'%s' (%.2f)", related$name, related$value )[ related$related ], collapse = ", " ) ) )

    out <- list( frequencies = frequencies, frequency.values = if ( run.frequencies ) 100 * ft$counts / ft$denominators,
                 frequency.data = frequency.data, counts = counts, count.values = if ( !is.null( counts ) ) ct$counts,
                 count.data = if ( !is.null( counts ) ) count.data, counts.anchor = if ( !is.null( counts ) ) counts.anchor,
                 markers = markers, marker.values = if ( !is.null( markers ) ) mt$values, samples = samples,
                 groups = stats::setNames( group, samples ), time = stats::setNames( time, samples ),
                 pairing = if ( !is.null( pairing ) ) stats::setNames( pairing, samples ), related = related,
                 settings = first$settings, notes = notes )
    for ( msg in notes ) message( msg )
    if ( !is.null( output.dir ) ) {
        dir.create( output.dir, recursive = TRUE, showWarnings = FALSE )
        for ( kind in c( "frequencies", "counts", "markers" ) ) if ( !is.null( out[[ kind ]] ) )
            utils::write.csv( out[[ kind ]]$table, file.path( output.dir, sprintf( "trend_%s.csv", kind ) ), row.names = FALSE )
        if ( figures ) write.trend.figures( out, output.dir )
    }
    out
}
