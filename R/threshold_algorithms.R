# threshold_algorithms.R
#
# One-dimensional threshold algorithms on the transformed (display) scale,
# as in Honeychrome Automated Gating.
#
#   tail     the negative population is assumed symmetric about its peak
#            (the tallest density peak in the lower half of the range, so a
#            positive population larger than the negatives is not taken
#            for them); the events below the peak are mirrored to model
#            it, and the threshold leaves a fraction tail.fraction of that
#            population above it.
#   robust_tail  as tail, but the spread of the negative population is
#            estimated from the whole of its lower side, by a robust line
#            through its quantiles, instead of from its lowest events.
#   positive_tail  robust_tail turned round, for a marker that nearly all
#            events carry: the lower edge of the positive population.
#   blend    a weighted mean of robust_tail and a 2-component mixture:
#            nearer the mixture the better its two components separate.
#   mixture  a Gaussian mixture (2 or 3 components, unequal variances) is
#            fitted; the threshold is where two components are equally
#            dense: the lowest and highest ("outer"), the lowest two
#            ("lower") or the highest two ("upper").
#   upper_edge  robust_tail read from the upper side of the peak: the upper edge
#            of cells that are nearly all negative, such as naive T cells for an
#            activation marker.  Their lower side can be wider or narrower.
#   kde_min  the lowest point of the density between its two highest
#            peaks; bimodal is the same rule.
#   otsu     the histogram split that maximises the between-class variance
#            (Otsu 1979).
#
# Kernel densities use a Gaussian kernel with Scott's bandwidth on 512
# points spanning the data; above 20,000 events the events are linearly
# binned on a finer grid and convolved with the kernel (agrees with the
# exact sum to about 1e-5 of the peak).
#
# The mixture is fitted by expectation-maximisation, initialised from a
# one-dimensional k-means started at evenly spaced quantiles, stopping when
# the mean log-likelihood changes by less than 1e-3 (as scikit-learn's
# GaussianMixture). It does not reproduce scikit-learn's random k-means++
# start, so thresholds can differ from Honeychrome's in the last digits of
# a converged fit.


# Settings of threshold.naive().  min.events: fewest cells on the side with the
# naive cells; peak, other.peak: lowest density peak counted among these cells and
# among the others, as a share of the highest; peak.events: with fewer cells than
# peak.events / peak, a memory peak counts from the share peak.events / cells, so that
# a few stray cells do not make one; below: spreads of the memory cells
# between their peak and that of the naive ones; main: lowest peak that counts as
# naive, as a share of the highest of these; tail: share of the naive cells beyond
# the furthest threshold; groups: place of the upper mixture component between the
# naive (0) and the memory peak (1) up to which the edge, and from which the mixture,
# is used.
ag.naive <- list(
    min.events  = 50L,
    peak        = 0.05,
    other.peak  = 0.25,
    peak.events = 100L,
    below       = 2,
    main        = 0.5,
    tail        = 0.01,
    groups      = c( 0.4, 0.6 )
)


#' Drop events outside interior quantiles
#'
#' @title Trim Events
#'
#' @param data Numeric vector or matrix.
#' @param q Quantile; events outside \eqn{[Q_q, Q_{1-q}]} on any column are
#'   dropped.
#'
#' @return The trimmed vector or matrix.
#'
#' @keywords internal
trim.events <- function( data, q = 0.001 ) {
    if ( q <= 0 || NROW( data ) == 0L )
        return( data )
    if ( is.null( dim( data ) ) ) {
        lo <- stats::quantile( data, q, names = FALSE )
        hi <- stats::quantile( data, 1 - q, names = FALSE )
        return( data[ data >= lo & data <= hi ] )
    }
    keep <- rep( TRUE, nrow( data ) )
    for ( j in seq_len( ncol( data ) ) ) {
        lo <- stats::quantile( data[ , j ], q, names = FALSE )
        hi <- stats::quantile( data[ , j ], 1 - q, names = FALSE )
        keep <- keep & data[ , j ] >= lo & data[ , j ] <= hi
    }
    data[ keep, , drop = FALSE ]
}


#' Restrict values to a window of their range
#'
#' @title Crop to Region
#'
#' @param col Numeric vector.
#' @param lo.frac,hi.frac Fractions of the empirical range (not
#'   percentiles).
#'
#' @return The values inside the window.
#'
#' @keywords internal
crop.to.region <- function( col, lo.frac, hi.frac ) {
    if ( length( col ) == 0L ) return( col )
    c.min <- min( col )
    c.max <- max( col )
    col[ col >= ( 1 - lo.frac ) * c.min + lo.frac * c.max &
         col <= ( 1 - hi.frac ) * c.min + hi.frac * c.max ]
}


#' Linear convolution by FFT
#'
#' @title FFT Convolution
#'
#' @param a,b Numeric vectors.
#'
#' @return The full linear convolution (length \code{length(a) +
#'   length(b) - 1}).
#'
#' @keywords internal
fft.convolve <- function( a, b ) {
    n.out <- length( a ) + length( b ) - 1L
    n.fft <- stats::nextn( n.out )
    fa <- stats::fft( c( a, numeric( n.fft - length( a ) ) ) )
    fb <- stats::fft( c( b, numeric( n.fft - length( b ) ) ) )
    Re( stats::fft( fa * fb, inverse = TRUE ) )[ seq_len( n.out ) ] / n.fft
}


#' Gaussian kernel density on a grid
#'
#' @title Kernel Density Grid
#'
#' @param x Numeric vector.
#' @param n.grid Number of grid points spanning the range of \code{x}.
#'
#' @return List with \code{grid} and \code{density}.
#'
#' @keywords internal
kde.grid <- function( x, n.grid = 512L ) {
    x <- as.numeric( x )
    remember( list( "kde.grid", x, n.grid, ag.defaults$kde.exact.max.events ), calculate.kde.grid( x, n.grid ) )
}


#' Calculate the density that kde.grid() returns
#'
#' @title Calculate Kernel Density Grid
#'
#' @inheritParams kde.grid
#'
#' @return As \code{\link{kde.grid}}.
#'
#' @keywords internal
calculate.kde.grid <- function( x, n.grid ) {
    n <- length( x )
    grid <- seq( min( x ), max( x ), length.out = n.grid )
    bw <- stats::sd( x ) * n^( -0.2 )

    if ( n > ag.defaults$kde.exact.max.events && all( is.finite( x ) ) ) {
        d <- binned.kde( x, grid, bw )
        if ( !is.null( d ) )
            return( list( grid = grid, density = d ) )
    }

    dens  <- numeric( n.grid )
    chunk <- max( 1L, floor( 2e6 / n ) )
    for ( s in seq( 1L, n.grid, by = chunk ) ) {
        idx <- s:min( n.grid, s + chunk - 1L )
        z <- outer( x, grid[ idx ], "-" ) / bw
        dens[ idx ] <- colSums( exp( -0.5 * z * z ) )
    }
    list( grid = grid, density = dens / ( n * bw * sqrt( 2 * pi ) ) )
}


#' Binned Gaussian kernel density
#'
#' @title Binned Kernel Density
#'
#' @param x Numeric vector.
#' @param grid Evenly spaced output grid.
#' @param bw Kernel bandwidth.
#' @param max.refine Largest refinement of the grid.
#'
#' @return Density at \code{grid}, or \code{NULL} when the bandwidth is too
#'   small for the range.
#'
#' @keywords internal
binned.kde <- function( x, grid, bw, max.refine = 2048L ) {
    n <- length( x )
    lo <- grid[ 1L ]
    hi <- grid[ length( grid ) ]
    if ( !( bw > 0 ) || hi <= lo )
        return( NULL )
    n.grid <- length( grid )
    refine <- max( 8L, as.integer( ceiling( 4 * ( hi - lo ) / ( ( n.grid - 1L ) * bw ) ) ) )
    if ( refine > max.refine )
        return( NULL )
    m <- ( n.grid - 1L ) * refine + 1L
    step <- ( hi - lo ) / ( m - 1L )
    pos  <- ( x - lo ) / step
    left <- pmin( pmax( floor( pos ), 0 ), m - 2L )
    frac <- pos - left
    bin  <- as.integer( left ) + 1L
    weights <- numeric( m )
    w1 <- rowsum( 1 - frac, bin, reorder = FALSE )
    w2 <- rowsum( frac, bin + 1L, reorder = FALSE )
    i1 <- as.integer( rownames( w1 ) )
    i2 <- as.integer( rownames( w2 ) )
    weights[ i1 ] <- w1[ , 1 ]
    weights[ i2 ] <- weights[ i2 ] + w2[ , 1 ]
    half <- min( as.integer( ceiling( 37.5 * bw / step ) ), m - 1L )
    offsets <- ( -half:half ) * step
    kernel <- exp( -0.5 * ( offsets / bw )^2 ) / ( bw * sqrt( 2 * pi ) * n )
    density <- fft.convolve( weights, kernel )[ ( half + 1L ):( half + m ) ]
    density[ seq( 1L, m, by = refine ) ]
}


#' Location of the highest density peak
#'
#' @title KDE Mode
#'
#' @param x Numeric vector.
#'
#' @return Numeric.
#'
#' @keywords internal
kde.mode <- function( x ) {
    x <- as.numeric( x )
    if ( length( x ) < 3L || max( x ) == min( x ) )
        return( if ( length( x ) ) stats::median( x ) else 0 )
    k <- kde.grid( x )
    k$grid[ which.max( k$density ) ]
}


#' Local maxima of a sequence
#'
#' @title Find Peaks
#'
#' @description
#' Indices of local maxima (a flat top counts once, at its middle); the
#' first and last points are never peaks.
#'
#' @param d Numeric vector.
#'
#' @return Integer indices.
#'
#' @keywords internal
find.peaks <- function( d ) {
    n <- length( d )
    peaks <- integer( 0 )
    i <- 2L
    while ( i < n ) {
        if ( d[ i - 1L ] < d[ i ] ) {
            j <- i
            while ( j < n && d[ j + 1L ] == d[ i ] ) j <- j + 1L
            if ( j < n && d[ j + 1L ] < d[ i ] ) {
                peaks <- c( peaks, ( i + j ) %/% 2L )
                i <- j
            }
        }
        i <- i + 1L
    }
    peaks
}


#' Peak of the negative population
#'
#' @title Negative Peak
#'
#' @description
#' The tallest density peak in the lower \code{tail.peak.window} (half) of
#' the range of \code{x}, counting only peaks that reach
#' \code{tail.peak.min} (5%) of the highest density, so that a positive
#' population larger than the negatives (CD4 T cells outnumbering CD8 and
#' DN cells on CD4) is not mirrored instead.  With no such peak, the highest
#' density (as \code{\link{kde.mode}}).
#'
#' @param x Numeric vector.
#'
#' @return Numeric.
#'
#' @keywords internal
negative.peak <- function( x ) {
    x <- as.numeric( x )
    if ( length( x ) < 3L || max( x ) == min( x ) )
        return( if ( length( x ) ) stats::median( x ) else 0 )
    k <- kde.grid( x )
    cut <- min( x ) + ag.defaults$tail.peak.window * ( max( x ) - min( x ) )
    peaks <- find.peaks( k$density )
    peaks <- peaks[ k$grid[ peaks ] <= cut &
                    k$density[ peaks ] >= ag.defaults$tail.peak.min * max( k$density ) ]
    if ( length( peaks ) == 0L )
        return( k$grid[ which.max( k$density ) ] )
    k$grid[ peaks[ which.max( k$density[ peaks ] ) ] ]
}


#' Tail threshold
#'
#' @title Tail Threshold
#'
#' @description
#' Upper tail of the negative population, assumed symmetric about its peak
#' (\code{\link{negative.peak}}):
#' \eqn{2 \cdot peak - Q_{2 f}(\mathrm{events\ below\ the\ peak})} for
#' tail fraction \eqn{f}.
#'
#' @param x Numeric vector.
#' @param tail.fraction Fraction of the negative population left above the
#'   threshold.
#'
#' @return Numeric threshold.
#'
#' @export
threshold.tail <- function( x, tail.fraction = ag.defaults$tail.fraction ) {
    x <- as.numeric( x )
    if ( length( x ) < ag.defaults$min.events )
        return( if ( length( x ) ) stats::median( x ) else 0 )
    peak <- negative.peak( x )
    lower <- x[ x <= peak ]
    if ( length( lower ) < 5L )
        return( stats::quantile( x, 1 - tail.fraction, names = FALSE ) )
    q <- min( max( 2 * tail.fraction, 0 ), 1 )
    2 * peak - stats::quantile( lower, q, names = FALSE )
}


#' Spread of the negative population
#'
#' @title Negative Spread
#'
#' @description
#' Standard deviation of the negative population, taken as symmetric about
#' \code{peak}, from the events below the peak alone.  The 2% to 50%
#' quantiles of their distances from the peak are regressed through the
#' origin on those of a half-normal distribution, by M-estimation with
#' bisquare weights (\code{MASS::rlm}), so neither the lowest events nor a
#' departure from the normal shape in part of the range decides the result.
#'
#' @param x Numeric vector.
#' @param peak Peak of the negative population.
#'
#' @return Numeric.
#'
#' @keywords internal
negative.spread <- function( x, peak )
    remember( list( "negative.spread", x, peak ), calculate.negative.spread( x, peak ) )


#' Calculate the spread that negative.spread() returns
#'
#' @title Calculate Negative Spread
#'
#' @inheritParams negative.spread
#'
#' @return As \code{\link{negative.spread}}.
#'
#' @keywords internal
calculate.negative.spread <- function( x, peak ) {
    distance <- peak - x[ x <= peak ]
    from.median <- stats::median( distance ) / stats::qnorm( 0.75 )
    if ( length( distance ) < 20L )
        return( from.median )
    p <- seq( 0.02, 0.5, by = 0.04 )
    normal <- stats::qnorm( 1 - p / 2 )
    observed <- stats::quantile( distance, 1 - p, names = FALSE )
    fit <- tryCatch(
        suppressWarnings( MASS::rlm( cbind( normal ), observed, psi = MASS::psi.bisquare, maxit = 50L ) ),
        error = function( e ) NULL )
    slope <- if ( is.null( fit ) ) NA_real_ else unname( stats::coef( fit ) )
    if ( is.finite( slope ) && slope > 0 ) slope else stats::median( observed / normal )
}


#' Robust tail threshold
#'
#' @title Robust Tail Threshold
#'
#' @description
#' Upper tail of the negative population, assumed symmetric about its peak
#' (\code{\link{negative.peak}}) and normal: \eqn{peak + z_{1 - f} s} for tail
#' fraction \eqn{f} and spread \eqn{s} (\code{\link{negative.spread}}).
#' \code{\link{threshold.tail}} mirrors the lowest events instead, so a few
#' outliers below the negatives move it.
#'
#' @param x Numeric vector.
#' @param tail.fraction Fraction of the negative population left above the
#'   threshold.
#'
#' @return Numeric threshold.
#'
#' @export
threshold.robust.tail <- function( x, tail.fraction = ag.defaults$tail.fraction ) {
    x <- as.numeric( x )
    peak <- negative.peak( x )
    if ( length( x ) < ag.defaults$min.events || sum( x <= peak ) < 5L )
        return( threshold.tail( x, tail.fraction ) )
    f <- min( max( tail.fraction, 1e-12 ), 0.5 )
    peak + stats::qnorm( 1 - f ) * negative.spread( x, peak )
}


#' Lower edge of the positive population
#'
#' @title Positive Tail Threshold
#'
#' @description
#' \code{\link{threshold.robust.tail}} turned round, for a marker that nearly all
#' events carry: the tallest density peak in the upper half of the range is
#' taken as the positive population, and the threshold leaves the fraction
#' \code{tail.fraction} of it below.
#'
#' @param x Numeric vector.
#' @param tail.fraction Fraction of the positive population left below the
#'   threshold.
#'
#' @return Numeric threshold.
#'
#' @export
threshold.positive.tail <- function( x, tail.fraction = ag.defaults$tail.fraction ) {
    if ( length( x ) ) -threshold.robust.tail( -as.numeric( x ), tail.fraction ) else 0
}


#' Blend of the robust tail and mixture thresholds
#'
#' @title Blend Threshold
#'
#' @description
#' \eqn{w \cdot mixture + (1 - w) \cdot robust\ tail}.  The weight of the
#' 2-component mixture threshold rises with the separation of its components
#' (Ashman's D): \eqn{w = 1 / (1 + e^{-(D - D_0) / s})}, with \eqn{D_0}
#' \code{ag.defaults$blend.separation} (1.25) and \eqn{s}
#' \code{ag.defaults$blend.width} (0.25).  It is 0 when a component holds less
#' than \code{ag.defaults$blend.min.weight} (5%) of the events.  Two clear
#' populations are thus divided by the mixture and a rare or absent positive
#' population by the tail, without a jump between the two.
#'
#' @param x Numeric vector.
#' @param tail.fraction As in \code{\link{threshold.robust.tail}}.
#'
#' @return Numeric threshold.
#'
#' @export
threshold.blend <- function( x, tail.fraction = ag.defaults$tail.fraction ) {
    x <- as.numeric( x )
    tail <- threshold.robust.tail( x, tail.fraction )
    if ( length( x ) < 20L )
        return( tail )
    fit <- fit.mixture( x, 2L )
    w <- mixture.weight( fit )
    if ( w == 0 ) tail else w * mixture.crossing( fit ) + ( 1 - w ) * tail
}


# depth      a low point in the density counts below this fraction of the next peak
# min.share  smallest fraction of the events beyond it
ag.valley <- list( depth = 0.6, min.share = 0.01 )


#' Keep a threshold below a rare positive population
#'
#' @title Threshold Below a Valley
#'
#' @description
#' Dead cells can be too few for a mixture, and the tail of the living cells can then
#' run on past them.  Where the density climbs again above its largest peak, by more
#' than a factor of 1 / \code{ag.valley$depth} over the lowest point before, and
#' the fraction \code{ag.valley$min.share} of the events lies beyond that
#' point, the threshold is at most that point.
#'
#' @param x Numeric vector.
#' @param threshold Threshold.
#'
#' @return The threshold, or the lowest point between the two populations where this is
#'   lower.
#'
#' @keywords internal
below.valley <- function( x, threshold ) {
    if ( length( x ) < 20L || max( x ) == min( x ) ) return( threshold )
    k <- kde.grid( x )
    top <- which.max( k$density )
    on <- top:length( k$grid )
    d <- k$density[ on ]
    lowest <- cummin( d )
    climb <- which( d > lowest / ag.valley$depth )
    for ( i in climb[ !duplicated( lowest[ climb ] ) ] ) {
        valley <- k$grid[ on[ match( lowest[ i ], d ) ] ]
        if ( mean( x > valley ) >= ag.valley$min.share ) return( min( threshold, valley ) )
    }
    threshold
}


#' Weight of the mixture threshold in a blend
#'
#' @title Mixture Weight
#'
#' @param fit 2-component fit (\code{\link{fit.mixture}}).
#'
#' @return The weight \eqn{w} of \code{\link{threshold.blend}}, 0 to 1.
#'
#' @keywords internal
mixture.weight <- function( fit ) {
    if ( min( fit$weight ) < ag.defaults$blend.min.weight ) return( 0 )
    separation <- sqrt( 2 ) * abs( diff( fit$mean ) ) / sqrt( sum( fit$sd^2 ) )
    stats::plogis( ( separation - ag.defaults$blend.separation ) / ag.defaults$blend.width )
}


#' Density valley threshold
#'
#' @title KDE Minimum Threshold
#'
#' @description
#' Lowest density between the two highest peaks; falls back to the tail
#' threshold at a tail fraction of 0.01 when the density has a single peak.
#'
#' @param x Numeric vector.
#'
#' @return Numeric threshold.
#'
#' @export
threshold.kde.min <- function( x ) {
    x <- as.numeric( x )
    if ( length( x ) < 20L || max( x ) == min( x ) )
        return( if ( length( x ) ) stats::median( x ) else 0 )
    k <- kde.grid( x )
    peaks <- find.peaks( k$density )
    if ( length( peaks ) < 2L )
        return( threshold.tail( x, ag.defaults$kde.min.fallback.tail ) )
    top <- sort( peaks[ order( k$density[ peaks ], decreasing = TRUE ) ][ 1:2 ] )
    k$grid[ top[ 1 ] - 1L + which.min( k$density[ top[ 1 ]:top[ 2 ] ] ) ]
}


#' Otsu threshold
#'
#' @title Otsu Threshold
#'
#' @description
#' The 256-bin histogram split that maximises the between-class variance;
#' the threshold is the upper edge of the split bin.
#'
#' @param x Numeric vector.
#' @param n.bins Number of histogram bins.
#'
#' @return Numeric threshold.
#'
#' @export
threshold.otsu <- function( x, n.bins = 256L ) {
    x <- as.numeric( x )
    if ( length( x ) < 20L || max( x ) == min( x ) )
        return( if ( length( x ) ) stats::median( x ) else 0 )
    lo <- min( x )
    hi <- max( x )
    edges <- seq( lo, hi, length.out = n.bins + 1L )
    idx <- floor( ( x - lo ) * ( n.bins / ( hi - lo ) ) )
    idx[ idx >= n.bins ] <- n.bins - 1L
    dec <- x < edges[ idx + 1L ]
    idx[ dec ] <- idx[ dec ] - 1L
    inc <- x >= edges[ idx + 2L ] & idx != n.bins - 1L
    idx[ inc ] <- idx[ inc ] + 1L
    h <- as.numeric( tabulate( idx + 1L, n.bins ) )
    centres <- ( edges[ -1L ] + edges[ -( n.bins + 1L ) ] ) / 2
    hc <- h * centres
    w0 <- cumsum( h )
    w1 <- rev( cumsum( rev( h ) ) )
    m0 <- cumsum( hc ) / pmax( w0, 1e-12 )
    m1 <- rev( cumsum( rev( hc ) ) / pmax( cumsum( rev( h ) ), 1e-12 ) )
    between <- w0[ -n.bins ] * w1[ -1L ] * ( m0[ -n.bins ] - m1[ -1L ] )^2
    edges[ which.max( between ) + 1L ]
}


#' Fit a one-dimensional Gaussian mixture
#'
#' @title Fit Gaussian Mixture
#'
#' @description
#' Expectation-maximisation with unequal variances, initialised from a
#' one-dimensional k-means started at evenly spaced quantiles; a variance
#' floor of 1e-6 is added as in scikit-learn.
#'
#' @param x Numeric vector.
#' @param n.components Number of components.
#' @param tol Convergence tolerance on the mean log-likelihood.
#' @param max.iter Maximum EM iterations.
#'
#' @return List with \code{mean}, \code{weight}, \code{sd}, \code{loglik}
#'   (total log-likelihood) and \code{bic}.
#'
#' @keywords internal
fit.mixture <- function( x, n.components, tol = 1e-3, max.iter = 200L ) {
    x <- as.numeric( x )
    remember( list( "fit.mixture", x, as.integer( n.components ), tol, max.iter ),
              calculate.mixture( x, n.components, tol, max.iter ) )
}


#' Calculate the mixture that fit.mixture() returns
#'
#' @title Calculate Gaussian Mixture
#'
#' @inheritParams fit.mixture
#'
#' @return As \code{\link{fit.mixture}}.
#'
#' @keywords internal
calculate.mixture <- function( x, n.components, tol, max.iter ) {
    n <- length( x )
    k <- as.integer( n.components )
    reg <- 1e-6

    # One-dimensional k-means: the centres stay sorted, so each cluster is
    # the run of sorted events between the midpoints of neighbouring
    # centres (an event on a midpoint joins the lower cluster).
    centres <- stats::quantile( x, ( seq_len( k ) - 0.5 ) / k, names = FALSE )
    used <- centres
    if ( k > 1L ) {
        xs <- sort( x )
        for ( it in seq_len( 300L ) ) {
            used <- centres
            ends <- c( findInterval( ( used[ -k ] + used[ -1L ] ) / 2, xs ), n )
            starts <- c( 0L, ends[ -k ] ) + 1L
            new <- vapply( seq_len( k ), function( j )
                if ( ends[ j ] >= starts[ j ] ) mean( xs[ starts[ j ]:ends[ j ] ] ) else used[ j ],
                numeric( 1 ) )
            if ( all( new == used ) ) break
            centres <- new
        }
    }
    cl <- if ( k == 1L ) rep( 1L, n ) else
        findInterval( x, ( used[ -k ] + used[ -1L ] ) / 2, left.open = TRUE ) + 1L
    resp <- matrix( 0, n, k )
    resp[ cbind( seq_len( n ), cl ) ] <- 1

    m.step <- function( resp ) {
        nk <- colSums( resp ) + 10 * .Machine$double.eps
        mu <- colSums( resp * x ) / nk
        v  <- colSums( resp * outer( x, mu, "-" )^2 ) / nk + reg
        list( weight = nk / n, mean = mu, var = v )
    }
    e.step <- function( p ) {
        lp <- vapply( seq_len( k ), function( j )
            stats::dnorm( x, p$mean[ j ], sqrt( p$var[ j ] ), log = TRUE ) + log( p$weight[ j ] ),
            numeric( n ) )
        lp <- matrix( lp, ncol = k )
        mx <- lp[ , 1L ]
        for ( j in seq_len( k )[ -1L ] ) mx <- pmax( mx, lp[ , j ] )
        norm <- mx + log( rowSums( exp( lp - mx ) ) )
        list( loglik = norm, resp = exp( lp - norm ) )
    }

    p <- m.step( resp )
    lower <- -Inf
    for ( it in seq_len( max.iter ) ) {
        e <- e.step( p )
        p <- m.step( e$resp )
        lb <- mean( e$loglik )
        if ( abs( lb - lower ) < tol ) break
        lower <- lb
    }
    ll <- sum( e.step( p )$loglik )
    list( mean = p$mean, weight = p$weight, sd = sqrt( p$var ), loglik = ll,
          bic = -2 * ll + ( 3 * k - 1 ) * log( n ) )
}


#' Crossing point of two mixture components
#'
#' @title Mixture Crossing
#'
#' @param fit Result of \code{\link{fit.mixture}}.
#' @param cut See \code{\link{threshold.mixture}}.
#'
#' @return Numeric threshold.
#'
#' @keywords internal
mixture.crossing <- function( fit, cut = "outer" ) {
    o <- order( fit$mean )
    k <- length( o )
    ij <- switch( cut, lower = c( 1L, 2L ), upper = c( k - 1L, k ), c( 1L, k ) )
    a <- o[ ij[ 1 ] ]
    b <- o[ ij[ 2 ] ]
    f <- function( v ) fit$weight[ a ] * stats::dnorm( v, fit$mean[ a ], fit$sd[ a ] ) -
        fit$weight[ b ] * stats::dnorm( v, fit$mean[ b ], fit$sd[ b ] )
    tryCatch(
        stats::uniroot( f, c( fit$mean[ a ], fit$mean[ b ] ), tol = 1e-12 )$root,
        error = function( e ) ( fit$mean[ a ] + fit$mean[ b ] ) / 2 )
}


#' Gaussian mixture crossover threshold
#'
#' @title Mixture Threshold
#'
#' @description
#' Point between two components' means where their weighted densities are
#' equal: the lowest and highest component (\code{cut = "outer"}), the
#' lowest two (\code{"lower"}) or the highest two (\code{"upper"}); with two
#' components the three are the same.  Falls back to the midpoint of the
#' means when the densities do not cross between them.
#'
#' @param x Numeric vector.
#' @param n.components 2 or 3.
#' @param cut \code{"outer"}, \code{"lower"} or \code{"upper"}.
#'
#' @return Numeric threshold.
#'
#' @export
threshold.mixture <- function( x, n.components = 2L, cut = "outer" ) {
    x <- as.numeric( x )
    if ( length( x ) < 20L )
        return( if ( length( x ) ) stats::median( x ) else 0 )
    mixture.crossing( fit.mixture( x, n.components ), cut )
}


#' Threshold when hardly any cell is negative
#'
#' @title Threshold Without Negatives
#'
#' @description
#' Negative cells lie around zero.  When the lower of two mixture components is
#' centred nearer to the upper one than to zero, both are positive (CD45 on the
#' cells of spleen or lymph node), and a threshold between them would divide the
#' positive cells.  The threshold is then set halfway between zero and the upper
#' component, or, where the lowest of three components does lie at zero (tissue
#' cells beside microglia and lymphocytes), between the lowest two.
#'
#' @param x Numeric vector (transformed scale).
#' @param threshold Threshold calculated on \code{x}.
#' @param zero Zero on the same scale.
#'
#' @return The threshold to use, at most \code{threshold}.
#'
#' @keywords internal
threshold.without.negatives <- function( x, threshold, zero ) {
    if ( length( x ) < ag.defaults$min.events ) return( threshold )
    centre <- range( fit.mixture( as.numeric( x ), 2L )$mean )
    halfway <- ( zero + centre[ 2L ] ) / 2
    if ( centre[ 1L ] <= halfway ) return( threshold )
    three <- fit.mixture( as.numeric( x ), 3L )
    if ( min( three$mean ) < ( zero + halfway ) / 2 ) halfway <- mixture.crossing( three, "lower" )
    min( threshold, halfway )
}


#' Threshold between naive and memory T cells
#'
#' @title Naive Cell Threshold
#'
#' @description
#' CD44 on the CD62L+ cells, which hold the naive cells and a varying share of
#' central memory cells.  Memory cells are bright: their place is the brightest
#' density peak of either the CD62L+ or the CD62L- cells.  Naive cells are the
#' brightest main peak of the CD62L+ cells clearly below it, so that two levels of
#' CD44 on naive cells are not taken for naive and memory cells.
#' \itemize{
#'   \item Where the CD62L+ cells are nearly all naive, the threshold is the upper edge
#'     of the naive peak, as many spreads above it as below the memory peak and at
#'     most at \code{ag.naive$tail} of the naive cells.
#'   \item Where they are in two groups, the upper of them nearer to the memory than to
#'     the naive peak and with at least \code{ag.naive$peak} of the cells, it is the
#'     crossing of their 2-component mixture.
#' }
#' In between, by the place of the upper component, the two are averaged.  Spreads
#' are read from the upper half of each peak: the cells below the naive peak are no
#' mirror image of those above it.
#'
#' @param x Values of the cells on the side with the naive cells (CD62L+).
#' @param other Values of the other cells of the gate (CD62L-), or \code{NULL}.
#'
#' @return Numeric threshold; \code{NA} where \code{x} has fewer than
#'   \code{ag.naive$min.events} events or no peak below the memory cells.
#'
#' @export
threshold.naive <- function( x, other = NULL ) {
    x <- as.numeric( x )
    other <- as.numeric( other )
    if ( length( x ) < ag.naive$min.events || length( other ) < ag.defaults$min.events ) return( NA_real_ )
    peaks <- function( values, min.height ) {
        if ( !( diff( range( values ) ) > 0 ) ) return( data.frame( at = numeric( 0 ), height = numeric( 0 ), spread = numeric( 0 ) ) )
        k <- kde.grid( values )
        at <- find.peaks( k$density )
        at <- at[ k$density[ at ] >= min.height * max( k$density ) ]
        half <- vapply( at, function( i ) {
            down <- which( k$density[ -seq_len( i ) ] <= k$density[ i ] / 2 )
            k$grid[ if ( length( down ) ) i + down[ 1L ] else length( k$grid ) ] }, numeric( 1 ) )
        data.frame( at = k$grid[ at ], height = k$density[ at ],
                    spread = ( half - k$grid[ at ] ) / sqrt( 2 * log( 2 ) ) )
    }
    own <- peaks( x, ag.naive$peak )
    bright <- rbind( own[ own$height >= min( 1, ag.naive$peak.events / length( x ) ) * max( own$height, 0 ), ],
                     peaks( other, ag.naive$other.peak ) )
    if ( nrow( own ) == 0L ) return( NA_real_ )
    memory <- bright[ which.max( bright$at ), ]
    own <- own[ own$at < memory$at - ag.naive$below * memory$spread, ]
    if ( nrow( own ) == 0L ) return( NA_real_ )
    own <- own[ own$height >= ag.naive$main * max( own$height ), ]
    naive <- own[ which.max( own$at ), ]

    edge <- min( naive$at + stats::qnorm( 1 - ag.naive$tail ) * naive$spread,
                 ( naive$at * memory$spread + memory$at * naive$spread ) / ( naive$spread + memory$spread ) )
    fit <- fit.mixture( x, 2L )
    upper <- ( max( fit$mean ) - naive$at ) / ( memory$at - naive$at )
    if ( fit$weight[ which.max( fit$mean ) ] < ag.naive$peak ) upper <- 0
    w <- min( 1, max( 0, ( upper - ag.naive$groups[ 1L ] ) / diff( ag.naive$groups ) ) )
    if ( w == 0 ) edge else w * mixture.crossing( fit ) + ( 1 - w ) * edge
}


# Settings of threshold.upper.edge() and of the thresholds taken from naive T cells
# (naive.threshold()).  tail: smallest share of the cells beyond the edge; peak: lowest
# density peak counted, as a share of the highest; valley, group: two peaks are two
# groups of cells where the density between them falls below the share valley of the
# lower one and each side holds the share group of the cells; min.events: fewest naive
# cells used; few.events: with fewer, a note says so; carried: a threshold this far above
# that of the naive cells of the other lineage means that naive cells carry the marker;
# samples: quantile of the samples' own edges that is used.
ag.edge <- list(
    tail       = 1e-3,
    peak       = 0.05,
    valley     = 0.8,
    group      = 0.1,
    min.events = 100L,
    few.events = 500L,
    carried    = 0.08,
    samples    = 0.75
)


#' Upper edge of cells that are nearly all negative
#'
#' @title Upper Edge Threshold
#'
#' @description
#' For cells that hardly carry a marker, such as naive T cells for an activation
#' marker: \eqn{peak + z_{1 - f} s}, with the spread \eqn{s} read at half the height of
#' the peak on its upper side.  The few positive cells among them do not reach that
#' height.  Where the cells are in two clear groups (Ly6C on naive CD8 T cells), the
#' threshold is the lowest point of the density between them.
#'
#' @param x Numeric vector.
#' @param tail.fraction Share \eqn{f} of the cells above the threshold; at least
#'   \code{ag.edge$tail}.
#'
#' @return Numeric threshold.
#'
#' @export
threshold.upper.edge <- function( x, tail.fraction = ag.defaults$tail.fraction ) {
    x <- as.numeric( x )
    if ( length( x ) < ag.defaults$min.events || !( diff( range( x ) ) > 0 ) )
        return( if ( length( x ) ) stats::median( x ) else 0 )
    k <- kde.grid( x )
    peaks <- find.peaks( k$density )
    peaks <- peaks[ k$density[ peaks ] >= ag.edge$peak * max( k$density ) ]
    if ( length( peaks ) == 0L ) peaks <- which.max( k$density )
    main <- peaks[ which.max( k$density[ peaks ] ) ]
    valleys <- vapply( setdiff( peaks, main ), function( p ) {
        between <- min( p, main ):max( p, main )
        at <- between[ which.min( k$density[ between ] ) ]
        above <- mean( x > k$grid[ at ] )
        apart <- k$density[ at ] < ag.edge$valley * k$density[ p ] && min( above, 1 - above ) > ag.edge$group
        if ( apart ) at else NA_integer_
    }, integer( 1 ) )
    valleys <- valleys[ !is.na( valleys ) ]
    if ( length( valleys ) )
        return( k$grid[ valleys[ which.min( k$density[ valleys ] ) ] ] )
    down <- which( k$density[ -seq_len( main ) ] <= k$density[ main ] / 2 )
    half <- k$grid[ if ( length( down ) ) main + down[ 1L ] else length( k$grid ) ]
    f <- min( max( tail.fraction, ag.edge$tail ), 0.5 )
    k$grid[ main ] + stats::qnorm( 1 - f ) * ( half - k$grid[ main ] ) / sqrt( 2 * log( 2 ) )
}


#' Run a threshold algorithm
#'
#' @title Compute Threshold
#'
#' @param x Numeric vector (transformed scale).
#' @param algorithm One of \code{ag.threshold.algorithms}; unknown names use
#'   \code{"tail"}.
#' @param params Named list: \code{tail.fraction},
#'   \code{mixture.components}, \code{mixture.cut} ("separate" cuts between two
#'   components only where they are clearly apart, see
#'   \code{\link{threshold.separate}}; "edge" does the same but else cuts at the
#'   lower edge of the cells themselves, "below" always cuts there,
#'   and "parted" where the dip test finds one group (\code{\link{threshold.parted}}); "brightest" is
#'   \code{\link{threshold.brightest}}; "naive" cuts between naive and memory cells, see
#'   \code{\link{threshold.naive}}, or is the blend of all cells where that finds no naive
#'   cells), and \code{other.cells}, the values of the cells on the other side of the
#'   second marker.
#'
#' @return Numeric threshold.
#'
#' @export
compute.threshold <- function( x, algorithm, params = list() ) {
    tf  <- as.numeric( params[[ "tail.fraction" ]] %||% ag.defaults$tail.fraction )
    nc  <- as.integer( params[[ "mixture.components" ]] %||% 2L )
    cut <- as.character( params[[ "mixture.cut" ]] %||% "outer" )
    switch( algorithm,
        kde_min = threshold.kde.min( x ),
        mixture = switch( cut,
            separate = threshold.separate( x, params[[ "other.cells" ]] ),
            edge = threshold.separate( x ),
            parted = threshold.parted( x ),
            below = threshold.positive.tail( x, ag.resident$below ),
            brightest = threshold.brightest( x, params[[ "brighter" ]] ),
            naive = {
                t <- threshold.naive( x, params[[ "other.cells" ]] )
                if ( is.finite( t ) ) t else threshold.blend( c( x, params[[ "other.cells" ]] ), tf )
            },
            threshold.mixture( x, nc, cut ) ),
        otsu    = threshold.otsu( x ),
        bimodal = threshold.kde.min( x ),
        robust_tail = threshold.robust.tail( x, tf ),
        positive_tail = threshold.positive.tail( x, tf ),
        upper_edge = threshold.upper.edge( x, tf ),
        blend   = {
            t <- threshold.blend( x, tf )
            if ( isTRUE( params[[ "stop.at.valley" ]] ) ) below.valley( x, t ) else t
        },
        threshold.tail( x, tf ) )
}


#' Threshold factor of one axis
#'
#' @title Threshold Factor
#'
#' @param gate.param Named list of gate parameters.
#' @param suffix \code{""}, \code{".x"} or \code{".y"}.
#'
#' @return \code{threshold.factor<suffix>}, else \code{threshold.factor},
#'   else 1.
#'
#' @keywords internal
threshold.factor <- function( gate.param, suffix = "" ) {
    v <- gate.param[[ paste0( "threshold.factor", suffix ) ]] %||%
        gate.param[[ "threshold.factor" ]] %||% ag.defaults$threshold.factor
    v <- suppressWarnings( as.numeric( v ) )
    if ( length( v ) == 1L && !is.na( v ) ) v else ag.defaults$threshold.factor
}


#' Multiply a threshold in raw units
#'
#' @title Nudge Threshold
#'
#' @description
#' Converts a display-scale threshold to raw units, multiplies it by
#' \code{factor} (2 = twice the intensity, i.e. stricter), and converts it
#' back.  A threshold at or below zero in raw units is left unchanged.
#'
#' @param t Threshold on the display scale.
#' @param factor Multiplier.
#' @param transform.params Transform parameters of the channel (see
#'   \code{\link{make.transform}}); \code{NULL} for untransformed data.
#'
#' @return List with \code{threshold} and \code{note} (empty unless the
#'   factor could not be applied).
#'
#' @keywords internal
nudge.threshold <- function( t, factor, transform.params = NULL ) {
    if ( factor == 1 || !is.finite( factor ) || factor <= 0 )
        return( list( threshold = t, note = "" ) )
    tf  <- make.transform( transform.params )
    raw <- tf$inverse( t )
    if ( !( raw > 0 ) )
        return( list( threshold = t, note = sprintf(
            "threshold %.4g is not above zero in raw units; factor %g not applied", raw, factor ) ) )
    list( threshold = tf$forward( raw * factor ), note = "" )
}


#' Evidence for two populations rather than one
#'
#' @title Bimodality Delta BIC
#'
#' @description
#' BIC of a one-component minus a two-component Gaussian mixture on the
#' quantile-trimmed values (a seeded subsample of at most
#' \code{max.events}).  Large positive values favour two populations.
#'
#' @param x Numeric vector.
#' @param max.events Largest number of events fitted.
#' @param trim Quantile trim.
#' @param seed Seed of the subsample (the caller's random stream is
#'   restored).
#'
#' @return Numeric \eqn{\Delta}BIC.
#'
#' @keywords internal
bimodality.delta.bic <- function( x, max.events = 5000L, trim = 0.001, seed = 0L ) {
    x <- as.numeric( x )
    x <- trim.events( x[ is.finite( x ) ], trim )
    if ( length( x ) < 50L )
        return( 0 )
    if ( length( x ) > max.events )
        x <- x[ seeded.call( seed, function() sample.int( length( x ), max.events ) ) ]
    fit.mixture( x, 1L )$bic - fit.mixture( x, 2L )$bic
}


#' Separation of a two-population fit
#'
#' @title Ashman's D
#'
#' @description
#' Ashman's D of a 2-component Gaussian mixture on \code{x}: the distance
#' between the two means over the components' pooled spread,
#' \eqn{D = \sqrt{2} |\mu_1 - \mu_2| / \sqrt{\sigma_1^2 + \sigma_2^2}}.
#' Two populations are cleanly separated when D is at least 2.  Unlike
#' \eqn{\Delta}BIC it does not grow with the number of events, so a skewed
#' single population does not pass for two on a large sample.
#'
#' @param x Numeric vector.
#' @param max.events Largest number of events fitted.
#' @param trim Quantile trim.
#' @param seed Seed of the subsample (the caller's random stream is
#'   restored).
#'
#' @return Numeric D (0 for fewer than 50 events).
#'
#' @keywords internal
bimodality.ashman.d <- function( x, max.events = 5000L, trim = 0.001, seed = 0L ) {
    x <- as.numeric( x )
    x <- trim.events( x[ is.finite( x ) ], trim )
    if ( length( x ) < 50L )
        return( 0 )
    if ( length( x ) > max.events )
        x <- x[ seeded.call( seed, function() sample.int( length( x ), max.events ) ) ]
    fit <- fit.mixture( x, 2L )
    sqrt( 2 ) * abs( diff( fit$mean ) ) / sqrt( sum( fit$sd^2 ) )
}
