# variance_table.R
#
# Analysis of variance (ANOVA): how much each variable of a design matters for each feature (a population's
# frequency, a marker median):
#
#   tests   one p-value per variable: does it help to predict the feature once
#           the other variables are accounted for?  Moderated F tests (Smyth
#           2004) of Type II form: a variable is added to the model of every
#           term that does not contain it, a group x covariate interaction to
#           all main effects, and every F uses the moderated residual variance
#           of the full model.  With the individual as a random effect the
#           fits allow for the correlation between samples of one individual
#           (limma's duplicateCorrelation), and the individual itself is
#           tested by a likelihood ratio against the 50:50 mixture of
#           chi-squared distributions with 0 and 1 degrees of freedom (Stram
#           and Lee 1994).
#   shares  a description without a p-value: of the spread of the feature over
#           all samples, the percentage that goes with each variable and what
#           is left over.  Variance components by restricted maximum
#           likelihood (REML), the group, categorical covariates and the
#           individual as random effects and numeric covariates as fixed
#           terms, as variancePartition does (Hoffman and Schadt 2016).
#
# False discovery rates (Benjamini and Hochberg) are within each term, over
# the features.


#' Restricted maximum likelihood fit of variance components
#'
#' @title Variance Components
#'
#' @param y Values.
#' @param X Design matrix of the fixed terms (with the intercept).
#' @param K Named list of covariance matrices \eqn{Z Z'} of the random terms.
#'
#' @return List with variance (one per random term, then Residuals), beta and
#'   log.lik (restricted log-likelihood, up to a constant).
#'
#' @keywords internal
variance.components <- function( y, X, K ) {
    n <- length( y )
    df <- n - ncol( X )
    fit <- function( ratio ) {
        V <- diag( n )
        for ( k in seq_along( K ) ) V <- V + ratio[ k ] * K[[ k ]]
        R <- chol( V )
        Xw <- backsolve( R, X, transpose = TRUE )
        yw <- backsolve( R, y, transpose = TRUE )
        q <- qr( Xw )
        s2 <- sum( qr.resid( q, yw )^2 ) / df
        list( s2 = s2, beta = qr.coef( q, yw ),
              log.lik = -0.5 * ( df * log( s2 ) + 2 * sum( log( diag( R ) ) ) + 2 * sum( log( abs( diag( qr.R( q ) ) ) ) ) + df ) )
    }
    ratio <- numeric( 0 )
    if ( length( K ) ) {
        target <- function( r ) -fit( r )$log.lik
        starts <- list( rep( 0.1, length( K ) ), rep( 1, length( K ) ) )
        tries <- lapply( starts, function( s ) stats::nlminb( s, target, lower = 0, upper = 1e4 ) )
        ratio <- tries[[ which.min( vapply( tries, `[[`, numeric( 1 ), "objective" ) ) ]]$par
    }
    best <- fit( ratio )
    list( variance = stats::setNames( best$s2 * c( ratio, 1 ), c( names( K ), "Residuals" ) ),
          beta = best$beta, log.lik = best$log.lik )
}


#' Tests and shares of variation of every variable
#'
#' @title Variance Table
#'
#' @param values Matrix samples x features on the scale tested.
#' @param group Group of each sample.
#' @param pairing,block The individual of each sample as a fixed term or as a
#'   random effect (\code{\link{resolve.pairing}}); at most one.
#' @param individual Name of that term.
#' @param covariates \code{data.frame} of covariates without missing values,
#'   or \code{NULL}.
#' @param meta Optional \code{data.frame} merged onto the table by feature.
#'
#' @return \code{data.frame} with one row per feature and term: feature,
#'   term, test ("F", "LR" or ""), df1, df2, statistic, P.Value, adj.P.Val,
#'   partial.R2 (share of what the other terms leave that the term explains)
#'   and variance.percent, with attribute notes.
#'
#' @keywords internal
variance.table <- function( values, group, pairing = NULL, block = NULL, individual = "Individual", covariates = NULL,
                            meta = NULL ) {
    if ( ncol( values ) < 3L ) stop( "at least three features are needed.", call. = FALSE )
    n <- nrow( values )
    notes <- character( 0 )
    indicators <- function( v, levels ) {
        out <- vapply( levels, function( l ) as.numeric( v == l ), numeric( n ) )
        matrix( out, n )
    }
    full.rank <- function( ... ) {
        m <- cbind( 1, ... )
        qr( m )$rank == ncol( m )
    }
    constant.within <- function( v, by ) all( vapply( split( v, by ), function( x ) length( unique( x ) ) == 1L, logical( 1 ) ) )

    # ---- Terms ----
    group.levels <- unique( group )
    terms <- list( Group = list( parts = "group", cols = indicators( group, group.levels[ -1L ] ) ) )
    numeric.names <- names( covariates )[ vapply( covariates, is.numeric, logical( 1 ) ) ]
    absorbed <- character( 0 )
    for ( name in names( covariates ) ) {
        v <- covariates[[ name ]]
        if ( length( unique( v ) ) < 2L ) next
        if ( !is.null( pairing ) && constant.within( v, pairing ) ) {
            notes <- c( notes, sprintf( "'%s' is the same within every %s, whose term already accounts for it.", name, individual ) )
            absorbed <- c( absorbed, name )
            next
        }
        cols <- if ( is.numeric( v ) ) matrix( v - mean( v ) ) else indicators( as.character( v ), sort( unique( as.character( v ) ) )[ -1L ] )
        if ( !full.rank( do.call( cbind, lapply( terms, `[[`, "cols" ) ), cols ) )
            stop( sprintf( "covariate '%s' is confounded with the groups.", name ), call. = FALSE )
        terms[[ name ]] <- list( parts = name, cols = cols )
    }
    main <- setdiff( names( terms ), "Group" )
    base <- do.call( cbind, lapply( terms, `[[`, "cols" ) )
    if ( !is.null( pairing ) ) {
        cols <- indicators( pairing, sort( unique( pairing ) )[ -1L ] )
        if ( full.rank( base, cols ) ) {
            terms[[ individual ]] <- list( parts = "individual", cols = cols )
            base <- cbind( base, cols )
        } else notes <- c( notes, sprintf( "The %s term is confounded with the groups or covariates and was left out.", individual ) )
    }
    for ( name in main ) {
        cols <- do.call( cbind, lapply( seq_len( ncol( terms$Group$cols ) ), function( k ) terms$Group$cols[ , k ] * terms[[ name ]]$cols ) )
        inter <- sprintf( "Group x %s", name )
        if ( full.rank( base, cols ) ) {
            terms[[ inter ]] <- list( parts = c( "group", name ), cols = cols )
            base <- cbind( base, cols )
        } else notes <- c( notes, sprintf( "%s could not be estimated and was left out.", inter ) )
    }

    # ---- Tests ----
    design <- function( names ) do.call( cbind, c( list( rep( 1, n ) ), lapply( terms[ names ], `[[`, "cols" ) ) )
    expr <- t( values )
    rho <- NULL
    if ( !is.null( block ) ) {
        rho <- limma::duplicateCorrelation( expr, design( names( terms ) ), block = block )$consensus.correlation
        if ( !is.finite( rho ) ) rho <- 0
    }
    fit <- function( names ) if ( is.null( block ) ) limma::lmFit( expr, design( names ) ) else
        limma::lmFit( expr, design( names ), block = block, correlation = rho )
    rss <- function( f ) ifelse( f$df.residual > 0, f$sigma^2 * f$df.residual, NA_real_ )
    full <- limma::eBayes( fit( names( terms ) ) )
    rows <- lapply( stats::setNames( nm = names( terms ) ), function( name ) {
        own <- terms[[ name ]]$parts
        ref <- names( terms )[ !vapply( terms, function( t ) all( own %in% t$parts ) && length( t$parts ) > length( own ), logical( 1 ) ) ]
        with.term <- fit( ref )
        without <- fit( setdiff( ref, name ) )
        df1 <- without$df.residual - with.term$df.residual
        drop <- pmax( rss( without ) - rss( with.term ), 0 )
        f <- ifelse( df1 > 0 & full$df.residual > 0, drop / df1 / full$s2.post, NA_real_ )
        data.frame( test = "F", df1 = df1, df2 = full$df.total, statistic = f,
                    P.Value = stats::pf( f, df1, full$df.total, lower.tail = FALSE ),
                    partial.R2 = drop / rss( without ), stringsAsFactors = FALSE )
    } )

    # ---- Shares ----
    square <- function( v ) outer( v, v, "==" ) * 1
    random <- list( Group = square( group ) )
    X <- matrix( 1, n, 1L )
    fixed <- list()
    for ( name in c( main, absorbed ) ) {
        v <- covariates[[ name ]]
        if ( name %in% numeric.names ) {
            fixed[[ name ]] <- ncol( X ) + 1L
            X <- cbind( X, v - mean( v ) )
        } else random[[ name ]] <- square( as.character( v ) )
    }
    for ( name in setdiff( main, numeric.names ) ) {
        inter <- sprintf( "Group x %s", name )
        if ( inter %in% names( terms ) ) random[[ inter ]] <- square( paste( group, covariates[[ name ]], sep = "\r" ) )
    }
    if ( !is.null( pairing %||% block ) ) random[[ individual ]] <- square( pairing %||% block )
    shares <- lapply( seq_len( ncol( values ) ), function( j ) {
        ok <- is.finite( values[ , j ] )
        tryCatch( {
            vc <- variance.components( values[ ok, j ], X[ ok, , drop = FALSE ], lapply( random, function( k ) k[ ok, ok ] ) )
            v <- c( vc$variance, vapply( fixed, function( k ) stats::var( X[ ok, k ] * vc$beta[ k ] ), numeric( 1 ) ) )
            100 * v / sum( v )
        }, error = function( e ) NULL )
    } )
    if ( !is.null( block ) ) {
        X.full <- design( names( terms ) )
        ratio <- vapply( seq_len( ncol( values ) ), function( j ) {
            ok <- is.finite( values[ , j ] )
            tryCatch( {
                q <- qr( X.full[ ok, , drop = FALSE ] )
                Xj <- X.full[ ok, q$pivot[ seq_len( q$rank ) ], drop = FALSE ]
                y <- values[ ok, j ]
                2 * ( variance.components( y, Xj, list( i = square( block[ ok ] ) ) )$log.lik - variance.components( y, Xj, list() )$log.lik )
            }, error = function( e ) NA_real_ )
        }, numeric( 1 ) )
        ratio <- pmax( ratio, 0 )
        rows[[ individual ]] <- data.frame( test = "LR", df1 = 1, df2 = NA_real_, statistic = ratio,
            P.Value = ifelse( ratio < 1e-8, 1, 0.5 * stats::pchisq( ratio, 1, lower.tail = FALSE ) ), partial.R2 = NA_real_, stringsAsFactors = FALSE )
    }
    order <- c( "Group", main, absorbed, setdiff( names( terms ), c( "Group", main, individual ) ),
                if ( individual %in% c( names( rows ), names( random ) ) ) individual, "Residuals" )
    out <- do.call( rbind, lapply( order, function( name ) {
        r <- rows[[ name ]] %||% data.frame( test = rep( "", ncol( values ) ), df1 = NA_real_, df2 = NA_real_, statistic = NA_real_,
                                             P.Value = NA_real_, partial.R2 = NA_real_, stringsAsFactors = FALSE )
        cbind( data.frame( feature = colnames( values ), term = name, stringsAsFactors = FALSE ),
               r[ , c( "test", "df1", "df2", "statistic", "P.Value" ) ], adj.P.Val = stats::p.adjust( r$P.Value, "BH" ),
               partial.R2 = r$partial.R2,
               variance.percent = vapply( shares, function( s ) if ( name %in% names( s ) ) s[[ name ]] else NA_real_, numeric( 1 ) ) )
    } ) )
    rownames( out ) <- NULL
    if ( !is.null( meta ) ) {
        extra <- setdiff( names( meta ), "feature" )
        out[ extra ] <- meta[ match( out$feature, meta$feature ), extra ]
    }
    attr( out, "notes" ) <- notes
    out
}


#' Variance table with one row per feature
#' @title Wide Variance Table
#' @param table Result of \code{\link{variance.table}}.
#' @return \code{data.frame} with the label columns, then the false discovery
#'   rate (where tested) and the percentage of variation of each term, ordered
#'   by the false discovery rate of the group.
#' @keywords internal
variance.wide <- function( table ) {
    first <- table[ table$term == "Group", , drop = FALSE ]
    out <- first[ , intersect( c( "feature", "label", "channel" ), names( table ) ), drop = FALSE ]
    for ( name in unique( table$term ) ) {
        r <- table[ table$term == name, , drop = FALSE ]
        r <- r[ match( out$feature, r$feature ), ]
        if ( any( nzchar( r$test ) ) ) out[[ paste( name, "FDR" ) ]] <- r$adj.P.Val
        out[[ paste( name, "%" ) ]] <- r$variance.percent
    }
    out[ order( first$adj.P.Val ), , drop = FALSE ]
}
