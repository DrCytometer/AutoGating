# sample_analysis.R
#
# All populations and markers of a sample taken together:
#
#   sample.pca          a map of the samples (principal component analysis):
#                       samples with a similar profile lie close together.
#   group.prediction      which small set of features separates two groups, and
#                       how well, with lasso logistic regression and random
#                       forest.
#   immune.age.model    how well the features predict a number, such as age,
#                       with an elastic net.
#
# The last two are judged by nested cross-validation: every sample is
# predicted by models that never saw it, all ranking, scaling and choice of
# settings happens inside the training samples, and the split is repeated.
# The samples of one individual can be kept on one side of every split;
# otherwise a model is tested on individuals it was trained on and looks
# better than it is.


sample.analysis.defaults <- list(
    min.per.group = 10L, recommended.per.group = 30L, min.individuals = 4L, min.age.samples = 20L, recommended.age.samples = 40L,
    age.mixes = c( 0.2, 0.5, 0.8, 1 ), age.penalties = 30L, age.min.observed = 0.8, age.permutations = 100L,
    trees = 300L, depths = c( 2L, 4L, 0L ), max.panel = 50L,
    panel.sizes = c( 1L, 2L, 3L, 4L, 5L, 6L, 8L, 10L, 12L, 15L, 20L, 25L, 30L, 40L, 50L ) )


#' Features of each sample
#'
#' @title Sample Features
#'
#' @param statistics Result of \code{\link{differential.statistics}} or
#'   \code{\link{trend.statistics}}.
#' @param labels Labels of the populations, named by key.
#' @param sources Any of "frequencies", "counts" and "markers".
#' @param log.frequencies Take log2 of the frequencies (% + 0.01).
#'
#' @return Matrix samples x features with an attribute meta (feature, label,
#'   key, source), without features that are missing or constant.
#'
#' @export
sample.features <- function( statistics, labels, sources = "frequencies", log.frequencies = FALSE ) {
    from <- list( frequencies = "frequency.values", counts = "count.values", markers = "marker.values" )
    word <- c( frequencies = "%", counts = "count", markers = "" )
    values <- list()
    meta <- list()
    for ( s in intersect( names( from ), sources ) ) {
        x <- statistics[[ from[[ s ]] ]]
        if ( is.null( x ) || ncol( x ) == 0L ) next
        if ( s == "frequencies" && log.frequencies ) x <- log2( x + 0.01 )
        key <- if ( s == "markers" ) sub( " \\| [^|]*$", "", colnames( x ) ) else colnames( x )
        text <- unname( ifelse( is.na( labels[ key ] ), key, labels[ key ] ) )
        # Two populations with the same label are told apart by their key.
        by.label <- tapply( key, text, function( k ) length( unique( k ) ) )
        shared <- text %in% names( by.label )[ by.label > 1L ] & text != key
        text[ shared ] <- sprintf( "%s (%s)", text[ shared ], key[ shared ] )
        what <- if ( s == "markers" ) sub( "^.* \\| ", "", colnames( x ) ) else word[[ s ]]
        meta[[ s ]] <- data.frame( feature = paste( s, colnames( x ), sep = ":" ), label = paste( text, what ), key = key, source = s, stringsAsFactors = FALSE )
        colnames( x ) <- meta[[ s ]]$feature
        values[[ s ]] <- x
    }
    if ( length( values ) == 0L ) stop( "None of the chosen tables were made by the statistics.", call. = FALSE )
    x <- do.call( cbind, unname( values ) )
    meta <- do.call( rbind, unname( meta ) )
    use <- feature.varies( x )
    out <- x[ , use, drop = FALSE ]
    attr( out, "meta" ) <- meta[ use, , drop = FALSE ]
    out
}

feature.varies <- function( x ) {
    s <- apply( x, 2L, stats::sd, na.rm = TRUE )
    is.finite( s ) & s > 1e-12
}


#' Map of the samples by their populations
#'
#' @title Sample PCA
#'
#' @description
#' Principal component analysis of the samples: each feature is scaled to
#' mean 0 and standard deviation 1 (missing values at the mean) and the two
#' directions along which the samples differ most are kept.  The loadings,
#' the correlation of each feature with the two directions, are reduced to
#' the longest.
#'
#' @param n.loadings Number of loadings kept.
#' @inheritParams sample.features
#'
#' @return List with scores (sample, PC1, PC2), loadings (feature, label,
#'   key, PC1, PC2), explained (share of the variance of each) and sources.
#'
#' @export
sample.pca <- function( statistics, labels, sources = "frequencies", n.loadings = 10L ) {
    x <- sample.features( statistics, labels, sources )
    meta <- attr( x, "meta" )
    if ( nrow( x ) < 3L || ncol( x ) < 2L ) stop( "The sample PCA needs at least 3 samples and 2 features.", call. = FALSE )
    centre <- colMeans( x, na.rm = TRUE )
    z <- sweep( x, 2L, centre )
    z <- sweep( z, 2L, sqrt( colMeans( z^2, na.rm = TRUE ) ), "/" )
    z[ is.na( z ) ] <- 0
    p <- stats::prcomp( z )
    turn <- sign( p$rotation[ cbind( apply( abs( p$rotation[ , 1:2 ] ), 2L, which.max ), 1:2 ) ] )
    at <- sweep( p$x[ , 1:2 ], 2L, turn, "*" )
    load <- sweep( p$rotation[ , 1:2 ], 2L, turn * p$sdev[ 1:2 ], "*" )
    longest <- utils::head( order( -sqrt( rowSums( load^2 ) ) ), max( 1L, as.integer( n.loadings ) ) )
    list( scores = data.frame( sample = rownames( x ), PC1 = at[ , 1L ], PC2 = at[ , 2L ], stringsAsFactors = FALSE, row.names = NULL ),
          loadings = data.frame( meta[ longest, c( "feature", "label", "key" ) ], PC1 = load[ longest, 1L ], PC2 = load[ longest, 2L ], row.names = NULL,
                                 stringsAsFactors = FALSE ),
          explained = ( p$sdev^2 / sum( p$sdev^2 ) )[ 1:2 ], sources = sources )
}


#' Folds for cross-validation
#'
#' @title Stratified Folds
#'
#' @param y Class of each sample, or \code{NULL} for unstratified folds.
#' @param k Number of folds.
#' @param block Samples of one block stay in one fold (\code{NULL}: samples
#'   alone).
#'
#' @return Fold of each sample.
#'
#' @keywords internal
stratified.folds <- function( y, k, block = NULL ) {
    n <- if ( is.null( y ) ) length( block ) else length( y )
    if ( is.null( block ) ) block <- seq_len( n )
    stratum <- if ( is.null( y ) ) rep( "", n ) else as.character( y )
    makeup <- tapply( stratum, block, function( s ) paste( sort( unique( s ) ), collapse = "\r" ) )
    fold <- stats::setNames( integer( length( makeup ) ), names( makeup ) )
    first <- 0L
    for ( members in split( names( makeup ), makeup ) ) {
        members <- members[ sample.int( length( members ) ) ]
        fold[ members ] <- ( first + seq_along( members ) - 1L ) %% k + 1L
        first <- first + length( members )
    }
    unname( fold[ as.character( block ) ] )
}


#' Area under the ROC curve
#' @title Rank AUC
#' @param y Logical, the positive class.
#' @param score Numeric score.
#' @return The chance that a positive sample scores above a negative one.
#' @keywords internal
rank.auc <- function( y, score ) {
    ok <- is.finite( score )
    y <- y[ ok ]
    n1 <- sum( y )
    n0 <- sum( !y )
    if ( n1 == 0L || n0 == 0L ) return( NA_real_ )
    ( sum( rank( score[ ok ] )[ y ] ) - n1 * ( n1 + 1 ) / 2 ) / ( n1 * n0 )
}


#' Fill and scale features by the training samples
#' @title Training Scale
#' @param train,test Matrices samples x features.
#' @return List with train and test: missing values at the training median,
#'   then mean 0 and standard deviation 1 in the training samples.
#' @keywords internal
training.scale <- function( train, test ) {
    middle <- apply( train, 2L, stats::median, na.rm = TRUE )
    middle[ !is.finite( middle ) ] <- 0
    fill <- function( x ) { gap <- which( is.na( x ), arr.ind = TRUE ); x[ gap ] <- middle[ gap[ , 2L ] ]; x }
    train <- fill( train )
    test <- fill( test )
    centre <- colMeans( train )
    spread <- sqrt( colMeans( sweep( train, 2L, centre )^2 ) )
    spread[ spread < 1e-12 ] <- 1
    scaled <- function( x ) sweep( sweep( x, 2L, centre ), 2L, spread, "/" )
    list( train = scaled( train ), test = scaled( test ), filled = train, filled.test = test )
}


#' Logistic regression with a ridge penalty
#' @title Ridge Logistic Regression
#' @param x Scaled matrix samples x features.
#' @param y Logical, the positive class.
#' @param w Weight of each sample.
#' @param penalty Weight of half the sum of the squared coefficients.
#' @return Coefficients, intercept first (not penalised).
#' @keywords internal
ridge.logistic <- function( x, y, w, penalty = 1 ) {
    X <- cbind( 1, x )
    P <- diag( c( 0, rep( penalty, ncol( x ) ) ), ncol( X ) )
    loss <- function( b ) {
        e <- drop( X %*% b )
        sum( w * ( ifelse( e > 30, e, log1p( exp( pmin( e, 30 ) ) ) ) - y * e ) ) + sum( diag( P ) * b^2 ) / 2
    }
    b <- numeric( ncol( X ) )
    now <- loss( b )
    for ( i in 1:50 ) {
        p <- stats::plogis( drop( X %*% b ) )
        step <- solve( crossprod( X, X * ( w * p * ( 1 - p ) ) ) + P + diag( 1e-10, ncol( X ) ), crossprod( X, w * ( y - p ) ) - P %*% b )
        size <- 1
        repeat {
            new <- loss( b + size * drop( step ) )
            if ( is.finite( new ) && new <= now + 1e-12 || size < 1e-6 ) break
            size <- size / 2
        }
        b <- b + size * drop( step )
        if ( abs( now - new ) < 1e-9 ) break
        now <- new
    }
    b
}

needs.package <- function( package, what ) if ( !requireNamespace( package, quietly = TRUE ) )
    stop( sprintf( "%s needs the R package '%s': install.packages( \"%s\" ).", what, package, package ), call. = FALSE )


#' Features that separate two groups
#'
#' @title Group Prediction
#'
#' @description
#' Nested cross-validation of two models that predict a sample's group from
#' its features, with both groups weighted alike:
#' \describe{
#'   \item{Lasso}{logistic regression that keeps few features; its penalty is
#'     chosen by an inner cross-validation.}
#'   \item{Random forest}{\code{trees} decision trees; their depth is chosen
#'     on the samples each tree was not grown on.}
#' }
#' Performance is the area under the ROC curve (AUC: the chance that a sample
#' of \code{positive} scores above one of \code{negative}; 0.5 is guessing)
#' and the balanced accuracy (mean share of each group classified
#' correctly).  A third model uses only the few features that differ most in
#' the training samples, to find how small a panel does nearly as well.
#'
#' @param features Result of \code{\link{sample.features}}.
#' @param groups Group of each sample, named by sample.
#' @param positive,negative The two groups.
#' @param individual Individual of each sample (named by sample); given, the
#'   samples of one individual stay together in every split.
#' @param models Any of "lasso" and "forest".
#' @param folds,repeats,inner.folds Outer folds, repeats of the outer split
#'   and inner folds.
#' @param seed Random seed.
#' @param progress Function of a fraction and a text, or \code{NULL}.
#'
#' @return List with performance (model, AUC, AUC.sd, balanced.accuracy,
#'   balanced.accuracy.sd), roc (model, false.positive, true.positive),
#'   importance (feature, label, key, direction, lasso.selection: share of
#'   the fits that keep the feature, lasso.coefficient, forest.importance,
#'   forest.importance.sd), panel (n.features, AUC, AUC.sd) and summary
#'   (positive, negative, n, n.features, minimal.panel: smallest panel with
#'   95% of the best AUC, folds, repeats, individuals, note).
#'
#' @export
group.prediction <- function( features, groups, positive, negative, individual = NULL, models = c( "lasso", "forest" ), folds = 5L,
                            repeats = 5L, inner.folds = 3L, seed = 42L, progress = NULL ) {
    defaults <- sample.analysis.defaults
    models <- match.arg( models, several.ok = TRUE )
    if ( "lasso" %in% models ) needs.package( "glmnet", "The lasso" )
    if ( "forest" %in% models ) needs.package( "ranger", "The random forest" )
    meta <- attr( features, "meta" )
    group <- groups[ rownames( features ) ]
    use <- group %in% c( positive, negative )
    x <- features[ use, , drop = FALSE ]
    vary <- feature.varies( x )
    x <- x[ , vary, drop = FALSE ]
    meta <- meta[ vary, , drop = FALSE ]
    y <- unname( group[ use ] == positive )
    size <- stats::setNames( c( sum( y ), sum( !y ) ), c( positive, negative ) )
    detail <- paste( names( size ), size, collapse = ", " )
    if ( min( size ) < defaults$min.per.group )
        stop( sprintf( "The prediction needs at least %d samples in each group (%s).", defaults$min.per.group, detail ), call. = FALSE )
    if ( ncol( x ) == 0L ) stop( "No feature varies.", call. = FALSE )
    block <- if ( !is.null( individual ) ) as.character( individual[ rownames( x ) ] )
    if ( !is.null( block ) && anyNA( block ) ) stop( "Some samples have no individual.", call. = FALSE )
    if ( !is.null( block ) && !anyDuplicated( block ) ) block <- NULL
    smallest <- if ( is.null( block ) ) min( size ) else min( length( unique( block[ y ] ) ), length( unique( block[ !y ] ) ) )
    if ( !is.null( block ) && smallest < defaults$min.individuals )
        stop( sprintf( "Keeping individuals together needs at least %d of them in each group; the smaller group has %d.",
                       defaults$min.individuals, smallest ), call. = FALSE )
    k <- min( folds, smallest )
    k.inner <- max( 2L, min( inner.folds, smallest - smallest %/% k - 1L ) )
    balance <- function( y ) ifelse( y, length( y ) / ( 2 * sum( y ) ), length( y ) / ( 2 * sum( !y ) ) )
    welch <- function( x, y ) {
        part <- function( rows ) {
            v <- x[ rows, , drop = FALSE ]
            n <- colSums( is.finite( v ) )
            m <- colMeans( v, na.rm = TRUE )
            list( m = m, v = colSums( sweep( v, 2L, m )^2, na.rm = TRUE ) / pmax( n - 1, 1 ) / n )
        }
        a <- part( y )
        b <- part( !y )
        t <- abs( a$m - b$m ) / sqrt( a$v + b$v )
        ifelse( is.finite( t ), t, 0 )
    }
    lasso <- function( tr, te ) {
        s <- training.scale( x[ tr, , drop = FALSE ], x[ te, , drop = FALSE ] )
        two <- function( m ) if ( ncol( m ) == 1L ) cbind( m, 0 ) else m
        path <- function( n ) 10^seq( 2, -2, length.out = 15L ) / n
        fold <- stratified.folds( y[ tr ], k.inner, block[ tr ] )
        fit <- function( a, y ) suppressWarnings( glmnet::glmnet( two( a ), y + 0, family = "binomial", weights = balance( y ),
                                                                  lambda = path( length( y ) ), standardize = FALSE ) )
        auc <- vapply( seq_len( k.inner ), function( f ) {
            inner <- training.scale( x[ tr[ fold != f ], , drop = FALSE ], x[ tr[ fold == f ], , drop = FALSE ] )
            m <- fit( inner$train, y[ tr[ fold != f ] ] )
            p <- stats::predict( m, two( inner$test ), s = path( sum( fold != f ) ) )
            apply( p, 2L, function( v ) rank.auc( y[ tr[ fold == f ] ], v ) )
        }, numeric( 15L ) )
        best <- which.max( rowMeans( auc, na.rm = TRUE ) )
        m <- fit( s$train, y[ tr ] )
        at <- path( length( tr ) )[ best ]
        list( p = drop( stats::predict( m, two( s$test ), s = at, type = "response" ) ),
              coefficient = as.numeric( stats::coef( m, s = at ) )[ 1L + seq_len( ncol( x ) ) ] )
    }
    forest <- function( tr, te, seed ) {
        s <- training.scale( x[ tr, , drop = FALSE ], x[ te, , drop = FALSE ] )
        name <- paste0( "v", seq_len( ncol( x ) ) )
        a <- stats::setNames( as.data.frame( s$filled ), name )
        b <- stats::setNames( as.data.frame( s$filled.test ), name )
        class <- factor( y[ tr ], levels = c( FALSE, TRUE ) )
        w <- balance( y[ tr ] )
        fits <- lapply( defaults$depths, function( d ) ranger::ranger( x = a, y = class, num.trees = defaults$trees, max.depth = d, probability = TRUE,
            min.node.size = 1L, class.weights = c( w[ !y[ tr ] ][ 1L ], w[ y[ tr ] ][ 1L ] ), importance = "impurity", seed = seed, num.threads = 1L ) )
        best <- fits[[ which.max( vapply( fits, function( m ) rank.auc( y[ tr ], m$predictions[ , "TRUE" ] ), numeric( 1 ) ) ) ]]
        list( p = stats::predict( best, b, num.threads = 1L )$predictions[ , "TRUE" ],
              importance = unname( best$variable.importance / max( sum( best$variable.importance ), 1e-300 ) ) )
    }
    sizes <- unique( pmin( defaults$panel.sizes, ncol( x ) ) )
    done <- seeded.call( seed, function() {
        guess <- lapply( stats::setNames( nm = models ), function( m ) matrix( NA_real_, length( y ), repeats ) )
        panel <- array( NA_real_, c( length( y ), length( sizes ), repeats ) )
        coefficients <- importances <- NULL
        for ( r in seq_len( repeats ) ) {
            fold <- stratified.folds( y, k, block )
            for ( f in seq_len( k ) ) {
                if ( !is.null( progress ) ) progress( ( ( r - 1 ) * k + f - 1 ) / ( repeats * k ), sprintf( "Repeat %d of %d, fold %d of %d", r, repeats, f, k ) )
                tr <- which( fold != f )
                te <- which( fold == f )
                if ( "lasso" %in% models ) {
                    m <- lasso( tr, te )
                    guess$lasso[ te, r ] <- m$p
                    coefficients <- rbind( coefficients, m$coefficient )
                }
                if ( "forest" %in% models ) {
                    m <- forest( tr, te, seed + r )
                    guess$forest[ te, r ] <- m$p
                    importances <- rbind( importances, m$importance )
                }
                top <- order( -welch( x[ tr, , drop = FALSE ], y[ tr ] ) )
                s <- training.scale( x[ tr, , drop = FALSE ], x[ te, , drop = FALSE ] )
                for ( i in seq_along( sizes ) ) {
                    cols <- top[ seq_len( sizes[ i ] ) ]
                    b <- ridge.logistic( s$train[ , cols, drop = FALSE ], y[ tr ], balance( y[ tr ] ) )
                    panel[ te, i, r ] <- stats::plogis( drop( cbind( 1, s$test[ , cols, drop = FALSE ] ) %*% b ) )
                }
            }
        }
        list( guess = guess, panel = panel, coefficients = coefficients, importances = importances )
    } )
    spread <- function( v ) if ( length( v ) > 1L ) stats::sd( v ) else 0
    grid <- seq( 0, 1, length.out = 101L )
    curve <- function( score ) {
        o <- order( -score )
        last <- !duplicated( score[ o ], fromLast = TRUE )
        tpr <- c( 0, ( cumsum( y[ o ] ) / sum( y ) )[ last ] )
        fpr <- c( 0, ( cumsum( !y[ o ] ) / sum( !y ) )[ last ] )
        stats::approx( fpr, tpr, grid, ties = max )$y
    }
    names.of <- c( lasso = "Lasso logistic regression", forest = "Random forest" )
    performance <- do.call( rbind, lapply( models, function( m ) {
        auc <- apply( done$guess[[ m ]], 2L, function( p ) rank.auc( y, p ) )
        accuracy <- apply( done$guess[[ m ]], 2L, function( p ) mean( c( mean( p[ y ] >= 0.5 ), mean( p[ !y ] < 0.5 ) ) ) )
        data.frame( model = names.of[[ m ]], AUC = mean( auc ), AUC.sd = spread( auc ), balanced.accuracy = mean( accuracy ),
                    balanced.accuracy.sd = spread( accuracy ), stringsAsFactors = FALSE )
    } ) )
    roc <- do.call( rbind, lapply( models, function( m ) {
        tpr <- rowMeans( apply( done$guess[[ m ]], 2L, curve ) )
        data.frame( model = names.of[[ m ]], false.positive = c( 0, grid ), true.positive = c( 0, tpr ), stringsAsFactors = FALSE )
    } ) )
    importance <- data.frame( meta[ , c( "feature", "label", "key" ) ],
                              direction = sign( colMeans( x[ y, , drop = FALSE ], na.rm = TRUE ) - colMeans( x[ !y, , drop = FALSE ], na.rm = TRUE ) ),
                              stringsAsFactors = FALSE )
    if ( "lasso" %in% models ) {
        importance$lasso.selection <- colMeans( done$coefficients != 0 )
        importance$lasso.coefficient <- colMeans( done$coefficients )
    }
    if ( "forest" %in% models ) {
        importance$forest.importance <- colMeans( done$importances )
        importance$forest.importance.sd <- apply( done$importances, 2L, spread )
    }
    keys <- intersect( c( "lasso.selection", "forest.importance" ), names( importance ) )
    importance <- importance[ do.call( order, lapply( keys, function( n ) -importance[[ n ]] ) ), ]
    rownames( importance ) <- NULL
    auc <- matrix( apply( done$panel, c( 2L, 3L ), function( p ) rank.auc( y, p ) ), length( sizes ) )
    panel <- data.frame( n.features = sizes, AUC = rowMeans( auc ), AUC.sd = apply( auc, 1L, spread ) )
    best <- max( panel$AUC )
    if ( !is.null( progress ) ) progress( 1, "Done" )
    list( performance = performance, roc = roc, importance = importance, panel = panel,
          summary = list( positive = positive, negative = negative, n = size, n.features = ncol( x ),
                          minimal.panel = min( panel$n.features[ panel$AUC >= 0.95 * best ] ), best.panel.AUC = best, folds = k, repeats = repeats,
                          individuals = if ( !is.null( block ) ) length( unique( block ) ),
                          note = if ( min( size ) < defaults$recommended.per.group )
                              sprintf( "%s: the results are noisy; %d or more samples in each group are recommended.", detail, defaults$recommended.per.group ) else "" ) )
}


#' Elastic net with its settings chosen by cross-validation
#'
#' @title Fit Elastic Net
#'
#' @param x Matrix samples x features.
#' @param y Numeric target.
#' @param block Block of each sample.
#' @param folds Inner folds.
#'
#' @return List with predict (function of a matrix), coefficients, bias
#'   (intercept and slope of the error of the cross-validated predictions on
#'   the target) and setting (penalty and mix).
#'
#' @keywords internal
fit.elastic.net <- function( x, y, block, folds = 3L ) {
    defaults <- sample.analysis.defaults
    if ( ncol( x ) == 1L ) x <- cbind( x, 0 )
    k <- max( 2L, min( folds, length( unique( block ) ) ) )
    fold <- stratified.folds( NULL, k, block )
    s <- training.scale( x, x )
    inner <- lapply( seq_len( k ), function( f ) training.scale( x[ fold != f, , drop = FALSE ], x[ fold == f, , drop = FALSE ] ) )
    best <- list( error = Inf )
    for ( mix in defaults$age.mixes ) {
        top <- max( abs( crossprod( s$train, y - mean( y ) ) ) ) / length( y ) / mix
        path <- max( top, 1e-8 ) * 10^seq( 0, -3, length.out = defaults$age.penalties )
        fit <- function( a, y ) suppressWarnings( glmnet::glmnet( a, y, alpha = mix, lambda = path, standardize = FALSE, thresh = 1e-6 ) )
        guess <- matrix( NA_real_, length( y ), length( path ) )
        for ( f in seq_len( k ) ) guess[ fold == f, ] <- stats::predict( fit( inner[[ f ]]$train, y[ fold != f ] ), inner[[ f ]]$test, s = path )
        error <- colMeans( ( guess - y )^2 )
        i <- which.min( error )
        if ( error[ i ] < best$error ) best <- list( error = error[ i ], mix = mix, penalty = path[ i ], guess = guess[ , i ], model = fit( s$train, y ) )
    }
    coefficients <- as.numeric( stats::coef( best$model, s = best$penalty ) )
    list( predict = function( new ) {
              if ( ncol( new ) == 1L ) new <- cbind( new, 0 )
              drop( cbind( 1, training.scale( x, new )$test ) %*% coefficients )
          },
          coefficients = coefficients[ -1L ], bias = unname( qr.coef( qr( cbind( 1, y ) ), best$guess - y ) ),
          setting = c( penalty = best$penalty, mix = best$mix ) )
}


#' Predict a number from the immune profile
#'
#' @title Immune Age Model
#'
#' @description
#' How well the features predict a numeric variable, such as age, which
#' features carry the prediction, and the gap of each sample: the predicted
#' minus the actual value.  A sample placed older than it is may be ahead for
#' its age.
#'
#' The model is an elastic net, a linear regression whose penalty keeps few
#' features but shares weight among correlated ones.  The predictions of such
#' a model are pulled towards the middle, so the plain gap follows the
#' variable; the corrected gap has that trend removed, as estimated within
#' the training samples (de Lange and Cole 2020), and only it should be
#' compared between samples or groups.  The whole procedure is repeated with
#' the variable shuffled among individuals to learn what chance gives.
#'
#' @param target The variable, named by sample.
#' @param group In-model group: with \code{groups}, only its samples are used
#'   to train and test; those of other groups are predicted by a final model.
#' @param permutations Repeats with the variable shuffled.
#' @inheritParams group.prediction
#'
#' @return List with performance (mean.error: mean absolute error, R2,
#'   correlation: rank correlation, each with .sd over the repeats,
#'   mean.error.baseline of always predicting the mean, P.Value: chance of an
#'   error as small), predictions (sample, group, actual, predicted,
#'   predicted.sd, gap, corrected.gap, cross.validated), by.group, importance
#'   (feature, label, key, selection, coefficient, direction), chance and
#'   summary.
#'
#' @references de Lange AG, Cole JH (2020). Commentary: Correction procedures
#'   in brain-age prediction. NeuroImage Clin 26:102229.
#'
#' @export
immune.age.model <- function( features, target, groups = NULL, group = NULL, individual = NULL, folds = 5L, repeats = 5L, inner.folds = 3L,
                              permutations = sample.analysis.defaults$age.permutations, seed = 42L, progress = NULL ) {
    needs.package( "glmnet", "The immune age model" )
    defaults <- sample.analysis.defaults
    meta <- attr( features, "meta" )
    samples <- rownames( features )
    groups <- if ( is.null( groups ) ) stats::setNames( rep( "all", length( samples ) ), samples ) else groups[ samples ]
    actual <- as.numeric( target[ samples ] )
    inside <- is.finite( actual ) & ( is.null( group ) | groups %in% group )
    outside <- !inside & !is.null( group ) & !is.na( groups ) & !( groups %in% group )
    n <- sum( inside )
    if ( n < defaults$min.age.samples )
        stop( sprintf( "The model needs at least %d samples with a value (%d here).", defaults$min.age.samples, n ), call. = FALSE )
    x <- features[ inside, , drop = FALSE ]
    use <- feature.varies( x ) & colMeans( is.finite( x ) ) >= defaults$age.min.observed
    if ( !any( use ) ) stop( sprintf( "No feature is measured in %g%% of the samples.", 100 * defaults$age.min.observed ), call. = FALSE )
    x <- x[ , use, drop = FALSE ]
    y <- actual[ inside ]
    block <- if ( is.null( individual ) ) samples[ inside ] else as.character( individual[ samples[ inside ] ] )
    if ( anyNA( block ) ) stop( "Some samples have no individual.", call. = FALSE )
    k <- max( 2L, min( folds, length( unique( block ) ) ) )
    scores <- function( y, p ) c( mean.error = mean( abs( p - y ) ), R2 = 1 - sum( ( p - y )^2 ) / sum( ( y - mean( y ) )^2 ),
                                  correlation = suppressWarnings( stats::cor( p, y, method = "spearman" ) ) )
    done <- seeded.call( seed, function() {
        steps <- ( repeats + permutations ) * k
        step <- 0L
        round <- function( y, text, keep ) {
            guess <- gap <- numeric( n )
            fold <- stratified.folds( NULL, k, block )
            for ( f in seq_len( k ) ) {
                if ( !is.null( progress ) ) progress( step / steps, text )
                te <- fold == f
                m <- fit.elastic.net( x[ !te, , drop = FALSE ], y[ !te ], block[ !te ], inner.folds )
                guess[ te ] <- m$predict( x[ te, , drop = FALSE ] )
                gap[ te ] <- guess[ te ] - y[ te ] - m$bias[ 1L ] - m$bias[ 2L ] * y[ te ]
                if ( keep ) coefficients <<- rbind( coefficients, m$coefficients[ seq_len( ncol( x ) ) ] )
                step <<- step + 1L
            }
            list( guess = guess, gap = gap )
        }
        coefficients <- NULL
        real <- lapply( seq_len( repeats ), function( r ) round( y, sprintf( "Repeat %d of %d", r, repeats ), TRUE ) )
        shared <- all( tapply( y, block, function( v ) length( unique( v ) ) ) == 1L )
        chance <- vapply( seq_len( permutations ), function( i ) {
            mixed <- if ( shared ) {
                first <- which( !duplicated( block ) )
                stats::setNames( y[ first ][ sample.int( length( first ) ) ], block[ first ] )[ block ]
            } else y[ sample.int( n ) ]
            mixed <- unname( mixed )
            scores( mixed, round( mixed, sprintf( "Chance check %d of %d", i, permutations ), FALSE )$guess )[[ 1L ]]
        }, numeric( 1 ) )
        list( guess = vapply( real, `[[`, numeric( n ), "guess" ), gap = vapply( real, `[[`, numeric( n ), "gap" ), coefficients = coefficients,
              chance = chance, final = if ( any( outside ) ) fit.elastic.net( x, y, block, inner.folds ) )
    } )
    each <- apply( done$guess, 2L, function( p ) scores( y, p ) )
    spread <- function( v ) if ( length( v ) > 1L ) stats::sd( v ) else 0
    performance <- data.frame( mean.error = mean( each[ 1L, ] ), mean.error.sd = spread( each[ 1L, ] ), R2 = mean( each[ 2L, ] ), R2.sd = spread( each[ 2L, ] ),
        correlation = mean( each[ 3L, ] ), correlation.sd = spread( each[ 3L, ] ), mean.error.baseline = mean( abs( y - mean( y ) ) ) * n / ( n - 1 ),
        P.Value = if ( permutations > 0L ) ( 1 + sum( done$chance <= mean( each[ 1L, ] ) ) ) / ( 1 + permutations ) else NA_real_ )
    middle <- rowMeans( done$guess )
    predictions <- data.frame( sample = samples[ inside ], group = unname( groups[ inside ] ), actual = y, predicted = middle,
        predicted.sd = apply( done$guess, 1L, spread ), gap = middle - y, corrected.gap = rowMeans( done$gap ), cross.validated = TRUE, stringsAsFactors = FALSE )
    if ( any( outside ) ) {
        p <- done$final$predict( features[ outside, use, drop = FALSE ] )
        gap <- p - actual[ outside ]
        predictions <- rbind( predictions, data.frame( sample = samples[ outside ], group = unname( groups[ outside ] ), actual = actual[ outside ], predicted = p,
            predicted.sd = NA_real_, gap = gap, corrected.gap = gap - done$final$bias[ 1L ] - done$final$bias[ 2L ] * actual[ outside ],
            cross.validated = FALSE, stringsAsFactors = FALSE ) )
    }
    rownames( predictions ) <- NULL
    by.group <- do.call( rbind, lapply( split( predictions, factor( predictions$group, levels = unique( predictions$group ) ) ), function( d ) {
        known <- d[ is.finite( d$actual ), , drop = FALSE ]
        average <- function( v ) if ( length( v ) ) mean( v ) else NA_real_
        data.frame( group = d$group[ 1L ], in.model = d$cross.validated[ 1L ], n = nrow( d ), mean.predicted = mean( d$predicted ), n.actual = nrow( known ),
                    mean.error = average( abs( known$gap ) ), mean.gap = average( known$gap ), mean.corrected.gap = average( known$corrected.gap ),
                    correlation = if ( nrow( known ) > 2L ) suppressWarnings( stats::cor( known$predicted, known$actual, method = "spearman" ) ) else NA_real_,
                    stringsAsFactors = FALSE )
    } ) )
    rownames( by.group ) <- NULL
    importance <- data.frame( meta[ use, c( "feature", "label", "key" ) ], selection = colMeans( done$coefficients != 0 ),
                              coefficient = colMeans( done$coefficients ), stringsAsFactors = FALSE )
    importance$direction <- sign( importance$coefficient )
    importance <- importance[ order( -importance$selection, -abs( importance$coefficient ) ), ]
    rownames( importance ) <- NULL
    if ( !is.null( progress ) ) progress( 1, "Done" )
    list( performance = performance, predictions = predictions, by.group = by.group, importance = importance, chance = done$chance,
          summary = list( n = n, group = group, n.features = ncol( x ), individuals = length( unique( block ) ), folds = k, repeats = repeats, permutations = permutations,
                          note = if ( n < defaults$recommended.age.samples )
                              sprintf( "%d samples: the results are noisy; %d or more are recommended.", n, defaults$recommended.age.samples ) else "" ) )
}
