scatter.gate <- function( type, algorithm, x, y, gate.param = list() )
    list( gate.name = "g", gate.number = 1L, gate.type = type, gate.marker.x = x,
          gate.marker.y = y, populations = list( `in` = list( region = "inside" ) ),
          algorithm = algorithm, gate.param = gate.param )

train.scatter <- function( g, data ) {
    limits <- stats::setNames( list( c( 0, 1 ), c( 0, 1 ) ), colnames( data ) )
    train.boundaries( list( g ), data, axis.limits = limits )
}

kept <- function( res, rows ) mean( rows %in% res$events$g$`in` )

test_that( "the singlet band runs between the density edges", {
    set.seed( 6 )
    x <- stats::runif( 5000, 0.3, 0.6 )
    res <- train.scatter( scatter.gate( "singlets", "singlets", "A", "H" ),
                          cbind( A = x, H = x + stats::rnorm( 5000, 0, 0.01 ) ) )
    poly <- res$boundaries$g$`in`$boundary
    expect_equal( range( poly[ , 1 ] ), c( 0.3, 0.6 ), tolerance = 0.01 )
    expect_gt( kept( res, 1:5000 ), 0.97 )
} )

test_that( "the singlet band keeps debris and dead cells on the diagonal", {
    set.seed( 9 )
    x <- c( stats::rlnorm( 3000, log( 0.12 ), 0.3 ), stats::rnorm( 6000, 0.46, 0.05 ) )
    res <- train.scatter( scatter.gate( "singlets", "singlets", "A", "H" ),
                          cbind( A = x, H = x * ( 0.9 + stats::rnorm( length( x ), 0, 0.02 ) ) ) )
    expect_gt( kept( res, 1:3000 ), 0.9 )
    expect_gt( kept( res, 3001:9000 ), 0.97 )
} )

test_that( "singlets_mixture keeps populations at two ratios and drops doublets", {
    set.seed( 11 )
    a <- c( stats::rnorm( 5000, 0.25, 0.04 ), stats::rnorm( 4000, 0.45, 0.05 ) )
    h <- a * c( stats::rnorm( 5000, 0.68, 0.025 ), stats::rnorm( 4000, 0.87, 0.02 ) )
    ad <- stats::rnorm( 800, 0.8, 0.08 )
    res <- train.scatter( scatter.gate( "singlets", "singlets_mixture", "A", "H" ),
                          cbind( A = c( a, ad ), H = c( h, ad * stats::rnorm( 800, 0.42, 0.03 ) ) ) )
    expect_gt( kept( res, 1:5000 ), 0.97 )
    expect_gt( kept( res, 5001:9000 ), 0.97 )
    expect_lt( kept( res, 9001:9800 ), 0.05 )
    expect_equal( max( res$boundaries$g$`in`$boundary[ , 1 ] ), 1 )
} )

test_that( "the debris cut falls between dead and live cells when debris is tallest", {
    set.seed( 10 )
    x <- c( stats::rlnorm( 4000, log( 0.11 ), 0.2 ), stats::rlnorm( 2500, log( 0.23 ), 0.15 ),
            stats::rlnorm( 3500, log( 0.46 ), 0.08 ) )
    cut <- debris.cut( x )
    expect_gt( cut, 0.28 )
    expect_lt( cut, 0.38 )
} )

not.debris.events <- function( neutrophils = TRUE ) {
    set.seed( 12 )
    debris <- cbind( stats::rlnorm( 3000, log( 0.05 ), 0.35 ), stats::rlnorm( 3000, log( 0.012 ), 0.4 ) )
    neut <- cbind( stats::rlnorm( 4000, log( 0.22 ), 0.12 ), stats::rlnorm( 4000, log( 0.18 ), 0.15 ) )
    lymph <- cbind( stats::rlnorm( 4000, log( 0.45 ), 0.08 ), stats::rlnorm( 4000, log( 0.05 ), 0.12 ) )
    d <- pmin( pmax( rbind( debris, if ( neutrophils ) neut, lymph ), 1e-4 ), 0.99 )
    colnames( d ) <- c( "FSC", "SSC" )
    d
}

test_that( "not_debris keeps cells low on forward scatter and drops the debris corner", {
    res <- train.scatter( scatter.gate( "free", "not_debris", "FSC", "SSC" ), not.debris.events() )
    expect_lt( kept( res, 1:3000 ), 0.1 )
    expect_gt( kept( res, 3001:7000 ), 0.97 )
    expect_gt( kept( res, 7001:11000 ), 0.97 )
} )

test_that( "the not_debris factor moves the curve and the weight reshapes it", {
    data <- not.debris.events( neutrophils = FALSE )
    run <- function( ... ) train.scatter( scatter.gate( "free", "not_debris", "FSC", "SSC", list( ... ) ),
                                          data )$events$g$`in`
    base <- run()
    out <- run( threshold.factor = 2 )
    expect_lt( length( out ), length( base ) )
    expect_length( setdiff( out, base ), 0L )
    leaning <- run( debris.fsc.weight = 1.5 )
    expect_lte( mean( 1:3000 %in% leaning ), mean( 1:3000 %in% base ) + 0.01 )
    expect_gt( mean( 3001:7000 %in% leaning ), 0.97 )
} )

test_that( "not_debris without debris keeps everything", {
    set.seed( 13 )
    s <- log10( stats::rlnorm( 6000, log( 0.45 ), 0.08 ) ) + log10( stats::rlnorm( 6000, log( 0.1 ), 0.2 ) )
    expect_null( not.debris.cut( s ) )
} )
