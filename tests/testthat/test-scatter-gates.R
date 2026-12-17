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

majority.events <- function( high = TRUE ) {
    set.seed( 21 )
    pop <- function( n, m ) cbind( stats::rlnorm( n, log( m ), 0.15 ), stats::rlnorm( n, log( m ), 0.15 ) )
    d <- rbind( pop( 8000, 0.03 ), pop( 1200, 0.03 * 10^0.3 ), if ( high ) pop( 600, 0.03 * 10^0.7 ) )
    d <- pmin( pmax( d, 1e-4 ), 0.99 )
    colnames( d ) <- c( "SSC", "CD15" )
    d
}

majority.gate <- function( gate.param = list( debris.majority = TRUE ) )
    list( gate.name = "g", gate.number = 1L, gate.type = "free", gate.marker.x = "SSC",
          gate.marker.y = "CD15", algorithm = "not_debris", gate.param = gate.param,
          populations = list( gran = list( label = "gran", region = "inside" ),
                              pbmc = list( label = "pbmc", region = "outside" ) ) )

test_that( "not_debris with the corner as the majority keeps only the high minority", {
    data <- majority.events()
    res <- train.scatter( majority.gate(), data )
    ev <- res$events$g
    expect_gt( mean( 9201:9800 %in% ev$gran ), 0.95 )
    expect_lt( mean( 8001:9200 %in% ev$gran ), 0.05 )
    expect_length( intersect( ev$gran, ev$pbmc ), 0L )
    expect_equal( sort( c( ev$gran, ev$pbmc ) ), seq_len( nrow( data ) ) )
    expect_identical( res$boundaries$g$gran$boundary, res$boundaries$g$pbmc$boundary )
    expect_equal( res$boundaries$g$pbmc$region, "outside" )
} )

test_that( "not_debris with debris.majority FALSE is unchanged", {
    data <- not.debris.events()
    run <- function( ... ) train.scatter( scatter.gate( "free", "not_debris", "FSC", "SSC", list( ... ) ), data )
    expect_identical( run( debris.majority = FALSE )$boundaries, run()$boundaries )
} )

test_that( "not_debris with the corner as the majority and no minority keeps nothing inside", {
    data <- majority.events( high = FALSE )
    res <- train.scatter( majority.gate(), data )
    expect_length( res$events$g$gran, 0L )
    expect_equal( res$events$g$pbmc, seq_len( nrow( data ) ) )
} )

test_that( "an outside population is the complement of the polygon in model files and figures", {
    gate <- majority.gate()
    data <- majority.events()
    res <- train.scatter( gate, data )
    model <- new.agmodel( list( gate ), res$boundaries )
    path <- tempfile( fileext = ".agmodel" )
    write.agmodel( model, path )
    back <- read.agmodel( path )
    expect_equal( back$gate.definitions[[ 1 ]]$populations$pbmc$region, "outside" )
    expect_equal( back$trained.boundaries$g$pbmc$region, "outside" )
    run <- function( m ) run.gating( m$gate.definitions, data, reference = m$trained.boundaries )
    applied <- run( back )
    expect_identical( applied$events, run( model )$events )
    expect_equal( lengths( applied$events$g ), c( gran = 0, pbmc = 0 ) +
                  c( length( res$events$g$gran ), nrow( data ) - length( res$events$g$gran ) ) )
    ann <- gate.annotations( gate, applied$boundaries$g, c( "SSC", "CD15" ), c( 0, 1 ), c( 0, 1 ) )
    expect_length( unique( ann$paths$group ), 1L )
    expect_equal( nrow( ann$labels ), 2L )
    expect_equal( unlist( ann$labels[ 2, c( "x", "y", "hjust", "vjust" ) ] ),
                  c( x = 0.02, y = 0.02, hjust = 0, vjust = 0 ) )
} )
