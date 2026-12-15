test_that( "the logicle width ignores samples whose negatives are outliers", {
    set.seed( 3 )
    real <- lapply( 1:3, function( i ) stats::rnorm( 5000, 1000, 800 ) )
    bright <- lapply( 1:3, function( i ) c( stats::rnorm( 10000, 50000, 5000 ), stats::rnorm( 30, -80000, 40000 ) ) )
    expect_equal( parks.moore.w( c( real, bright ), 262144, 4.5 ), parks.moore.w( real, 262144, 4.5 ) )
    expect_null( parks.moore.w( bright, 262144, 4.5 ) )
    expect_null( parks.moore.w( stats::runif( 3000, 10, 1e5 ), 262144, 4.5 ) )
} )

test_that( "the negative reference is the median of the samples' own estimates", {
    set.seed( 4 )
    samples <- list( stats::rnorm( 4000, 0, 100 ), stats::rnorm( 4000, 0, 1000 ), stats::rnorm( 4000, 0, 10000 ) )
    own <- vapply( samples, function( a ) stats::quantile( a[ a < 0 ], 0.05, names = FALSE ), numeric( 1 ) )
    expect_equal( negative.reference( samples ), stats::median( own ) )
    few <- lapply( 1:3, function( i ) c( stats::rnorm( 2000, 30000, 3000 ), -seq( 100, 2000, length.out = 30 ) ) )
    expect_equal( negative.reference( few ),
                  stats::quantile( unlist( lapply( few, function( a ) a[ a < 0 ] ) ), 0.05, names = FALSE ) )
} )
