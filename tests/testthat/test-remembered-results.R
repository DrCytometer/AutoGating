test_that( "remembered results equal calculated ones", {
    set.seed( 1 )
    x <- c( stats::rnorm( 600, 0.2, 0.04 ), stats::rnorm( 300, 0.6, 0.08 ) )
    forget.results()
    for ( pass in 1:2 ) {
        expect_identical( kde.grid( x ), calculate.kde.grid( x, 512L ) )
        expect_identical( fit.mixture( x, 2L ), calculate.mixture( x, 2L, 1e-3, 200L ) )
        expect_identical( negative.spread( x, 0.2 ), calculate.negative.spread( x, 0.2 ) )
    }
    expect_equal( ag.remembered$count, 3L )
} )

test_that( "a result is calculated once for the same key and again for another", {
    forget.results()
    calls <- 0L
    square <- function( v ) { calls <<- calls + 1L; v^2 }
    expect_equal( remember( list( "square", 3 ), square( 3 ) ), 9 )
    expect_equal( remember( list( "square", 3 ), square( 3 ) ), 9 )
    expect_equal( calls, 1L )
    expect_equal( remember( list( "square", 4 ), square( 4 ) ), 16 )
    expect_equal( calls, 2L )
} )

test_that( "the store is emptied when it is full", {
    forget.results()
    limit <- ag.remembered$limit
    on.exit( { ag.remembered$limit <- limit; forget.results() } )
    ag.remembered$limit <- 2L
    for ( i in 1:3 ) remember( list( "number", i ), i )
    expect_equal( ag.remembered$count, 1L )
} )
