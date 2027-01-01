# A function called t.cells() is a method of t() for the class "cells" to R and
# roxygen2, so no function name may start with the name of a generic.

method.names <- function( env ) {
    found <- Filter( function( f ) is.function( get( f, envir = env ) ) && utils::isS3method( f, envir = env ), ls( env, all.names = TRUE ) )
    # compare() is a generic of testthat, which is attached only while the tests run.
    found[ !( sub( "[.].*", "", found ) %in% getNamespaceExports( "testthat" ) ) ]
}

test_that( "names that start with a generic are found", {
    env <- new.env( parent = asNamespace( "AutoGating" ) )
    for ( f in c( "t.cells", "time.figure", "density.along", "fitted.values.of", "tcell.figure" ) ) assign( f, identity, env )
    expect_setequal( method.names( env ), c( "t.cells", "time.figure", "density.along", "fitted.values.of" ) )
} )

test_that( "only registered S3 methods are named like one", {
    ns <- asNamespace( "AutoGating" )
    registered <- getNamespaceInfo( ns, "S3methods" )[ , 3L ]
    expect_identical( setdiff( method.names( ns ), registered ), character( 0 ) )
} )

test_that( "no function of the app is named like an S3 method", {
    expect_identical( method.names( app.functions() ), character( 0 ) )
} )
