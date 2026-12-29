names.of <- c( "CD3", "LIVE DEAD Blue-A", "BV421-A" )

test_that( "a viability dye is found by its channel and through the panel", {
    skip_if( system.file( "extdata", "fluorophore_database.csv", package = "AutoSpectral" ) == "" )
    forget.results()
    for ( pass in 1:2 ) {
        expect_identical( viability.channels( names.of ), "LIVE DEAD Blue-A" )
        expect_identical( viability.channels( c( "CD3", "Dump" ), data.frame( dye = c( "BV421-A", "LIVE DEAD Blue-A" ), antigen = c( "CD3", "Dump" ) ) ), "Dump" )
        expect_identical( viability.channels( c( "CD3", "CD4" ) ), character( 0 ) )
    }
    expect_identical( viability.channels( c( NA, "" ) ), character( 0 ) )
} )

test_that( "each name is looked up in the fluorophore database once", {
    skip_if( system.file( "extdata", "fluorophore_database.csv", package = "AutoSpectral" ) == "" )
    forget.results()
    looked.up <- character( 0 )
    local_mocked_bindings( match.fluorophores = function( name, ... ) { looked.up <<- c( looked.up, name ); character( 0 ) } )
    for ( pass in 1:3 ) stained.channels( c( d1 = "CD3", d2 = "CD19", d3 = "CD4" ) )
    expect_equal( anyDuplicated( looked.up ), 0L )
    forget.results()
} )
