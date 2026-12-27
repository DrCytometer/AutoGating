as.panel <- function( ... ) { m <- c( ... ); stats::setNames( as.list( m ), m ) }

test_that( "markers tell the species", {
    mouse <- detect.species( as.panel( "CD3", "CD4", "NK1.1", "F4/80", "Foxp3", "CD11b", "Gr-1", "CD44" ) )
    expect_equal( mouse$species, "mouse" )
    expect_equal( mouse$score, -1 )
    expect_true( all( c( "NK1.1", "F4/80", "Gr-1", "CD44" ) %in% mouse$mouse ) )
    human <- detect.species( as.panel( "CD3", "CD4", "CD14", "CD16", "FoxP3", "CD45RA", "CCR7", "CD26" ) )
    expect_equal( human$species, "human" )
    expect_equal( human$score, 1 )
    expect_length( human$mouse, 0 )
} )

test_that( "a few markers of the other species do not decide", {
    d <- detect.species( as.panel( "CD45RA", "CCR7", "CD56", "CD14", "CD11b", "CD62L", "CD103" ) )
    expect_equal( d$species, "human" )
    expect_true( d$score > 0 && d$score < 1 )
} )

test_that( "markers of both species leave the species open", {
    d <- detect.species( as.panel( "CD3", "CD4", "CD8", "CD19" ) )
    expect_true( is.na( d$species ) )
    expect_true( is.na( d$score ) )
} )

test_that( "the spelling of Foxp3 decides only without other markers", {
    expect_equal( detect.species( as.panel( "CD4", "Foxp3" ) )$species, "mouse" )
    expect_equal( detect.species( as.panel( "CD4", "FOXP3" ) )$species, "human" )
    expect_equal( detect.species( as.panel( "CD4", "FoxP3" ) )$species, "human" )
    expect_equal( detect.species( as.panel( "CD45RA", "Foxp3" ) )$species, "human" )
} )

test_that( "two antigens on one dye both count", {
    d <- detect.species( list( A = "CD8_CD11b", B = "TCRVa7.2_CD1c", C = "CD45RA" ) )
    expect_equal( d$species, "human" )
    expect_true( "CD1c" %in% d$human )
} )
