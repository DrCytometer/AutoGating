panel <- data.frame( dye = c( "FSC-A", "FSC-H", "SSC-A", "d1", "d2" ), antigen = c( "FSC-A", "FSC-H", "SSC-A", "CD4", "CD8" ),
                     type = c( "scatter", "scatter", "scatter", "lineage", "lineage" ), stringsAsFactors = FALSE )
lin <- list( id = 0L, scale.t = 262144, linear.a = 0 )
transforms <- stats::setNames( rep( list( lin ), 5L ), panel$antigen )
draw <- function( ..., defs = list() ) drawn.gates( list( ... ), defs, panel, transforms, c( "FSC-A", "FSC-H" ) )
box <- function( name, lower, upper, parent = "" )
    list( kind = "rectangle", parent = parent, channels = c( "CD4", "CD8" ), name = name, lower = lower, upper = upper )
set.seed( 3 )
n <- 6000L
cd4 <- rep( c( TRUE, FALSE ), length.out = n )
events <- cbind( `FSC-A` = stats::rnorm( n, 0.4, 0.05 ), `FSC-H` = stats::rnorm( n, 0.35, 0.05 ), `SSC-A` = stats::rnorm( n, 0.3, 0.05 ),
                 CD4 = ifelse( cd4, stats::rnorm( n, 0.7, 0.04 ), stats::rnorm( n, 0.2, 0.04 ) ),
                 CD8 = ifelse( cd4, stats::rnorm( n, 0.2, 0.04 ), stats::rnorm( n, 0.7, 0.04 ) ) )

test_that( "a quadrant becomes one gate, applied as drawn and then converted", {
    q <- list( kind = "quadrant", parent = "", channels = c( "CD4", "CD8" ), centre = c( 0.45, 0.45 ),
               name = c( `x+y-` = "CD4 T", `x-y+` = "CD8 T", `x-y-` = "" ) )
    g <- draw( q )
    expect_length( g, 1L )
    expect_equal( g[[ 1 ]]$gate.type, "2dsep" )
    expect_equal( g[[ 1 ]]$algorithm, "imported" )
    expect_named( g[[ 1 ]]$populations, c( "CD4 T", "CD8 T" ) )
    res <- train.boundaries( g, events, transforms = transforms )
    expect_equal( length( res$events[[ 1 ]][[ "CD4 T" ]] ), sum( events[ , "CD4" ] >= 0.45 & events[ , "CD8" ] < 0.45 ) )
    conv <- convert.imported.gates( g, events, transforms, panel )
    d <- conv$gate.definitions[[ 1 ]]
    expect_false( d$algorithm == "imported" )
    back <- gate.as.drawn( d )
    expect_equal( back$algorithm, "imported" )
    expect_equal( back$gate.type, "2dsep" )
    expect_equal( back$template[[ "CD4 T" ]]$boundary, g[[ 1 ]]$template[[ "CD4 T" ]]$boundary )
} )

test_that( "rectangles that are quadrants of one plot are combined, others are not", {
    a <- box( "CD4 T", c( 0.5, NA ), c( NA, 0.45 ) )
    b <- box( "CD8 T", c( NA, 0.45 ), c( 0.5, NA ) )
    together <- draw( a, b )
    expect_length( together, 1L )
    expect_setequal( names( together[[ 1 ]]$populations ), c( "CD4 T", "CD8 T" ) )
    apart <- drawn.gates( list( a, b ), list(), panel, transforms, merge.siblings = FALSE )
    expect_length( apart, 2L )
    expect_error( draw( a, a ), "both named" )
    expect_error( draw( box( "x", c( 0.5, 0.2 ), c( 0.4, 0.3 ) ) ), "no area" )
} )

test_that( "drawn gates go below populations of the model and get free names", {
    cells <- draw( list( kind = "polygon", parent = "", channels = c( "FSC-A", "SSC-A" ), name = "Cells",
                         vertices = cbind( c( 0.2, 0.6, 0.6, 0.2 ), c( 0.1, 0.1, 0.5, 0.5 ) ) ) )
    expect_equal( cells[[ 1 ]]$gate.type, "free" )
    model <- add.gates( new.agmodel( list() ), cells )
    singlets <- draw( list( kind = "polygon", parent = "Cells/Cells", channels = c( "FSC-A", "FSC-H" ), name = "Cells",
                            vertices = cbind( c( 0.2, 0.6, 0.6, 0.2 ), c( 0.1, 0.4, 0.6, 0.3 ) ) ), defs = model$gate.definitions )
    expect_equal( singlets[[ 1 ]]$gate.type, "singlets" )
    expect_equal( singlets[[ 1 ]]$parent.gate, "Cells" )
    expect_false( singlets[[ 1 ]]$gate.name == "Cells" )
    model <- add.gates( model, singlets )
    expect_equal( model$gate.definitions[[ 2 ]]$gate.number, 2L )
    expect_error( add.gates( model, singlets ), "already in the model" )
    expect_error( draw( box( "x", c( 0.5, NA ), c( NA, NA ), "nowhere/x" ) ), "Not a population" )
} )

test_that( "the outline along the edge of the plot takes in the events off the scale", {
    limits <- list( c( 0, 1 ), c( 0, 1 ) )
    corner <- polygon.open.edges( cbind( c( 0, 0.4, 0.4, 0 ), c( 0, 0, 0.5, 0.5 ) ), limits )
    inside <- function( x, y, p ) inside.polygon( x, y, rbind( p, p[ 1, ] ) )
    expect_identical( inside( c( 0.2, -0.1, 0.2, -0.1, 0.5, -0.1 ), c( 0.2, 0.2, -0.1, -0.1, 0.2, 0.6 ), corner ),
                      c( TRUE, TRUE, TRUE, TRUE, FALSE, FALSE ) )
    free <- cbind( c( 0.1, 0.4, 0.4 ), c( 0.1, 0.1, 0.5 ) )
    expect_identical( polygon.open.edges( free, limits ), free )
} )
