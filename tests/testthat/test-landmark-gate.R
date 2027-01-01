# T cells and monocytes among debris and dead cells; `small` is the share of
# T cells that have shrunk, and `dying` the share of dead events at that size;
# a few dead cells have full size.
make.scatter <- function( n = 20000L, mono = 0.1, small = 0, dying = 0.5 ) {
    set.seed( 2 )
    kind <- sample( c( "T", "mono", "debris", "small", "dead", "large" ), n, TRUE,
                    c( 0.6 * ( 1 - small ), mono, 0.15, 0.6 * small, 0.6 * small * dying / ( 1 - dying ), 0.02 ) )
    at <- function( t, m, b, s, d, sd, l = d ) stats::rnorm( n, c( T = t, mono = m, debris = b, small = s, dead = d, large = l )[ kind ], sd )
    list( kind = kind, x = cbind(
        F = abs( at( 0.45, 0.6, 0.1, 0.25, 0.25, 0.03, 0.45 ) ), S = abs( at( 0.12, 0.35, 0.04, 0.1, 0.1, 0.02, 0.12 ) ),
        V = at( 0.2, 0.22, 0.2, 0.2, 0.7, 0.04 ), L = at( 0.7, 0.7, 0.1, 0.7, 0.5, 0.05 ),
        A = at( 0.7, 0.1, 0.1, 0.7, 0.3, 0.05 ), B = at( 0.1, 0.7, 0.1, 0.1, 0.2, 0.05 ) ) )
}
cells.gate <- function() list( gate.name = "c", gate.type = "free", algorithm = "landmarks", gate.marker.x = "F", gate.marker.y = "S",
    populations = list( Cells = list( region = "inside" ) ),
    gate.param = list( landmarks = list( markers = list( CD3 = "A", CD14 = "B" ), viability = "V", cd45 = "L" ) ) )
kept <- function( d, ctx = gate.context() ) {
    b <- calculate.gate( d$x, cells.gate(), ctx )$Cells$boundary
    tapply( inside.polygon( d$x[ , "F" ], d$x[ , "S" ], b ), d$kind, mean )
}

test_that( "the landmark gate keeps T cells and monocytes and leaves debris out", {
    k <- kept( make.scatter() )
    expect_gt( min( k[ c( "T", "mono" ) ] ), 0.93 )
    expect_lt( k[[ "debris" ]], 0.02 )
    expect_gt( kept( make.scatter( mono = 0.01 ) )[[ "mono" ]], 0.9 )
} )

test_that( "small T cells are left out only where dead cells are frequent at their size", {
    ctx <- gate.context()
    expect_lt( kept( make.scatter( small = 0.3 ), ctx )[[ "small" ]], 0.05 )
    expect_match( ctx$notes, "small dying cells", all = FALSE )
    expect_gt( kept( make.scatter( small = 0.3, dying = 0 ) )[[ "small" ]], 0.8 )
} )

test_that( "without monocytes the landmark gate is a rectangle", {
    ctx <- gate.context()
    d <- make.scatter( mono = 0 )
    d$x[ , "B" ] <- 0.1
    b <- calculate.gate( d$x, cells.gate(), ctx )$Cells$boundary
    expect_length( unique( b[ , 1L ] ), 2L )
    expect_match( ctx$notes, "rectangle", all = FALSE )
} )

test_that( "the gating plan uses landmarks when CD3 and CD14 are stained, and renaming keeps them", {
    map <- list( `FSC-A` = "FSC-A", `FSC-H` = "FSC-H", `SSC-A` = "SSC-A", b1 = "CD3", b2 = "CD14", b3 = "CD45" )
    build <- function( map ) suppressMessages( build.gating.model( plan.populations( c( "T cell" ), map ), map ) )
    m <- build( map )
    g <- m$gate.definitions[[ 1L ]]
    expect_identical( g$algorithm, "landmarks" )
    expect_identical( g$gate.param$landmarks, list( markers = list( CD3 = "b1", CD14 = "b2" ), cd45 = "b3" ) )
    to <- rename.model.channels( m, c( b1 = "r1" ) )$gate.definitions[[ 1L ]]$gate.param$landmarks
    expect_identical( to$markers$CD3, "r1" )
    file <- tempfile( fileext = ".agmodel" )
    write.agmodel( m, file )
    expect_equal( read.agmodel( file )$gate.definitions[[ 1L ]]$gate.param$landmarks, g$gate.param$landmarks )
    alone <- build( map[ names( map ) != "b2" ] )$gate.definitions[[ 1L ]]
    expect_identical( alone$algorithm, "landmarks" )
    expect_identical( alone$gate.param$landmarks, list( markers = list( CD3 = "b1" ), cd45 = "b3" ) )
} )

test_that( "a panel without a lymphocyte marker gets a rectangle and says so", {
    map <- list( `FSC-A` = "FSC-A", `FSC-H` = "FSC-H", `SSC-A` = "SSC-A", b1 = "TCRab", b2 = "CD14", b3 = "CD45" )
    plan <- suppressMessages( plan.populations( "T cell", map ) )
    expect_message( m <- build.gating.model( plan, map ), "is a rectangle" )
    expect_identical( m$gate.definitions[[ 1L ]]$algorithm, "cells" )
} )

test_that( "a human panel without CD3 or CD14 uses the landmarks it has", {
    d <- make.scatter()
    without <- function( markers ) {
        g <- cells.gate()
        ctx <- gate.context()
        g$gate.param$landmarks$markers <- markers
        b <- calculate.gate( d$x, g, ctx )$Cells$boundary
        expect_false( any( grepl( "rectangle", ctx$notes ) ) )
        k <- tapply( inside.polygon( d$x[ , "F" ], d$x[ , "S" ], b ), d$kind, mean )
        expect_gt( min( k[ c( "T", "mono" ) ] ), 0.85 )
        expect_lt( k[[ "debris" ]], 0.05 )
    }
    without( list( CD3 = "A" ) )                  # no CD14
    without( list( CD19 = "A", CD14 = "B" ) )     # no CD3
} )

test_that( "granulocytes without a landmark marker keep the rectangle", {
    ctx <- gate.context()
    d <- make.scatter()
    more <- d$x[ rep( which( d$kind == "T" ), 2L ), ]
    more[ , "S" ] <- more[ , "S" ] + 0.6
    more[ , c( "A", "L" ) ] <- 0.1
    b <- calculate.gate( rbind( d$x, more ), cells.gate(), ctx )$Cells$boundary
    expect_gt( mean( inside.polygon( more[ , "F" ], more[ , "S" ], b ) ), 0.9 )
    expect_match( ctx$notes, "no landmark marker", all = FALSE )
} )

test_that( "a gate without its landmarks gets those of the panel", {
    map <- list( b1 = "CD3", b2 = "CD14" )
    g <- list( gate.name = "Cells", gate.type = "free", gate.marker.x = "FSC-A", gate.marker.y = "SSC-A", algorithm = "landmarks" )
    expect_identical( give.landmarks( g, map )$gate.param$landmarks$markers, list( CD3 = "b1", CD14 = "b2" ) )
    expect_identical( give.landmarks( g, map[ 1L ] )$gate.param$landmarks$markers, list( CD3 = "b1" ) )
    expect_null( give.landmarks( g, map[ 2L ] )$gate.param$landmarks )
    g$algorithm <- "cells"
    expect_identical( give.landmarks( g, map ), g )
} )

# Mouse tissue: T cells, myeloid cells, small dying T cells and large
# autofluorescent cells, which look positive for everything.
make.tissue <- function( n = 12000L, small = 0.3, myeloid = 0.15 ) {
    set.seed( 3 )
    kind <- sample( c( "T", "myeloid", "small", "auto", "debris" ), n, TRUE, c( 0.3, myeloid, small, 0.05, 0.2 ) )
    at <- function( t, m, s, a, d, sd ) stats::rnorm( n, c( T = t, myeloid = m, small = s, auto = a, debris = d )[ kind ], sd )
    list( kind = kind, x = cbind(
        F = at( 0.35, 0.45, 0.2, 0.62, 0.1, 0.03 ), S = at( 0.2, 0.4, 0.32, 0.8, 0.2, 0.03 ),
        V = at( 0.2, 0.22, 0.25, 0.3, 0.2, 0.04 ), L = at( 0.7, 0.7, 0.7, 0.7, 0.15, 0.04 ),
        CD4 = at( 0.7, 0.15, 0.7, 0.6, 0.15, 0.05 ), CD3 = at( 0.7, 0.15, 0.7, 0.6, 0.15, 0.05 ),
        CD11b = at( 0.15, 0.7, 0.15, 0.6, 0.15, 0.05 ), Ly6G = at( 0.15, 0.6, 0.15, 0.6, 0.15, 0.05 ) ) )
}
tissue.gate <- function() {
    g <- cells.gate()
    g$gate.param$landmarks <- list( lymphoid = list( CD4 = "CD4", CD3 = "CD3" ), myeloid = list( CD11b = "CD11b", Ly6G = "Ly6G" ),
                                    viability = "V", cd45 = "L" )
    g
}
kept.tissue <- function( d, ctx = gate.context() ) {
    b <- calculate.gate( d$x, tissue.gate(), ctx )$Cells$boundary
    tapply( inside.polygon( d$x[ , "F" ], d$x[ , "S" ], b ), d$kind, mean )
}

test_that( "in mouse tissue small T cells are left out, even where they are most", {
    for ( small in c( 0.1, 0.5 ) ) {
        k <- kept.tissue( make.tissue( small = small ) )
        expect_gt( min( k[ c( "T", "myeloid" ) ] ), 0.9 )
        expect_lt( k[[ "small" ]], 0.05 )
        expect_lt( k[[ "debris" ]], 0.02 )
    }
} )

test_that( "a mouse landmark that is hardly found is replaced by the next", {
    d <- make.tissue()
    cells <- function( x ) landmark.cells( x, c( "F", "S" ), tissue.gate()$gate.param$landmarks )$roles
    expect_equal( cells( d$x ), c( lymphoid = "CD4", myeloid = "CD11b" ) )
    d$x[ , "CD11b" ] <- 0.1
    d$x[ 1:20, "CD11b" ] <- 0.7
    expect_equal( cells( d$x )[[ "myeloid" ]], "Ly6G" )
} )

test_that( "without a myeloid marker, viable cells without a lymphocyte marker stand in for myeloid cells", {
    d <- make.tissue()
    g <- tissue.gate()
    g$gate.param$landmarks$myeloid <- list()
    ctx <- gate.context()
    b <- calculate.gate( d$x, g, ctx )$Cells$boundary
    expect_gt( length( unique( b[ , 1L ] ) ), 2L )
    expect_false( any( grepl( "rectangle", ctx$notes ) ) )
    k <- tapply( inside.polygon( d$x[ , "F" ], d$x[ , "S" ], b ), d$kind, mean )
    expect_gt( min( k[ c( "T", "myeloid" ) ] ), 0.9 )
    expect_lt( max( k[ c( "small", "debris" ) ] ), 0.05 )
} )

test_that( "mouse panels use one lymphoid and one myeloid landmark", {
    map <- list( `FSC-A` = "FSC-A", `FSC-H` = "FSC-H", `SSC-A` = "SSC-A", b1 = "CD19", b2 = "Ly-6C", b3 = "CD8", b4 = "CD3" )
    m <- suppressMessages( build.gating.model( plan.populations( "B cell", map, species = "mouse" ), map, species = "mouse" ) )
    expect_equal( m$gate.definitions[[ 1L ]]$gate.param$landmarks,
                  list( lymphoid = list( CD3 = "b4", CD19 = "b1", CD8 = "b3" ), myeloid = list( Ly6C = "b2" ) ) )
    alone <- landmark.channels( stained.channels( map[ names( map ) != "b2" ] ), "mouse" )
    expect_equal( alone, list( lymphoid = list( CD3 = "b4", CD19 = "b1", CD8 = "b3" ) ) )
    expect_null( landmark.channels( stained.channels( map[ c( "FSC-A", "FSC-H", "SSC-A", "b2" ) ] ), "mouse" ) )
} )

test_that( "whole blood keeps granulocytes smaller than T cells and those without a landmark", {
    d <- make.scatter( n = 30000L )
    neutrophils <- d$x[ rep( which( d$kind == "T" ), 2L ), ]
    neutrophils[ , "F" ] <- neutrophils[ , "F" ] - 0.25
    neutrophils[ , "S" ] <- neutrophils[ , "S" ] + 0.25
    neutrophils[ , "A" ] <- 0.1
    inside <- function( sample, cd16 ) {
        g <- cells.gate()
        g$gate.param$sample <- sample
        g$gate.param$landmarks$markers$CD16 <- "N"
        x <- rbind( cbind( d$x, N = d$x[ , "B" ] ), cbind( neutrophils, N = cd16 * d$x[ rep( which( d$kind == "T" ), 2L ), "A" ] + ( 1 - cd16 ) * 0.1 ) )
        b <- calculate.gate( x, g, gate.context() )$Cells$boundary
        tapply( inside.polygon( x[ , "F" ], x[ , "S" ], b ), c( d$kind, rep( "neutrophil", nrow( neutrophils ) ) ), mean )
    }
    expect_lt( inside( NULL, 1 )[[ "neutrophil" ]], 0.1 )
    k <- inside( "whole blood", 1 )
    expect_gt( min( k[ c( "T", "mono", "neutrophil" ) ] ), 0.93 )
    expect_lt( k[[ "debris" ]], 0.05 )

    more <- d$x[ rep( which( d$kind == "T" ), 2L ), ]
    more[ , "S" ] <- more[ , "S" ] + 0.6
    more[ , "A" ] <- 0.1
    g <- cells.gate()
    g$gate.param$sample <- "whole blood"
    b <- calculate.gate( rbind( d$x, more ), g, gate.context() )$Cells$boundary
    expect_gt( length( unique( b[ , 1L ] ) ), 2L )
    expect_gt( mean( inside.polygon( more[ , "F" ], more[ , "S" ], b ) ), 0.93 )
} )

test_that( "the gating plan takes whole blood for human samples only", {
    map <- list( `FSC-A` = "FSC-A", `FSC-H` = "FSC-H", `SSC-A` = "SSC-A", b1 = "CD3", b2 = "CD14", b3 = "CD45" )
    build <- function( ... ) suppressMessages( build.gating.model( plan.populations( "T cell", map ), map, ... ) )$gate.definitions[[ 1L ]]$gate.param
    expect_identical( build( sample = "whole blood" )$sample, "whole blood" )
    expect_null( build()$sample )
    expect_error( build( sample = "whole blood", species = "mouse" ), "human" )
} )
