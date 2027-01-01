quadrant.drawn <- function( name, x, y, parent, tx, ty ) {
    corner <- function( lo.x, lo.y ) {
        gx <- if ( lo.x ) c( 0, tx ) else c( tx, 1 )
        gy <- if ( lo.y ) c( 0, ty ) else c( ty, 1 )
        cbind( gx[ c( 1, 2, 2, 1 ) ], gy[ c( 1, 1, 2, 2 ) ] )
    }
    shapes <- list( `x-y-` = corner( TRUE, TRUE ), `x+y-` = corner( FALSE, TRUE ),
                    `x-y+` = corner( TRUE, FALSE ), `x+y+` = corner( FALSE, FALSE ) )
    list( gate.name = name, gate.number = 1L, gate.type = "2dsep", gate.marker.x = x, gate.marker.y = y,
          parent.gate = parent[ 1 ], parent.popul = parent[ 2 ], algorithm = "imported",
          proposal.rule = "histogram", gate.param = list(),
          populations = lapply( stats::setNames( nm = names( shapes ) ), function( r ) list( label = r, region = r ) ),
          template = Map( function( b, r ) list( shape.channels = c( x, y ), boundary = b, region = r ), shapes, names( shapes ) ) )
}

side.drawn <- function( name, x, y, populations, t ) {
    box <- function( lo, hi ) cbind( c( lo, hi, hi, lo ), c( 0, 0, 1, 1 ) )
    list( gate.name = name, gate.number = 1L, gate.type = "1dsep", gate.marker.x = x, gate.marker.y = y,
          parent.popul = "root", sep.axis = "x", algorithm = "imported", proposal.rule = "histogram", gate.param = list(),
          populations = stats::setNames( list( list( label = populations[ 1 ], region = "below" ),
                                               list( label = populations[ 2 ], region = "above" ) ), populations ),
          template = stats::setNames( list( list( shape.channels = c( x, y ), boundary = box( 0, t ), region = "below" ),
                                            list( shape.channels = c( x, y ), boundary = box( t, 1 ), region = "above" ) ), populations ) )
}

test_that( "brightness levels come from the expression table", {
    table <- marker.expression()
    db <- gating.database()
    levels <- function( type, marker ) fj.expected.levels( list( parent = type, near = type ), marker, table, db )
    expect_gt( levels( "Leukocyte", "CD56" ), 2 )
    # NK cells carry CD56 themselves: the level above them counts too.
    expect_gt( levels( "NK", "CD56" ), 2 )
    expect_equal( levels( "T cell", "CD56" ), 2 )
    expect_equal( levels( "CD8", "CD45RA" ), 2 )
    expect_gt( levels( NA_character_, "CD16" ), 2 )
    expect_equal( levels( "T cell", "no such marker" ), 2 )
} )

test_that( "CCR7 of CD4 T cells is placed on their CD45RA- cells", {
    set.seed( 2 )
    n <- 20000
    cd4 <- stats::runif( n ) < 0.6
    naive <- stats::runif( n ) < 0.6
    memory.high <- stats::runif( n ) < 0.6
    data <- cbind( CD4 = ifelse( cd4, stats::rnorm( n, 0.7, 0.04 ), stats::rnorm( n, 0.2, 0.04 ) ),
                   CCR7 = ifelse( naive, stats::rnorm( n, 0.6, 0.05 ),
                                  ifelse( memory.high, stats::rnorm( n, 0.5, 0.05 ), stats::rnorm( n, 0.2, 0.04 ) ) ),
                   CD45RA = ifelse( naive, stats::rnorm( n, 0.7, 0.05 ), stats::rnorm( n, 0.2, 0.05 ) ) )
    # Drawn far too high on CCR7.
    gates <- list( side.drawn( "lineage", "CD4", "CCR7", c( "CD4-", "CD4" ), 0.45 ),
                   quadrant.drawn( "memory", "CCR7", "CD45RA", c( "lineage", "CD4" ), 0.55, 0.45 ) )
    out <- convert.imported.gates( gates, data )$gate.definitions[[ 2 ]]
    expect_identical( out$gate.param$within.x, "-" )
    expect_identical( out$gate.param$algorithm.x, "mixture" )
    b <- train.boundaries( list( convert.imported.gates( gates, data )$gate.definitions[[ 1 ]], out ), data )$boundaries$memory
    expect_lt( abs( b[[ 1 ]]$threshold.x - 0.35 ), 0.08 )
} )

test_that( "a marker carried by nearly half of the parent is replicated from above", {
    set.seed( 3 )
    n <- 40000
    small <- stats::runif( n ) < 0.1
    cd8 <- stats::runif( n ) < ifelse( small, 0.46, 0.2 )
    # In the small population the CD8+ cells reach down to the gap.
    data <- cbind( CD56 = ifelse( small, stats::rnorm( n, 0.7, 0.04 ), stats::rnorm( n, 0.2, 0.04 ) ),
                   CD2 = stats::rnorm( n, 0.6, 0.05 ),
                   CD8 = ifelse( cd8, 0.75 - ifelse( small, stats::rexp( n, 12 ), 0 ) + stats::rnorm( n, 0, 0.03 ),
                                 stats::rnorm( n, 0.15, 0.04 ) ) )
    gates <- list( side.drawn( "split", "CD56", "CD8", c( "low", "high" ), 0.45 ),
                   quadrant.drawn( "daughters", "CD2", "CD8", c( "split", "high" ), 0.3, 0.4 ),
                   side.drawn( "first", "CD2", "CD8", c( "neg", "pos" ), 0.3 ) )
    gates <- list( gates[[ 3 ]], gates[[ 1 ]], gates[[ 2 ]] )
    gates[[ 2 ]]$parent.gate <- "first"
    gates[[ 2 ]]$parent.popul <- "pos"
    out <- convert.imported.gates( gates, data, keep.as.drawn = FALSE )$gate.definitions[[ 3 ]]
    expect_identical( out$gate.param$algorithm.y, "replicate" )
    expect_identical( out$gate.param$replicate.y$population, "first/pos" )
} )

test_that( "a population above keeps its place against a slightly better threshold on the parent", {
    fit <- c( upstream1 = 0.83, blend = 0.90, mixture = 0.89 )
    expect_equal( fj.pick.fit( fit, list( "upstream1" ) ), "upstream1" )
    expect_equal( fj.pick.fit( fit ), "blend" )
    expect_equal( fj.pick.fit( replace( fit, "upstream1", 0.75 ), list( "upstream1" ) ), "blend" )
} )

test_that( "robust_tail replaces tail where outliers lie below the negatives", {
    expect_equal( fj.pick.fit( c( tail = 0.84, robust_tail = 0.80 ) ), "robust_tail" )
    expect_equal( fj.pick.fit( c( tail = 0.90, robust_tail = 0.80 ) ), "tail" )
    set.seed( 4 )
    n <- 20000
    clean <- stats::rnorm( n, 0.2, 0.02 )
    outliers <- replace( clean, seq_len( 40 ), stats::runif( 40, -0.6, -0.2 ) )
    expect_false( fj.outlying.negatives( list( clean ) ) )
    expect_true( fj.outlying.negatives( list( clean, outliers ) ) )
    rare <- function( v ) replace( v, 1001:1400, stats::rnorm( 400, 0.45, 0.03 ) )
    algorithm <- function( v ) {
        gate <- side.drawn( "g", "A", "B", c( "A-", "A+" ), 0.3 )
        convert.imported.gates( list( gate ), cbind( A = rare( v ), B = stats::runif( n ) ) )$gate.definitions[[ 1 ]]$algorithm
    }
    expect_identical( algorithm( clean ), "tail" )
    expect_identical( algorithm( outliers ), "robust_tail" )
} )

test_that( "a nearly empty gate stays as drawn instead of taking the cells beside it", {
    set.seed( 5 )
    n <- 20000
    # A handful of cells is drawn on the edge of the positive ones.
    data <- cbind( A = ifelse( stats::runif( n ) < 0.5, stats::rnorm( n, 0.2, 0.04 ), stats::rnorm( n, 0.6, 0.05 ) ),
                   B = stats::runif( n ) )
    gate <- side.drawn( "g", "A", "B", c( "rest", "few" ), 0.76 )
    drawn <- sum( data[ , "A" ] >= 0.76 )
    expect_message( out <- convert.imported.gates( list( gate ), data ), "Kept as drawn.*: g" )
    expect_identical( out$gate.definitions[[ 1 ]]$algorithm, "imported" )
    expect_match( out$proposals$reason.x, "do not reproduce 'few'", fixed = TRUE )
    expect_equal( length( train.boundaries( out$gate.definitions, data )$events$g$few ), drawn, tolerance = 0.01 )
    all.of.them <- convert.imported.gates( list( gate ), data, keep.as.drawn = FALSE )$gate.definitions
    expect_gt( length( train.boundaries( all.of.them, data )$events$g$few ), 50 * drawn )
} )
