# T cells (A+), monocytes (B+) that are brighter than T cells on the viability
# channel V, and dead cells far above both.
make.cells <- function( n = 20000L, mono = 0.31 ) {
    set.seed( 1 )
    kind <- sample( c( "T", "mono", "dead" ), n, TRUE, c( 0.8, 0.12, 0.08 ) )
    at <- function( t, m, d, s = 0.03 ) stats::rnorm( n, c( T = t, mono = m, dead = d )[ kind ], s )
    list( kind = kind, x = cbind( V = at( 0.2, mono, 0.85, 0.04 ), A = at( 0.8, 0.2, 0.3 ), B = at( 0.2, 0.7, 0.3 ) ) )
}
gate <- function( name, channel, algorithm, regions, parent = NULL, popul = NULL, param = list() )
    list( gate.name = name, gate.type = "1dsep", gate.marker.x = channel, parent.gate = parent, parent.popul = popul,
          populations = lapply( regions, function( r ) list( region = r ) ), algorithm = algorithm, gate.param = param )
three <- function( ... ) new.agmodel( list(
    gate( "live", "V", "robust_tail", c( viable = "below" ), ... ),
    gate( "a", "A", "mixture", c( T = "above", rest = "below" ), "live", "viable" ),
    gate( "b", "B", "mixture", c( mono = "above" ), "live", "viable" ) ), channel.map = list( V = "V", A = "A", B = "B" ) )

test_that( "a threshold that cuts into a population below it is moved past the population", {
    d <- make.cells( mono = 0.31 )
    mono <- which( d$kind == "mono" )
    before <- train.boundaries( three()$gate.definitions, d$x )
    expect_lt( mean( mono %in% before$events$b$mono ), 0.9 )
    out <- backgate( three(), d$x )
    expect_gt( mean( mono %in% out$result$events$b$mono ), 0.97 )
    expect_lt( mean( which( d$kind == "dead" ) %in% out$result$events$live$viable ), 0.01 )
    expect_equal( out$moves$gate, "live" )
    expect_equal( out$moves$population, "b/mono" )
    expect_gt( out$moves$lost.before, 0.1 )
    expect_lt( out$moves$lost.after, 0.03 )
    expect_match( out$result$status$live$message, "had cut off" )
    # The move belongs to the gate and is added when it is calculated again.
    again <- train.boundaries( out$model$gate.definitions, d$x )
    expect_equal( again$boundaries, out$result$boundaries )
    expect_equal( again$boundaries$live[[ 1L ]]$threshold.x,
                  before$boundaries$live[[ 1L ]]$threshold.x + out$moves$move )
} )

test_that( "a threshold that may only be lowered is not raised", {
    d <- make.cells( mono = 0.31 )
    expect_null( backgate( three( param = list( never.raised.x = TRUE ) ), d$x )$moves )
} )

test_that( "a viability threshold is not raised past the low point below the dead cells", {
    local_mocked_bindings( backgate.move = function( ... ) 0.6 )
    d <- make.cells( mono = 0.31 )
    move <- function( ... ) {
        model <- three( param = list( ... ) )
        fit <- train.boundaries( model$gate.definitions, d$x )
        checks <- backgate.checks( model$gate.definitions, fit, d$x )
        c( fit$boundaries$live[[ 1L ]]$threshold.x, checks$move[ checks$gate == "live" ][ 1L ] )
    }
    expect_equal( move()[ 2L ], 0.6 )
    expect_equal( sum( move( stop.at.valley = TRUE ) ), below.valley( d$x[ , "V" ], Inf ), tolerance = 0.01 )
} )

test_that( "gates that cut into nothing, and gates set by hand, stay", {
    d <- make.cells( mono = 0.21 )
    out <- backgate( three(), d$x )
    expect_null( out$moves )
    expect_equal( out$result$boundaries, train.boundaries( three()$gate.definitions, d$x )$boundaries )
    d <- make.cells( mono = 0.31 )
    out <- backgate( three( param = list( fixed.threshold.x = 0.31 ) ), d$x )
    expect_equal( out$result$boundaries$live[[ 1L ]]$threshold.x, 0.31 )
    stored <- train.boundaries( three()$gate.definitions, d$x )$boundaries
    out <- backgate( three(), d$x, done = stored[ "live" ] )
    expect_equal( out$result$boundaries$live[[ 1L ]]$threshold.x, stored$live[[ 1L ]]$threshold.x )
} )

test_that( "earlier moves are discarded before a gate is checked again", {
    d <- make.cells( mono = 0.31 )
    once <- backgate( three(), d$x )
    twice <- backgate( once$model, d$x )
    expect_equal( twice$result$boundaries, once$result$boundaries )
} )

test_that( "the reach of a population ends at the gap before the next one", {
    set.seed( 1 )
    v <- c( stats::rnorm( 5000L, -0.05, 0.05 ), stats::rnorm( 8000L, 0.5, 0.05 ) )
    r <- population.reach( v )
    expect_gt( r$bound, 0.08 )
    expect_lt( r$bound, 0.35 )
    expect_equal( r$lost, mean( stats::pnorm( 0, -0.05, 0.05, lower.tail = FALSE ) ), tolerance = 0.1 )
    expect_null( population.reach( v[ v > 0 ] ) )
} )

test_that( "a threshold stops where it would climb into other cells", {
    set.seed( 1 )
    v <- c( stats::rnorm( 2000L, -0.1, 0.03 ), stats::rnorm( 9000L, 0.3, 0.04 ) )
    expect_lt( free.range( v, 0.3 ), 0.2 )
    expect_equal( free.range( v, 0.05 ), 0.05 )
    expect_equal( free.range( v[ v < 0 ], 0.3 ), 0.3 )
} )

test_that( "models made from marker names ask for backgating and use the marker rules", {
    markers <- c( "FSC-A", "FSC-H", "SSC-A", "Viability", "CD45", "CD3", "CD19", "CD4", "CD8", "CCR7", "CD45RA", "CD123", "HLA-DR", "CD56", "CD161", "CD16" )
    map <- stats::setNames( as.list( markers ), markers )
    panel <- data.frame( dye = markers, antigen = markers, type = ifelse( grepl( "SC-", markers ), "scatter", "lineage" ) )
    cells <- c( "CD4", "CD8", "CD4 Tconv CM", "CD4 Tconv EM", "CD8 Tconv CM", "CD8 Tconv EM", "Basophil", "NK" )
    m <- suppressMessages( build.gating.model( plan.populations( cells, map, panel ), map, panel ) )
    expect_true( m$metadata$backgating )
    of <- function( name ) Filter( function( g ) name %in% names( g$populations ), m$gate.definitions )[[ 1L ]]
    cm <- of( "CD4 Tconv CM" )
    ccr7 <- if ( cm$gate.marker.x == "CCR7" ) "x" else "y"
    expect_equal( cm$gate.param[[ paste0( "within.", ccr7 ) ]], "-" )
    expect_equal( cm$gate.param[[ paste0( "mixture.cut.", ccr7 ) ]], "lower" )
    ra <- if ( of( "CD8 Tconv CM" )$gate.marker.x == "CD45RA" ) "x" else "y"
    expect_equal( of( "CD8 Tconv CM" )$gate.param[[ paste0( "mixture.components.", ra ) ]], 3L )
    expect_true( "kde_min" %in% unlist( of( "Basophil" )$gate.param ) )
    expect_equal( of( "Single cells" )$algorithm, "singlets_mixture" )
    expect_equal( of( "Leukocyte" )$algorithm, "mixture" )
    dyed <- panel$antigen != "Viability"
    bare <- suppressMessages( build.gating.model( plan.populations( "CD4", map[ dyed ], panel[ dyed, ] ), map[ dyed ], panel[ dyed, ] ) )
    expect_equal( Filter( function( g ) "Leukocyte" %in% names( g$populations ), bare$gate.definitions )[[ 1L ]]$algorithm, "robust_tail" )
} )

test_that( "a move between two populations that one marker divides leaves half of the cells beyond", {
    d <- seq( -1, 1, length.out = 2001L )
    expect_equal( limit.move( 0.2, d, 0 ), 0.2 )
    expect_equal( limit.move( 0.8, d, 0 ), 0.5, tolerance = 0.01 )
    expect_equal( limit.move( -0.8, d, 0 ), -0.5, tolerance = 0.01 )
    # A threshold that has moved by 0.4 has 0.1 left.
    expect_equal( limit.move( 0.8, d - 0.4, 0.4 ), 0.1, tolerance = 0.01 )
    expect_equal( limit.move( 0, d, 0 ), 0 )
} )

test_that( "a population that counts only in a later round is reported", {
    d <- make.cells( mono = 0.31 )
    checks <- backgate.checks
    round <- 0L
    local_mocked_bindings( backgate.checks = function( ... ) {
        found <- checks( ... )
        round <<- round + 1L
        if ( round == 1L ) found[ found$gate == "live", c( "foreign", "move" ) ] <- list( TRUE, 0.02 )
        found
    } )
    expect_equal( backgate( three(), d$x )$moves$population, "b/mono" )
} )

test_that( "a threshold that would move as far as allowed goes back, and a clean-up gate stops at its own limit", {
    d <- make.cells( mono = 0.31 )
    checks <- backgate.checks
    local_mocked_bindings( backgate.checks = function( ... ) {
        found <- checks( ... )
        found$move[ found$gate == "live" ] <- 1
        found
    } )
    shift <- function( b, gate ) threshold.shift( "x", Filter( function( g ) g$gate.name == gate, b$model$gate.definitions )[[ 1L ]]$gate.param )
    expect_equal( shift( backgate( three(), d$x ), "live" ), 0 )
    local_mocked_bindings( ag.clean.up = names( population.regions( three()$gate.definitions[[ 1L ]] ) ) )
    expect_equal( shift( backgate( three(), d$x ), "live" ), ag.backgate$max.clean.up )
} )

test_that( "a threshold pulled one way and then past its own place goes back there", {
    d <- make.cells( mono = 0.31 )
    checks <- backgate.checks
    pulls <- c( 0.06, -0.13, 0.06, 0.06 )
    round <- 0
    local_mocked_bindings( backgate.checks = function( ... ) {
        found <- checks( ... )
        round <<- round + 1
        found$move <- ifelse( found$gate == "live", pulls[ min( round, 4 ) ], 0 )
        found
    } )
    live <- Filter( function( g ) g$gate.name == "live", backgate( three(), d$x )$model$gate.definitions )[[ 1L ]]
    expect_equal( threshold.shift( "x", live$gate.param ), 0 )
    expect_equal( round, 3 )
} )

test_that( "a clean-up cut is not moved", {
    d <- make.cells( mono = 0.31 )
    model <- three( param = list( clean.up = TRUE ) )
    expect_false( "live" %in% backgate( model, d$x )$moves$gate )
} )

# T cells (A+), monocytes (B+) with a lower ratio of height to area, and
# doublets with half of the ratio.
make.sized <- function( n = 20000L, mono = 0.75 ) {
    set.seed( 1 )
    kind <- sample( c( "T", "mono", "doublet" ), n, TRUE, c( 0.85, 0.04, 0.11 ) )
    pick <- function( t, m, d ) c( T = t, mono = m, doublet = d )[ kind ]
    area <- pick( 0.25, 0.5, 0.5 ) * exp( stats::rnorm( n, 0, 0.1 ) )
    ratio <- pick( 0.85, mono, 0.425 ) * exp( stats::rnorm( n, 0, pick( 0.03, 0.06, 0.04 ) ) )
    list( kind = kind, x = cbind( `FSC-A` = area, `FSC-H` = area * ratio, A = stats::rnorm( n, pick( 0.8, 0.2, 0.8 ), 0.03 ),
                                  B = stats::rnorm( n, pick( 0.2, 0.7, 0.2 ), 0.03 ) ) )
}
sized.model <- function() new.agmodel( list(
    list( gate.name = "Single cells", gate.type = "singlets", gate.marker.x = "FSC-A", gate.marker.y = "FSC-H",
          populations = list( `Single cells` = list( region = "inside" ) ), algorithm = "singlets_mixture", gate.param = list() ),
    gate( "a", "A", "mixture", c( T = "above", rest = "below" ), "Single cells", "Single cells" ),
    gate( "b", "B", "mixture", c( mono = "above" ), "Single cells", "Single cells" ) ),
    channel.map = list( `FSC-A` = "FSC-A", `FSC-H` = "FSC-H", A = "A", B = "B" ) )

test_that( "a singlet gate that loses one cell type more than the others is lowered, but not to the doublets", {
    d <- make.sized()
    mono <- which( d$kind == "mono" )
    kept <- function( r ) mean( mono %in% r$events$b$mono )
    before <- train.boundaries( sized.model()$gate.definitions, d$x )
    expect_lt( kept( before ), 0.7 )
    out <- backgate( sized.model(), d$x )
    expect_gt( kept( out$result ), 0.95 )
    expect_lt( mean( which( d$kind == "doublet" ) %in% out$result$events[[ "Single cells" ]][[ 1L ]] ), 0.1 )
    expect_equal( out$moves$gate, "Single cells" )
    expect_equal( out$moves$channel, "FSC-H" )
    expect_equal( out$moves$population, "b/mono" )
    expect_equal( threshold.shift( "ratio", out$model$gate.definitions[[ 1L ]]$gate.param ), out$moves$move )
    expect_match( out$result$status[[ "Single cells" ]]$message, "height to area" )
    expect_equal( train.boundaries( out$model$gate.definitions, d$x )$boundaries, out$result$boundaries )
} )

test_that( "a smaller loss of monocytes or granulocytes than of other cells lowers a singlet gate", {
    set.seed( 1 )
    n <- 1000L
    lymphocytes <- rep( c( TRUE, FALSE ), each = n )
    ratio <- 0.85 * exp( stats::rnorm( 2L * n, ifelse( lymphocytes, 0, -0.08 ), 0.03 ) )
    x <- cbind( `FSC-A` = rep( 0.4, 2L * n ), `FSC-H` = 0.4 * ratio )
    edge <- unname( stats::quantile( ratio[ !lymphocytes ], 0.06 ) )
    boundary <- list( list( boundary = cbind( c( 0, 1, 1, 0 ), c( 0, edge, 1, 1 ) ) ) )
    check <- function( ... ) ratio.checks( sized.model()$gate.definitions[[ 1L ]], boundary, x, c( "T", "large" ),
                                           function( key ) lymphocytes == ( key == "T" ), ... )
    expect_true( all( check()$move == 0 ) )
    expect_true( all( check( landmarks = "large", compare = "T" )$move < 0 ) )
    expect_true( all( check( landmarks = "T", compare = "large" )$move == 0 ) )
    # CD66b is enough to find granulocytes, as the cells that the clean-up gate takes out.
    d <- make.sized()
    m <- sized.model()
    names( m$gate.definitions[[ 2L ]]$populations )[ 1L ] <- "T cell"
    m$gate.definitions[[ 3L ]] <- gate( "b", "B", "mixture", c( `Non-granulocyte` = "below" ), "Single cells", "Single cells" )
    checks <- backgate.checks( m$gate.definitions, train.boundaries( m$gate.definitions, d$x ), d$x, gates = "Single cells" )
    granulocytes <- checks[ checks$population == population.key( "b", "Granulocyte" ), ]
    expect_gt( granulocytes$lost, 0.5 )
    expect_lt( granulocytes$move, 0 )
} )

test_that( "a singlet gate that treats all cell types alike stays", {
    d <- make.sized( mono = 0.85 )
    expect_null( backgate( sized.model(), d$x )$moves )
} )

# CD4 T cells (A+ D+), CD8 T cells (A+ D-), B cells (A- D-) that are S+ like the
# CD8 T cells, and other cells.  There are more B cells than T cells.
make.stand.in <- function( n = 20000L ) {
    set.seed( 1 )
    kind <- sample( c( "CD4", "CD8", "B", "other" ), n, TRUE, c( 0.2, 0.1, 0.5, 0.2 ) )
    at <- function( ... ) stats::rnorm( n, c( ... )[ kind ], 0.05 )
    list( kind = kind, x = cbind( A = at( CD4 = 0.6, CD8 = 0.6, B = 0.42, other = 0.2 ), D = at( CD4 = 0.8, CD8 = 0.2, B = 0.2, other = 0.2 ),
                                  S = at( CD4 = 0.2, CD8 = 0.8, B = 0.8, other = 0.2 ) ) )
}
stand.in.model <- function( stand.in ) {
    m <- new.agmodel( list( gate( "t", "A", "mixture", c( T = "above" ) ), gate( "d", "D", "mixture", c( CD4 = "above", CD8 = "below" ), "t", "T" ),
                            gate( "s", "S", "mixture", c( memory = "above" ), "d", "CD8" ) ), channel.map = list( A = "A", D = "D", S = "S" ) )
    if ( stand.in ) m$gate.definitions[[ 2L ]]$populations$CD8$stand.in <- TRUE
    m
}

test_that( "a cell type told only by a missing marker does not move the gate above it", {
    d <- make.stand.in()
    own <- train.boundaries( stand.in.model( TRUE )$gate.definitions, d$x )
    checked <- function( stand.in ) backgate.checks( stand.in.model( stand.in )$gate.definitions, own, d$x, gates = "t" )
    expect_equal( checked( FALSE )$population, c( "d/CD4", "s/memory" ) )
    expect_equal( checked( TRUE )$population, "d/CD4" )
    expect_true( "t" %in% backgate( stand.in.model( FALSE ), d$x )$moves$gate )
    expect_equal( backgate( stand.in.model( TRUE ), d$x )$result$boundaries$t, own$boundaries$t )
    # A gate above one whose marker is positive on the cell type is still checked.
    m <- stand.in.model( TRUE )
    m$gate.definitions <- c( list( gate( "live", "V", "robust_tail", c( viable = "below" ) ) ), m$gate.definitions )
    m$gate.definitions[[ 2L ]][ c( "parent.gate", "parent.popul" ) ] <- list( "live", "viable" )
    x <- cbind( d$x, V = stats::rnorm( nrow( d$x ), 0.2, 0.03 ) )
    trained <- train.boundaries( m$gate.definitions, x )
    expect_true( "s/memory" %in% backgate.checks( m$gate.definitions, trained, x, gates = "live" )$population )
} )

test_that( "a plan that names CD8 T cells by CD4- marks them as told by a missing marker", {
    markers <- c( "FSC-A", "FSC-H", "SSC-A", "Viability", "CD3", "CD4", "CD8", "CD44", "CD62L" )
    build <- function( antigens, cd8 ) {
        map <- stats::setNames( as.list( antigens ), antigens )
        panel <- data.frame( dye = antigens, antigen = antigens, type = ifelse( grepl( "SC-", antigens ), "scatter", "lineage" ) )
        plan <- data.frame( path = c( "T cell", "T cell > CD4", "T cell > CD8" ), population = c( "T cell", "CD4", "CD8" ),
                            gate_markers = c( "CD3+", "CD4+", cd8 ), cell_type = c( "T cell", "CD4", "CD8" ), note = "" )
        defs <- suppressMessages( build.gating.model( plan, map, panel, species = "mouse" ) )$gate.definitions
        unlist( lapply( defs, function( g ) names( Filter( function( p ) isTRUE( p$stand.in ), g$populations ) ) ) )
    }
    expect_equal( build( setdiff( markers, "CD8" ), "CD4-" ), "CD8" )
    expect_length( build( markers, "CD8+" ), 0L )
} )

test_that( "a part of a cell type does not move the gates above it", {
    # CM and EM cells differ in C alone.  The P+ ones are found in both.
    set.seed( 1 )
    kind <- sample( c( "naive", "CM", "EM" ), 20000L, TRUE, c( 0.5, 0.2, 0.3 ) )
    at <- function( ..., sd = 0.05 ) stats::rnorm( length( kind ), c( ... )[ kind ], sd )
    x <- cbind( C = at( naive = 0.6, CM = 0.6, EM = 0.25 ), R = at( naive = 0.7, CM = 0.2, EM = 0.2 ),
                P = ifelse( kind != "naive" & stats::runif( length( kind ) ) < 0.5, 0.8, 0.2 ) + stats::rnorm( length( kind ), 0, 0.03 ) )
    model <- function( subset ) {
        memory <- gate( "m", "C", "mixture", c( CM = "x+y-", EM = "x-y-" ) )
        memory[ c( "gate.type", "gate.marker.y" ) ] <- c( "2dsep", "R" )
        m <- new.agmodel( list( memory, gate( "p", "P", "mixture", c( `P+` = "above" ), "m", "CM" ) ), channel.map = list( C = "C", R = "R", P = "P" ) )
        if ( subset ) m$gate.definitions[[ 2L ]]$populations$`P+`$subset <- TRUE
        m
    }
    own <- train.boundaries( model( TRUE )$gate.definitions, x )
    checked <- function( subset ) backgate.checks( model( subset )$gate.definitions, own, x, gates = "m" )
    expect_true( "p/P+" %in% checked( FALSE )$population )
    expect_false( "p/P+" %in% checked( TRUE )$population )
    expect_equal( backgate( model( TRUE ), x )$result$boundaries$m, own$boundaries$m )
} )

test_that( "a plan marks the parts of a cell type", {
    markers <- c( "FSC-A", "FSC-H", "SSC-A", "Viability", "CD3", "CD4", "CD8", "CCR7", "CD38", "PD1" )
    map <- stats::setNames( as.list( markers ), markers )
    panel <- data.frame( dye = markers, antigen = markers, type = ifelse( grepl( "SC-", markers ), "scatter", "lineage" ) )
    plan <- plan.populations( c( "CD4", "CD8" ), map, panel )
    cd8 <- plan$path[ plan$cell_type %in% "CD8" ]
    plan <- plan.add.own( plan, "CD8 PD1+", cd8, "PD1+" )
    plan <- plan.add.own( plan, "CD8 PD1+CCR7+", paste0( cd8, plan.sep, "CD8 PD1+" ), "CCR7+" )
    plan <- plan.add.own( plan, "CD8 CD38+PD1+", cd8, "CD38+;PD1+" )
    defs <- suppressMessages( build.gating.model( plan, map, panel ) )$gate.definitions
    marked <- unlist( lapply( defs, function( g ) names( Filter( function( p ) isTRUE( p$subset ), g$populations ) ) ) )
    viability <- Filter( function( g ) "Viable cells" %in% names( g$populations ), defs )[[ 1L ]]
    expect_true( viability$gate.param$stop.at.valley )
    expect_setequal( marked, c( "CD8 PD1+", "CD8 PD1+CCR7+", "CD8 CD38+PD1+" ) )
    expect_false( is.part.of.type( "T > own", 2L, data.frame( path = c( "T", "T > CD8", "T > own" ), cell_type = c( "T cell", "CD8", NA ) ) ) )
} )

test_that( "a definition without the marker of the cell type is a stand-in", {
    db <- gating.database( "human" )
    expect_true( is.stand.in( "CD8", c( CD4 = "-" ), c( CD3 = "+" ), db ) )
    expect_false( is.stand.in( "CD8", c( CD8 = "+", CD4 = "-" ), c( CD3 = "+" ), db ) )
    expect_false( is.stand.in( "CD4 Tconv EM", c( CD45RA = "-", CCR7 = "-" ), c( CD3 = "+", CD4 = "+" ), db ) )
    expect_false( is.stand.in( NA_character_, c( CD4 = "-" ), character( 0 ), db ) )
} )
