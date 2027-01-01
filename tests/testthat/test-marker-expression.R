# Choice of algorithms from the expected expression, on a small table: a lineage
# marker (LIN), a marker that is rare on T cells (RARE), one that nearly all of
# them carry (MOST), one without two peaks (MID) and a graded one (CD38).
entry <- function( type, marker, percent, peaks, level, positive = 9 )
    data.frame( cell_type = type, marker = marker, percent_positive = percent, peaks = peaks, level = level, level_positive = positive )
small.table <- rbind(
    entry( "Leukocyte", "LIN", 50, 2L, 5 ), entry( "Leukocyte", "MOST", 60, 2L, 6 ), entry( "Leukocyte", "RARE", 5, 1L, 1 ),
    entry( "T cell", "RARE", 3, 1L, 1 ), entry( "T cell", "MOST", 97, 1L, 9 ), entry( "T cell", "MID", 40, 1L, 3 ),
    entry( "Leukocyte", "HALF", 60, 1L, 5 ), entry( "T cell", "HALF", 70, 1L, 7 ),
    entry( "B cell", "CD38", 43, 1L, 3.7, 5.4 ), entry( "Plasmablast", "CD38", 99, 1L, 10 ), entry( "Na\u00efve B cell", "CD38", 47, 1L, 4, 5 ) )
gate <- function( name, channel, positive, parent = NULL ) list(
    gate.name = name, gate.type = "1dsep", gate.marker.x = channel, algorithm = "tail", parent.gate = parent[ 1L ], parent.popul = parent[ 2L ],
    populations = stats::setNames( list( list( region = "below" ), list( region = "above" ) ), c( paste( "not", positive ), positive ) ), gate.param = list() )
defs <- list( gate( "live", "d0", "Leukocytes" ), gate( "lin", "d1", "T cells", c( "live", "Leukocytes" ) ),
              gate( "b", "d1", "B cells", c( "live", "Leukocytes" ) ) )
map <- list( d1 = "LIN", d2 = "RARE", d3 = "MOST", d4 = "MID", d5 = "CD38", d6 = "other", d7 = "RARE_CD38", d8 = "HALF" )
choose <- function( g, ... ) recommend.algorithm( g, c( defs, list( g ) ), map, table = small.table, ... )
on.t <- c( "lin", "T cells" )

test_that( "the expected percentage and peaks choose the algorithm and the population", {
    expect_equal( choose( gate( "g", "d2", "R+", on.t ) )$gate.def$algorithm, "robust_tail" )
    expect_equal( choose( gate( "g", "d4", "M+", on.t ) )$gate.def$algorithm, "blend" )
    expect_equal( choose( defs[[ 2 ]] )$gate.def$algorithm, "mixture" )
    most <- choose( gate( "g", "d3", "M+", on.t ) )
    expect_equal( most$gate.def$algorithm, "replicate" )
    expect_equal( most$gate.def$gate.param$replicate.x, list( population = "live/Leukocytes", algorithm = "mixture" ) )
    expect_match( most$reason[[ "x" ]], "MOST expected 60% positive on Leukocyte" )
    half <- choose( gate( "g", "d8", "H+", on.t ) )
    expect_equal( half$gate.def$gate.param$replicate.x, list( population = "live/Leukocytes", algorithm = "blend" ) )
} )

test_that( "a marker on nearly all cells gets the lower edge of the positives", {
    on.live <- c( "live", "Leukocytes" )
    all <- rbind( small.table, entry( "Leukocyte", "MOST2", 96, 1L, 9 ) )
    g <- gate( "g", "d9", "M+", on.live )
    expect_equal( recommend.algorithm( g, c( defs, list( g ) ), c( map, d9 = "MOST2" ), table = all )$gate.def$algorithm, "positive_tail" )
} )

test_that( "T, B and NK cells borrow thresholds from each other before the populations above", {
    beside <- rbind( small.table, entry( "Leukocyte", "BOTH", 40, 1L, 5 ), entry( "T cell", "BOTH", 80, 1L, 8 ),
                     entry( "B cell", "BOTH", 98, 1L, 9 ), entry( "NK", "BOTH", 4, 1L, 1 ),
                     entry( "Leukocyte", "ALL", 96, 1L, 9 ), entry( "T cell", "ALL", 97, 1L, 9 ), entry( "B cell", "ALL", 70, 2L, 5 ),
                     entry( "Leukocyte", "FULL", 45, 1L, 5 ), entry( "T cell", "FULL", 80, 1L, 9 ), entry( "B cell", "FULL", 60, 1L, 9 ) )
    model <- c( defs, list( gate( "nk", "d10", "NK cells", c( "live", "Leukocytes" ) ) ) )
    pick <- function( g, others = model )
        recommend.algorithm( g, c( others, list( g ) ), c( map, d9 = "BOTH", d11 = "ALL", d12 = "FULL" ), table = beside )
    from <- function( chosen ) chosen$gate.def$gate.param$replicate.x
    on.b <- c( "b", "B cells" )

    expect_equal( from( pick( gate( "g", "d9", "+", on.t ) ) ), list( population = "nk/NK cells", algorithm = "robust_tail" ) )
    expect_equal( from( pick( gate( "g", "d9", "+", on.b ) ) )$population, "nk/NK cells" )
    expect_match( pick( gate( "g", "d9", "+", on.t ) )$reason[[ "x" ]], "BOTH expected 80% positive on T cell; 4% on NK" )
    # A subset borrows like the cells it is part of.
    subset <- c( model, list( gate( "sub", "d4", "CD4", on.t ) ) )
    expect_equal( from( pick( gate( "g", "d9", "+", c( "sub", "CD4" ) ), subset ) )$population, "nk/NK cells" )
    # Two peaks make a mixture, also where every population above is positive.
    expect_equal( from( pick( gate( "g", "d11", "+", on.t ) ) ), list( population = "b/B cells", algorithm = "mixture" ) )
    # Too few negative cells on the others, or none of them gated: the population above.
    expect_equal( from( pick( gate( "g", "d12", "+", on.t ) ) )$population, "live/Leukocytes" )
    expect_equal( from( pick( gate( "g", "d9", "+", on.t ), defs[ 1:2 ] ) )$population, "live/Leukocytes" )
    # Enough negative cells of its own.
    expect_null( from( pick( gate( "g", "d4", "+", on.t ) ) ) )
} )

test_that( "a population that depends on the gate lends no threshold", {
    lin <- gate( "g", "d9", "T cells", c( "live", "Leukocytes" ) )
    after <- gate( "nk", "d10", "NK cells", c( "g", "not T cells" ) )
    model <- list( defs[[ 1 ]], lin, after )
    types <- c( "live/Leukocytes" = "Leukocyte", "g/T cells" = "T cell", "nk/NK cells" = "NK" )
    child <- gate( "h", "d9", "+", c( "g", "T cells" ) )
    others <- function( g, all ) other.lymphocytes( g, all, types, parent.line( g, all, types ) )
    expect_equal( others( child, c( model, list( child ) ) ), c( "nk/NK cells" = "NK" ) )
    expect_length( others( lin, model ), 0L )
    needed <- utils::modifyList( after, list( parent.gate = "h", parent.popul = "not +" ) )
    expect_length( others( child, list( defs[[ 1 ]], lin, child, needed ) ), 0L )
} )

test_that( "a population named after the cell type counts before those typed by their markers", {
    expect_equal( lymphocyte.populations( c( "a/CD14-CD16+" = "NK", "b/NK cells" = "NK", "c/T cells" = "T cell" ) ),
                  c( "c/T cells", "b/NK cells" ) )
    expect_equal( lymphocyte.populations( c( "a/CD3-CD56+" = "NK" ) ), "a/CD3-CD56+" )
} )

test_that( "tail is replaced only where most of the parent is expected to be positive", {
    types <- population.cell.types( defs, table = small.table )
    avoid <- function( g ) avoid.tail.on.positives( g, defs, map, types, small.table )
    most <- avoid( gate( "g", "d3", "M+", on.t ) )
    expect_equal( most$gate.def$gate.param$replicate.x, list( population = "live/Leukocytes", algorithm = "mixture" ) )
    expect_match( most$reason[[ "x" ]], "MOST expected" )
    for ( g in list( gate( "g", "d2", "R+", on.t ), gate( "g", "d6", "O+", on.t ), utils::modifyList( gate( "g", "d3", "M+", on.t ), list( algorithm = "blend" ) ) ) )
        expect_equal( avoid( g ), list( gate.def = g, reason = character( 0 ) ) )
    quad <- list( gate.name = "q", gate.type = "2dsep", gate.marker.x = "d2", gate.marker.y = "d3", algorithm = "tail",
                  parent.gate = "lin", parent.popul = "T cells", populations = list( DP = list( region = "x+y+" ) ), gate.param = list() )
    changed <- avoid( quad )
    expect_equal( names( changed$reason ), "y" )
    expect_equal( axis.algorithm( changed$gate.def, "x" ), "tail" )
    expect_equal( changed$gate.def$gate.param$algorithm.y, "replicate" )
} )

test_that( "a daughter brighter than the parent's positive cells gets the upper cut", {
    bright <- choose( gate( "g", "d5", "Plasmablasts", c( "b", "B cells" ) ) )$gate.def
    expect_equal( bright$algorithm, "mixture" )
    expect_equal( bright$gate.param$mixture.components, 3L )
    expect_equal( bright$gate.param$mixture.cut, "upper" )
    expect_equal( choose( gate( "g", "d5", "CD38+", c( "b", "B cells" ) ) )$gate.def$algorithm, "blend" )
    expect_equal( choose( gate( "g", "d5", "Naive B cells", c( "b", "B cells" ) ) )$gate.def$algorithm, "blend" )
    # An earlier choice does not linger.
    again <- choose( utils::modifyList( bright, list( gate.marker.x = "d6" ) ) )$gate.def
    expect_equal( again$algorithm, "blend" )
    expect_null( again$gate.param$mixture.components )
} )

test_that( "each axis of a 2dsep gate is chosen on its own", {
    quad <- list( gate.name = "q", gate.type = "2dsep", gate.marker.x = "d2", gate.marker.y = "d3", algorithm = "tail",
                  parent.gate = "lin", parent.popul = "T cells", populations = list( DP = list( region = "x+y+" ) ),
                  gate.param = list( tail.fraction.x = 0.01 ) )
    g <- choose( quad )$gate.def
    expect_equal( g$gate.param$algorithm.x, "robust_tail" )
    expect_equal( g$gate.param$algorithm.y, "replicate" )
    expect_equal( g$gate.param$tail.fraction.x, 0.01 )
    quad$gate.param$fixed.threshold.x <- 0.4
    kept <- choose( quad )
    expect_equal( kept$reason[[ "x" ]], "manual threshold kept" )
    expect_equal( kept$gate.def$gate.param$fixed.threshold.x, 0.4 )
} )

test_that( "unknown markers get blend, and unknown populations use the one above", {
    expect_match( choose( gate( "g", "d6", "O+", on.t ) )$reason[[ "x" ]], "no expected expression of other" )
    child <- gate( "g", "d2", "R+", c( "sub", "odd" ) )
    all <- c( defs, list( gate( "sub", "d4", "odd", on.t ), child ) )
    expect_match( recommend.algorithm( child, all, map, table = small.table )$reason[[ "x" ]], "on T cell" )
    named <- recommend.algorithm( child, all, map, cell.types = c( "sub/odd" = "B cell" ), table = small.table )
    expect_match( named$reason[[ "x" ]], "on T cell" )
    expect_warning( recommend.algorithm( child, all, map, cell.types = c( "sub/none" = "B cell" ), table = small.table ), "No such population" )
    # Two antigens on one dye: the one with an entry on the population counts.
    expect_match( choose( gate( "g", "d7", "R+", on.t ) )$reason[[ "x" ]], "^RARE_CD38 expected 3%" )
} )

test_that( "the shipped tables agree with the cell type database", {
    database <- utils::read.csv( system.file( "extdata", "cell_type_database.csv", package = "AutoGating" ), encoding = "UTF-8" )
    tissue <- utils::read.csv( system.file( "extdata", "tissue_cell_types.csv", package = "AutoGating" ), encoding = "UTF-8" )
    for ( species in ag.species ) {
        table <- marker.expression( species = species )
        aliases <- cell.type.aliases( species )
        names <- c( database$cell_type[ of.species( database$species, species ) ], tissue$cell_type[ of.species( tissue$species, species ) ] )
        expect_true( all( table$cell_type %in% names ) )
        expect_true( all( aliases$cell_type %in% c( names, table$cell_type ) ) )
        expect_false( anyDuplicated( table[ c( "cell_type", "marker" ) ] ) > 0L )
        expect_false( anyDuplicated( plain.name( aliases$alias ) ) > 0L )
        expect_true( all( table$level >= 1 & table$level <= 10, na.rm = TRUE ) )
        expect_true( all( table$percent_positive >= 0 & table$percent_positive <= 100 ) )
    }
    human <- marker.expression()
    expect_true( all( human$percent_positive[ is.na( human$level ) ] >= ag.expression$rare ) )
    expect_equal( unname( population.cell.types( defs )[ c( "live/Leukocytes", "lin/T cells" ) ] ), c( "Leukocyte", "T cell" ) )
} )

test_that( "CD39 on monocytes and CCR6 on B cells are cut where cells without them are", {
    line <- c( defs, list( gate( "mono", "d4", "CD14 Monocytes", c( "live", "Leukocytes" ) ) ) )
    chosen <- function( channel, parent )
        recommend.algorithm( gate( "g", channel, "+", parent ), line, list( d1 = "CD3", d4 = "CD14", d9 = "CD39", d10 = "CCR6" ) )$gate.def
    expect_equal( chosen( "d9", c( "mono", "CD14 Monocytes" ) )$gate.param$replicate.x$population, "live/Leukocytes" )
    expect_equal( chosen( "d10", c( "b", "B cells" ) )$gate.param$replicate.x$population, "lin/T cells" )
} )

test_that( "MAIT cells take a threshold from CD4 Tconv or the population above", {
    plan <- function( cells, ... ) {
        map <- list( A = "FSC-A", H = "FSC-H", S = "SSC-A", V = "Viability", d1 = "CD3", d2 = "CD19", d3 = "CD4", d4 = "CD8", d5 = "FOXP3",
                     d6 = "TCRgd", d7 = "TCR Va7.2", d8 = "CD161", d9 = "PD-1", d10 = "CD27" )
        panel <- data.frame( dye = names( map ), antigen = unlist( map ), type = rep( c( "scatter", "lineage" ), c( 3, 11 ) ) )
        p <- plan.populations( cells, map, panel )
        on <- rbind( ... )
        more <- data.frame( path = paste( p$path[ match( on[ , 2 ], p$population ) ], paste( on[ , 1 ], on[ , 2 ] ), sep = " > " ),
                            population = paste( on[ , 1 ], on[ , 2 ] ), gate_markers = on[ , 1 ], cell_type = NA, note = "" )
        m <- suppressMessages( build.gating.model( rbind( p[ names( more ) ], more ), map, panel ) )
        gate.for <- function( name ) parse.population.key( with( attr( m, "plan" ), gate[ population == name ] ) )[ 1L ]
        list( defs = gates.by.name( m$gate.definitions ), named = gate.for, key = function( name ) with( attr( m, "plan" ), gate[ population == name ] ),
              reason = attr( m, "reason" ), map = map )
    }
    cells <- c( "T cell", "CD4", "CD8", "MAIT" )
    pd1 <- c( "PD-1+", "MAIT" )

    m <- plan( c( cells, "CD4 Tconv" ), pd1, c( "PD-1+", "CD4 Tconv" ), c( "PD-1hi", "MAIT" ), c( "CD27+", "MAIT" ) )
    g <- m$defs[[ m$named( "PD-1+ MAIT" ) ]]
    expect_equal( g$algorithm, "replicate" )
    expect_equal( g$gate.param$replicate.x, list( gate = m$named( "PD-1+ CD4 Tconv" ) ) )
    expect_null( g$gate.param$expected.x )
    expect_match( m$reason[[ g$gate.name ]][[ "x" ]], "threshold of the CD4 Tconv" )
    expect_equal( m$defs[[ m$named( "PD-1+ CD4 Tconv" ) ]]$gate.param$expected.x, "robust_tail" )
    expect_equal( recommend.algorithm( g, m$defs, m$map )$gate.def$gate.param$replicate.x, g$gate.param$replicate.x )
    expect_equal( m$defs[[ m$named( "PD-1hi MAIT" ) ]]$algorithm, "mixture" )
    expect_false( has.value( m$defs[[ m$named( "CD27+ MAIT" ) ]]$gate.param$replicate.x$gate ) )

    m <- plan( c( cells, "CD4 Tconv" ), pd1, c( "PD-1hi", "CD4 Tconv" ) )
    expect_equal( m$defs[[ m$named( "PD-1+ MAIT" ) ]]$gate.param$replicate.x, list( population = m$key( "CD4 Tconv" ), algorithm = "robust_tail" ) )
    expect_equal( m$defs[[ m$named( "PD-1+ MAIT" ) ]]$gate.param$expected.x, "robust_tail" )

    m <- plan( cells, pd1 )
    above <- m$defs[[ m$named( "MAIT" ) ]]
    expect_equal( m$defs[[ m$named( "PD-1+ MAIT" ) ]]$gate.param$replicate.x$population, population.key( above$parent.gate, above$parent.popul ) )
} )

test_that( "CD28 on T cells is calculated where cells without it are", {
    cd4 <- gate( "cd4", "d4", "CD4", on.t )
    line <- c( defs, list( cd4 ) )
    chosen <- function( parent ) recommend.algorithm( gate( "g", "d9", "CD28+", parent ), line, list( d1 = "CD3", d4 = "CD4", d9 = "CD28_CD20" ) )
    subset <- chosen( c( "cd4", "CD4" ) )
    expect_equal( subset$gate.def$gate.param$replicate.x$population, "live/Leukocytes" )
    expect_match( subset$reason[[ "x" ]], "expected 90% positive on CD4" )
} )

test_that( "the mixture setting survives the form", {
    g <- gate( "g", "d5", "Plasmablasts" )
    g$algorithm <- "mixture"
    g$gate.param <- list( mixture.components = 3L, mixture.cut = "upper" )
    v <- gate.form.values( g )
    expect_equal( v$mixture.x, "3.upper" )
    expect_equal( gate.from.form( v, g )$gate.param$mixture.cut, "upper" )
    v$mixture.x <- "2"
    expect_null( gate.from.form( v, g )$gate.param$mixture.components )
} )

test_that( "dim populations get a threshold closer to the negative cells", {
    markers <- c( "FSC-A", "FSC-H", "SSC-A", "Viability", "CD3", "CD19", "CD14", "HLA-DR", "CD4", "CD8", "TCRgd", "CD127", "CD25", "FOXP3", "CD56", "CD161", "CD16" )
    map <- stats::setNames( as.list( markers ), markers )
    panel <- data.frame( dye = markers, antigen = markers, type = ifelse( grepl( "SC-", markers ), "scatter", "lineage" ) )
    cells <- c( "ab T cell", "gd T cell", "CD4", "CD8", "CD4 Treg", "NK", "CD14 Monocyte", "CD16 Monocyte" )
    m <- suppressMessages( build.gating.model( plan.populations( cells, map, panel ), map, panel ) )
    of <- function( name ) Filter( function( g ) name %in% names( g$populations ), m$gate.definitions )[[ 1L ]]
    expect_equal( of( "gd T cell" )$algorithm, "blend" )
    expect_equal( of( "CD4 Treg" )$gate.param$tail.fraction, 1e-2 )
    expect_equal( of( "NK" )$gate.param$tail.fraction, 1e-2 )
    expect_null( of( "CD4" )$gate.param$tail.fraction )
    expect_null( of( "CD14 Monocyte" )$gate.param$tail.fraction )
} )

test_that( "gamma-delta T cells of the mouse are the uppermost of three components", {
    markers <- c( "FSC-A", "FSC-H", "SSC-A", "Viability", "CD45", "CD3", "CD4", "CD8", "CD11b", "TCRgd" )
    map <- stats::setNames( as.list( markers ), markers )
    panel <- data.frame( dye = markers, antigen = markers, type = ifelse( grepl( "SC-", markers ), "scatter", "lineage" ) )
    m <- suppressMessages( build.gating.model(
        plan.populations( c( "ab T cell", "gd T cell" ), map, panel, species = "mouse" ), map, panel, species = "mouse" ) )
    gate <- Filter( function( g ) "gd T cell" %in% names( g$populations ), m$gate.definitions )[[ 1L ]]
    expect_equal( gate$algorithm, "mixture" )
    expect_equal( gate$gate.param$mixture.components, 3L )
    expect_equal( gate$gate.param$mixture.cut, "upper" )
} )

test_that( "follicular T cells are cut by the blend on CD4 Tconv cells", {
    gate <- list( gate.name = "g", gate.type = "2dsep", gate.marker.x = "d1", gate.marker.y = "d2", algorithm = "replicate",
                  gate.param = list( algorithm.x = "replicate", replicate.x = list( population = "NK/NK", algorithm = "robust_tail" ),
                                     algorithm.y = "robust_tail", expected.y = "robust_tail" ) )
    map <- list( d1 = "CXCR5", d2 = "PD1", d3 = "CXCR3" )
    types <- c( `t/CD4 Tconv` = "CD4 Tconv", `t/Treg` = "CD4 Treg" )
    rules <- function( g, on, ... ) apply.marker.rules( g, types[ on ], map, types = types, ... )$gate.def
    tfh <- rules( gate, 1L )
    expect_identical( c( tfh$algorithm, tfh$gate.param$algorithm.x, tfh$gate.param$algorithm.y ), rep( "blend", 3L ) )
    expect_null( tfh$gate.param$replicate.x )
    expect_null( tfh$gate.param$expected.y )
    # The regulatory ones take both thresholds from the CD4 Tconv cells beside them.
    tfr <- rules( gate, 2L )
    from <- list( population = "t/CD4 Tconv", algorithm = "blend" )
    expect_identical( tfr$gate.param$replicate.x, from )
    expect_identical( tfr$gate.param$replicate.y, from )
    # Without the other marker, and for the mouse, the expected expression decides.
    gate$gate.marker.y <- "d3"
    expect_identical( rules( gate, 1L ), gate )
    gate$gate.marker.y <- "d2"
    expect_identical( rules( gate, 1L, species = "mouse" ), gate )
} )
