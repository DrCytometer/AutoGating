# Models from population names, on a small T and B cell panel.
panel <- c( `FSC-A` = "FSC-A", `FSC-H` = "FSC-H", `SSC-A` = "SSC-A", d1 = "Viability", d2 = "CD3", d3 = "CD19",
            d4 = "CD4", d5 = "CD8", d6 = "CD45RA", d7 = "CCR7", d8 = "CD38", d9 = "CD27", d10 = "CD25", d11 = "FoxP3" )
plan.of <- function( ... ) plan.hierarchy( c( ... ), panel )
build <- function( plan, map = panel ) suppressMessages( build.gating.model( plan, map ) )
row <- function( plan, population ) plan[ plan$population == population, ]
gate.at <- function( model, key ) {
    p <- parse.population.key( key, gates.by.name( model$gate.definitions ) )
    gates.by.name( model$gate.definitions )[[ p[ 1L ] ]]
}

test_that( "the list holds only what the panel can gate", {
    can <- gateable.populations( panel )
    expect_true( all( c( "T cell", "CD4 Treg", "CD8 Tconv EM", "Plasmablast" ) %in% can$cell_type ) )
    expect_false( any( c( "NK", "pDC", "CD14 Monocyte" ) %in% can$cell_type ) )
    expect_error( plan.populations( "pDC", panel ), "cannot be gated" )
    expect_error( plan.populations( "Unicorn cells", panel ), "Not in the cell type database" )
} )

test_that( "chosen populations bring the ones they are gated from, parents first", {
    plan <- plan.populations( c( "CD8 Tconv EM", "CD8 Tconv CM" ), panel )
    expect_true( all( c( "Cells", "Single cells", "Viable cells", "T cell", "CD8" ) %in% plan$cell_type ) )
    up <- sub( " > [^>]*$", "", plan$path[ grepl( ">", plan$path ) ] )
    expect_true( all( match( up, plan$path ) < match( plan$path[ grepl( ">", plan$path ) ], plan$path ) ) )
    model <- build( plan )
    done <- attr( model, "plan" )
    expect_false( anyNA( done$gate ) )
    # Siblings on the same markers share one gate.
    em <- gate.at( model, done$gate[ done$cell_type == "CD8 Tconv EM" ] )
    expect_identical( em, gate.at( model, done$gate[ done$cell_type == "CD8 Tconv CM" ] ) )
    expect_equal( em$gate.type, "2dsep" )
    expect_setequal( c( em$gate.marker.x, em$gate.marker.y ), c( "d6", "d7" ) )
} )

test_that( "CD27 and IgE stand in for CCR7 and CD123 only when these are not stained", {
    memory <- c( "Na\u00efve CD8 Tconv", "CD8 Tconv CM", "CD8 Tconv EM", "CD8 Tconv TEMRA" )
    markers.of <- function( types, map ) { can <- gateable.populations( map ); can$gate_markers[ match( types, can$cell_type ) ] }
    expect_true( all( grepl( "CCR7", markers.of( memory, panel ), fixed = TRUE ) ) )
    without <- panel[ panel != "CCR7" ]
    expect_equal( markers.of( memory, without ), c( "CD45RA+;CD27+", "CD45RA-;CD27+", "CD45RA-;CD27-", "CD45RA+;CD27-" ) )
    expect_equal( markers.of( "CD4 Tconv CM", without ), NA_character_ )
    ige <- c( panel, d12 = "IgE", d13 = "HLA-DR" )
    expect_equal( markers.of( "Basophil", ige ), "IgE+;HLA-DR-" )
    expect_equal( markers.of( "Basophil", c( ige, d14 = "CD123" ) ), "CD123+;HLA-DR-" )
} )

test_that( "human NK cells take a first step on CD161 and CD56 where CD161 is stained", {
    nk <- c( panel, d12 = "CD56", d13 = "CD16", d14 = "CD14", d15 = "CD161" )
    plan <- plan.populations( "NK", nk )
    expect_equal( utils::tail( plan$population, 2L ), c( "NK or ILC", "NK" ) )
    model <- build( plan, nk )
    done <- attr( model, "plan" )
    first <- gate.at( model, done$gate[ done$population == "NK or ILC" ] )
    second <- gate.at( model, done$gate[ done$population == "NK" ] )
    expect_setequal( c( first$gate.marker.x, first$gate.marker.y ), c( "d12", "d15" ) )
    expect_setequal( c( second$gate.marker.x, second$gate.marker.y ), c( "d12", "d13" ) )
    expect_equal( second$parent.popul, "NK or ILC" )
    for ( g in list( first, second ) ) expect_equal( g$populations[[ 1L ]]$region, "x+y-|x-y+|x+y+" )
    one <- plan.populations( "NK", nk[ nk != "CD161" ] )
    expect_equal( utils::tail( one$gate_markers, 1L ), "CD56+;CD14-" )
    expect_false( "NK or ILC" %in% one$population )
    # Below a population of the user's own, the first step is not there.
    given <- plan.hierarchy( c( "Cells", "Cells > CD3-CD19-", "Cells > CD3-CD19- > NK" ), nk )
    expect_match( row( given, "NK" )$gate_markers, "CD56+;CD14-", fixed = TRUE )
} )

test_that( "names are understood by type, by lineage above, and by signs", {
    plan <- plan.of( "Cells", "Cells > Singlets", "Cells > Singlets > T cells", "Cells > Singlets > T cells > CD8+",
                     "Cells > Singlets > T cells > CD8+ > Tem", "Cells > Singlets > T cells > CD8+ > CD38+",
                     "Cells > Singlets > T cells > CD8+ > Odd ones", "Cells > Singlets > T cells > CD8+ > CD56+" )
    expect_equal( row( plan, "Tem" )$cell_type, "CD8 Tconv EM" )
    expect_equal( row( plan, "CD38+" )$gate_markers, "CD38+" )
    expect_true( is.na( row( plan, "Odd ones" )$gate_markers ) )
    expect_equal( row( plan, "Odd ones" )$note, "name not recognised" )
    expect_match( row( plan, "CD56+" )$note, "CD56" )
    # The viability dye has no population of its own in this hierarchy.
    expect_equal( sum( plan$cell_type %in% "Viable cells" ), 1L )
    expect_match( row( plan, "T cells" )$path, "Singlets > Viable cells > T cells" )
    done <- attr( build( plan ), "plan" )
    expect_equal( done$population[ is.na( done$gate ) ], c( "Odd ones", "CD56+" ) )
} )

test_that( "signs beyond the type's own are kept, and other names of a marker are known", {
    plan <- plan.of( "B cells", "CD38+ B cells", "B cells > CD197+" )
    expect_match( row( plan, "CD38+ B cells" )$gate_markers, "CD38+", fixed = TRUE )
    expect_true( is.na( row( plan, "CD38+ B cells" )$cell_type ) )
    model <- build( plan )
    done <- attr( model, "plan" )
    expect_equal( gate.at( model, done$gate[ done$population == "CD197+" ] )$gate.marker.x, "d7" )
} )

test_that( "FlowJo's quadrant names and names with 'T cells' are read", {
    expect_equal( quadrant.name( "Q2: ICOS (CD278)-A+ , CD39-A-" ), "ICOS+CD39-" )
    expect_equal( quadrant.name( "Q1 cells" ), "Q1 cells" )
    plan <- plan.of( "T cells", "T cells > CD8+", "T cells > CD8+ > naive T cells", "T cells > CD8+ > Q1: CD38-A- , CD27-A+",
                     "T cells > CD8+ > Q2: CD38-A+ , CD27-A+" )
    expect_equal( row( plan, "naive T cells" )$cell_type, "Na\u00efve CD8 Tconv" )
    expect_equal( row( plan, "Q1: CD38-A- , CD27-A+" )$gate_markers, "CD38-;CD27+" )
    model <- build( plan )
    key <- attr( model, "plan" )$gate[ grepl( "^Q", plan$population ) ]
    expect_identical( gate.at( model, key[ 1L ] ), gate.at( model, key[ 2L ] ) )
} )

test_that( "a cell type defined as the rest of another can be reached from further up", {
    gd <- c( panel, d12 = "TCRgd" )
    plan <- plan.hierarchy( c( "Cells", "Cells > non B", "Cells > non B > CD3+ ab T cells", "Cells > non B > CD3+ ab T cells > CD4+" ), gd )
    expect_match( row( plan, "CD3+ ab T cells" )$gate_markers, "CD3+;CD19-;TCRgd-", fixed = TRUE )
    expect_false( is.na( attr( build( plan, gd ), "plan" )$gate[ plan$population == "CD4+" ] ) )
    # Everything but Tregs takes two markers, which no single sign can say.
    far <- plan.hierarchy( c( "Cells", "Cells > CD4 Tconv" ), panel )
    expect_match( row( far, "CD4 Tconv" )$note, "in one step" )
} )

test_that( "the rest of a gate, and marker-only populations of an unbuilt parent", {
    plan <- plan.of( "T cells", "T cells > CD8+", "T cells > non-CD8+", "T cells > Mystery", "T cells > Mystery > CD25+",
                     "T cells > Mystery > CD4+" )
    plan$gate_markers[ plan$population == "non-CD8+" ] <- "not CD8+"
    model <- build( plan )
    done <- attr( model, "plan" )
    g <- gate.at( model, done$gate[ done$population == "CD8+" ] )
    expect_identical( g, gate.at( model, done$gate[ done$population == "non-CD8+" ] ) )
    expect_true( is.na( done$gate[ done$population == "CD25+" ] ) )
    # Its own definition does not depend on the population that is missing.
    expect_match( done$note[ done$population == "CD4+" ], "gated from T cells" )
    plan$gate_markers[ plan$population == "Mystery" ] <- "CD27+"
    expect_false( anyNA( attr( build( plan ), "plan" )$gate ) )
} )

test_that( "'hi' cuts above the positive cells", {
    model <- build( plan.of( "B cells", "B cells > CD38hi" ) )
    g <- gate.at( model, attr( model, "plan" )$gate[ attr( model, "plan" )$population == "CD38hi" ] )
    expect_equal( g$algorithm, "mixture" )
    expect_equal( g$gate.param$mixture.components, 3L )
    expect_equal( g$gate.param$mixture.cut, "upper" )
} )

test_that( "a model from names trains and finds the cells", {
    set.seed( 1 )
    n <- 20000L
    t <- stats::runif( n ) < 0.6
    cd4 <- t & stats::runif( n ) < 0.65
    on <- function( pos ) stats::rnorm( n, ifelse( pos, 0.75, 0.2 ), 0.05 )
    data <- cbind( d2 = on( t ), d3 = on( !t ), d4 = on( cd4 ), d5 = on( t & !cd4 ) )
    map <- panel[ colnames( data ) ]
    model <- build( plan.hierarchy( c( "T cells", "T cells > CD4+", "T cells > CD8+", "B cells" ), map ), map )
    done <- attr( model, "plan" )
    events <- train.boundaries( model$gate.definitions, data )$events
    of <- function( p ) { k <- parse.population.key( done$gate[ done$population == p ], names( events ) ); events[[ k[ 1L ] ]][[ k[ 2L ] ]] }
    expect_gt( mean( cd4[ of( "CD4+" ) ] ), 0.99 )
    expect_gt( length( of( "CD4+" ) ) / sum( cd4 ), 0.97 )
    expect_gt( length( of( "B cells" ) ) / sum( !t ), 0.97 )
} )

test_that( "a species has its own cell types and is kept in the model", {
    expect_error( gateable.populations( "CD3", species = "rat" ), "species must be" )
    expect_equal( of.species( c( "human", "human;mouse", "mouse", "" ), "mouse" ), c( FALSE, TRUE, TRUE, TRUE ) )
    expect_equal( name.cell.type( "CD8 TEM", "", gating.database() ), "CD8 Tconv EM" )
    model <- suppressMessages( build.gating.model( plan.of( "T cells" ), panel ) )
    expect_equal( model$metadata$species, "human" )
} )

test_that( "a mouse panel gets mouse gates and expression levels", {
    markers <- c( "Viability", "CD45", "CD3", "CD19", "TCRb", "CD4", "CD8", "Foxp3", "CD44", "CD62L", "Ly-6C", "NK1.1", "IA/IE", "CD11c" )
    mouse <- stats::setNames( as.list( markers ), markers )
    found <- gateable.populations( mouse, species = "mouse" )$cell_type
    expect_true( all( c( "CD4 Treg", "Memory CD8", "NK", "DC" ) %in% found ) )
    expect_false( any( c( "CD4 Tconv EM", "Monocyte" ) %in% found ) )
    plan <- plan.populations( c( "CD4 TCM", "Memory CD8" ), mouse, species = "mouse" )
    expect_setequal( plan$gate_markers[ plan$population %in% c( "Memory CD4 Tconv", "Memory CD8" ) ], "CD44+;CD62L+" )
    table <- marker.expression( species = "mouse" )
    expect_true( all( table$cell_type %in% gating.database( "mouse" )$cell_type ) )
    model <- suppressMessages( build.gating.model( plan, mouse, species = "mouse" ) )
    expect_identical( model$metadata$species, "mouse" )
} )

test_that( "CD15 separates granulocytes before the natural killer gate, but not the monocytes", {
    markers <- c( "Viability", "CD45", "CD3", "CD19", "CD14", "CD16", "CD56", "CD161", "HLA-DR" )
    parents <- function( markers ) {
        map <- stats::setNames( as.list( markers ), markers )
        plan <- plan.populations( c( "NK", "DC", "CD14 Monocyte" ), map )
        stats::setNames( grepl( "Non-granulocyte", plan$path ), plan$cell_type )[ c( "NK", "DC", "CD14 Monocyte" ) ]
    }
    expect_equal( unname( parents( c( markers, "CD15" ) ) ), c( TRUE, TRUE, FALSE ) )
    expect_equal( unname( parents( markers ) ), c( FALSE, FALSE, FALSE ) )
} )

test_that( "CD14+ cells are kept out of human eosinophils, not out of neutrophils", {
    gates <- function( markers, cell ) {
        map <- stats::setNames( as.list( markers ), markers )
        plan <- plan.populations( c( "T cell", "B cell", "Neutrophil", "Eosinophil" ), map, species = "human" )
        defs <- suppressMessages( build.gating.model( plan, map, species = "human" ) )$gate.definitions
        Filter( function( d ) cell %in% names( d$populations ), defs )[[ 1L ]]
    }
    markers <- c( "CD45", "CD3", "CD19", "CD16", "CD15" )
    expect_equal( gates( c( markers, "CD14" ), "Eosinophil" )$gate.marker.x, "CD14" )
    expect_setequal( unlist( gates( c( markers, "CD14" ), "Neutrophil" )[ c( "gate.marker.x", "gate.marker.y" ) ] ), c( "CD15", "CD16" ) )
    expect_true( "Neutrophil" %in% names( gates( markers, "Eosinophil" )$populations ) )
} )

test_that( "CD15 is cut on T cells, and the human CD19 and CD14 thresholds are never raised", {
    build <- function( cells, markers, species = "human" ) {
        map <- stats::setNames( as.list( markers ), markers )
        defs <- suppressMessages( build.gating.model( plan.populations( cells, map, species = species ), map, species = species ) )$gate.definitions
        function( p ) Filter( function( g ) p %in% names( g$populations ), defs )[[ 1L ]]
    }
    human <- c( "CD3", "CD19", "CD14", "CD16", "CD56", "CD15" )
    g <- build( c( "T cell", "B cell", "NK" ), human )( "Non-granulocyte" )
    expect_equal( g$gate.param$replicate.x$algorithm, "robust_tail" )
    expect_equal( parse.population.key( g$gate.param$replicate.x$population )[ 2L ], "T cell" )
    expect_true( g$gate.param$settled.x )
    # Without T cells in the model, the cells of the gate itself are divided.
    expect_equal( build( "NK", human )( "Non-granulocyte" )$algorithm, "mixture" )
    on.cd19 <- function( g ) paste0( "never.raised.", if ( g$gate.marker.x == "CD19" ) "x" else "y" )
    b <- build( c( "T cell", "B cell" ), human )( "B cell" )
    expect_true( b$gate.param[[ on.cd19( b ) ]] )
    expect_null( b$gate.param[[ setdiff( c( "never.raised.x", "never.raised.y" ), on.cd19( b ) ) ]] )
    d <- build( c( "B cell", "DC", "cDC" ), c( human, "HLA-DR", "CD11c" ) )( "HLA-DR+CD14-" )
    expect_true( d$gate.param[[ paste0( "never.raised.", if ( d$gate.marker.x == "CD14" ) "x" else "y" ) ]] )
    b <- build( c( "T cell", "B cell" ), c( "CD3", "CD19" ), "mouse" )( "B cell" )
    expect_null( b$gate.param[[ on.cd19( b ) ]] )
} )

test_that( "CD56 of human dendritic cells is cut on B cells", {
    dc <- function( cells, species = "human" ) {
        map <- stats::setNames( nm = c( "CD3", "CD19", "CD14", "CD16", "CD56", "HLA-DR", "CD11c" ) )
        defs <- suppressMessages( build.gating.model( plan.populations( cells, as.list( map ), species = species ),
                                                      as.list( map ), species = species ) )$gate.definitions
        g <- Filter( function( g ) "DC" %in% names( g$populations ), defs )[[ 1L ]]
        axis <- if ( g$gate.marker.x == "CD56" ) "x" else "y"
        list( from = g$gate.param[[ paste0( "replicate.", axis ) ]],
              algorithm = g$gate.param[[ paste0( "algorithm.", axis ) ]],
              tail = g$gate.param[[ paste0( "tail.fraction.", axis ) ]] )
    }
    with.b <- dc( c( "B cell", "DC" ) )
    expect_equal( with.b$from$algorithm, "robust_tail" )
    expect_equal( parse.population.key( with.b$from$population )[ 2L ], "B cell" )
    expect_equal( with.b$from$own, "blend" )
    expect_equal( with.b$tail, 1e-2 )
    expect_equal( dc( "DC" )$algorithm, "blend" )
    expect_null( dc( "DC" )$tail )
} )

test_that( "neutrophils are taken out of human CD16+ monocytes where they can be told", {
    cells <- c( "T cell", "CD14 Monocyte", "CD14+CD16+ Monocyte", "CD16 Monocyte" )
    build <- function( more ) {
        map <- as.list( stats::setNames( nm = c( "CD3", "CD19", "CD14", "CD16", "CD56", "HLA-DR", more ) ) )
        suppressMessages( build.gating.model( plan.populations( cells, map ), map ) )$gate.definitions
    }
    of <- function( defs, p ) Filter( function( g ) p %in% names( g$populations ), defs )[[ 1L ]]
    source <- c( CD15 = "CD14 Monocyte", CD66b = "Non-T non-B" )
    for ( m in names( source ) ) for ( p in cells[ 3:4 ] ) {
        g <- of( build( m ), p )
        expect_equal( g$gate.marker.x, m )
        expect_equal( g$populations[[ p ]]$region, "below" )
        expect_equal( parse.population.key( g$gate.param$replicate.x$population )[ 2L ], source[[ m ]] )
    }
    # Classical monocytes lack CD16 and need no such cut.
    expect_setequal( unlist( of( build( "CD15" ), "CD14 Monocyte" )[ c( "gate.marker.x", "gate.marker.y" ) ] ), c( "CD14", "CD16" ) )
    plain <- build( NULL )
    expect_setequal( unlist( of( plain, "CD14+CD16+ Monocyte" )[ c( "gate.marker.x", "gate.marker.y" ) ] ), c( "CD14", "CD16" ) )
    expect_setequal( unlist( of( plain, "CD16 Monocyte" )[ c( "gate.marker.x", "gate.marker.y" ) ] ), c( "CD56", "HLA-DR" ) )
} )

test_that( "a gate's own threshold is used unless it falls below cells that lack the marker", {
    set.seed( 4 )
    n <- 2000L
    data <- cbind( CD56 = c( stats::rnorm( n, 0.3, 0.05 ), stats::rnorm( n, 0.3, 0.05 ), stats::rnorm( n, 0.8, 0.05 ) ) )
    g <- list( gate.name = "DC", gate.type = "1dsep", gate.marker.x = "CD56", parent.gate = "a", parent.popul = "b",
               algorithm = "replicate", gate.param = list( tail.fraction = 1e-2,
                   replicate.x = list( population = "r/B cell", algorithm = "robust_tail", own = "mixture" ) ) )
    result <- function( parent ) list( events = list( a = list( b = parent ), r = list( `B cell` = seq_len( n ) ) ) )
    two <- own.threshold.first( g, data, result( n + seq_len( 2L * n ) ) )
    expect_equal( two$algorithm, "mixture" )
    expect_null( two$gate.param$replicate.x )
    # A few dim cells pull the cut below the cells that lack the marker.
    data[ n + 1:400, "CD56" ] <- stats::rnorm( 400L, -0.3, 0.05 )
    one <- own.threshold.first( g, data, result( n + seq_len( n ) ) )
    expect_equal( one, g )
} )

test_that( "rare cell types get a second cut on the lineage markers they lack", {
    markers <- c( "Viability", "CD45", "CD3", "CD19", "CD14", "CD56", "HLA-DR", "CD127", "CD34" )
    build <- function( markers, cells ) {
        map <- stats::setNames( as.list( markers ), markers )
        suppressMessages( build.gating.model( plan.populations( cells, map ), map ) )
    }
    holds <- function( model, name ) Filter( function( g ) name %in% names( g$populations ), model$gate.definitions )[[ 1L ]]
    model <- build( markers, c( "T cell", "B cell", "ILC", "HSC" ) )
    clean <- holds( model, "CD3-negative cell" )
    expect_equal( clean$gate.param$replicate.x$algorithm, "robust_tail" )
    expect_equal( parse.population.key( clean$gate.param$replicate.x$population )[ 2L ], "B cell" )
    expect_equal( clean$gate.param$tail.fraction, ag.clean.up.tail )
    # Of the lineage markers, only those that are stained are used.
    expect_equal( unlist( holds( model, "Lineage-negative cell" )[ c( "gate.marker.x", "gate.marker.y" ) ], use.names = FALSE ), "CD14" )
    expect_equal( holds( model, "HSC" )$parent.popul, "CD34+ cell" )
    expect_equal( holds( model, "HSC" )$gate.param$mixture.cut, "upper" )
    # Without T and B cells in the plan, the parent's own cells set the cut.
    alone <- holds( build( markers, "HSC" ), "CD3-negative cell" )
    expect_equal( alone$algorithm, "robust_tail" )
    expect_null( alone$gate.param$replicate.x )
} )

test_that( "human dendritic cells are gated without B cells that carry IgD or IgM", {
    holds <- function( more, name, cells = c( "T cell", "B cell", "CD14 Monocyte", "DC", "pDC", "cDC" ) ) {
        markers <- c( "CD3", "CD19", "CD14", "HLA-DR", "CD11c", "CD123", more )
        map <- stats::setNames( as.list( markers ), markers )
        defs <- suppressMessages( build.gating.model( plan.populations( cells, map ), map ) )$gate.definitions
        Filter( function( g ) name %in% names( g$populations ), defs )[[ 1L ]]
    }
    both <- holds( c( "IgD", "IgM" ), "Surface Ig-negative cell" )
    expect_setequal( unlist( both[ c( "gate.marker.x", "gate.marker.y" ) ] ), c( "IgD", "IgM" ) )
    expect_true( both$gate.param$clean.up )
    expect_equal( holds( "IgM", "DC" )$parent.popul, "Surface Ig-negative cell" )
    expect_equal( holds( character( 0 ), "DC" )$parent.popul, "Non-T non-B" )
    from <- function( g ) parse.population.key( g$gate.param$replicate.x$population )[ 2L ]
    expect_equal( from( holds( "IgM", "Surface Ig-negative cell" ) ), "T cell" )
    expect_setequal( unlist( holds( "CD303", "pDC" )[ c( "gate.marker.x", "gate.marker.y" ) ] ), c( "CD123", "CD303" ) )
    expect_setequal( unlist( holds( character( 0 ), "pDC" )[ c( "gate.marker.x", "gate.marker.y" ) ] ), c( "CD123", "CD11c" ) )
} )

test_that( "plasmablasts are cut twice, by CD20 or by CD38", {
    second <- function( ... ) {
        markers <- c( "CD3", "CD19", "CD27", "CD38", ... )
        map <- stats::setNames( as.list( markers ), markers )
        plan <- plan.populations( "Plasmablast", map )
        expect_true( "CD27+CD38+ B cell" %in% plan$population )
        plan$gate_markers[ plan$population == "Plasmablast" ]
    }
    expect_equal( second( "CD20" ), "CD20-" )
    expect_equal( second(), "CD38hi" )
} )

test_that( "the viability threshold rises with side scatter, so granular cells stay", {
    map <- c( `FSC-A` = "FSC-A", `SSC-A` = "SSC-A", V = "Viability", A = "CD3", B = "CD19" )
    viable <- function( map, species = "human" ) {
        plan <- plan.populations( c( "T cell", "B cell" ), as.list( map ), list( name = names( map ), desc = unname( map ) ),
                                  species = species )
        m <- suppressMessages( build.gating.model( plan, as.list( map ), species = species ) )
        gates.by.name( m$gate.definitions )[[ "Viable cells" ]]
    }
    g <- viable( map )
    expect_equal( g$gate.marker.y, "SSC-A" )
    expect_equal( g$gate.param$boundary.shape, "sloped" )
    expect_null( viable( map[ names( map ) != "SSC-A" ] )$gate.marker.y )
    expect_null( viable( map, "mouse" )$gate.marker.y )
    set.seed( 1 )
    n <- 20000L
    dead <- stats::runif( n ) < 0.05
    side <- stats::runif( n, 0.1, 0.9 )
    x <- cbind( V = stats::rnorm( n, ifelse( dead, 0.8, 0.15 + 0.25 * side ), 0.03 ), `SSC-A` = side )
    g$parent.gate <- g$parent.popul <- NULL
    kept <- seq_len( n ) %in% train.boundaries( list( g ), x )$events[[ 1L ]][[ 1L ]]
    expect_gt( mean( kept[ !dead & side > 0.8 ] ), 0.97 )
    expect_lt( mean( kept[ dead ] ), 0.01 )
} )

test_that( "basophils come after natural killer cells when they share a dye", {
    made <- function( ... ) {
        markers <- c( "FSC-A", "FSC-H", "SSC-A", "Viability", "CD45", "CD3", "CD19", "CD56", "CD161", "CD16", "CD14",
                      "HLA-DR", "CD11c", "CD141", "CD27", "IgD", "CD38", ... )
        map <- stats::setNames( as.list( markers ), markers )
        can <- gateable.populations( map )$cell_type
        defs <- build.gating.model( plan.populations( can, map ), map )$gate.definitions
        function( p ) Filter( function( g ) p %in% names( g$populations ), defs )[[ 1L ]]
    }
    alone <- made( "CD123", "T-bet" )
    shared <- made( "T-bet_CD123" )( "Basophil" )
    expect_equal( alone( "Basophil" )$parent.popul, "Non-T non-B" )
    expect_equal( shared$parent.popul, "Neither NK nor ILC" )
    expect_true( shared$populations$Basophil$stand.in )
    expect_equal( shared$gate.param$replicate.x, list( population = "DC/DC", algorithm = "kde_min" ) )
    expect_equal( shared$gate.param$bright.group.x, "kde_min" )
    # cDC1 are brighter for CD141 than the CD14+ monocytes.
    expect_equal( alone( "cDC1" )$gate.param$replicate.x$algorithm, "robust_tail" )
    expect_equal( alone( "cDC1" )$gate.param$tail.fraction, 1e-3 )
    expect_equal( parse.population.key( alone( "cDC1" )$gate.param$replicate.x$population )[ 2L ], "CD14 Monocyte" )
} )

test_that( "marker names with a slash are read in population names", {
    map <- stats::setNames( nm = c( "CD45", "CD3", "CD19", "CD11b", "F4/80", "CD64" ) )
    signs <- function( name ) plan.hierarchy( list( c( "CD45+", name ) ), map, species = "mouse" )$gate_markers
    expect_equal( signs( "F4/80+" ), "F4/80+" )
    expect_equal( signs( "F4\u221580+ CD64+" ), "F4/80+;CD64+" )
    expect_equal( signs( "CD11b+F4/80-" ), "CD11b+;F4/80-" )
    expect_equal( signs( "F480+" ), "F4/80+" )
    model <- build.gating.model( plan.hierarchy( list( "CD45+", c( "CD45+", "F4/80+ CD64+" ), c( "CD45+", "F4/80+ CD64+", "CD11b+" ) ), map, species = "mouse" ),
                    map, species = "mouse" )
    expect_length( model$gate.definitions, 3L )
} )

test_that( "a panel with only a T cell or only a B cell marker gates the other leukocytes", {
    offered <- function( ..., species = "human" ) gateable.populations( stats::setNames( nm = c( ... ) ), species = species )
    t.panel <- c( "CD3", "CD4", "CD8", "CD56", "CD16", "CD127", "CRTH2", "c-Kit" )
    found <- offered( t.panel )
    expect_true( all( c( "NK", "ILC", "ILC2", "ILC3" ) %in% found$cell_type ) )
    expect_equal( found$gate_markers[ found$cell_type == "Non-T non-B" ], "CD3-" )
    myeloid <- c( "CD19", "CD14", "CD16", "CD123", "HLA-DR", "CD11c", "CD1c", "CD141", "CD127", "CD56" )
    found <- offered( myeloid )$cell_type
    expect_true( all( c( "CD14 Monocyte", "Basophil", "pDC", "cDC1", "cDC2" ) %in% found ) )
    # T cells carry CD127 and B cells HLA-DR.
    expect_false( "ILC" %in% found )
    expect_false( "DC" %in% offered( "CD3", "CD14", "HLA-DR" )$cell_type )
    expect_true( "DC" %in% offered( "CD3", "CD14", "HLA-DR", "Dump" )$cell_type )
} )

test_that( "cells in a dump channel are left out of the leukocytes", {
    map <- stats::setNames( nm = c( "CD45", "Lineage", "CD127", "CD3" ) )
    plan <- plan.populations( "ILC", map, species = "mouse" )
    expect_equal( plan$gate_markers[ plan$cell_type == "Leukocyte" ], "CD45+;Dump-" )
    model <- build.gating.model( plan, map, species = "mouse" )
    first <- Filter( function( g ) "Leukocyte" %in% names( g$populations ), model$gate.definitions )[[ 1L ]]
    expect_setequal( c( first$gate.marker.x, first$gate.marker.y ), c( "CD45", "Lineage" ) )
    # Macrophages would be lost to it.
    map <- stats::setNames( nm = c( "CD45", "Lineage", "CD64", "F4/80", "CD3", "CD19" ) )
    plan <- plan.populations( "Macrophage", map, species = "mouse" )
    expect_equal( plan$gate_markers[ plan$cell_type == "Leukocyte" ], "CD45+" )
} )


test_that( "resident memory T cells with CD103 are gated from the resident ones", {
    map <- function( m ) stats::setNames( m, m )
    full <- map( c( "CD3", "CD19", "CD4", "CD8", "FoxP3", "CD25", "CD44", "CD62L", "CD69", "CD103" ) )
    g <- gateable.populations( full, species = "mouse" )
    row <- function( type, g ) unlist( g[ g$cell_type == type, c( "parent", "gate_markers" ) ], use.names = FALSE )
    expect_equal( row( "CD8 resident", g ), c( "CD8 Tconv", "CD44+;CD69+" ) )
    expect_equal( row( "CD4 Treg resident", g ), c( "CD4 Treg", "CD44+;CD69+" ) )
    expect_equal( row( "CD8 TRM", g ), c( "CD8 resident", "CD103+" ) )
    expect_equal( row( "CD4 TRM", g ), c( "CD4 Tconv resident", "CD103+" ) )

    without <- gateable.populations( full[ names( full ) != "CD103" ], species = "mouse" )$cell_type
    expect_true( all( c( "CD8 resident", "CD4 Tconv resident" ) %in% without ) )
    expect_false( any( c( "CD8 TRM", "CD4 TRM" ) %in% without ) )

    human <- gateable.populations( full, species = "human" )
    expect_equal( row( "CD8 resident", human ), c( "CD8 Tconv", "CD69+" ) )
    expect_equal( row( "CD8 TRM", human ), c( "CD8 resident", "CD103+" ) )

    plan <- plan.populations( "CD8 TRM", full, species = "mouse" )
    expect_equal( utils::tail( plan$population, 2L ), c( "CD8 resident", "CD8 TRM" ) )
    db <- gating.database( "mouse" )
    expect_equal( name.cell.type( "resident", "CD8", db ), "CD8 resident" )
    expect_equal( name.cell.type( "resident", "CD4 Tconv", db ), "CD4 Tconv resident" )
    expect_equal( name.cell.type( "TRM", "CD8", db ), "CD8 TRM" )
} )
