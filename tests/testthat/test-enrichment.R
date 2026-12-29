test_that( "the library holds states of both species and leaves out rows it cannot use", {
    for ( s in c( "human", "mouse" ) ) {
        expect_no_message( lib <- enrichment.library( s ) )
        expect_true( all( table( lib$immune_state ) >= 3L ) )
        expect_setequal( unique( lib$species ), s )
    }
    file <- tempfile( fileext = ".csv" )
    writeLines( c( "immune_state,cell_type,feature_kind,marker,direction", "S,CD8 T cell,Marker,PD-1,UP", "S,CD8 T cell,Marker,PD1,UP",
                   "S,CD8 T cell,Marker,PD-1,SIDEWAYS", "S,Martian cell,Marker,PD-1,UP", "S,CD8 T cell,Marker,NotAMarker99,UP",
                   "S,CD8 T cell,Abund,PD-1,UP" ), file )
    notes <- capture_messages( lib <- enrichment.library( file = file ) )
    expect_length( notes, 5L )
    expect_equal( lib$marker, "PD-1" )
} )

test_that( "populations are told apart by their labels and lineage", {
    gates <- list( gate( "B cells", "2dsep", pops = "B cells", regions = "x+y+", x = "c19", y = "c20" ),
                   gate( "Mem", "2dsep", c( `B cells` = "B cells" ), "Memory", "x+y+", "c27", "c21" ),
                   gate( "T cells", "2dsep", pops = "T cells", regions = "x+y-", x = "c3", y = "c19" ),
                   gate( "TMem", "2dsep", c( `T cells` = "T cells" ), "Memory", "x-y+", "c45", "c27" ),
                   gate( "CD28+ (TMem)", "1dsep", c( TMem = "Memory" ), "CD28+", x = "shared" ),
                   gate( "CD20+ (Mem)", "1dsep", c( Mem = "Memory" ), "CD20+", x = "shared" ),
                   gate( "Helios", "1dsep", c( TMem = "Memory" ), c( "Helios+", "Helios-" ), c( "above", "below" ), x = "ch" ),
                   gate( "PD", "2dsep", c( TMem = "Memory" ), "PD1+", "x-y+|x+y+", "cx", "cy" ) )
    kinds <- population.kinds( gates )
    expect_equal( kinds[ c( "Helios/Helios+", "Helios/Helios-", "PD/PD1+", "TMem/Memory" ), "kind" ],
                  c( "positivity", "complement", "positivity", "phenotype" ) )
    expect_equal( kinds[ "PD/PD1+", c( "marker", "channel" ) ], data.frame( marker = "PD-1", channel = "cy", row.names = "PD/PD1+" ) )
    cells <- map.cell.types( kinds )
    expect_equal( cells[ "Mem/Memory", "cell_type" ], "Resting memory B cell" )
    expect_equal( cells[ "TMem/Memory", "method" ], "other lineage" )
    expect_equal( map.cell.types( kinds, c( `TMem/Memory` = "CD8 Tconv CM" ) )[ "TMem/Memory", "cell_type" ], "CD8 Tconv CM" )
    expect_equal( channel.markers( kinds, c( "TMem/Memory", "Mem/Memory", "T cells/T cells" ), rep( "shared", 3L ), c( shared = "CD20" ) ),
                  c( "CD28", "CD20", "CD28" ) )
    expect_equal( channel.markers( kinds, rep( "T cells/T cells", 2L ), c( "CTLA4_BAFFR", "PD1" ) ), c( "", "PD-1" ) )
} )

test_that( "features that repeat or mirror another are found", {
    v <- cbind( a = c( 1, 2, NA ), b = c( 1, 2, NA ), c = c( -1, -2, NA ), d = 3, e = c( 0.5, 0.1, 0.2 ) )
    expect_equal( collapse.features( v ), ignore_attr = TRUE, data.frame( kept = c( "a", "a", "a", "", "e" ), orientation = c( 1L, 1L, -1L, 1L, 1L ) ) )
} )

test_that( "the statistics of many labellings and of one model agree with limma", {
    set.seed( 3 )
    y <- matrix( stats::rnorm( 60 * 24, 5 ), 60 )
    codes <- rep( 0:2, each = 8 )
    x <- cbind( 1, codes == 1, codes == 2 )
    fit <- limma::eBayes( limma::lmFit( y, x ) )
    for ( k in 1:2 ) {
        fast <- group.statistics( y, cbind( codes, rev( codes ) ), k )
        expect_equal( fast$t[ , 1L ], unname( fit$t[ , k + 1L ] ) )
        expect_equal( abs( fast$r[ , 1L ] ), -log10( unname( fit$p.value[ , k + 1L ] ) ) )
    }
    y[ sample( length( y ), 100 ) ] <- NA
    expect_equal( coefficient.statistics( y, x, 2L )$t, group.statistics( y, matrix( codes ), 1L )$t )
} )

test_that( "enrichment scores equal a running sum made step by step", {
    set.seed( 5 )
    r <- matrix( stats::rnorm( 600 ), 200 )
    sets <- list( list( at = c( 4, 18, 41, 42, 100 ), sign = c( 1, 1, -1, 1, -1 ) ), list( at = seq( 1, 200, 25 ), sign = rep( 1, 8 ) ) )
    slow <- function( r, s ) {
        r[ s$at ] <- r[ s$at ] * s$sign
        inside <- seq_along( r ) %in% s$at
        step <- ifelse( inside, abs( r ) / sum( abs( r[ inside ] ) ), -1 / sum( !inside ) )[ order( -r ) ]
        cumsum( step )[ which.max( abs( cumsum( step ) ) ) ]
    }
    es <- enrichment.scores( r, sets )
    expect_equal( es, vapply( sets, function( s ) apply( r, 2L, slow, s = s ), numeric( 3 ) ) )
    one <- running.sum( r[ , 1L ], sets[[ 1L ]]$at, sets[[ 1L ]]$sign )
    expect_equal( one$es, es[ 1L, 1L ] )
    expect_equal( utils::tail( one$curve, 1L ), 0 )
} )

test_that( "labels move individual by individual", {
    codes <- rep( 0:1, each = 6 )
    block <- rep( letters[ 1:6 ], each = 2 )
    all <- individual.relabellings( codes, block, rep( TRUE, 12 ), 100L )
    expect_equal( all$total, 20 )
    expect_equal( ncol( all$codes ), 19L )
    expect_true( all( apply( all$codes, 2L, function( v ) all( tapply( v, block, stats::var ) == 0 ) && sum( v ) == 6 && any( v != codes ) ) ) )
} )

test_that( "a planted immune state is found, and the same one again", {
    sim <- simulated.gating( shift = 1.2 )
    run <- function( ... ) suppressMessages( immune.state.enrichment( sim$gating, sim$samples, library = planted.library(), permutations = 300, ... ) )
    res <- run()
    states <- res$states
    rownames( states ) <- states$immune_state
    expect_equal( res$comparisons, "B vs A" )
    expect_equal( states[ "Planted", "direction" ], "gained" )
    expect_equal( states[ "Planted", "n.tested" ], 6L )
    expect_lt( states[ "Planted", "adj.P.Val" ], 0.05 )
    expect_lt( states[ "Planted", "self.adj.P.Val" ], 0.05 )
    expect_gt( states[ "Null", "self.P.Value" ], 0.05 )
    expect_match( states[ "Small", "note" ], "not tested" )
    expect_equal( run()$states, res$states )
    expect_lt( run( covariates = "age" )$states$P.Value[ 1L ], 0.05 )
    nested <- run( pairing.column = "donor" )
    expect_equal( nested$settings$pairing.mode, "random" )
    expect_equal( nested$states$immune_state[ 1L ], "Planted" )
    dir <- tempfile()
    files <- write.enrichment.figures( res, dir )
    expect_true( all( file.size( files ) > 0 ) )
    expect_length( files, 1L + 2L * sum( res$states$adj.P.Val < 0.05, na.rm = TRUE ) )
} )

test_that( "small groups are not tested", {
    sim <- simulated.gating()
    few <- sim$samples[ c( 1:20, 21:25 ), ]
    expect_error( immune.state.enrichment( sim$gating, few, library = planted.library() ), "5 and 20 samples" )
} )

test_that( "the dot plot is high enough for its legend with any number of states", {
    grDevices::pdf( NULL )
    on.exit( grDevices::dev.off() )
    for ( n in c( 1L, 3L, 12L, 40L ) ) {
        enrichment <- list( comparisons = "patient vs control", states = data.frame(
            immune_state = sprintf( "State %02d", seq_len( n ) ), comparison = "patient vs control",
            NES = seq( -1.5, 1.8, length.out = n ), n.leading = 3, n.tested = 6, adj.P.Val = 0.01 ) )
        grob <- ggplot2::ggplotGrob( enrichment.dot.plot( enrichment ) )
        legend <- grob$grobs[[ which( grob$layout$name == "guide-box-right" ) ]]
        needed <- grid::convertHeight( grid::grobHeight( legend ), "inches", valueOnly = TRUE )
        height <- enrichment.dot.height( enrichment )
        expect_lt( needed, height - 0.1 )
        expect_gte( height, 0.28 * n )
    }
} )
