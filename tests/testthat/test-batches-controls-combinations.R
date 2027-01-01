# Gates of each batch, control files and marker combinations, on the experiment
# of helper-batch-experiment.R.

quiet <- function( x ) suppressMessages( x )
batch.fixture <- local( {
    made <- NULL
    function() {
        if ( is.null( made ) ) {
            fs <- quiet( setup.autogating( batch.experiment() ) )
            made <<- list( fs = fs, ap = fs$ap, shared = quiet( define.gates( fs, fs$ap, batch.gates() ) ) )
            made$models <<- quiet( define.gates.by.batch( fs, fs$ap, made$shared ) )
        }
        made
    }
} )
threshold.of <- function( model, gate ) threshold.height( model$trained.boundaries[[ gate ]], "x" )

test_that( "controls are neither trained on nor gated as samples", {
    x <- batch.fixture()
    expect_equal( x$fs$fcs.sample.control, list( b1_fmo = "CD39", b2_fmo = "CD39" ) )
    expect_setequal( training.set( x$fs, x$ap )$samples, paste0( rep( c( "b1_s", "b2_s" ), each = 3L ), 1:3 ) )
    expect_false( any( grepl( "fmo", unlist( x$shared$training.summary$training_sample_names ) ) ) )
    g <- quiet( run.autogating( x$fs, x$shared, x$ap ) )
    expect_false( any( grepl( "fmo", g$population.table$sample ) ) )
    expect_equal( nrow( g$controls ), 2L )
    expect_true( file.exists( file.path( x$ap$statistics.dir, "control_check.csv" ) ) )
    expect_null( g$models )
    expect_true( has.display.events( g ) )
} )

test_that( "without marked training samples the gates are trained on every sample but the controls", {
    fs <- list( fcs.sample = c( "a", "b", "fmo" ), fcs.sample.gate.calc = character( 0 ), fcs.sample.control = list( fmo = "CD39" ) )
    expect_equal( training.samples( fs ), c( "a", "b" ) )
} )

test_that( "the markers of a control are found in the panel", {
    map <- c( CD39 = "CD39", IFNg = "IFNg", `CD14_CD19` = "CD14_CD19", `HLA-DR` = "HLA-DR" )
    dye <- c( CD39 = "BV421-A", IFNg = "PE-A", `CD14_CD19` = "FITC-A", `HLA-DR` = "APC-A" )
    expect_equal( control.channels( "FMO CD39", map ), "CD39" )
    expect_equal( control.channels( "cd39 FMO; HLADR", map ), c( "CD39", "HLA-DR" ) )
    expect_equal( control.channels( "IFN-g;CD19", map ), c( "IFNg", "CD14_CD19" ) )
    expect_equal( control.channels( "BV421-A", map, dye ), "CD39" )
    expect_error( control.channels( "CD3", map ), "CD3" )
} )

test_that( "each batch gets its own thresholds, and a kept gate that of all batches", {
    x <- batch.fixture()
    expect_named( x$models, c( "b1", "b2" ) )
    expect_gt( threshold.of( x$models$b2, "CD39" ), threshold.of( x$models$b1, "CD39" ) + 0.03 )
    expect_equal( unlist( x$models$b1$training.summary$training_sample_names ), paste0( "b1_s", 1:3 ) )
    cmp <- compare.batch.gates( x$models )
    expect_equal( cmp$gate[ 1L ], "CD39" )
    expect_equal( cmp$range[ 1L ], cmp$b2[ 1L ] - cmp$b1[ 1L ] )
    kept <- quiet( define.gates.by.batch( x$fs, x$ap, x$shared, keep = list( b2 = "CD39" ) ) )
    expect_equal( threshold.of( kept$b2, "CD39" ), threshold.of( x$shared, "CD39" ) )
    expect_equal( threshold.of( kept$b1, "CD39" ), threshold.of( x$models$b1, "CD39" ) )
    expect_equal( threshold.of( kept$b2, "TNF" ), threshold.of( x$models$b2, "TNF" ) )
    expect_error( define.gates.by.batch( x$fs, x$ap, batch.gates(), keep = "CD39" ), "No trained boundary" )
    expect_error( define.gates.by.batch( x$fs, x$ap, x$shared, batches = "b3" ), "b3" )
} )

test_that( "a batch without training samples or a sample without a batch stops the training", {
    x <- batch.fixture()
    fs <- x$fs
    fs$fcs.sample.gate.calc <- paste0( "b1_s", 1:3 )
    expect_error( define.gates.by.batch( fs, x$ap, x$shared ), "Batch b2 has no training sample" )
    fs <- x$fs
    fs$fcs.sample.batch[[ "b2_s1" ]] <- ""
    expect_error( define.gates.by.batch( fs, x$ap, x$shared ), "b2_s1" )
    fs$fcs.sample.batch <- NULL
    expect_error( define.gates.by.batch( fs, x$ap, x$shared ), "no batch column" )
} )

test_that( "a run gates each sample with the model of its batch", {
    x <- batch.fixture()
    g <- quiet( run.autogating( x$fs, x$models, x$ap ) )
    expect_equal( unname( g$batch ), rep( c( "b1", "b2" ), each = 3L ) )
    for ( b in c( "b1", "b2" ) ) {
        s <- paste0( b, "_s2" )
        alone <- quiet( run.autogating( x$fs, x$models[[ b ]], x$ap ) )$population.table
        expect_equal( g$population.table$n.events[ g$population.table$sample == s ], alone$n.events[ alone$sample == s ] )
    }
    expect_error( run.autogating( x$fs, x$models[ "b1" ], x$ap ), "No gating model for batch: b2" )
    # A pooled figure shows one batch with the gate of that batch.
    p <- pooled.population( g, "CD39/CD39+", c( "b2_s1", "b2_s2" ) )
    expect_equal( p$batch, "b2" )
    share <- mean( p$events[ , "CD39" ] > threshold.of( x$models$b2, "CD39" ) )
    expect_equal( unname( p$fractions ), share, tolerance = 0.01 )
    expect_match( pooled.gate.figure( g, "CD39/CD39+", names( g$batch ), "A" )$subtitle[ 1L ], "3 samples of batch b1" )
} )

test_that( "background above a gate is flagged, and only where there are cells to judge", {
    x <- batch.fixture()
    low <- x$shared
    low$gate.definitions[[ 2L ]]$gate.param$fixed.threshold.x <- median( read.sample.events( x$fs, "b1_fmo" )[ 1:3000, "CD39" ] )
    low$trained.boundaries$CD39 <- NULL
    low <- quiet( define.gates( x$fs, x$ap, low ) )
    found <- quiet( check.controls( x$fs, low, x$ap ) )
    expect_equal( found$flag, rep( "high background", 2L ) )
    expect_equal( found$share.above[ 1L ], 0.5, tolerance = 0.01 )
    expect_gt( found$share.stained[ 1L ], 0.5 )
    expect_true( all( is.na( quiet( check.controls( x$fs, x$models, x$ap ) )$flag ) ) )
    expect_equal( quiet( check.controls( x$fs, low, x$ap, min.events = 1e5 ) )$flag, rep( "few cells", 2L ) )
} )

test_that( "a threshold taken from a control leaves the chosen share above it, in each batch its own", {
    x <- batch.fixture()
    set <- quiet( thresholds.from.controls( x$fs, x$shared, x$ap, "CD39", fraction = 0.02 ) )
    by.batch <- quiet( define.gates.by.batch( x$fs, x$ap, set ) )
    found <- quiet( check.controls( x$fs, by.batch, x$ap ) )
    expect_equal( found$share.above, c( 0.02, 0.02 ), tolerance = 0.02 )
    expect_equal( found$flag, rep( "set from a control", 2L ) )
    expect_gt( threshold.of( by.batch$b2, "CD39" ), threshold.of( by.batch$b1, "CD39" ) )
    # The other gates on the same parent stay; the one below is calculated again.
    expect_equal( set$trained.boundaries$TNF, x$shared$trained.boundaries$TNF, ignore_attr = TRUE )
    expect_false( is.null( set$trained.boundaries[[ "IFNg on CD39+" ]] ) )
    expect_error( thresholds.from.controls( x$fs, x$shared, x$ap, "TNF" ), "No control for a threshold of: TNF" )
    # The choice is saved with the model.
    file <- tempfile( fileext = ".agmodel" )
    write.agmodel( set, file, x$fs$fcs.panel )
    read <- read.agmodel( file, x$fs$fcs.panel )
    expect_equal( control.axes( gates.by.name( read$gate.definitions )$CD39 ), "x" )
    # Without a control in the batch the threshold is calculated from the cells.
    fs <- x$fs
    fs$fcs.sample.control <- fs$fcs.sample.control[ "b1_fmo" ]
    expect_message( without <- define.gates.by.batch( fs, x$ap, set ), "no control with 250 cells" )
    expect_equal( threshold.of( without$b2, "CD39" ), threshold.of( x$models$b2, "CD39" ) )
} )

test_that( "a threshold typed in place of one from a control stays", {
    x <- batch.fixture()
    set <- quiet( thresholds.from.controls( x$fs, x$shared, x$ap, "CD39" ) )
    g <- gates.by.name( set$gate.definitions )$CD39
    expect_equal( gate.table( set )$algorithm[ gate.table( set )$gate == "CD39" ], "control" )
    expect_length( control.axes( gate.from.form( gate.form.values( g ), g ) ), 1L )
    v <- gate.form.values( g )
    v$fixed.threshold.x <- 0.5
    typed <- gate.from.form( v, g )
    expect_length( control.axes( typed ), 0L )
    expect_equal( typed$gate.param$fixed.threshold.x, 0.5 )
} )

test_that( "every cell of the parent is counted in one combination", {
    x <- batch.fixture()
    keys <- c( "IFNg/IFNg+", "TNF/TNF+" )
    m <- add.combinations( x$shared, keys )
    expect_equal( m$metadata$combinations[[ 1L ]]$name, "T cells" )
    g <- quiet( run.autogating( x$fs, m, x$ap ) )
    d <- g$combinations[ g$combinations$sample == "b1_s1", ]
    expect_equal( d$population, c( "IFNg+ TNF+", "IFNg- TNF+", "IFNg+ TNF-", "IFNg- TNF-" ) )
    expect_equal( sum( d$n.events ), d$n.parent[ 1L ] )
    pt <- g$population.table
    expect_equal( sum( d$n.events[ c( 1L, 3L ) ] ), pt$n.events[ pt$sample == "b1_s1" & pt$key == keys[ 1L ] ] )
    # Planted: 10% of the T cells make both, 10% IFNg alone, 5% TNF alone.
    expect_equal( d$fraction.of.parent, c( 0.10, 0.05, 0.10, 0.75 ), tolerance = 0.03 )
    expect_s3_class( combination.figure( g, stats::setNames( rep( "A", 6L ), names( g$display$files ) ) ), "ggplot" )
    expect_length( add.combinations( m, character( 0 ), "T cells" )$metadata$combinations, 0L )
} )

test_that( "combinations of gates that cannot be combined are refused", {
    m <- batch.gates()
    expect_error( add.combinations( m, "IFNg/IFNg+" ), "Choose 2 to 8" )
    expect_error( add.combinations( m, c( "IFNg/IFNg+", "IL2/IL2+" ) ), "IL2/IL2\\+" )
    expect_error( add.combinations( m, c( "IFNg/IFNg+", "IFNg on CD39+/IFNg+" ) ), "different parents" )
} )

test_that( "combinations follow a renamed gate", {
    m <- add.combinations( batch.gates(), c( "IFNg/IFNg+", "TNF/TNF+" ) )
    g <- gates.by.name( m$gate.definitions )$TNF
    g$gate.name <- "TNF gate"
    m <- put.gate( m, g, "TNF" )
    expect_equal( unlist( m$metadata$combinations[[ 1L ]]$populations ), c( "IFNg/IFNg+", "TNF gate/TNF+" ) )
} )

test_that( "a planted difference in one combination is found", {
    samples <- paste0( "s", 1:12 )
    group <- rep( c( "A", "B" ), each = 6L )
    counts <- seeded.call( 3L, function() do.call( rbind, lapply( seq_along( samples ), function( i ) {
        both <- if ( group[ i ] == "B" ) 0.08 else 0.02
        p <- c( both, 0.05, 0.05, 0.9 - both ) * exp( stats::rnorm( 4L, 0, 0.1 ) )
        n <- as.integer( stats::rmultinom( 1L, 5000L, p ) )
        data.frame( sample = samples[ i ], key = paste0( "T/", c( "a+ b+", "a- b+", "a+ b-", "a- b-" ) ), gate = "T", population = c( "a+ b+", "a- b+", "a+ b-", "a- b-" ),
                    label = c( "a+ b+", "a- b+", "a+ b-", "a- b-" ), n.events = n, parent.key = "root", n.parent = 5000L, fraction.of.parent = n / 5000,
                    n.stats.parent = NA_real_, stats.parent.missing = FALSE, n.positive = c( 2L, 1L, 1L, 0L ) )
    } ) ) )
    gating <- list( population.table = NULL, combinations = counts, model = batch.gates() )
    s <- quiet( combination.statistics( gating, data.frame( sample = samples, group = group ) ) )
    expect_equal( s$frequencies$feature[ which.min( s$frequencies$P.Value ) ], "T/a+ b+" )
    expect_true( s$frequencies$significant[ s$frequencies$feature == "T/a+ b+" ] )
    expect_error( combination.statistics( list(), data.frame() ), "no combinations" )
} )

test_that( "the app's run script gates with one model for each batch", {
    env <- app.functions()
    x <- batch.fixture()
    dir <- tempfile( "run_" )
    dir.create( dir )
    p <- env$run.parameters( x$ap, list( panel.filename = "p.csv", experiment.filename = "e.csv" ), list( events.per.sample = 20000L ) )
    expect_equal( p$args$events.per.sample, 20000L )
    text <- env$run.script( dir, p, c( b1 = "run_inputs/model_batch_1.agmodel", b2 = "run_inputs/model_batch_2.agmodel" ) )
    expect_true( any( grepl( "lapply( c(b1 = \"run_inputs/model_batch_1.agmodel\"", text, fixed = TRUE ) ) )
    expect_silent( parse( text = text ) )
} )

test_that( "the experiment table keeps the control column and leaves it out when empty", {
    env <- app.functions()
    file <- tempfile( fileext = ".csv" )
    utils::write.csv( data.frame( filename = c( "a.fcs", "b.fcs" ), sample = c( "a", "b" ), control = c( "", "CD39" ) ), file, row.names = FALSE )
    tbl <- env$read.experiment.table( file )
    expect_equal( tbl$control, c( "", "CD39" ) )
    expect_true( "control" %in% names( env$experiment.to.save( tbl ) ) )
    tbl$control <- ""
    expect_false( "control" %in% names( env$experiment.to.save( tbl ) ) )
} )
