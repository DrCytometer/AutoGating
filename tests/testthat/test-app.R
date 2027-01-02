# The functions of the app's pages that need no browser.

test_that( "shapes sent by the browser keep open sides", {
    env <- app.functions()
    s <- env$shape.geometry( list( kind = "rectangle", lower = list( 0.2, NULL ), upper = list( 0.8, 0.5 ) ) )
    expect_equal( s, list( lower = c( 0.2, NA ), upper = c( 0.8, 0.5 ) ) )
    s <- env$shape.geometry( list( vertices = list( list( 0, 0 ), list( 1, 0 ), list( 1, 1 ) ) ) )
    expect_equal( s$vertices, rbind( c( 0, 0 ), c( 1, 0 ), c( 1, 1 ) ) )
} )

test_that( "the script of a run gives the parameters in use", {
    env <- app.functions()
    ap <- get.autogating.param( "symphony", data.dir = tempdir(), panel.filename = "p.csv", experiment.filename = "e.csv", seed = 7L )
    ap$figure.width <- 4
    p <- env$run.parameters( ap, list( panel.filename = "run_inputs/panel.csv", experiment.filename = "run_inputs/experiment.csv" ),
                             list( figure.samples = TRUE, time.qc = FALSE, worker.n = 2L ) )
    expect_equal( p$other, list( figure.width = 4 ) )
    text <- env$run.script( tempdir(), p )
    made <- new.env( parent = asNamespace( "AutoGating" ) )
    code <- parse( text = text )
    keep <- vapply( code, function( e ) any( all.vars( e ) == "ap" ) && !any( all.names( e ) %in% c( "setup.autogating", "run.autogating", "sample.qc" ) ),
                    logical( 1 ) )
    for ( e in code[ keep ] ) eval( e, made )
    expect_equal( made$ap$figure.width, 4 )
    expect_equal( made$ap$seed, 7L )
    expect_true( made$ap$figure.samples )
    expect_equal( made$ap$figure.limits, ap$figure.limits )
} )

test_that( "the state of a run is read from its log", {
    env <- app.functions()
    dir <- tempfile()
    dir.create( dir )
    expect_equal( env$run.state( dir )$overall, "not started" )
    log <- file.path( dir, env$run.log.file )
    writeLines( c( "Gating a (1 of 3)", "Gating b (2 of 3)" ), log )
    st <- env$run.state( dir )
    expect_equal( st[ c( "overall", "samples", "sample.n" ) ], list( overall = "stopped", samples = 2L, sample.n = 3L ) )
    cat( "Run finished.\n", file = log, append = TRUE )
    expect_equal( env$run.state( dir )$overall, "finished" )
} )

test_that( "agreement is the lowest F1 score of the shared populations", {
    env <- app.functions()
    expect_equal( env$event.agreement( list( a = 1:4, b = 1:2 ), list( a = 1:4, b = 2:3 ) ), 0.5 )
    expect_true( is.na( env$event.agreement( list( a = 1:4 ), NULL ) ) )
} )

test_that( "the tissues are those of the file names until others are chosen for the same files", {
    env <- app.functions()
    env$training.set <- function( ... ) list( messages = NULL, data = matrix( 0, 0, 1 ), rows = 1:3, samples = "a" )
    open <- function( files, saved = list() ) {
        setup <- list( fcs.sample.filename = files, fcs.sample = sub( ".fcs", "", files, fixed = TRUE ), fcs.marker = list( CD45 = "CD45" ),
                       fcs.expr.data = matrix( 0, 1, 1, dimnames = list( NULL, "CD45" ) ) )
        out <- NULL
        testServer( function( input, output, session ) {
            engine <- env$gating.engine( function( ... ) NULL, list( setup = saved ) )
            isolate( engine$install.data( setup, list() ) )
            out <<- isolate( list( tissue = engine$rv$tissue, tissue.for = engine$rv$tissue.for ) )
        }, NULL )
        out
    }
    first <- open( c( "Brain_1.fcs", "Liver_1.fcs" ) )
    expect_equal( first$tissue, c( "Brain", "Liver" ) )
    expect_equal( open( c( "Brain_1.fcs", "Liver_1.fcs" ), list( tissue = "Skin", tissue.for = first$tissue.for ) )$tissue, "Skin" )
    expect_null( open( c( "Brain_1.fcs", "Liver_1.fcs" ), list( tissue = NULL, tissue.for = first$tissue.for ) )$tissue )
    expect_equal( open( "Spleen.fcs", list( tissue = "Skin", tissue.for = first$tissue.for ) )$tissue, "Spleen" )
} )

test_that( "an experiment starts on scales fitted to its events, unless a file gives them", {
    env <- app.functions()
    set.seed( 5 )
    ap <- get.autogating.param( "aurora", data.dir = tempdir(), panel.filename = "p.csv", experiment.filename = "e.csv" )
    tr <- make.transform( ap$transform.defaults$fluorescence )
    raw <- c( stats::rnorm( 3000, 0, 150 ), stats::rnorm( 1000, 20000, 4000 ) )
    ap$transform <- list( CD3 = tr$forward )
    ap$transform.inv <- list( CD3 = tr$inverse )
    ap$transform.params <- list( CD3 = ap$transform.defaults$fluorescence )
    setup <- list( ap = ap, fcs.expr.data = matrix( tr$forward( raw ), dimnames = list( NULL, "CD3" ) ),
                   fcs.event.sample = factor( rep( "a", length( raw ) ) ) )
    fitted <- env$starting.scales( setup )
    p <- fitted$ap$transform.params$CD3
    expect_equal( p$logicle.w, parks.moore.w( raw, p$scale.t, p$logicle.m ), tolerance = 1e-6 )
    expect_lt( p$logicle.w, ap$transform.defaults$fluorescence$logicle.w )
    setup$ap$transformation.filename <- "transformation.csv"
    expect_identical( env$starting.scales( setup ), setup )
} )

test_that( "another sign between stacked markers is used for the panel", {
    env <- app.functions()
    env$training.set <- function( ... ) list( messages = NULL, data = matrix( 0, 0, 5 ), rows = 1:3, samples = "a" )
    antigens <- c( "Viability", "CD45", "CD3", "CD19", "CD8/CD14", "CD4/CD20" )
    panel <- data.frame( dye = paste0( "D", 1:6, "-A" ), antigen = antigens, type = "lineage" )
    setup <- list( fcs.sample.filename = "a.fcs", fcs.sample = "a", fcs.marker = antigens, fcs.panel = panel,
                   fcs.channel.map = panel.channel.map( antigens, panel ),
                   fcs.expr.data = matrix( 0, 1, 6, dimnames = list( NULL, antigens ) ) )
    testServer( function( input, output, session ) {
        engine <- env$gating.engine( function( source, text, kind ) if ( identical( kind, "error" ) ) stop( text ), list() )
        auto <- env$setup.auto.server( "auto", engine )
    }, {
        engine$install.data( setup, get.autogating.param( "aurora", data.dir = ".", panel.filename = "p.csv", experiment.filename = "e.csv" ) )
        session$flushReact()
        expect_false( "CD8" %in% gateable.populations( engine$channel.map(), panel )$cell_type )
        engine$use.separator( "/" )
        session$flushReact()
        expect_true( all( c( "CD4", "CD8" ) %in% gateable.populations( engine$channel.map(), panel )$cell_type ) )
        expect_equal( engine$rv$ap$stacked.separator, "/" )
        expect_equal( engine$rv$model$channel.map[[ "CD8/CD14" ]], "CD8_CD14" )
    } )
    expect_equal( env$stacked.text( c( a = "CD8 and CD14" ) ), "1 channel with several markers: CD8 and CD14." )
} )

test_that( "presets follow the tissues of the files and are added to the plan", {
    env <- app.functions()
    env$training.set <- function( ... ) list( messages = NULL, data = matrix( 0, 0, 7 ), rows = 1:3, samples = "a" )
    antigens <- c( "Viability", "CD45", "CD64", "F4/80", "Siglec F", "CD11c", "CD11b" )
    panel <- data.frame( dye = paste0( "D", 1:7, "-A" ), antigen = antigens, type = "lineage" )
    setup <- list( fcs.sample.filename = "Lung_1.fcs", fcs.sample = "a", fcs.marker = antigens, fcs.panel = panel,
                   fcs.channel.map = panel.channel.map( antigens, panel ),
                   fcs.expr.data = matrix( 0, 1, 7, dimnames = list( NULL, antigens ) ) )
    testServer( function( input, output, session ) {
        engine <- env$gating.engine( function( source, text, kind ) if ( identical( kind, "error" ) ) stop( text ), list() )
        auto <- env$setup.auto.server( "auto", engine )
    }, {
        engine$install.data( setup, get.autogating.param( "aurora", data.dir = ".", panel.filename = "p.csv", experiment.filename = "e.csv" ) )
        engine$rv$species <- "mouse"
        session$flushReact()
        expect_equal( engine$rv$tissue, "Lung" )
        session$setInputs( `auto-preset` = "Lung macrophages", `auto-add_preset` = 1 )
        expect_true( all( c( "Macrophage", "Alveolar Mac", "Interstitial Mac" ) %in% auto$plan()$cell_type ) )
        expect_false( "Ly6G+ lung Mac" %in% auto$plan()$cell_type )
        expect_match( output[[ "auto-preset_text" ]], "No markers for" )
        engine$rv$tissue <- "Spleen"
        session$flushReact()
        expect_match( output[[ "auto-preset_text" ]], "^Published strategies" )
    } )
} )

test_that( "second cuts are made for the samples approved in the review", {
    env <- app.functions()
    proposal <- list( summary = data.frame( fraction.removed = 0.1, fraction.proposed = 0.25, proposed.channel = "SSC-A" ) )
    local_mocked_bindings( qc.time.proposals = function( ... ) list( b = proposal, c = proposal ) )
    engine <- list( rv = reactiveValues( fcs.setup = list( fcs.sample = c( "a", "b", "c" ), fcs.sample.n = 3L ),
                                         ap = list( data.dir = tempdir(), time.qc = TRUE, time.qc.second.cut = character( 0 ) ) ),
                    need.experiment = function() NULL, run.step = function( source, expr ) expr )
    engine$use.second.cuts <- function( samples ) engine$rv$ap$time.qc.second.cut <- samples
    used <- function() engine$rv$ap$time.qc.second.cut
    testServer( env$qc.time.review.server, args = list( engine = engine ), {
        session$setInputs( find = 1 )
        expect_equal( shown(), "b" )
        expect_match( output$status, "2 to review" )
        session$setInputs( cut = 1 )
        expect_equal( shown(), "c" )
        expect_equal( used(), character( 0 ) )
        expect_true( unused() )
        session$setInputs( keep = 1 )
        expect_match( output$status, "all reviewed" )
        suppressMessages( session$setInputs( use = 1 ) )
        expect_equal( used(), "b" )
        expect_false( unused() )
        expect_equal( env$review.table( proposals(), decided() )$decision, c( "second cut", "keep the events" ) )
        expect_equal( env$approved.cuts( engine$rv$second.cuts, tempdir() ), "b" )
        expect_equal( env$approved.cuts( engine$rv$second.cuts, tempfile() ), character( 0 ) )
    } )
    ap <- get.autogating.param( "symphony", data.dir = tempdir(), panel.filename = "p.csv", experiment.filename = "e.csv",
                                time.qc.second.cut = "b" )
    p <- env$run.parameters( ap, list( panel.filename = "p.csv", experiment.filename = "e.csv" ), list( time.qc = TRUE ) )
    expect_equal( p$args$time.qc.second.cut, "b" )
} )

test_that( "the boundary correction is switched on the Train page", {
    env <- app.functions()
    calls <- logical( 0 )
    engine <- list( rv = reactiveValues( model = new.agmodel( list() ), ts = list( samples = character( 0 ) ), ap = list( events.per.sample = 10L ) ),
                    run.step = function( source, expr ) expr )
    engine$change.correction <- function( correct ) {
        calls <<- c( calls, correct )
        engine$rv$model <- set.boundary.correction( engine$rv$model, correct )
    }
    for ( card in c( "batch.card.server", "control.card.server", "combination.card.server", "gate.list.server" ) ) env[[ card ]] <- function( ... ) NULL
    testServer( env$train.page.server, args = list( engine = engine ), {
        session$setInputs( correct = FALSE )
        session$setInputs( correct = TRUE )
        expect_true( engine$rv$model$application$boundary.correction )
        session$setInputs( correct = FALSE )
        expect_null( engine$rv$model$application$boundary.correction )
    } )
    expect_identical( calls, c( TRUE, FALSE ) )
} )
