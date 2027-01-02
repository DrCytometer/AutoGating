# run_page.R
#
# Run page: gates every sample with the model in use, in a separate R process
# that goes on when the app is closed, and follows it.
#
# A run folder holds what the page wrote (run_inputs/ with the tables, the
# transforms and the model; the script run_autogating.R; run_process.csv)
# beside what the run writes: its log run_log.txt, the statistics/, the
# figures/ if asked for, and gating.rds, which the Results page reads.

run.script.file  <- "run_autogating.R"
run.log.file     <- "run_log.txt"
run.process.file <- "run_process.csv"
run.result.file  <- "gating.rds"

# ---- Recent runs ----
# Kept in the user's AutoGating settings folder, newest first.

recent.runs.file <- function() file.path( tools::R_user_dir( "AutoGating", "config" ), "recent_runs.csv" )

recent.runs <- function() {
    f <- recent.runs.file()
    x <- if ( file.exists( f ) ) tryCatch( utils::read.csv( f, stringsAsFactors = FALSE ), error = function( e ) NULL )
    if ( NROW( x ) == 0L ) character( 0 ) else x$dir[ dir.exists( x$dir ) ]
}

remember.run <- function( dir ) {
    runs <- utils::head( unique( c( normalizePath( dir ), recent.runs() ) ), 20L )
    dir.create( dirname( recent.runs.file() ), recursive = TRUE, showWarnings = FALSE )
    utils::write.csv( data.frame( dir = runs ), recent.runs.file(), row.names = FALSE )
}

# ---- Run state ----

# The run's process, or NULL when it has ended.  A process id can be given to
# another program later, so the time the process started has to agree.
run.process <- function( dir ) {
    f <- file.path( dir, run.process.file )
    if ( !file.exists( f ) ) return( NULL )
    tryCatch( {
        x <- utils::read.csv( f )
        h <- ps::ps_handle( as.integer( x$pid ) )
        if ( abs( as.numeric( ps::ps_create_time( h ) ) - x$started ) < 2 && ps::ps_status( h ) != "zombie" ) h
    }, error = function( e ) NULL )
}

# The run folder as it stands: "running", "finished", "stopped", "failed" or
# "not started", the end of the log and how many samples are gated.
run.state <- function( dir ) {
    f <- file.path( dir, run.log.file )
    log <- if ( file.exists( f ) ) gsub( "\033\\[[0-9;]*m", "", readLines( f, warn = FALSE ) ) else character( 0 )
    alive <- !is.null( run.process( dir ) )
    overall <- if ( alive ) "running" else if ( !length( log ) ) "not started" else
        if ( any( log == "Run finished." ) ) "finished" else
            if ( any( log == "Execution halted" ) ) "failed" else "stopped"
    at <- grep( "^Gating .* \\([0-9]+ of [0-9]+\\)$", log, value = TRUE )
    list( overall = overall, alive = alive, log = utils::tail( log, 40L ),
          samples = length( at ), sample.n = if ( length( at ) ) as.integer( sub( ".* of ([0-9]+)\\)$", "\\1", at[ 1L ] ) ) )
}

# A reactive of the run folder's state, read every 2 seconds while the run
# goes on and every 5 otherwise; pages redraw only when it differs.
run.poller <- function( run.dir ) {
    state <- reactiveVal( NULL )
    observe( {
        d <- run.dir()
        invalidateLater( if ( isTRUE( isolate( state() )$alive ) ) 2000 else 5000 )
        state( if ( !is.null( d ) && dir.exists( d ) ) run.state( d ) )
    } )
    state
}

# ---- Starting a run ----

# The arguments of get.autogating.param() for a run in `dir`, and the
# parameters that differ from what they give.
run.parameters <- function( ap, inputs, options ) {
    cytometer <- tolower( ap$cytometer )
    args <- list( data.dir = normalizePath( ap$data.dir ) )
    args <- c( args, inputs )
    defaults <- formals( get.autogating.param )
    # The training events are not used again, so few are read; the check of the
    # controls compares them with the training samples.
    if ( is.null( options$events.per.sample ) ) options$events.per.sample <- 1000L
    keep <- setdiff( names( defaults ), c( "cytometer", names( args ), names( options ), "model.filename", "population.gates.filename",
                                           "activation.gates.filename", "compensation.filename", "transformation.filename",
                                           "figure.dir", "statistics.dir" ) )
    for ( key in keep ) if ( !is.null( ap[[ key ]] ) && !isTRUE( all.equal( ap[[ key ]], eval( defaults[[ key ]] ) ) ) ) args[[ key ]] <- ap[[ key ]]
    args <- c( args, options )
    given <- do.call( get.autogating.param, c( list( cytometer ), args ) )
    settled <- c( names( defaults ), "cytometer", "transform", "transform.inv", "transform.params" )
    other <- Filter( function( key ) !identical( ap[[ key ]], given[[ key ]] ), setdiff( names( ap ), settled ) )
    list( cytometer = cytometer, args = args, other = ap[ other ] )
}

# The run as an R script that also works without the app.  `models`: the model
# files, relative to the run folder, named by batch where each batch has its own.
run.script <- function( dir, parameters, models = "run_inputs/model.agmodel" ) {
    code <- function( x ) paste( deparse( x, width.cutoff = 500L ), collapse = "\n" )
    args <- parameters$args
    lines <- sprintf( "    %s = %s", names( args ), vapply( args, code, character( 1 ) ) )
    other <- parameters$other
    c( sprintf( "# AutoGating run written by the AutoGating app on %s.", format( Sys.time(), "%Y-%m-%d %H:%M" ) ),
       "# Run it again with source() or, in a terminal, Rscript run_autogating.R.",
       "",
       "library( AutoGating )",
       "",
       sprintf( "setwd( %s )", code( dir ) ),
       "",
       "ap <- get.autogating.param(",
       paste0( c( sprintf( "    %s", code( parameters$cytometer ) ), lines ), c( rep( ",", length( lines ) ), " )" ) ),
       if ( length( other ) ) sprintf( "ap$%s <- %s", names( other ), vapply( other, code, character( 1 ) ) ),
       "",
       if ( is.null( names( models ) ) ) "# Every sample of the experiment, gated with the model." else
           "# Every sample of the experiment, gated with the model of its batch.",
       "fcs.setup <- setup.autogating( ap )",
       if ( is.null( names( models ) ) ) sprintf( "model     <- read.agmodel( %s, fcs.setup$fcs.panel )", code( models ) ) else
           sprintf( "model     <- lapply( %s, read.agmodel, panel = fcs.setup$fcs.panel )", code( models ) ),
       "gating    <- run.autogating( fcs.setup, model, ap )",
       "",
       "# Share of removed and viable events per sample.",
       "samples <- sample.qc( gating, ap, fcs.setup$fcs.panel )",
       "",
       sprintf( "saveRDS( list( gating = gating, sample.qc = samples ), \"%s\" )", run.result.file ),
       "message( \"Run finished.\" )" )
}

# Writes the inputs and the script to the run folder and starts the script in
# a process that outlives this one (cleanup = FALSE).
# On macOS the computer is kept from idle sleep while it runs.
# `model`: the model, or a list of one for each batch.
launch.run <- function( dir, model, fcs.setup, ap, options ) {
    inputs <- file.path( dir, "run_inputs" )
    dir.create( inputs, recursive = TRUE, showWarnings = FALSE )
    copy <- function( from, name ) {
        to <- file.path( inputs, name )
        if ( !isTRUE( normalizePath( from ) == normalizePath( to, mustWork = FALSE ) ) && !file.copy( from, to, overwrite = TRUE ) )
            stop( sprintf( "Could not write %s.", to ), call. = FALSE )
        file.path( "run_inputs", name )
    }
    files <- list( panel.filename = copy( ap$panel.filename, "panel.csv" ), experiment.filename = copy( ap$experiment.filename, "experiment.csv" ) )
    if ( !is.null( ap$compensation.filename ) ) files$compensation.filename <- copy( ap$compensation.filename, "compensation.csv" )
    write.transformation.csv( fcs.setup, file.path( inputs, "transformation.csv" ) )
    files$transformation.filename <- "run_inputs/transformation.csv"
    unlink( list.files( inputs, "\\.agmodel$", full.names = TRUE ) )
    if ( is.batch.models( model ) ) {
        models <- stats::setNames( sprintf( "run_inputs/model_batch_%d.agmodel", seq_along( model ) ), names( model ) )
        for ( b in names( model ) ) write.agmodel( model[[ b ]], file.path( dir, models[[ b ]] ), fcs.setup$fcs.panel )
    } else {
        models <- "run_inputs/model.agmodel"
        write.agmodel( model, file.path( dir, models ), fcs.setup$fcs.panel )
    }
    if ( length( fcs.setup$fcs.sample.control ) ) options$events.per.sample <- ap$events.per.sample
    script <- file.path( dir, run.script.file )
    writeLines( run.script( dir, run.parameters( ap, files, options ), models ), script )

    log <- file.path( dir, run.log.file )
    unlink( c( log, file.path( dir, run.result.file ) ) )
    proc <- callr::rscript_process$new( callr::rscript_process_options(
        script = script, stdout = log, stderr = "2>&1", extra = list( supervise = FALSE, cleanup = FALSE ) ) )
    started <- tryCatch( as.numeric( ps::ps_create_time( ps::ps_handle( proc$get_pid() ) ) ), error = function( e ) as.numeric( Sys.time() ) )
    utils::write.csv( data.frame( pid = proc$get_pid(), started = sprintf( "%.3f", started ) ), file.path( dir, run.process.file ),
                      row.names = FALSE, quote = FALSE )
    if ( Sys.info()[[ "sysname" ]] == "Darwin" && nzchar( Sys.which( "caffeinate" ) ) )
        system2( "caffeinate", c( "-i", "-w", proc$get_pid() ), wait = FALSE, stdout = FALSE, stderr = FALSE )
    proc
}

# Ends the run's process and its workers.
stop.run <- function( dir ) {
    h <- run.process( dir )
    if ( is.null( h ) ) return( FALSE )
    for ( p in c( tryCatch( ps::ps_children( h, recursive = TRUE ), error = function( e ) list() ), list( h ) ) )
        tryCatch( ps::ps_kill( p ), error = function( e ) NULL )
    cat( "Run stopped from the app.\n", file = file.path( dir, run.log.file ), append = TRUE )
    TRUE
}

run.page.ui <- function( id ) {
    ns <- NS( id )
    div( class = "ag-outer",
         div( class = "ag-sidebar",
              section.label( "Run folder" ),
              div( class = "dir-display", textOutput( ns( "target" ) ) ),
              conditionalPanel( "!output.existing", ns = ns,
                                textInput( ns( "name" ), "New run folder name", "", width = "100%" ),
                                path.field( ns, "base", "Made in", app.dir(), "dir" ) ),
              conditionalPanel( "output.existing", ns = ns,
                                actionButton( ns( "new" ), "Set up a new run instead", class = "btn-tool btn-sidebar-tool" ) ),
              path.field( ns, "open", "Open an existing run", "", "dir" ),
              selectInput( ns( "recent" ), "Recent runs", c( "(choose)" = "" ), width = "100%" ),
              section.label( "Options" ),
              checkboxInput( ns( "figures" ), "Draw every gate for every sample", FALSE ),
              checkboxInput( ns( "time_qc" ), "Remove events of disturbed flow (time QC)", FALSE ),
              checkboxInput( ns( "discovery" ), "Explore cells without a name (exploratory)", FALSE ),
              conditionalPanel( "input.discovery", ns = ns,
                                selectInput( ns( "discovery_condition" ), "Explore each group by itself", c( "(all samples together)" = "" ), width = "100%" ),
                                selectInput( ns( "discovery_start" ), "Populations to explore (empty: automatic)", NULL, multiple = TRUE, width = "100%" ) ),
              numericInput( ns( "workers" ), "Samples gated at the same time", 1L, min = 1, step = 1 ),
              section.label( "Run" ),
              actionButton( ns( "start" ), "Start the run", class = "btn-ag-save" ),
              actionButton( ns( "stop" ), "Stop the run", class = "btn-tool-danger btn-sidebar-tool" ),
              page.instructions(
                  "Every sample of the experiment is gated on all of its events with the gates as they stand when you press Start.",
                  "When the gates were calculated in each batch on the Train page, every sample is gated with the gates of its batch. The control files check the gates and are left out of the results.",
                  "Each new run gets its own folder. Its run_autogating.R makes the same run from R or a terminal, without the app.",
                  "Exploring looks for markers that divide the cells you did not gate further into two clear groups. It starts from the basic lineages without gated subsets and from the cells in no named population. It shows what is there; it does not name cell types.",
                  "Choose the column with your conditions, such as genotype, to see which groups of cells exist in which condition. The same cuts are then used in every sample.",
                  "The run goes on in its own R process: closing the app or the browser does not stop it. Open its folder again to follow it.",
                  "On a Mac the computer is kept from idle sleep during the run; closing the lid still puts it to sleep." ) ),
         div( class = "ag-main",
              page.card( "What Start will use",
                         div( id = ns( "inputs_panel" ), class = "ag-check-output", textOutput( ns( "inputs" ), container = pre ) ) ),
              page.card( textOutput( ns( "title" ), inline = TRUE ), dot = "dot-green",
                         div( class = "ag-subhead", "Log (last lines)" ),
                         div( class = "ag-check-output", textOutput( ns( "log" ), container = pre ) ) ) )
    )
}

run.page.server <- function( id, engine, run.dir, saved = NULL, kept = NULL ) {
    moduleServer( id, function( input, output, session ) {
        rv <- engine$rv
        path.server( input, session, "base", "dir" )
        path.server( input, session, "open", "dir" )
        new.name <- function() format( Sys.time(), "AutoGating_run_%Y%m%d_%H%M%S" )
        updateTextInput( session, "name", value = new.name() )
        state <- run.poller( run.dir )

        # The folder Start uses: the run opened, or a new one.
        target <- reactive( {
            if ( !is.null( run.dir() ) ) return( run.dir() )
            name <- trimws( input$name %||% "" )
            file.path( path.of( input$base ) %||% app.dir(), gsub( "[/\\\\:]", "_", if ( nzchar( name ) ) name else new.name() ) )
        } )
        output$target <- renderText( paste0( if ( is.null( run.dir() ) ) "New run (made at Start):\n" else "Run:\n", target() ) )
        output$existing <- reactive( !is.null( run.dir() ) )
        outputOptions( output, "existing", suspendWhenHidden = FALSE )

        show.recent <- function( selected = "" ) {
            runs <- recent.runs()
            updateSelectInput( session, "recent", choices = c( "(choose)" = "", stats::setNames( runs, basename( runs ) ) ), selected = selected )
        }
        show.recent()
        open.run <- function( d ) {
            if ( is.null( d ) || !dir.exists( d ) ) return()
            if ( !file.exists( file.path( d, run.script.file ) ) )
                return( engine$note( "Opening a run", sprintf( "%s is not a run folder: it has no %s.", d, run.script.file ), "warning" ) )
            run.dir( normalizePath( d ) )
        }
        opened <- debounce( reactive( path.of( input$open ) ), 600 )
        observeEvent( opened(), open.run( opened() ) )
        observeEvent( input$recent, if ( nzchar( input$recent ) ) open.run( input$recent ) )
        observeEvent( input$new, {
            run.dir( NULL )
            updateTextInput( session, "name", value = new.name() )
            updateTextInput( session, "open", value = "" )
            show.recent()
        } )
        if ( !is.null( saved$base ) && dir.exists( saved$base ) ) updateTextInput( session, "base", value = saved$base )
        if ( !is.null( saved$run.dir ) && dir.exists( saved$run.dir ) ) run.dir( saved$run.dir )
        observe( kept$run <- list( run.dir = run.dir(), base = path.of( input$base ) ) )
        observeEvent( rv$ap, {
            updateCheckboxInput( session, "figures", value = isTRUE( rv$ap$figure.samples ) )
            updateCheckboxInput( session, "time_qc", value = isTRUE( rv$ap$time.qc ) )
            updateNumericInput( session, "workers", value = rv$ap$worker.n %||% 1L )
            updateCheckboxInput( session, "discovery", value = isTRUE( rv$ap$discovery ) )
        } )
        # Columns of the experiment table and populations offered for exploring.
        observeEvent( list( input$discovery, rv$ap, rv$fcs.setup, rv$model ), {
            if ( !isTRUE( input$discovery ) ) return()
            file <- rv$ap$experiment.filename
            columns <- if ( length( file ) && file.exists( file ) )
                setdiff( names( utils::read.csv( file, nrows = 1L, check.names = FALSE ) ), c( "filename", "sample", "gate.calculation" ) )
            now <- intersect( c( input$discovery_condition[ nzchar( input$discovery_condition ) ], rv$ap$discovery.condition, columns[ tolower( columns ) == "group" ] ), columns )
            updateSelectInput( session, "discovery_condition", choices = c( "(all samples together)" = "", columns ), selected = c( now, "" )[ 1L ] )
            kinds <- if ( length( engine$defs() ) ) population.kinds( engine$defs() )
            updateSelectInput( session, "discovery_start", choices = if ( length( kinds$key ) ) stats::setNames( kinds$key, make.unique( as.character( kinds$label ) ) ) else character( 0 ),
                               selected = intersect( c( input$discovery_start, rv$ap$discovery.start ), kinds$key ) )
        } )

        # ---- What the run will use ----
        without.boundary <- reactive( setdiff( names( engine$by.name() ), names( rv$model$trained.boundaries ) ) )
        problems <- reactive( {
            if ( is.null( rv$fcs.setup ) ) return( "Load an experiment on the Data page." )
            missing <- Filter( function( key ) !isTRUE( file.exists( rv$ap[[ key ]] ) ), c( "panel.filename", "experiment.filename", "data.dir" ) )
            c( if ( !length( engine$defs() ) ) "There are no gates: make them on the Setup page.",
               if ( length( missing ) ) sprintf( "Not found: %s.", paste( vapply( missing, function( k ) rv$ap[[ k ]] %||% k, "" ), collapse = ", " ) ) )
        } )
        output$inputs <- renderText( {
            p <- problems()
            if ( length( p ) ) return( paste( c( "Before starting:", paste( "  -", p ) ), collapse = "\n" ) )
            flagged <- names( Filter( function( s ) has.value( s$flag ), rv$result$status ) )
            drawn <- sum( vapply( engine$defs(), function( g ) identical( g$algorithm, "imported" ), logical( 1 ) ) )
            paste( c( sprintf( "Folder of FCS files:  %s", rv$ap$data.dir ),
                      sprintf( "Samples:              %d%s", length( stained.samples( rv$fcs.setup ) ),
                               if ( length( rv$fcs.setup$fcs.sample.control ) ) sprintf( " and %d control(s)", length( rv$fcs.setup$fcs.sample.control ) ) else "" ),
                      if ( !is.null( rv$batch.models ) ) sprintf( "Gates of each batch:  %s", paste( names( rv$batch.models ), collapse = ", " ) ),
                      sprintf( "Gates:                %d%s", length( engine$defs() ), if ( drawn ) sprintf( " (%d applied as drawn)", drawn ) else "" ),
                      if ( length( flagged ) ) sprintf( "Flagged gates:        %s", paste( flagged, collapse = ", " ) ),
                      if ( length( without.boundary() ) ) sprintf( "Without a boundary:   %s", paste( without.boundary(), collapse = ", " ) ) ),
                   collapse = "\n" )
        } )
        observe( {
            shinyjs::toggleClass( "inputs_panel", "has-warnings", condition = length( problems() ) > 0L )
            shinyjs::toggleClass( "inputs_panel", "all-ok", condition = length( problems() ) == 0L )
            shinyjs::toggleState( "start", condition = !length( problems() ) && !isTRUE( state()$alive ) )
            shinyjs::toggleState( "stop", condition = isTRUE( state()$alive ) )
        } )

        # ---- Start, stop ----
        launch <- function() engine$run.step( "Starting the run", {
            d <- target()
            if ( !is.null( run.process( d ) ) ) stop( "A run is going on in this folder.", call. = FALSE )
            if ( is.null( run.dir() ) && length( list.files( d ) ) )
                stop( sprintf( "%s is not empty: rename the new run, or open it as an existing run.", d ), call. = FALSE )
            if ( !dir.exists( d ) && !dir.create( d, recursive = TRUE, showWarnings = FALSE ) )
                stop( sprintf( "Could not make the folder %s.", d ), call. = FALSE )
            d <- normalizePath( d )
            workers <- input$workers
            options <- list( figure.samples = isTRUE( input$figures ), time.qc = isTRUE( input$time_qc ),
                             worker.n = if ( isTRUE( workers >= 1 ) ) as.integer( workers ) else 1L, discovery = isTRUE( input$discovery ) )
            if ( options$discovery ) options <- c( options, list( discovery.condition = input$discovery_condition %||% "",
                                                                  discovery.start = input$discovery_start %||% character( 0 ) ) )
            proc <- launch.run( d, rv$batch.models %||% rv$model, rv$fcs.setup, rv$ap, options )
            run.dir( d )
            state( run.state( d ) )
            remember.run( d )
            show.recent( normalizePath( d ) )
            showNotification( sprintf( "Run started (process %d). It goes on if the app is closed.", proc$get_pid() ), type = "message" )
        } )
        observeEvent( input$start, {
            if ( is.null( run.dir() ) || !file.exists( file.path( run.dir(), run.result.file ) ) ) return( launch() )
            showModal( modalDialog( title = "Run again in this folder?", "The results of the run in this folder will be replaced.",
                footer = tagList( modalButton( "Cancel" ), actionButton( session$ns( "confirm_start" ), "Run again", class = "btn-danger" ) ) ) )
        } )
        observeEvent( input$confirm_start, { removeModal(); launch() } )
        observeEvent( input$stop, {
            if ( is.null( run.dir() ) || !stop.run( run.dir() ) ) return( showNotification( "No run is going on in this folder.", type = "message" ) )
            state( run.state( run.dir() ) )
            showNotification( "Run stopped.", type = "warning" )
        } )

        # ---- Progress ----
        output$title <- renderText( {
            st <- state()
            if ( is.null( st ) ) return( "Progress" )
            sprintf( "Progress: %s%s", st$overall, if ( st$alive && st$samples ) sprintf( ", sample %d of %d", st$samples, st$sample.n ) else "" )
        } )
        output$log <- renderText( if ( length( state()$log ) ) paste( state()$log, collapse = "\n" ) else "No log yet." )
        observeEvent( state()$overall, if ( identical( state()$overall, "failed" ) )
            engine$note( "Run", "The run ended with an error: see the log on the Run page.", "error" ) )
    } )
}
