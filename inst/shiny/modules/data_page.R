# data_page.R
#
# Data page: the experiment.  Choosing the folder of FCS files fills in one
# row per file (sample, training or not, donor, batch, group, control) and one row per
# channel (dye, antigen, type); both tables can be corrected here or opened
# from CSV files, and are saved as the experiment and panel CSV files that
# setup.autogating() reads.

experiment.columns <- c( "filename", "sample", "gate.calculation", "donor", "batch", "Group", "control" )

# FCS files of a folder and its subfolders as an experiment table.
experiment.from.folder <- function( dir ) {
    files <- sort( list.files( dir, pattern = "\\.fcs$", ignore.case = TRUE, recursive = TRUE ) )
    if ( length( files ) == 0L ) stop( sprintf( "No FCS files in %s or its subfolders.", dir ), call. = FALSE )
    data.frame( filename = files, sample = make.unique( sub( "\\.fcs$", "", basename( files ), ignore.case = TRUE ), sep = "_" ),
                gate.calculation = TRUE, donor = "", batch = "", Group = "", control = "", stringsAsFactors = FALSE )
}

# Experiment CSV with the columns the page edits.
read.experiment.table <- function( file ) {
    tbl <- utils::read.csv( file, stringsAsFactors = FALSE, check.names = FALSE )
    if ( !all( c( "filename", "sample" ) %in% names( tbl ) ) )
        stop( "The experiment CSV needs the columns filename and sample.", call. = FALSE )
    tbl$gate.calculation <- if ( is.null( tbl$gate.calculation ) ) TRUE else as.logical( tbl$gate.calculation ) %in% TRUE
    for ( col in setdiff( experiment.columns, names( tbl ) ) ) tbl[[ col ]] <- rep( "", nrow( tbl ) )
    for ( col in c( "sample", "donor", "batch", "Group", "control" ) ) {
        tbl[[ col ]] <- as.character( tbl[[ col ]] )
        tbl[[ col ]][ is.na( tbl[[ col ]] ) ] <- ""
    }
    tbl[ , c( experiment.columns, setdiff( names( tbl ), experiment.columns ) ), drop = FALSE ]
}

# The table to save: optional columns nobody filled in are left out.
experiment.to.save <- function( tbl ) {
    empty <- vapply( c( "donor", "batch", "Group", "control" ), function( col ) !any( nzchar( tbl[[ col ]] ) ), logical( 1 ) )
    tbl[ , setdiff( names( tbl ), names( empty )[ empty ] ), drop = FALSE ]
}

read.panel.table <- function( file ) {
    tbl <- utils::read.csv( file, stringsAsFactors = FALSE )
    if ( !all( c( "dye", "antigen", "type" ) %in% names( tbl ) ) )
        stop( "The panel CSV needs the columns dye, antigen and type.", call. = FALSE )
    tbl
}

panel.from.fcs <- function( file ) {
    out <- tempfile()
    on.exit( unlink( paste0( out, ".csv" ) ) )
    suppressMessages( create.panel.file( file, out ) )
}

# What has to be put right before the experiment can be loaded.
experiment.problems <- function( experiment, panel ) {
    out <- character( 0 )
    if ( is.null( experiment ) || !nrow( experiment ) ) out <- c( out, "No samples: choose the folder of FCS files." ) else {
        if ( anyDuplicated( experiment$sample ) )
            out <- c( out, sprintf( "Two files have the sample name '%s'.", experiment$sample[ anyDuplicated( experiment$sample ) ] ) )
        if ( any( !nzchar( trimws( experiment$sample ) ) ) ) out <- c( out, "A sample has no name." )
        if ( length( experiment$control ) && all( nzchar( experiment$control ) ) ) out <- c( out, "Every sample is a control." )
        if ( !any( experiment$gate.calculation & !nzchar( experiment$control %||% "" ) ) ) out <- c( out, "No sample is marked for training: every sample will be used." )
    }
    if ( is.null( panel ) || !nrow( panel ) ) out <- c( out, "No panel: choose the folder of FCS files or a panel CSV." ) else {
        if ( anyDuplicated( panel$antigen ) )
            out <- c( out, sprintf( "Two channels have the antigen '%s'.", panel$antigen[ anyDuplicated( panel$antigen ) ] ) )
        if ( !all( panel$type %in% c( "scatter", "time", "lineage", "activation" ) ) )
            out <- c( out, "Every channel needs the type scatter, time, lineage or activation." )
    }
    out
}

data.page.ui <- function( id, saved = NULL ) {
    ns <- NS( id )
    ap <- app.start()$ap %||% app.start()$fcs.setup$ap
    value <- function( field, key, default = "" ) as.character( ap[[ key ]] %||% saved[[ field ]] %||% default )
    div( class = "ag-outer",
         div( class = "ag-sidebar",
              section.label( "Samples" ),
              path.field( ns, "data_dir", "Folder of FCS files", value( "data_dir", "data.dir" ), "dir" ),
              section.label( "Tables" ),
              path.field( ns, "experiment_file", "Experiment CSV", value( "experiment_file", "experiment.filename",
                                                                        file.path( app.dir(), "fcs_experiment.csv" ) ), types = "csv" ),
              path.field( ns, "panel_file", "Panel CSV", value( "panel_file", "panel.filename",
                                                              file.path( app.dir(), "fcs_panel.csv" ) ), types = "csv" ),
              tags$details( class = "ag-advanced",
                            tags$summary( "Compensation, transforms" ),
                            path.field( ns, "compensation_file", "Compensation CSV (optional)",
                                        value( "compensation_file", "compensation.filename" ), types = "csv" ),
                            path.field( ns, "transformation_file", "Transformation CSV (optional)",
                                        value( "transformation_file", "transformation.filename" ), types = "csv" ) ),
              section.label( "Training events" ),
              numericInput( ns( "events_per_sample" ), "Events per training sample",
                            ap$events.per.sample %||% saved$events_per_sample %||% 50000L, min = 1000, step = 1000 ),
              checkboxInput( ns( "time_qc" ), "Remove events of disturbed flow (time QC)", isTRUE( ap$time.qc %||% saved$time_qc ) ),
              actionButton( ns( "load" ), "Load the experiment", class = "btn-ag-save" ),
              page.instructions(
                  "Choose the folder of FCS files: its files and channels fill the two tables. Existing CSV files at the paths above are opened instead.",
                  "Samples marked for training are pooled to calculate the gates; every sample is gated on the Run page.",
                  "Give donors when a donor has more than one sample or to test how far the gates depend on the donors (Train page). The group is used on the Results page.",
                  "Control for marks a control file: a sample stained without one antibody (FMO), or not stimulated. Give the markers it is negative for, separated by \";\", such as CD39 or IFNg;IL-2. Controls take no part in the training or the results; they check the gates on the Train page.",
                  "Load the experiment saves changed tables to the two CSV files and reads the training samples. The scale of each channel is fitted to its events, unless a transformation CSV is given." ) ),
         div( class = "ag-main",
              page.card( "Samples",
                         div( class = "tbl-toolbar",
                              actionButton( ns( "all_samples" ), "Select all shown", class = "btn-tool" ),
                              actionButton( ns( "no_samples" ), "Select none", class = "btn-tool" ),
                              actionButton( ns( "drop_samples" ), "Leave out selected", class = "btn-tool-danger" ) ),
                         table.frame( ns( "samples" ) ),
                         conditionalPanel( "output.samples_selected", ns = ns,
                             div( class = "row-editor",
                                  div( class = "editor-grid",
                                       selectInput( ns( "set_training" ), "Training", c( "(keep)" = "", "yes", "no" ), width = "100%" ),
                                       textInput( ns( "set_donor" ), "Donor", placeholder = "(keep)", width = "100%" ),
                                       textInput( ns( "set_batch" ), "Batch", placeholder = "(keep)", width = "100%" ),
                                       textInput( ns( "set_group" ), "Group", placeholder = "(keep)", width = "100%" ),
                                       textInput( ns( "set_control" ), "Control for", placeholder = "(keep), e.g. CD39", width = "100%" ) ),
                                  div( class = "editor-apply-row",
                                       actionButton( ns( "apply_samples" ), "Apply to selected rows", class = "btn-ag-primary btn-inline" ),
                                       hint( "Double-click a cell to change one value." ) ) ) ) ),
              page.card( "Panel", dot = "dot-violet",
                         div( class = "tbl-toolbar",
                              actionButton( ns( "all_panel" ), "Select all shown", class = "btn-tool" ),
                              actionButton( ns( "no_panel" ), "Select none", class = "btn-tool" ),
                              actionButton( ns( "type_lineage" ), "Set to lineage", class = "btn-tool" ),
                              actionButton( ns( "type_activation" ), "Set to activation", class = "btn-tool" ),
                              actionButton( ns( "drop_panel" ), "Leave out selected", class = "btn-tool-danger" ) ),
                         table.frame( ns( "panel" ) ),
                         hint( "Double-click an antigen to correct it. Antigen names decide which populations the panel can gate." ) ),
              time.qc.review.ui( ns( "review" ) ),
              page.card( "Check", dot = "dot-green",
                         div( id = ns( "check_panel" ), class = "ag-check-output", textOutput( ns( "check" ), container = pre ) ) ) )
    )
}

data.page.server <- function( id, engine, cytometer, saved = NULL, kept = NULL ) {
    moduleServer( id, function( input, output, session ) {
        rv <- engine$rv
        tables <- reactiveValues( experiment = NULL, panel = NULL, changed.experiment = FALSE, changed.panel = FALSE )
        time.qc.review.server( "review", engine )
        path.server( input, session, "data_dir", "dir" )
        for ( f in c( "experiment_file", "panel_file", "compensation_file", "transformation_file" ) )
            path.server( input, session, f, "file", "csv" )

        typed <- lapply( stats::setNames( nm = c( "data_dir", "experiment_file", "panel_file" ) ), function( f )
            debounce( reactive( path.of( input[[ f ]] ) ), 600 ) )
        is.file <- function( f ) !is.null( f ) && file.exists( f ) && !dir.exists( f )

        observeEvent( typed$experiment_file(), if ( is.file( typed$experiment_file() ) ) engine$run.step( "Experiment CSV", {
            tables$experiment <- read.experiment.table( typed$experiment_file() )
            tables$changed.experiment <- FALSE
        } ) )
        observeEvent( typed$panel_file(), if ( is.file( typed$panel_file() ) ) engine$run.step( "Panel CSV", {
            tables$panel <- read.panel.table( typed$panel_file() )
            tables$changed.panel <- FALSE
        } ) )

        # The folder fills the tables unless they, or the CSV files, belong to it.
        observeEvent( typed$data_dir(), {
            d <- typed$data_dir()
            if ( !dir.exists( d ) ) return()
            engine$run.step( "Folder of FCS files", {
                in.folder <- function( tbl ) !is.null( tbl ) && any( file.exists( file.path( d, tbl$filename ) ) )
                file <- path.of( input$experiment_file )
                own <- if ( in.folder( tables$experiment ) ) tables$experiment else if ( is.file( file ) ) read.experiment.table( file )
                if ( !in.folder( own ) ) {
                    tables$experiment <- own <- experiment.from.folder( d )
                    tables$changed.experiment <- TRUE
                }
                found <- panel.from.fcs( file.path( d, own$filename[ file.exists( file.path( d, own$filename ) ) ][ 1L ] ) )
                file <- path.of( input$panel_file )
                panel <- tables$panel %||% if ( is.file( file ) ) read.panel.table( file )
                if ( is.null( panel ) || !all( panel$dye %in% found$dye ) ) {
                    tables$panel <- found
                    tables$changed.panel <- TRUE
                }
            } )
        } )

        show.table <- function( name ) {
            output[[ name ]] <- DT::renderDT( {
                tbl <- if ( name == "samples" ) tables$experiment else tables$panel
                validate( need( !is.null( tbl ), "Choose the folder of FCS files." ) )
                if ( name == "samples" ) tbl$gate.calculation <- ifelse( tbl$gate.calculation, "yes", "no" )
                fixed <- if ( name == "samples" ) c( "filename", "gate.calculation" ) else c( "dye", "type" )
                names( tbl )[ names( tbl ) == "gate.calculation" ] <- "training"
                fixed <- which( names( tbl ) %in% c( fixed, "training" ) ) - 1L
                DT::datatable( tbl, rownames = FALSE, class = "stripe hover compact",
                               selection = list( mode = "multiple", target = "row" ),
                               editable = list( target = "cell", disable = list( columns = fixed ) ),
                               options = list( dom = "ft", paging = FALSE, ordering = FALSE ) )
            }, server = FALSE )
        }
        show.table( "samples" )
        show.table( "panel" )
        for ( name in c( "samples", "panel" ) ) local( {
            table.id <- name
            proxy <- DT::dataTableProxy( table.id )
            observeEvent( input[[ paste0( "all_", table.id ) ]], DT::selectRows( proxy, input[[ paste0( table.id, "_rows_all" ) ]] ) )
            observeEvent( input[[ paste0( "no_", table.id ) ]], DT::selectRows( proxy, NULL ) )
        } )
        output$samples_selected <- reactive( length( input$samples_rows_selected ) > 0L )
        outputOptions( output, "samples_selected", suspendWhenHidden = FALSE )

        observeEvent( input$samples_cell_edit, {
            e <- input$samples_cell_edit
            col <- names( tables$experiment )[ e$col + 1L ]
            tables$experiment[ e$row, col ] <- trimws( e$value )
            if ( col == "control" && nzchar( trimws( e$value ) ) ) tables$experiment$gate.calculation[ e$row ] <- FALSE
            tables$changed.experiment <- TRUE
        } )
        observeEvent( input$panel_cell_edit, {
            e <- input$panel_cell_edit
            if ( !nzchar( trimws( e$value ) ) ) return()
            tables$panel[ e$row, names( tables$panel )[ e$col + 1L ] ] <- trimws( e$value )
            tables$changed.panel <- TRUE
        } )
        observeEvent( input$apply_samples, {
            i <- input$samples_rows_selected
            tbl <- tables$experiment
            if ( nzchar( input$set_training ) ) tbl$gate.calculation[ i ] <- input$set_training == "yes"
            for ( col in c( donor = "set_donor", batch = "set_batch", Group = "set_group", control = "set_control" ) ) {
                v <- trimws( input[[ col ]] )
                if ( nzchar( v ) ) tbl[ i, c( set_donor = "donor", set_batch = "batch", set_group = "Group", set_control = "control" )[[ col ]] ] <- v
                updateTextInput( session, col, value = "" )
            }
            tbl$gate.calculation[ nzchar( tbl$control ) ] <- FALSE
            updateSelectInput( session, "set_training", selected = "" )
            tables$experiment <- tbl
            tables$changed.experiment <- TRUE
        } )
        observeEvent( input$drop_samples, {
            i <- input$samples_rows_selected
            if ( !length( i ) ) return()
            tables$experiment <- tables$experiment[ -i, , drop = FALSE ]
            tables$changed.experiment <- TRUE
        } )
        observeEvent( input$drop_panel, {
            i <- input$panel_rows_selected
            if ( !length( i ) ) return()
            tables$panel <- tables$panel[ -i, , drop = FALSE ]
            tables$changed.panel <- TRUE
        } )
        for ( type in c( "lineage", "activation" ) ) local( {
            to <- type
            observeEvent( input[[ paste0( "type_", to ) ]], {
                i <- input$panel_rows_selected
                i <- i[ !( tables$panel$type[ i ] %in% c( "scatter", "time" ) ) ]
                if ( !length( i ) ) return()
                tables$panel$type[ i ] <- to
                tables$changed.panel <- TRUE
            } )
        } )

        # ---- Loading ----
        load.experiment <- function() engine$run.step( "Loading the experiment", {
            optional <- function( x, what ) if ( !is.null( path.of( x ) ) ) existing.path( x, what )
            dir <- existing.path( input$data_dir, "Folder of FCS files" )
            experiment.file <- output.path( input$experiment_file, "Experiment CSV" )
            panel.file <- output.path( input$panel_file, "Panel CSV" )
            if ( tables$changed.experiment ) utils::write.csv( experiment.to.save( tables$experiment ), experiment.file, row.names = FALSE )
            if ( tables$changed.panel ) utils::write.csv( tables$panel, panel.file, row.names = FALSE )
            tables$changed.experiment <- tables$changed.panel <- FALSE
            events <- input$events_per_sample
            if ( !isTRUE( events >= 1 ) ) stop( "Give the number of events per training sample.", call. = FALSE )
            ap <- get.autogating.param( cytometer(), data.dir = dir, panel.filename = panel.file, experiment.filename = experiment.file,
                                        compensation.filename = optional( input$compensation_file, "Compensation CSV" ),
                                        transformation.filename = optional( input$transformation_file, "Transformation CSV" ),
                                        events.per.sample = events, time.qc = isTRUE( input$time_qc ),
                                        time.qc.second.cut = approved.cuts( rv$second.cuts, dir ),
                                        stacked.separator = rv$separator )
            fcs.setup <- withProgress( message = "Reading the training samples", value = 0.5, setup.autogating( ap ) )
            engine$install.data( starting.scales( fcs.setup ), ap )
            showNotification( "Experiment loaded.", type = "message" )
        } )

        observeEvent( input$load, {
            p <- experiment.problems( tables$experiment, tables$panel )
            p <- p[ !startsWith( p, "No sample is marked" ) ]
            if ( length( p ) ) return( engine$note( "Loading the experiment", p, "error" ) )
            files <- c( if ( tables$changed.experiment ) path.of( input$experiment_file ), if ( tables$changed.panel ) path.of( input$panel_file ) )
            files <- files[ file.exists( as.character( files ) ) ]
            if ( !length( files ) ) return( load.experiment() )
            showModal( modalDialog( title = "Save the changed tables?",
                p( "These files will be overwritten:" ), tags$ul( lapply( files, tags$li ) ),
                footer = tagList( modalButton( "Cancel" ), actionButton( session$ns( "confirm_load" ), "Save and load", class = "btn-ag-primary btn-inline" ) ) ) )
        } )
        observeEvent( input$confirm_load, { removeModal(); load.experiment() } )

        output$check <- renderText( {
            p <- experiment.problems( tables$experiment, tables$panel )
            fs <- rv$fcs.setup
            lines <- if ( is.null( fs ) ) "No experiment loaded yet." else c(
                sprintf( "Samples:          %d (%d for training)", fs$fcs.sample.n, length( rv$ts$samples ) ),
                if ( length( fs$fcs.sample.control ) ) sprintf( "Controls:         %s", paste( sprintf( "%s (%s)", names( fs$fcs.sample.control ),
                    vapply( fs$fcs.sample.control, paste, "", collapse = ", " ) ), collapse = "; " ) ),
                sprintf( "Donors:           %d in the training samples", length( unique( rv$ts$donor ) ) ),
                sprintf( "Training events:  %s", format( length( rv$ts$rows ), big.mark = "," ) ),
                sprintf( "Channels:         %d", ncol( fs$fcs.expr.data ) ),
                sprintf( "Populations of the cell type database this panel can gate: %s", paste( vapply( names( species.choices ), function( s )
                    sprintf( "%d %s", nrow( gateable.populations( engine$channel.map(), fs$fcs.panel, species = s, tissue = rv$tissue ) ), s ), "" ), collapse = ", " ) ),
                if ( tables$changed.experiment || tables$changed.panel ) "The tables were changed: load the experiment again to use them." )
            paste( c( lines, if ( length( p ) ) c( "", "To check:", paste( "  -", p ) ) ), collapse = "\n" )
        } )
        observe( {
            state <- if ( length( experiment.problems( tables$experiment, tables$panel ) ) ) "has-warnings" else if ( !is.null( rv$fcs.setup ) ) "all-ok"
            for ( k in c( "has-warnings", "all-ok" ) ) shinyjs::toggleClass( "check_panel", k, condition = identical( k, state ) )
        } )

        observe( kept$data <- stats::setNames( lapply( data.fields, function( f ) input[[ f ]] ), data.fields ) )
    } )
}

# The scales an experiment starts on: those of its transformation CSV, else
# logicle widths fitted to the viable cells of the training events.
starting.scales <- function( fcs.setup ) {
    if ( has.value( fcs.setup$ap$transformation.filename ) ) fcs.setup else auto.transform( fcs.setup )
}

data.fields <- c( "data_dir", "experiment_file", "panel_file", "compensation_file", "transformation_file", "events_per_sample", "time_qc" )
