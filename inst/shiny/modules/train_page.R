# train_page.R
#
# Train page: the training samples and events the gates are calculated on,
# recalculation of every gate, the strictness of the tail thresholds, the correction of the
# cells near a lineage threshold, the test of how far each gate depends on the
# donors, the gates of each batch, the check with the control files, the marker
# combinations to count, and a figure of every gate.

strictness.choices <- c( "0.01% (default, strictest)" = 1e-4, "0.1%" = 1e-3, "1%" = 1e-2, "5% (loosest)" = 5e-2 )

train.page.ui <- function( id ) {
    ns <- NS( id )
    div( class = "ag-outer",
         div( class = "ag-sidebar",
              section.label( "Training events" ),
              numericInput( ns( "events" ), "Events per training sample", 50000L, min = 1000, step = 1000 ),
              actionButton( ns( "resample" ), "Take these events", class = "btn-tool btn-sidebar-tool" ),
              section.label( "Gates" ),
              actionButton( ns( "calculate" ), "Calculate every gate", class = "btn-ag-save" ),
              actionButton( ns( "draw" ), "Draw every gate", class = "btn-tool btn-sidebar-tool" ),
              section.label( "Tail strictness" ),
              selectInput( ns( "strictness" ), "Negative cells allowed above a threshold", strictness.choices ),
              actionButton( ns( "set_strictness" ), "Apply to the model", class = "btn-tool btn-sidebar-tool" ),
              section.label( "Boundary correction" ),
              checkboxInput( ns( "correct" ), "Correct cells near the CD19 and CD3 thresholds", FALSE ),
              section.label( "Donors" ),
              numericInput( ns( "splits" ), "Splits of the donors into halves", 10L, min = 1, max = 50, step = 1 ),
              actionButton( ns( "stability" ), "Test the gates between donors", class = "btn-tool btn-sidebar-tool" ),
              page.instructions(
                  "Gates are calculated on the pooled events of the training samples as soon as they are made or changed. Calculate every gate replaces all stored boundaries, for example those of a loaded model.",
                  "Tail strictness is the fraction of the negative population that tail, blend and sloped thresholds leave above them. A larger one keeps more dim cells. Applying it calculates every gate again. Gates with a tail fraction of their own keep it, marked \"own\" in the list; change it on the Hierarchy page.",
                  "Boundary correction takes B cells with dim CD19 out of the dendritic cells. Each cell near the threshold is compared with clear B cells and clear dendritic cells on the other lineage markers, and moved if it looks like a B cell. Doublets stay, and the threshold does not change. T cells with dim CD3 are taken out of the ILC in the same way. The Notes and the gate list say how many cells moved.",
                  "Gates applied as drawn, and thresholds set by hand, stay where they are.",
                  "The donor test trains each gate on halves of the donors and compares the cells they select. An overlap of 1 is the same cells; gates below 0.5 in any split are flagged unstable, and gates below a flagged one are flagged too." ) ),
         div( class = "ag-main",
              page.card( "Training samples", table.frame( ns( "samples" ), "ag-resizable-short" ),
                         hint( "Mark the training samples on the Data page." ) ),
              page.card( textOutput( ns( "title" ), inline = TRUE ), dot = "dot-green", table.frame( ns( "gates" ) ) ),
              conditionalPanel( "output.tested", ns = ns,
                                page.card( "Dependence on the donors", dot = "dot-amber", table.frame( ns( "stability_table" ) ) ) ),
              batch.card.ui( ns( "batches" ) ),
              control.card.ui( ns( "controls" ) ),
              combination.card.ui( ns( "combinations" ) ),
              page.card( "Figures", dot = "dot-violet", uiOutput( ns( "gallery" ) ) ) )
    )
}

train.page.server <- function( id, engine ) {
    moduleServer( id, function( input, output, session ) {
        rv <- engine$rv
        batch.card.server( "batches", engine )
        control.card.server( "controls", engine )
        combination.card.server( "combinations", engine )
        folder <- tempfile( "training_figures_" )
        dir.create( folder )
        resource <- paste0( "ag-training-", gsub( "[^A-Za-z0-9]", "", session$token ) )
        addResourcePath( resource, folder )
        session$onSessionEnded( function() {
            removeResourcePath( resource )
            unlink( folder, recursive = TRUE )
        } )
        figures <- reactiveVal( NULL )

        observeEvent( rv$ap, updateNumericInput( session, "events", value = rv$ap$events.per.sample ) )
        observeEvent( rv$model, figures( NULL ), ignoreNULL = FALSE )
        output$samples <- DT::renderDT( {
            validate( need( !is.null( rv$ts ), "Load an experiment on the Data page." ) )
            ts <- rv$ts
            fs <- rv$fcs.setup
            used <- vapply( ts$samples, function( s ) as.numeric( ts$per.sample[[ s ]]$n_events_used %||% NA ), numeric( 1 ) )
            plain.table( data.frame( sample = ts$samples, donor = unname( fs$fcs.sample.donor[ ts$samples ] ),
                                     `events in the file` = unname( fs$fcs.sample.event.n[ ts$samples ] ), `events used` = unname( used ),
                                     check.names = FALSE, stringsAsFactors = FALSE ) )
        } )
        gate.list.server( input, output, session, "gates", engine )
        output$title <- renderText( {
            st <- rv$result$status
            flagged <- sum( vapply( st, function( s ) has.value( s$flag ), logical( 1 ) ) )
            sprintf( "Gates: %d calculated or applied, %d flagged", length( rv$model$trained.boundaries ), flagged )
        } )

        observeEvent( input$resample, engine$run.step( "Training events", {
            engine$need.experiment()
            if ( !isTRUE( input$events >= 1 ) ) stop( "Give the number of events per training sample.", call. = FALSE )
            read <- rv$fcs.setup$ap$events.per.sample %||% input$events
            if ( input$events > read && any( rv$fcs.setup$fcs.sample.event.n[ rv$ts$samples ] > read, na.rm = TRUE ) )
                stop( sprintf( "Only %d events per sample were read. Give the larger number on the Data page and load the experiment again.", read ), call. = FALSE )
            ap <- rv$ap
            ap$events.per.sample <- as.integer( input$events )
            rv$ap <- ap
            engine$sample.training()
            model <- rv$model
            model$trained.boundaries <- list()
            engine$set.model( model )
        } ) )
        observeEvent( input$calculate, engine$run.step( "Training", {
            engine$need.experiment()
            model <- rv$model
            model$trained.boundaries <- list()
            engine$recompute( model )
            showNotification( sprintf( "%d gate(s) calculated.", length( rv$model$trained.boundaries ) ), type = "message" )
        } ) )

        # ---- Strictness ----
        # A value set in R that is not among the choices is added to them.
        observe( {
            f <- rv$model$application$tail.fraction %||% ag.defaults$tail.fraction
            choices <- strictness.choices
            if ( !( f %in% choices ) ) choices <- sort( c( choices, stats::setNames( f, percent.text( f ) ) ) )
            updateSelectInput( session, "strictness", choices = choices, selected = as.character( f ) )
        } )
        observeEvent( input$set_strictness, engine$run.step( "Tail strictness", {
            engine$need.experiment()
            engine$change.strictness( as.numeric( input$strictness ) )
        } ) )

        # ---- Boundary correction ----
        observe( updateCheckboxInput( session, "correct", value = isTRUE( rv$model$application$boundary.correction ) ) )
        observeEvent( input$correct, if ( !is.null( rv$model ) && !is.null( rv$ts ) && input$correct != isTRUE( rv$model$application$boundary.correction ) )
            engine$run.step( "Boundary correction", engine$change.correction( input$correct ) ), ignoreInit = TRUE )

        # ---- Donors ----
        observeEvent( input$stability, engine$run.step( "Donor test", {
            engine$need.experiment()
            if ( length( unique( rv$ts$donor ) ) < 2L )
                stop( "The training samples come from one donor. Mark samples of more donors for training on the Data page.", call. = FALSE )
            if ( !length( engine$defs() ) ) stop( "There are no gates yet.", call. = FALSE )
            model <- withProgress( message = "Training on halves of the donors", value = 0.4,
                flag.dependents( record.stability( rv$model, rv$ts, names( engine$by.name() ), as.integer( input$splits ) ) ) )
            rv$model <- model
            rv$result <- engine$with.flags( rv$result, model )
        } ) )
        tested <- reactive( rv$model$training.summary$stability )
        output$tested <- reactive( length( tested() ) > 0L )
        outputOptions( output, "tested", suspendWhenHidden = FALSE )
        output$stability_table <- DT::renderDT( {
            req( length( tested() ) > 0L )
            cell <- function( key ) vapply( tested(), function( s ) as.character( s[[ key ]] %||% NA ), character( 1 ) )
            number <- function( key ) round( suppressWarnings( as.numeric( cell( key ) ) ), 2 )
            flag <- cell( "flag" )
            plain.table( data.frame( gates = htmltools::htmlEscape( vapply( tested(), function( s ) paste( unlist( s$gates ), collapse = ", " ), "" ) ),
                                     channel = cell( "channel" ), algorithm = cell( "algorithm" ),
                                     overlap = number( "overlap" ), `lowest overlap` = number( "overlap.worst" ),
                                     flag = chip( ifelse( is.na( flag ), "", flag ), "check" ), check.names = FALSE, stringsAsFactors = FALSE ), escape = FALSE )
        } )

        # ---- Figures ----
        observeEvent( input$draw, engine$run.step( "Training figures", {
            engine$need.experiment()
            unlink( list.files( folder, full.names = TRUE ), recursive = TRUE )
            files <- withProgress( message = "Drawing the gates", value = 0.4,
                write.gate.figures( engine$defs(), rv$result, rv$ts$data, rv$fcs.setup, rv$ap, folder ) )
            figures( basename( files ) )
        } ) )
        output$gallery <- renderUI( {
            f <- figures()
            if ( is.null( f ) ) return( hint( "Draw every gate shows them here together." ) )
            stamp <- as.integer( Sys.time() )
            div( class = "ag-gallery", lapply( f, function( x ) {
                src <- sprintf( "%s/%s?%d", resource, utils::URLencode( x, reserved = TRUE ), stamp )
                tags$figure( tags$a( href = src, target = "_blank", tags$img( src = src, alt = x, loading = "lazy" ) ) )
            } ) )
        } )
    } )
}
