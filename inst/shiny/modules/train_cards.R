# train_cards.R
#
# Three cards of the Train page: the gates of each batch, the check of the gates
# with the control files, and the combinations of markers a run counts.

# ---- Batches ----

batch.card.ui <- function( id ) {
    ns <- NS( id )
    page.card( "Batches", dot = "dot-green",
               hint( "Calculates every gate once in each batch, on the training samples of that batch pooled, so staining that drifted between batches does not shift the gates. Every batch should hold samples of every group: otherwise the difference between the groups is taken for a batch effect." ),
               div( class = "tbl-toolbar",
                    actionButton( ns( "calculate" ), "Calculate the gates in each batch", class = "btn-tool" ),
                    conditionalPanel( "output.by_batch", ns = ns, style = "display: inline-block",
                                      actionButton( ns( "drop" ), "Use one set of gates for all batches", class = "btn-tool" ) ) ),
               conditionalPanel( "output.by_batch", ns = ns,
                                 table.frame( ns( "thresholds" ) ),
                                 hint( "Thresholds on the display scale, those that moved most first. Select a gate to see it in each batch. The gates stay with the model they were calculated from: changing a gate removes them." ),
                                 plotOutput( ns( "figure" ), height = "auto" ),
                                 conditionalPanel( "output.chosen", ns = ns,
                                                   div( class = "ag-form-row",
                                                        selectInput( ns( "batch" ), "Batch", NULL, width = "200px" ),
                                                        actionButton( ns( "keep" ), "Use the gate of all batches here", class = "btn-tool" ),
                                                        actionButton( ns( "own" ), "Use the batch's own gate", class = "btn-tool" ) ),
                                                   textOutput( ns( "kept" ) ) ) ) )
}

batch.card.server <- function( id, engine ) moduleServer( id, function( input, output, session ) {
    rv <- engine$rv
    keep <- reactiveVal( list() )
    settings <- function() {
        ap <- rv$ap
        ap$figure.training <- FALSE
        ap$stability.splits <- 0L
        ap
    }
    train <- function( kept, batches = NULL ) {
        models <- withProgress( message = "Calculating the gates of each batch", value = 0.4,
                                define.gates.by.batch( rv$fcs.setup, settings(), rv$model, batches, kept ) )
        if ( is.null( batches ) ) rv$batch.models <- models else {
            all <- rv$batch.models
            all[ batches ] <- models
            rv$batch.models <- all
        }
        keep( kept )
    }
    observeEvent( input$calculate, engine$run.step( "Batches", {
        engine$need.experiment()
        if ( !length( engine$defs() ) ) stop( "There are no gates yet.", call. = FALSE )
        train( list() )
        message( sprintf( "Gates calculated in %d batches. The Run page uses them.", length( rv$batch.models ) ) )
    } ) )
    observeEvent( input$drop, rv$batch.models <- NULL )
    output$by_batch <- reactive( !is.null( rv$batch.models ) )
    table <- reactive( { req( rv$batch.models ); compare.batch.gates( rv$batch.models ) } )
    output$thresholds <- DT::renderDT( {
        x <- table()
        number <- vapply( x, is.numeric, logical( 1 ) )
        x[ number ] <- lapply( x[ number ], round, 3 )
        names( x )[ names( x ) == "range" ] <- "largest difference"
        plain.table( x[ names( x ) != "axis" ], selection = "single", options = list( dom = "ft", scrollX = TRUE ) )
    } )
    gate <- reactiveVal( NULL )
    observeEvent( input$thresholds_rows_selected, {
        name <- table()$gate[ input$thresholds_rows_selected ]
        if ( length( name ) == 1L ) gate( name )
    } )
    chosen <- reactive( if ( !is.null( rv$batch.models ) && isTRUE( gate() %in% names( engine$by.name() ) ) ) gate() )
    output$chosen <- reactive( !is.null( chosen() ) )
    for ( name in c( "by_batch", "chosen" ) ) outputOptions( output, name, suspendWhenHidden = FALSE )
    observeEvent( names( rv$batch.models ), updateSelectInput( session, "batch", choices = names( rv$batch.models ) ) )

    # The training events of each batch gated with its model.
    gated <- reactive( {
        req( rv$batch.models )
        lapply( stats::setNames( nm = names( rv$batch.models ) ), function( b ) {
            ts <- suppressMessages( training.set( batch.setup( rv$fcs.setup, b ), rv$ap ) )
            list( data = ts$data, result = stored.gating( rv$batch.models[[ b ]], ts$data, ts$tissue ) )
        } )
    } )
    grid.of <- function( n ) c( ceiling( n / min( n, 3L ) ), min( n, 3L ) )
    output$figure <- renderPlot( {
        req( chosen() )
        figures <- Filter( Negate( is.null ), lapply( names( gated() ), function( b ) {
            by.name <- gates.by.name( rv$batch.models[[ b ]]$gate.definitions )
            x <- gated()[[ b ]]
            gate.figure( effective.gate.def( by.name[[ chosen() ]], by.name ), x$result, x$data, engine$axes(), rv$ap, title = sprintf( "Batch %s", b ) )
        } ) )
        validate( need( length( figures ) > 0L, "This gate has no boundary in any batch." ) )
        old <- graphics::par( mfrow = grid.of( length( figures ) ) )
        on.exit( graphics::par( old ) )
        for ( f in figures ) print( f )
    }, res = 88, height = function() if ( is.null( chosen() ) ) 1 else 330 * grid.of( length( rv$batch.models ) )[ 1L ] )

    change <- function( add ) engine$run.step( "Batches", {
        req( chosen(), input$batch %in% names( rv$batch.models ) )
        kept <- keep()
        kept[[ input$batch ]] <- if ( add ) union( kept[[ input$batch ]], chosen() ) else setdiff( kept[[ input$batch ]], chosen() )
        train( kept, input$batch )
    } )
    observeEvent( input$keep, change( TRUE ) )
    observeEvent( input$own, change( FALSE ) )
    output$kept <- renderText( {
        k <- Filter( length, keep() )
        if ( length( k ) ) paste( sprintf( "Batch %s uses the gate of all batches for: %s.", names( k ), vapply( k, paste, "", collapse = ", " ) ), collapse = " " ) else ""
    } )
} )

# ---- Controls ----

control.hint <- paste( "Cells of a control above a gate on its marker are background. \"High background\": more than 1% of them, and more than chance explains.",
                       "\"Few cells\": fewer than 200 cells of the parent population in the control, which is not judged." )

# The check of the controls as the pages show it, those with most background first.
control.order <- function( x ) order( !( x$flag %in% "high background" ), x$flag %in% c( "few cells", "set from a control" ), -x$share.above )
control.table <- function( x, selection = "none" ) {
    x <- x[ control.order( x ), , drop = FALSE ]
    percent <- function( v ) round( 100 * v, 2 )
    out <- data.frame( control = htmltools::htmlEscape( x$control ), batch = htmltools::htmlEscape( x$batch ), marker = htmltools::htmlEscape( x$channel ),
                       gate = htmltools::htmlEscape( x$gate ), `cells of the parent` = x$n.parent, `% of the control above` = percent( x$share.above ),
                       `% of the stained above` = percent( x$share.stained ), `% of the stained above the control's top 1%` = percent( x$share.stained.control.level ),
                       flag = chip( ifelse( is.na( x$flag ), "", x$flag ), "check" ), check.names = FALSE, stringsAsFactors = FALSE )
    if ( all( is.na( x$batch ) ) ) out$batch <- NULL
    plain.table( out, selection = selection, escape = FALSE, options = list( dom = "ft", scrollX = TRUE ) )
}

control.card.ui <- function( id ) {
    ns <- NS( id )
    page.card( "Controls", dot = "dot-amber",
               conditionalPanel( "!output.any", ns = ns,
                                 hint( "Mark FMO and unstimulated files in the \"control\" column of the Data page to check the gates with them." ) ),
               conditionalPanel( "output.any", ns = ns,
                                 div( class = "tbl-toolbar", actionButton( ns( "check" ), "Check the gates with the controls", class = "btn-tool" ) ),
                                 conditionalPanel( "output.checked", ns = ns,
                                                   table.frame( ns( "table" ) ), hint( control.hint ),
                                                   div( class = "ag-form-row",
                                                        numericInput( ns( "percent" ), "% of the control's cells above the threshold", 0.5, min = 0.05, max = 10, step = 0.1, width = "320px" ),
                                                        actionButton( ns( "take" ), "Take the thresholds of the selected gates from the control", class = "btn-tool" ) ),
                                                   hint( "Gates of the batches are dropped when a threshold is taken: calculate them again afterwards." ),
                                                   hint( "A control that sets a gate can no longer test it. Use this for markers without a gap between negative and positive cells. To undo it, clear the manual threshold on the Hierarchy page or press Undo." ) ) ) )
}

control.card.server <- function( id, engine ) moduleServer( id, function( input, output, session ) {
    rv <- engine$rv
    found <- reactiveVal( NULL )
    observeEvent( list( rv$model, rv$batch.models ), found( NULL ), ignoreNULL = FALSE )
    output$any <- reactive( length( rv$fcs.setup$fcs.sample.control ) > 0L )
    output$checked <- reactive( !is.null( found() ) )
    for ( name in c( "any", "checked" ) ) outputOptions( output, name, suspendWhenHidden = FALSE )
    observeEvent( input$check, engine$run.step( "Controls", {
        engine$need.experiment()
        ap <- rv$ap
        ap$statistics.dir <- tempfile( "controls_" )
        on.exit( unlink( ap$statistics.dir, recursive = TRUE ) )
        x <- withProgress( message = "Gating the controls", value = 0.4, check.controls( rv$fcs.setup, rv$batch.models %||% rv$model, ap ) )
        if ( nrow( x ) == 0L ) stop( "No gate has a threshold on a marker of the controls.", call. = FALSE )
        found( x )
    } ) )
    output$table <- DT::renderDT( { req( found() ); control.table( found(), "multiple" ) } )
    observeEvent( input$take, engine$run.step( "Thresholds from the controls", {
        gates <- unique( found()$gate[ control.order( found() ) ][ input$table_rows_selected ] )
        if ( length( gates ) == 0L ) stop( "Select the gates in the table first.", call. = FALSE )
        engine$recompute( mark.controlled.gates( rv$model, rv$fcs.setup, gates, input$percent / 100 ) )
    } ) )
} )

# ---- Marker combinations ----

combination.card.ui <- function( id ) {
    ns <- NS( id )
    page.card( "Marker combinations", dot = "dot-violet",
               hint( "Choose the positive populations of two to eight markers below the same parent, for example IFNg+, IL-2+ and TNF+ on CD4 T cells. The run then counts the cells of every combination in each sample." ),
               div( class = "ag-form-row",
                    selectInput( ns( "parent" ), "Parent population", NULL, width = "280px" ),
                    selectInput( ns( "populations" ), "Populations", NULL, multiple = TRUE, width = "420px" ),
                    actionButton( ns( "add" ), "Count these combinations", class = "btn-tool" ) ),
               conditionalPanel( "output.any", ns = ns,
                                 table.frame( ns( "chosen" ), "ag-resizable-short" ),
                                 div( class = "tbl-toolbar", actionButton( ns( "remove" ), "Remove the selected", class = "btn-tool-danger" ) ) ) )
}

combination.card.server <- function( id, engine ) moduleServer( id, function( input, output, session ) {
    rv <- engine$rv
    # Populations by parent, for the parents with two gates or more below them.
    below <- reactive( {
        defs <- engine$by.name()
        parent <- vapply( defs, function( g ) if ( has.value( g$parent.gate ) ) population.key( g$parent.gate, g$parent.popul %||% "" ) else "All events", "" )
        keys <- lapply( defs, function( g ) population.key( g$gate.name, names( effective.gate.def( g, defs )$populations ) ) )
        Filter( function( k ) length( k ) > 1L, split( keys, parent ) )
    } )
    observeEvent( below(), updateSelectInput( session, "parent", choices = names( below() ), selected = intersect( isolate( input$parent ), names( below() ) ) ) )
    observeEvent( list( input$parent, below() ), updateSelectInput( session, "populations", choices = unlist( below()[[ input$parent %||% "" ]], use.names = FALSE ), selected = intersect( isolate( input$populations ), unlist( below()[[ input$parent %||% "" ]] ) ) ) )
    sets <- reactive( rv$model$metadata$combinations )
    output$any <- reactive( length( sets() ) > 0L )
    outputOptions( output, "any", suspendWhenHidden = FALSE )
    # The boundaries do not change, so neither do the gates of the batches.
    change <- function( populations, name = NULL ) engine$run.step( "Marker combinations", {
        engine$need.experiment()
        changed <- add.combinations( rv$model, populations, name )
        if ( !is.null( rv$batch.models ) )
            rv$batch.models <- lapply( rv$batch.models, function( m ) { m$metadata$combinations <- changed$metadata$combinations; m } )
        rv$model <- changed
    } )
    observeEvent( input$add, change( input$populations %||% "" ) )
    observeEvent( input$remove, for ( name in vapply( sets()[ input$chosen_rows_selected ], `[[`, "", "name" ) ) change( character( 0 ), name ) )
    output$chosen <- DT::renderDT( {
        req( length( sets() ) > 0L )
        plain.table( data.frame( parent = vapply( sets(), `[[`, "", "name" ), populations = vapply( sets(), function( s ) paste( unlist( s$populations ), collapse = ", " ), "" ),
                                 combinations = vapply( sets(), function( s ) 2^length( s$populations ), 1 ) ), selection = "multiple" )
    } )
} )
