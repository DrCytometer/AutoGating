# time_qc_review.R
#
# Card of the Data page for samples whose signal still shifts after time QC
# (qc_time.R).  Every sample is checked on request; those with a proposed
# second cut are listed and drawn, and the cut is made only for the samples
# the user approves.  The decisions are kept in the session with the folder of
# FCS files they were made for, and take effect when they are used: the
# training events are then read again, and runs leave the same events out.

# The samples of `dir` whose second cut was approved.
approved.cuts <- function( cuts, dir ) {
    if ( is.null( cuts ) || !identical( cuts$dir, normalizePath( dir, mustWork = FALSE ) ) ) return( character( 0 ) )
    names( cuts$decided )[ cuts$decided == "yes" ]
}

# One row per proposal, with the decision on it.
review.table <- function( proposals, decided ) {
    of <- function( key ) unname( vapply( proposals, function( q ) q$summary[[ key ]], proposals[[ 1L ]]$summary[[ key ]] ) )
    now <- unname( decided[ names( proposals ) ] )
    data.frame( sample = names( proposals ), `removed (%)` = round( 100 * of( "fraction.removed" ), 1 ),
                `second cut (%)` = round( 100 * of( "fraction.proposed" ), 1 ), `shifts most` = of( "proposed.channel" ),
                decision = ifelse( is.na( now ), "to review", ifelse( now == "yes", "second cut", "keep the events" ) ),
                check.names = FALSE, stringsAsFactors = FALSE )
}

# A proposal as it looks once decided: an approved cut is removed.
as.decided <- function( q, answer ) {
    if ( !identical( unname( answer ), "yes" ) ) return( q )
    q$bins$removed <- q$bins$removed | q$bins$proposed
    q$summary$fraction.removed <- q$summary$fraction.removed + q$summary$fraction.proposed
    q
}

# The sample to show after a decision on `sample`: the next one undecided.
next.to.review <- function( samples, decided, sample ) {
    from <- match( sample, samples )
    ordered <- samples[ c( seq_along( samples )[ -seq_len( from ) ], seq_len( from ) ) ]
    open <- setdiff( ordered, names( decided ) )
    if ( length( open ) ) open[ 1L ] else sample
}

qc.time.review.ui <- function( id ) {
    ns <- NS( id )
    conditionalPanel( "output.available", ns = ns,
        page.card( "Time QC: samples to review", dot = "dot-amber",
            hint( "When the signal jumps through much of a file, the jumps look usual for that file and time QC keeps them. ",
                  "This finds such samples and proposes a second cut for each. Only the cuts you approve are made." ),
            div( class = "tbl-toolbar",
                 actionButton( ns( "find" ), "Check every sample", class = "btn-tool",
                               title = "Reads every event of every sample: allow several minutes for a large experiment" ) ),
            div( class = "row-editor-hint", textOutput( ns( "status" ) ) ),
            conditionalPanel( "output.found", ns = ns,
                table.frame( ns( "table" ), "ag-resizable-short" ),
                plotOutput( ns( "figure" ), height = "460px" ),
                div( class = "editor-apply-row",
                     actionButton( ns( "cut" ), "Make the second cut", class = "btn-ag-primary btn-inline" ),
                     actionButton( ns( "keep" ), "Keep these events", class = "btn-tool" ),
                     hint( "Red: removed by time QC. Amber: the proposed second cut." ) ) ),
            conditionalPanel( "output.unused", ns = ns,
                div( class = "editor-apply-row",
                     actionButton( ns( "use" ), "Use the decisions", class = "btn-ag-primary btn-inline" ),
                     hint( "Reads the training events again without the approved cuts. Runs leave them out too." ) ) ) ) )
}

qc.time.review.server <- function( id, engine ) {
    moduleServer( id, function( input, output, session ) {
        rv <- engine$rv
        proposals <- reactiveVal( NULL )
        shown <- reactiveVal( NULL )

        experiment <- reactive( if ( !is.null( rv$fcs.setup ) )
            list( dir = normalizePath( rv$ap$data.dir, mustWork = FALSE ), samples = as.character( rv$fcs.setup$fcs.sample ) ) )
        current <- reactiveVal( NULL )
        observeEvent( experiment(), if ( !identical( experiment(), current() ) ) {
            current( experiment() )
            proposals( NULL )
            shown( NULL )
            if ( !identical( rv$second.cuts$dir, experiment()$dir ) ) rv$second.cuts <- NULL
        } )
        decided <- reactive( rv$second.cuts$decided %||% character( 0 ) )
        approved <- reactive( intersect( experiment()$samples, names( decided() )[ decided() == "yes" ] ) )

        unused <- reactive( !is.null( rv$fcs.setup ) && !setequal( approved(), rv$ap$time.qc.second.cut ) )

        flag <- function( name, value ) {
            output[[ name ]] <- value
            outputOptions( output, name, suspendWhenHidden = FALSE )
        }
        flag( "available", reactive( !is.null( rv$fcs.setup ) && isTRUE( rv$ap$time.qc ) ) )
        flag( "found", reactive( length( proposals() ) > 0L ) )
        flag( "unused", unused )

        observeEvent( input$find, engine$run.step( "Time QC review", {
            engine$need.experiment()
            n <- rv$fcs.setup$fcs.sample.n
            found <- withProgress( message = "Checking every sample", value = 0, qc.time.proposals( rv$fcs.setup, rv$ap,
                progress = function( i, sample ) setProgress( ( i - 1 ) / n, detail = sprintf( "%s (%d of %d)", sample, i, n ) ) ) )
            proposals( found )
            shown( if ( length( found ) ) {
                open <- setdiff( names( found ), names( decided() ) )
                c( open, names( found ) )[ 1L ]
            } )
        } ) )

        output$status <- renderText( {
            p <- proposals()
            if ( is.null( p ) ) return( if ( length( approved() ) ) sprintf( "Second cuts approved earlier: %s.", paste( approved(), collapse = ", " ) ) else "" )
            if ( !length( p ) ) return( "No sample needs a review." )
            open <- length( setdiff( names( p ), names( decided() ) ) )
            sprintf( "%d of %d sample(s) have a proposed second cut; %s.", length( p ), length( experiment()$samples ),
                     if ( open ) sprintf( "%d to review", open ) else "all reviewed" )
        } )
        output$table <- DT::renderDT( {
            req( length( proposals() ) > 0L )
            plain.table( review.table( proposals(), decided() ),
                         selection = list( mode = "single", target = "row", selected = match( isolate( shown() ), names( proposals() ) ) ) )
        }, server = FALSE )
        proxy <- DT::dataTableProxy( "table" )
        observeEvent( shown(), {
            at <- match( shown(), names( proposals() ) )
            if ( !identical( as.integer( input$table_rows_selected ), at ) ) DT::selectRows( proxy, at )
        } )
        observeEvent( input$table_rows_selected, shown( names( proposals() )[ input$table_rows_selected ] ) )
        output$figure <- renderPlot( {
            req( shown() %in% names( proposals() ) )
            qc.time.figure( as.decided( proposals()[[ shown() ]], decided()[ shown() ] ), shown() )
        }, res = 96 )

        decide <- function( answer ) {
            sample <- shown()
            req( sample %in% names( proposals() ) )
            now <- decided()
            now[ sample ] <- answer
            shown( next.to.review( names( proposals() ), now, sample ) )
            rv$second.cuts <- list( dir = experiment()$dir, decided = now )
        }
        observeEvent( input$cut, decide( "yes" ) )
        observeEvent( input$keep, decide( "no" ) )
        observeEvent( input$use, engine$run.step( "Time QC review", {
            withProgress( message = "Reading the training samples", value = 0.5, engine$use.second.cuts( approved() ) )
            message( sprintf( "The second cut is made for %d sample(s). Gates that were trained before keep their boundaries until they are trained again.",
                              length( approved() ) ) )
        } ) )
    } )
}
