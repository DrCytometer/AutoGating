# populations_page.R
#
# Populations page: one population at a time, compared between the groups or
# along the variable of the Results page.  A population is chosen in the list
# or by a click on a table row or a plot of the Results page; its gate is
# drawn on the pooled events of each group beside the value of every sample.
# Populations can be ticked for the report.

populations.page.ui <- function( id ) {
    ns <- NS( id )
    div( class = "ag-outer",
         div( class = "ag-sidebar",
              section.label( "Run" ),
              div( class = "dir-display", textOutput( ns( "run" ) ) ),
              section.label( "Compared" ),
              textOutput( ns( "compared" ) ),
              conditionalPanel( "output.several", ns = ns, selectInput( ns( "comparison" ), "Comparison", NULL, width = "100%" ) ),
              section.label( "Values" ),
              selectInput( ns( "measure" ), "Shown", c( "% of parent" = "percent", "Events" = "events" ), width = "100%" ),
              section.label( "Save the figure" ),
              selectInput( ns( "format" ), "Format", c( PNG = "png", PDF = "pdf", SVG = "svg" ), width = "100%" ),
              downloadButton( ns( "save" ), "Save image", class = "btn-tool", icon = NULL ),
              page.instructions(
                  "Choose a population in the list, or click a row or a point on the Results page.",
                  "The biplots show the events of the parent population pooled over the samples of each group, an equal share of each, with the gate of the model. Gates recalculated on a sample are not drawn.",
                  "In the dot and violin plot every dot is a sample, the shape shows how the values spread and the bar is the median. Point at a dot to see its sample.",
                  "A star marks the populations called significant on the Results page." ) ),
         div( class = "ag-main",
              div( class = "ag-columns",
                   div( class = "ag-side-narrow",
                        page.card( "Populations",
                                   checkboxInput( ns( "called" ), "Show only the significant ones", FALSE ),
                                   table.frame( ns( "list" ), "ag-resizable-tall ag-clickable" ) ) ),
                   div( class = "ag-wide",
                        page.card( textOutput( ns( "title" ), inline = TRUE ), dot = "dot-violet",
                                   uiOutput( ns( "missing" ) ),
                                   plotOutput( ns( "biplots" ), height = "auto" ),
                                   checkboxInput( ns( "report" ), "Include in the report", FALSE ) ),
                        page.card( "Every sample", dot = "dot-green",
                                   textOutput( ns( "pointed" ) ),
                                   plotOutput( ns( "values" ), height = "430px", hover = hoverOpts( ns( "hover" ), delay = 80, delayType = "throttle" ) ) ),
                        conditionalPanel( "output.composed", ns = ns,
                                          page.card( "Make-up of the gate", dot = "dot-green", plotOutput( ns( "composition" ), height = "460px" ),
                                                     hint( "The shares of all populations of this gate: the fitted curves above, the samples in order of the variable below." ) ) ) ) ) )
    )
}

# Returns the populations ticked for the report (keys).
populations.page.server <- function( id, run.dir, results ) {
    moduleServer( id, function( input, output, session ) {
        gating <- reactive( results$result()$gating )
        output$run <- renderText( if ( is.null( run.dir() ) ) "No run opened" else if ( is.null( gating() ) ) "The run opened has not finished" else run.dir() )
        stats <- reactive( results$compared()$stats )
        trend <- reactive( identical( results$compared()$mode, "trend" ) )
        statistics.dir <- reactive( file.path( run.dir(), "statistics" ) )

        # The groups of samples shown: those compared, else every sample together.
        groups <- reactive( {
            req( gating() )
            if ( !is.null( stats() ) ) return( list( of = stats()$groups, levels = stats()$group.levels %||% stats()$settings$group.levels ) )
            samples <- unique( gating()$population.table$sample )
            list( of = stats::setNames( rep( "all samples", length( samples ) ), samples ), levels = "all samples" )
        } )
        output$compared <- renderText( {
            s <- stats()
            if ( is.null( s ) ) return( "No comparison yet: every sample is shown together. Compare groups on the Results page." )
            if ( trend() ) return( sprintf( "Trend with %s, %d samples.", variable.label( s$settings ), length( s$settings$samples ) ) )
            sizes <- table( factor( s$groups, levels = s$group.levels ) )
            paste( names( sizes ), sizes, collapse = ", " )
        } )
        comparisons <- reactive( if ( !is.null( stats() ) && !trend() ) stats()$comparisons )
        output$several <- reactive( length( comparisons() ) > 1L )
        outputOptions( output, "several", suspendWhenHidden = FALSE )
        observeEvent( comparisons(), updateSelectInput( session, "comparison", choices = c( "All groups" = "", comparisons() ) ), ignoreNULL = FALSE )
        comparison <- reactive( if ( length( comparisons() ) > 1L && ( input$comparison %||% "" ) %in% comparisons() ) input$comparison )
        shown.levels <- reactive( {
            g <- groups()$levels
            if ( is.null( comparison() ) ) return( g )
            pairs <- expand.grid( a = g, b = g, stringsAsFactors = FALSE )
            hit <- pairs[ sprintf( "%s vs %s", pairs$a, pairs$b ) == comparison(), ]
            g[ g %in% c( hit$a, hit$b ) ]
        } )

        # ---- List ----
        rows <- reactive( {
            req( gating() )
            kinds <- population.kinds( gating()$model$gate.definitions )
            pt <- gating()$population.table
            below <- function( key ) unlist( lapply( kinds$key[ kinds$parent == key ], function( k ) c( k, below( k ) ) ) )
            keys <- below( "root" )
            keys <- keys[ keys %in% pt$key ]
            tests <- if ( trend() ) stats()$frequencies$table else stats()$frequencies
            if ( !is.null( comparison() ) ) tests <- tests[ tests$comparison == comparison(), , drop = FALSE ]
            if ( !is.null( tests ) ) tests <- tests[ order( tests$P.Value ), , drop = FALSE ]
            at <- match( keys, tests$feature )
            called <- keys %in% tests$feature[ tests$significant %in% TRUE ]
            fdr <- if ( is.null( tests ) ) rep( NA_real_, length( keys ) ) else ( tests$adj.P.Val.global %||% tests$adj.P.Val )[ at ]
            data.frame( key = keys, label = pt$label[ match( keys, pt$key ) ], depth = kinds$depth[ match( keys, kinds$key ) ],
                        FDR = signif( fdr, 2 ), called = called, stringsAsFactors = FALSE )
        } )
        listed <- reactive( { r <- rows(); if ( isTRUE( input$called ) ) r[ r$called, , drop = FALSE ] else r } )
        current <- reactiveVal( NULL )
        observeEvent( rows(), if ( !isTRUE( current() %in% rows()$key ) ) current( rows()$key[ 1L ] ) )
        output$list <- DT::renderDT( {
            validate( need( !is.null( gating() ), "Open a finished run on the Run page." ),
                      need( nrow( listed() ) > 0L, "No population is significant." ) )
            r <- listed()
            at <- match( isolate( current() ), r$key )
            tbl <- data.frame( population = sprintf( "<span style=\"padding-left: %.1fem\">%s</span>", if ( isTRUE( input$called ) ) 0 else r$depth * 0.7,
                                                     htmltools::htmlEscape( r$label ) ),
                               FDR = r$FDR, ` ` = ifelse( r$called, "\u2605", "" ), check.names = FALSE, stringsAsFactors = FALSE )
            if ( is.null( stats() ) ) tbl <- tbl[ , "population", drop = FALSE ]
            plain.table( tbl, escape = FALSE, selection = list( mode = "single", selected = if ( is.na( at ) ) NULL else at ),
                         options = list( dom = "ft", ordering = TRUE, order = list() ) )
        }, server = FALSE )
        observeEvent( input$list_rows_selected, current( listed()$key[ input$list_rows_selected ] ) )
        observeEvent( results$chosen(), {
            pick <- results$chosen()
            if ( !( pick$key %in% rows()$key ) ) return()
            current( pick$key )
            wanted( pick$measure )
            if ( isTRUE( input$called ) && !( pick$key %in% listed()$key ) ) updateCheckboxInput( session, "called", value = FALSE )
            DT::selectRows( DT::dataTableProxy( "list" ), match( pick$key, listed()$key ) )
            shinyjs::delay( 600, shinyjs::runjs( sprintf(
                "(function(){ var r = document.querySelector('#%s tr.selected'); if (r) r.closest('.ag-dt-wrapper').scrollTop = r.offsetTop - 120; })()", session$ns( "list" ) ) ) )
        } )

        # ---- What is measured ----
        wanted <- reactiveVal( "percent" )
        observeEvent( input$measure, wanted( input$measure ) )
        observeEvent( list( current(), stats(), wanted() ), {
            req( current() )
            m <- stats()$markers
            if ( trend() ) m <- m$table
            channels <- unique( m$channel[ m$population == current() ] )
            choices <- c( if ( trend() && is.null( stats()$counts ) ) c( "% of parent" = "percent" ) else c( "% of parent" = "percent", "Events" = "events" ),
                          if ( length( channels ) ) stats::setNames( paste0( "marker:", channels ), paste( "Median of", channels ) ) )
            updateSelectInput( session, "measure", choices = choices, selected = if ( wanted() %in% choices ) wanted() else "percent" )
        } )
        channel <- reactive( if ( startsWith( input$measure, "marker:" ) ) sub( "marker:", "", input$measure, fixed = TRUE ) )

        # ---- Figure ----
        draw <- function( max.events = 100000L ) population.figure( gating(), current(), groups()$of, shown.levels(), stats(), comparison(),
            if ( input$measure == "events" ) "events" else "percent", channel(), statistics.dir(), max.events )
        has.events <- reactive( !is.null( gating() ) && has.display.events( gating(), statistics.dir() ) )
        biplots <- reactive( {
            req( current(), has.events() )
            withProgress( message = "Pooling the events", value = 0.5, {
                g <- groups()$of
                out <- lapply( stats::setNames( nm = shown.levels() ), function( l )
                    pooled.gate.figure( gating(), current(), names( g )[ g %in% l ], l, statistics.dir() ) )
                Filter( Negate( is.null ), out )
            } )
        } )
        grid.of <- function( n ) c( ceiling( n / min( n, 3L ) ), min( n, 3L ) )
        output$missing <- renderUI( if ( !is.null( gating() ) && !has.events() )
            hint( "This run was made without keeping events to draw. Start it again on the Run page to see its biplots here; the statistics do not need it." ) )
        output$biplots <- renderPlot( {
            b <- biplots()
            validate( need( length( b ) > 0L, "This population has no gate to draw or no events in these samples." ) )
            old <- graphics::par( mfrow = grid.of( length( b ) ) )
            on.exit( graphics::par( old ) )
            for ( fig in b ) print( fig )
        }, res = 84, height = function() {
            if ( !isTRUE( has.events() ) ) return( 1 )
            n <- length( shown.levels() )
            width <- session$clientData[[ paste0( "output_", session$ns( "biplots" ), "_width" ) ]] %||% 800
            max( 200, min( 460, width / grid.of( n )[ 2L ] * 1.08 ) * grid.of( n )[ 1L ] )
        } )
        output$title <- renderText( { r <- rows(); req( current() ); r$label[ match( current(), r$key ) ] } )
        values <- reactive( {
            req( current(), current() %in% rows()$key, input$measure )
            quiet <- gating()
            quiet$display <- NULL
            population.figure( quiet, current(), groups()$of, shown.levels(), stats(), comparison(),
                               if ( input$measure == "events" ) "events" else "percent", channel() )$values
        } )
        output$values <- renderPlot( {
            validate( need( !is.null( values() ), "Not measured in these samples." ) )
            values()
        }, res = 92 )
        output$pointed <- renderText( {
            d <- tryCatch( values()$data, error = function( e ) NULL )
            near <- if ( !is.null( input$hover ) && !is.null( d ) ) nearPoints( d, input$hover, xvar = "x", yvar = "value", threshold = 12, maxpoints = 1 )
            if ( is.null( near ) || nrow( near ) == 0L ) return( "Point at a dot to see its sample." )
            sprintf( "%s (%s): %s", near$sample, near$group, format( signif( near$value, 4 ) ) )
        } )
        composition <- reactive( if ( trend() && !is.null( current() ) ) tryCatch( trend.composition( gating(), stats(), current() ), error = function( e ) NULL ) )
        output$composed <- reactive( !is.null( composition() ) )
        outputOptions( output, "composed", suspendWhenHidden = FALSE )
        output$composition <- renderPlot( { req( composition() ); composition.figure( composition(), stats()$settings ) }, res = 88 )
        output$save <- downloadHandler(
            filename = function() sprintf( "%s.%s", gsub( "[^[:alnum:]+-]+", "_", rows()$label[ match( current(), rows()$key ) ] ), input$format ),
            content = function( file ) write.population.figure( draw(), file ) )

        # ---- Report ----
        ticked <- reactiveVal( character( 0 ) )
        observeEvent( gating(), ticked( character( 0 ) ), ignoreNULL = FALSE )
        observeEvent( list( current(), ticked() ), updateCheckboxInput( session, "report", value = isTRUE( current() %in% ticked() ) ) )
        observeEvent( input$report, {
            req( current() )
            ticked( if ( input$report ) union( ticked(), current() ) else setdiff( ticked(), current() ) )
        }, ignoreInit = TRUE )
        ticked
    } )
}
