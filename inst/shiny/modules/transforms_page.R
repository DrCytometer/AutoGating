# transforms_page.R
#
# Transforms page: the logicle, log or linear transform of each channel,
# previewed on the training events or any population before it is applied.
# The scales of a FlowJo workspace or a SpectroFlo experiment can be taken
# for all channels at once.

scale.types <- c( "wsp", "wspt", "Expt", "WTML" )

transforms.page.ui <- function( id ) {
    ns <- NS( id )
    div( class = "ag-outer",
         div( class = "ag-sidebar",
              section.label( "Scales of the experiment" ),
              path.field( ns, "scale_file", "FlowJo workspace, or SpectroFlo .Expt or .WTML", types = scale.types ),
              conditionalPanel( "output.has_sources", ns = ns, selectInput( ns( "scale_source" ), "Scales of", c( "(none)" = "" ) ) ),
              textOutput( ns( "scales_found" ) ),
              actionButton( ns( "use_scales" ), "Use these scales", class = "btn-tool btn-sidebar-tool" ),
              actionButton( ns( "fit_scales" ), "Fit the scales to the data", class = "btn-tool btn-sidebar-tool" ),
              section.label( "Channel" ),
              selectInput( ns( "channel" ), "Channel", NULL ),
              selectInput( ns( "population" ), "Events shown", c( "All training events" = "" ) ),
              section.label( "Transform" ),
              radioButtons( ns( "id" ), NULL, c( Logicle = "1", Log = "2", Linear = "0" ), inline = TRUE ),
              numericInput( ns( "t" ), "Top of the scale, T (raw units)", NA ),
              conditionalPanel( "input.id == '1'", ns = ns,
                                numericInput( ns( "w" ), "Linear width, W (decades)", NA, step = 0.05 ),
                                numericInput( ns( "m" ), "Width of the display, M (decades)", NA, step = 0.1 ) ),
              conditionalPanel( "input.id == '2'", ns = ns, numericInput( ns( "logm" ), "Width of the display, M (decades)", NA, step = 0.1 ) ),
              conditionalPanel( "input.id == '0'", ns = ns, numericInput( ns( "a" ), "Offset, A (raw units)", 0 ) ),
              actionButton( ns( "apply" ), "Apply to this channel", class = "btn-ag-primary" ),
              actionButton( ns( "reset" ), "Reset the fields", class = "btn-tool btn-sidebar-tool" ),
              page.instructions(
                  "Take the scales from the experiment's own file when there is one: they are the scales its gates were drawn on. Channels without a scale in the file stay as they are.",
                  "Without such a file, the width W of each channel was fitted to its negative events when the experiment was loaded. Fit the scales to the data does it again for every channel.",
                  "Logicle is linear around zero and logarithmic further out. Widen W until the negative cells form one peak around zero.",
                  "The figure previews the fields; Apply uses them. Gates on the channel move with the change.",
                  "Set the transforms before calculating gates. Save them as a CSV on the Export page." ) ),
         div( class = "ag-main",
              page.card( "Preview", plotOutput( ns( "plot" ), height = "400px" ), textOutput( ns( "text" ) ) ),
              page.card( "All channels", dot = "dot-violet", table.frame( ns( "table" ) ) ) )
    )
}

transforms.page.server <- function( id, engine ) {
    moduleServer( id, function( input, output, session ) {
        rv <- engine$rv
        observeEvent( rv$fcs.setup, {
            ch <- engine$channels()
            ch <- ch[ ch %in% names( engine$data.transforms() ) ]
            updateSelectInput( session, "channel", choices = ch, selected = if ( isTRUE( input$channel %in% ch ) ) input$channel else c( setdiff( ch, rv$fcs.setup$fcs.marker.scatter ), ch )[ 1L ] )
            fill()
        } )
        observeEvent( rv$model, {
            choices <- c( "All training events" = "", population.keys( engine$defs() ) )
            keep <- input$population %||% ""
            updateSelectInput( session, "population", choices = choices, selected = if ( keep %in% choices ) keep else "" )
        } )
        fill <- function() {
            p <- rv$fcs.setup$ap$transform.params[[ input$channel ]]
            if ( length( p ) == 0L ) return()
            updateRadioButtons( session, "id", selected = as.character( p$id ) )
            updateNumericInput( session, "t", value = p$scale.t )
            updateNumericInput( session, "w", value = p$logicle.w %||% 0.5 )
            updateNumericInput( session, "m", value = p$logicle.m %||% 4.5 )
            updateNumericInput( session, "logm", value = p$log.m %||% 4.5 )
            updateNumericInput( session, "a", value = p$linear.a %||% 0 )
        }

        path.server( input, session, "scale_file", types = scale.types )
        scale.file <- debounce( reactive( path.of( input$scale_file ) ), 600 )
        workspace <- reactiveVal( NULL )
        scales <- reactiveVal( NULL )
        read.scales <- function( expr ) {
            scales( NULL )
            engine$run.step( "Scales of the experiment", scales( expr ) )
        }
        observeEvent( scale.file(), {
            workspace( NULL )
            scales( NULL )
            f <- scale.file()
            if ( is.null( f ) || !file.exists( f ) || dir.exists( f ) ) return()
            if ( !( tolower( tools::file_ext( f ) ) %in% c( "wsp", "wspt" ) ) )
                return( read.scales( withProgress( message = "Reading the scales", value = 0.5, read.display.scales( f ) ) ) )
            engine$run.step( "Scales of the experiment", {
                ws <- withProgress( message = "Reading the workspace", value = 0.5, read.flowjo.workspace( f ) )
                if ( !length( ws$sources ) ) stop( "The workspace has no samples.", call. = FALSE )
                default <- fj.default.source( ws ) %||% ws$sources[[ 1L ]]
                name <- vapply( ws$sources, function( s ) sprintf( "%s: %s", if ( s$kind == "group" ) "Group" else "Sample", s$name ), character( 1 ) )
                at <- which( vapply( ws$sources, identical, logical( 1 ), default ) )[ 1L ]
                updateSelectInput( session, "scale_source", choices = stats::setNames( as.character( seq_along( name ) ), name ),
                                   selected = as.character( at ) )
                workspace( ws )
                scales( c( list( path = f ), flowjo.scales( ws, default ) ) )
            } )
        }, ignoreNULL = FALSE )
        observeEvent( input$scale_source, {
            ws <- workspace()
            i <- suppressWarnings( as.integer( input$scale_source ) )
            if ( !is.null( ws ) && !is.na( i ) && i <= length( ws$sources ) )
                read.scales( c( list( path = ws$path ), flowjo.scales( ws, ws$sources[[ i ]] ) ) )
        } )
        output$has_sources <- reactive( !is.null( workspace() ) )
        outputOptions( output, "has_sources", suspendWhenHidden = FALSE )
        output$scales_found <- renderText( {
            if ( is.null( scales() ) || is.null( rv$fcs.setup ) ) return( "" )
            paste( display.scale.messages( scales(), match.display.scales( scales(), fj.experiment( rv$fcs.setup$fcs.panel ) ) ), collapse = " " )
        } )
        observe( shinyjs::toggleState( "use_scales", condition = !is.null( rv$fcs.setup ) && !is.null( scales() ) ) )
        observeEvent( input$use_scales, engine$run.step( "Transforms", {
            engine$need.experiment()
            engine$take.scales( scales() )
        } ) )
        observe( shinyjs::toggleState( "fit_scales", condition = !is.null( rv$fcs.setup ) ) )
        observeEvent( input$fit_scales, engine$run.step( "Transforms", {
            engine$need.experiment()
            engine$fit.scales()
        } ) )

        observeEvent( input$channel, if ( nzchar( input$channel ) ) fill() )
        observeEvent( input$reset, fill() )

        candidate <- reactive( {
            req( rv$fcs.setup, input$id, is.finite( input$t ), input$t > 0 )
            if ( input$id == "1" ) {
                req( is.finite( input$w ), is.finite( input$m ), input$w >= 0, input$m > 2 * input$w )
                list( id = 1L, scale.t = input$t, logicle.w = input$w, logicle.m = input$m, logicle.a = 0 )
            } else if ( input$id == "2" ) {
                req( is.finite( input$logm ), input$logm > 0 )
                list( id = 2L, scale.t = input$t, log.m = input$logm )
            } else list( id = 0L, scale.t = input$t, linear.a = if ( is.finite( input$a ) ) input$a else 0 )
        } )
        preview <- reactive( {
            ch <- input$channel
            req( rv$ts, ch %in% colnames( rv$ts$data ) )
            tr <- make.transform( candidate() )
            raw <- rv$fcs.setup$ap$transform.inv[[ ch ]]( rv$ts$data[ engine$population.rows( input$population ), ch ] )
            changed <- rv$fcs.setup
            changed$ap$transform[[ ch ]] <- tr$forward
            changed$ap$transform.inv[[ ch ]] <- tr$inverse
            changed$ap$transform.params[[ ch ]] <- candidate()
            list( x = tr$forward( raw ), raw = raw, zero = tr$forward( 0 ), axis = figure.axes( changed, rv$ap, rv$ts$data )[[ ch ]] )
        } )
        output$plot <- renderPlot( {
            pv <- preview()
            lim <- pv$axis$limits
            x <- pv$x
            x[ !is.finite( x ) ] <- lim[ 1 ]
            x <- pmin( pmax( x, lim[ 1 ] ), lim[ 2 ] )
            counts <- graphics::hist( x, breaks = seq( lim[ 1 ], lim[ 2 ], length.out = 257L ), plot = FALSE )$counts
            mid <- seq( lim[ 1 ], lim[ 2 ], length.out = 257L )
            graphics::par( mar = c( 4.2, 4.6, 1, 1 ), las = 1, mgp = c( 2.8, 0.6, 0 ), tcl = -0.3 )
            graphics::plot( NA, xlim = lim, ylim = c( 0, max( counts, 1 ) * 1.05 ), xaxs = "i", yaxs = "i", axes = FALSE,
                            xlab = pv$axis$title, ylab = "Events" )
            graphics::rect( mid[ -257L ], 0, mid[ -1L ], counts, col = "#7fa6b8", border = NA )
            graphics::abline( v = pv$zero, lty = 2, col = "#C0392B" )
            graphics::axis( 1, at = pv$axis$breaks, labels = pv$axis$labels )
            graphics::axis( 1, at = pv$axis$minor, labels = FALSE, tcl = -0.15 )
            graphics::axis( 2 )
            graphics::box()
        }, res = 96 )
        output$text <- renderText( {
            pv <- preview()
            lim <- pv$axis$limits
            sprintf( "%s events; %.1f%% below zero (dashed line); %.1f%% at or below the bottom of the axis.",
                     format( length( pv$raw ), big.mark = "," ), 100 * mean( pv$raw < 0 ),
                     100 * mean( !is.finite( pv$x ) | pv$x <= lim[ 1 ] ) )
        } )
        output$table <- DT::renderDT( {
            validate( need( !is.null( rv$fcs.setup ), "Load an experiment on the Data page." ) )
            params <- engine$data.transforms()
            cell <- function( key ) vapply( params, function( p ) as.numeric( p[[ key ]] %||% NA ), numeric( 1 ) )
            m <- ifelse( cell( "id" ) == 2, cell( "log.m" ), cell( "logicle.m" ) )
            plain.table( data.frame( channel = names( params ), transform = c( "linear", "logicle", "log" )[ cell( "id" ) + 1L ],
                                     T = round( cell( "scale.t" ) ), W = round( cell( "logicle.w" ), 3 ), M = round( m, 3 ),
                                     A = cell( "linear.a" ), stringsAsFactors = FALSE ) )
        } )
        observeEvent( input$apply, engine$run.step( "Transforms", {
            engine$need.experiment()
            ch <- input$channel
            engine$change.transform( ch, candidate() )
            message( sprintf( "Transform of %s changed; the gates on it were moved with it.", ch ) )
        } ) )
    } )
}
