# setup_draw.R
#
# Draw: polygons, rectangles and quadrants drawn on any population of the
# training events (drawing.js draws the plot and reports the shapes).  Shapes
# wait beside the plot, where they can be renamed, moved and removed, until
# they are added to the gates as drawn; a calculated gate is then proposed for
# each.

draw.events <- 40000L

setup.draw.ui <- function( id, species = NULL ) {
    ns <- NS( id )
    tool <- function( value, label ) tags$button( type = "button", `data-tool` = value, `aria-pressed` = "false", label )
    page.card( "Draw on the training events",
        div( class = "ag-columns",
             div( class = "ag-draw", id = ns( "plot" ), style = "flex: 0 1 560px; min-width: 0",
                  div( class = "tbl-toolbar",
                       div( class = "ag-tools", role = "group", `aria-label` = "Drawing tool",
                            tool( "polygon", "Polygon" ), tool( "rectangle", "Rectangle" ), tool( "quadrant", "Quadrants" ), tool( "select", "Move" ) ) ),
                  tags$canvas( width = 560, height = 560, tabindex = "0", `aria-label` = "Plot to draw gates on" ),
                  textOutput( ns( "plot_note" ) ) ),
             div( class = "ag-wide",
                  div( class = "ag-form-row",
                       selectizeInput( ns( "parent" ), "Population shown", NULL, width = "280px" ),
                       selectInput( ns( "x" ), "X axis", NULL, width = "200px" ),
                       selectInput( ns( "y" ), "Y axis", NULL, width = "200px" ) ),
                  div( class = "ag-subhead", "Shapes to add" ),
                  table.frame( ns( "shapes" ), "ag-resizable-short" ),
                  div( class = "tbl-toolbar", style = "margin-top: 10px",
                       actionButton( ns( "add" ), "Add to the gates", class = "btn-ag-primary btn-inline" ),
                       actionButton( ns( "rename" ), "Rename", class = "btn-tool" ),
                       actionButton( ns( "remove" ), "Remove selected", class = "btn-tool-danger" ) ),
                  checkboxInput( ns( "merge" ), "Combine shapes on the same plot that are sides or quadrants of one gate", TRUE ),
                  checkboxInput( ns( "propose" ), "Propose calculated gates as soon as they are added", TRUE ),
                  species.field( ns, species, "Species of the samples, for the algorithm proposed" ),
                  hint( "Polygon: click the corners; double-click or click the first corner to close it. Rectangle: drag. Quadrants: click where the lines should cross." ),
                  hint( "A side drawn on the edge of the plot is open: events beyond the scale belong to the gate. Click an axis label to change the channel." ),
                  hint( "Add a gate before drawing on its populations. Dashed outlines are gates already on this plot." ) ) ) )
}

# A shape as the page's table shows it.
shape.label <- function( s ) if ( s$kind == "quadrant" ) paste( s$name[ nzchar( s$name ) ], collapse = ", " ) else s$name

# Numbers sent by the browser: a pair, or a matrix of pairs.
pair.of <- function( v ) vapply( v, function( e ) if ( is.null( e ) ) NA_real_ else as.numeric( e ), numeric( 1 ) )
channel.pairs <- function( v ) unname( if ( is.matrix( v ) ) v else do.call( rbind, lapply( v, pair.of ) ) )
shape.geometry <- function( v ) {
    if ( !is.null( v$vertices ) ) list( vertices = channel.pairs( v$vertices ) )
    else if ( !is.null( v$centre ) ) list( centre = pair.of( v$centre ) )
    else list( lower = pair.of( v$lower ), upper = pair.of( v$upper ) )
}

setup.draw.server <- function( id, engine, put ) {
    moduleServer( id, function( input, output, session ) {
        rv <- engine$rv
        species.server( input, session, engine )
        ns <- session$ns
        shapes <- reactiveVal( list() )
        naming <- reactiveVal( NULL )
        last.id <- 0L
        all.events <- "(all events)"
        parent.key <- reactive( if ( ( input$parent %||% "" ) %in% c( "", all.events ) ) "" else input$parent )

        observeEvent( rv$fcs.setup, {
            ch <- engine$gated.channels()
            pick <- function( now, pattern, other ) if ( isTRUE( now %in% ch ) ) now else c( grep( pattern, ch, value = TRUE ), ch[ other ] )[ 1L ]
            updateSelectInput( session, "x", choices = ch, selected = pick( input$x, "^FSC.*A$", 1L ) )
            updateSelectInput( session, "y", choices = ch, selected = pick( input$y, "^SSC.*A$", 2L ) )
            shapes( list() )
        } )
        observeEvent( rv$model, {
            keys <- population.keys( engine$defs() )
            at <- input$parent %||% ""
            updateSelectizeInput( session, "parent", choices = c( all.events, keys ), selected = if ( at %in% keys ) at else all.events )
            shapes( Filter( function( s ) s$parent %in% c( "", keys ), shapes() ) )
        } )
        observeEvent( input$draw_axis, updateSelectInput( session, input$draw_axis$axis, selected = input$draw_axis$value ) )

        here <- function( s ) identical( s$parent, parent.key() ) && identical( s$channels, c( input$x, input$y ) )

        # ---- Plot ----
        observe( {
            req( rv$ts, rv$result, input$x, input$y )
            axes <- engine$axes()
            req( input$x %in% names( axes ), input$y %in% names( axes ) )
            if ( input$x == input$y ) return()
            rows <- engine$population.rows( parent.key() )
            n <- length( rows )
            if ( n > draw.events ) rows <- rows[ seeded.call( 1L, function() sample.int( n, draw.events ) ) ]
            axis <- function( ch ) {
                a <- axes[[ ch ]]
                values <- rv$ts$data[ rows, ch ]
                values[ !is.finite( values ) ] <- a$limits[ 1L ]
                list( name = ch, label = a$title, limits = a$limits, breaks = as.list( a$breaks ), labels = as.list( as.character( a$labels ) ),
                      minor = as.list( a$minor ), values = as.list( round( pmin( pmax( values, a$limits[ 1L ] ), a$limits[ 2L ] ), 4 ) ) )
            }
            ch <- engine$gated.channels()
            session$sendCustomMessage( "ag-draw", list(
                id = ns( "plot" ), input = ns( "" ),
                title = sprintf( "%s, %s events", if ( nzchar( parent.key() ) ) parse.population.key( parent.key(), engine$by.name() )[ 2L ] else "All training events",
                                 format( n, big.mark = "," ) ),
                x = axis( input$x ), y = axis( input$y ), gates = on.this.plot(),
                choices = unname( Map( function( value, label ) list( value = value, label = label ), unname( ch ), names( ch ) ) ) ) )
        } )
        # Outlines of the gates of the model on this population and pair of channels.
        on.this.plot <- function() {
            out <- list()
            for ( g in engine$defs() ) {
                key <- if ( has.value( g$parent.gate ) ) population.key( g$parent.gate, g$parent.popul ) else ""
                b <- rv$result$boundaries[[ g$gate.name ]]
                if ( key != parent.key() || length( b ) == 0L ) next
                chans <- if ( is.shape.boundary( b ) ) unlist( b[[ 1L ]]$shape.channels ) else gate.channels( effective.gate.def( g, engine$by.name() ) )
                if ( length( chans ) != 2L || !setequal( chans, c( input$x, input$y ) ) ) next
                for ( p in b ) {
                    m <- p$boundary
                    if ( !is.matrix( m ) || nrow( m ) < 3L ) next
                    if ( chans[ 1L ] != input$x ) m <- m[ , 2:1 ]
                    out[[ length( out ) + 1L ]] <- list( outline = lapply( seq_len( nrow( m ) ), function( i ) m[ i, ] ) )
                }
            }
            out
        }
        observe( {
            now <- lapply( Filter( here, shapes() ), function( s ) {
                out <- list( id = s$id, kind = s$kind )
                if ( s$kind == "quadrant" ) c( out, list( centre = s$centre, names = as.list( s$name ) ) )
                else if ( s$kind == "polygon" ) c( out, list( name = s$name, vertices = lapply( seq_len( nrow( s$vertices ) ), function( i ) s$vertices[ i, ] ) ) )
                else c( out, list( name = s$name, lower = s$lower, upper = s$upper ) )
            } )
            session$sendCustomMessage( "ag-draw-shapes", list( id = ns( "plot" ), shapes = unname( now ) ) )
        } )
        output$plot_note <- renderText( if ( is.null( rv$fcs.setup ) ) "Load an experiment on the Data page." else
            if ( identical( input$x, input$y ) ) "Choose two different channels." else "" )

        # ---- Naming ----
        # The markers of the axes, for the names offered for a new shape.
        default.names <- function( s ) {
            zero <- vapply( s$channels, function( ch ) {
                p <- rv$fcs.setup$ap$transform.params[[ ch ]]
                if ( length( p ) ) make.transform( p )$forward( 0 ) else 0
            }, numeric( 1 ) )
            if ( s$kind == "quadrant" )
                return( stats::setNames( vapply( ag.quadrant.regions, function( r )
                    paste0( s$channels[ 1L ], substr( r, 2L, 2L ), s$channels[ 2L ], substr( r, 4L, 4L ) ), character( 1 ) ), ag.quadrant.regions ) )
            if ( all( s$channels %in% rv$fcs.setup$fcs.marker.scatter ) )
                return( if ( fj.is.singlet.pair( s$channels, fj.experiment( rv$fcs.setup$fcs.panel, singlet.pair = rv$ap$singlet.scatter.parameter ) ) )
                    "Singlets" else "Cells" )
            low <- if ( s$kind == "polygon" ) apply( s$vertices, 2L, min ) else ifelse( is.na( s$lower ), -Inf, s$lower )
            paste0( s$channels, ifelse( low > zero, "+", "-" ), collapse = "" )
        }
        ask.names <- function( s ) {
            naming( s )
            quadrant <- c( `x-y+` = "Top left", `x+y+` = "Top right", `x-y-` = "Bottom left", `x+y-` = "Bottom right" )
            fields <- if ( s$kind != "quadrant" ) textInput( ns( "new_name" ), "Population name", s$name, width = "100%" ) else tagList(
                hint( "Empty a name to leave a quadrant out." ),
                div( style = "display: grid; grid-template-columns: 1fr 1fr; gap: 0 14px",
                     lapply( names( quadrant ), function( r )
                         textInput( ns( paste0( "new_name_", match( r, ag.quadrant.regions ) ) ), quadrant[[ r ]], s$name[[ r ]], width = "100%" ) ) ) )
            showModal( modalDialog( title = "Name", fields, size = "s",
                                    footer = tagList( modalButton( "Cancel" ), actionButton( ns( "name_ok" ), "OK", class = "btn-ag-primary btn-inline" ) ) ) )
        }
        observeEvent( input$name_ok, {
            s <- naming()
            s$name <- if ( s$kind == "quadrant" )
                stats::setNames( vapply( seq_along( ag.quadrant.regions ), function( i ) trimws( input[[ paste0( "new_name_", i ) ]] ), character( 1 ) ), ag.quadrant.regions )
                else trimws( input$new_name )
            if ( !any( nzchar( s$name ) ) ) return( showNotification( "Give a name.", type = "warning" ) )
            now <- shapes()
            at <- which( vapply( now, `[[`, numeric( 1 ), "id" ) == s$id )
            now[[ if ( length( at ) ) at else length( now ) + 1L ]] <- s
            shapes( now )
            removeModal()
        } )

        observeEvent( input$draw_shape, {
            if ( nzchar( parent.key() ) && !( parent.key() %in% population.keys( engine$defs() ) ) ) return()
            last.id <<- last.id + 1L
            axes <- engine$axes()
            s <- c( list( id = last.id, kind = input$draw_shape$kind, parent = parent.key(), channels = c( input$x, input$y ),
                          limits = list( axes[[ input$x ]]$limits, axes[[ input$y ]]$limits ) ), shape.geometry( input$draw_shape ) )
            s$name <- default.names( s )
            ask.names( s )
        } )
        observeEvent( input$draw_edit, shapes( lapply( shapes(), function( s ) {
            if ( s$id == input$draw_edit$id ) s <- utils::modifyList( s, shape.geometry( input$draw_edit ) )
            s
        } ) ) )
        observeEvent( input$draw_delete, shapes( Filter( function( s ) s$id != input$draw_delete$id, shapes() ) ) )

        # ---- The list ----
        # Share of the parent's events in each drawn population.
        shares <- function( s ) {
            x <- rv$ts$data[ engine$population.rows( s$parent ), s$channels, drop = FALSE ]
            if ( nrow( x ) == 0L ) return( "" )
            masks <- if ( s$kind == "quadrant" ) {
                kept <- names( s$name )[ nzchar( s$name ) ]
                lapply( stats::setNames( kept, s$name[ kept ] ), quadrant.mask, x[ , 1L ] >= s$centre[ 1L ], x[ , 2L ] >= s$centre[ 2L ] )
            } else {
                exp <- fj.experiment( rv$fcs.setup$fcs.panel, engine$data.transforms() )
                poly <- tryCatch( drawn.piece( s$name, s, exp )$shape$boundary, error = function( e ) NULL )
                if ( is.null( poly ) ) return( "" )
                list( inside.polygon( x[ , 1L ], x[ , 2L ], poly ) )
            }
            paste( sprintf( "%.1f%%", 100 * vapply( masks, mean, numeric( 1 ) ) ), collapse = ", " )
        }
        output$shapes <- DT::renderDT( {
            now <- shapes()
            validate( need( length( now ) > 0L, "Draw on the plot: the shapes are listed here." ) )
            plain.table( data.frame( shape = vapply( now, `[[`, "", "kind" ), populations = vapply( now, shape.label, "" ),
                                     `% of parent` = vapply( now, shares, "" ),
                                     `gated from` = vapply( now, function( s ) if ( nzchar( s$parent ) ) s$parent else "all events", "" ),
                                     plot = vapply( now, function( s ) paste( s$channels, collapse = " x " ), "" ),
                                     check.names = FALSE, stringsAsFactors = FALSE ), selection = "multiple" )
        } )
        observeEvent( input$rename, {
            i <- input$shapes_rows_selected
            if ( length( i ) == 1L ) ask.names( shapes()[[ i ]] ) else showNotification( "Select one shape to rename.", type = "message" )
        } )
        observeEvent( input$remove, if ( length( input$shapes_rows_selected ) ) shapes( shapes()[ -input$shapes_rows_selected ] ) )

        observeEvent( input$add, {
            ok <- engine$run.step( "Drawn gates", {
                engine$need.experiment()
                if ( !length( shapes() ) ) stop( "Draw a shape first.", call. = FALSE )
                made <- drawn.gates( shapes(), engine$defs(), rv$fcs.setup$fcs.panel, engine$data.transforms(),
                                     rv$ap$singlet.scatter.parameter, merge.siblings = isTRUE( input$merge ) )
                put( made, replace = FALSE )
                shapes( list() )
                message( sprintf( "%d gate(s) added as drawn.", length( made ) ) )
            } )
            if ( ok && isTRUE( input$propose ) ) engine$run.step( "Proposed conversions", engine$propose() )
        } )
    } )
}
