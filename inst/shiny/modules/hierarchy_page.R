# hierarchy_page.R
#
# Hierarchy page: the gate tree with each population's share of its parent,
# the figure of the selected gate (beside its shapes as drawn when it was
# converted from a drawn or imported gate) and the editor of the gate.
# Changes are calculated at once and can be undone.

region.id <- function( region ) gsub( "+", "p", gsub( "-", "m", region, fixed = TRUE ), fixed = TRUE )
region.labels <- c( below = "Below the threshold", above = "Above the threshold",
                    `x-y-` = "X- Y-", `x+y-` = "X+ Y-", `x-y+` = "X- Y+", `x+y+` = "X+ Y+",
                    inside = "Inside", outside = "Outside" )
default.algorithm <- c( `1dsep` = "blend", `2dsep` = "blend", singlets = "singlets", free = "landmarks", replicate = "replicate" )

gate.type.choices <- function() {
    labels <- c( `1dsep` = "One threshold (1dsep)", `2dsep` = "Two thresholds, quadrants (2dsep)", singlets = "Singlets",
                 free = "Outline (free)", replicate = "Copy of another gate (replicate)" )
    stats::setNames( ag.gate.types, ifelse( ag.gate.types %in% names( labels ), labels[ ag.gate.types ], ag.gate.types ) )
}

hierarchy.page.ui <- function( id ) {
    ns <- NS( id )
    div( class = "ag-main",
         div( class = "ag-columns",
              div( class = "ag-wide",
                   page.card( "Gate hierarchy", dot = "dot-green",
                              div( class = "tbl-toolbar",
                                   actionButton( ns( "new" ), "New gate", class = "btn-tool" ),
                                   actionButton( ns( "recalculate" ), "Recalculate", class = "btn-tool", title = "Calculate the selected gate again" ),
                                   actionButton( ns( "delete" ), "Delete", class = "btn-tool-danger" ) ),
                              table.frame( ns( "gates" ), "ag-resizable-tall" ) ),
                   page.card( "Training events",
                              div( class = "ag-pair",
                                   div( plotOutput( ns( "figure" ), height = "440px", click = ns( "click" ) ), textOutput( ns( "click_note" ) ) ),
                                   conditionalPanel( "output.converted", ns = ns,
                                                     div( class = "ag-subhead", "As drawn" ),
                                                     plotOutput( ns( "drawn" ), height = "400px" ),
                                                     actionButton( ns( "use_drawn" ), "Use the shapes as drawn", class = "btn-tool" ) ),
                                   conditionalPanel( "output.as_drawn", ns = ns,
                                                     div( class = "ag-subhead", "Applied as drawn" ),
                                                     hint( "The gate is not calculated: its shapes are applied to every sample as they are." ),
                                                     actionButton( ns( "convert" ), "Convert to a calculated gate", class = "btn-ag-primary btn-inline" ) ) ) ) ),
              div( class = "ag-side ag-side-narrow",
                   page.card( "Edit the gate", dot = "dot-violet",
                              div( class = "tbl-toolbar",
                                   actionButton( ns( "apply" ), "Apply", class = "btn-ag-primary btn-inline" ),
                                   actionButton( ns( "recommend" ), "Recommend algorithm", class = "btn-tool",
                                                 title = "Choose the algorithm from the marker's expected expression" ) ),
                              uiOutput( ns( "editor" ) ) ) ) )
    )
}

hierarchy.page.server <- function( id, engine ) {
    moduleServer( id, function( input, output, session ) {
        rv <- engine$rv
        ns <- session$ns
        form <- reactiveVal( NULL )
        gate.list.server( input, output, session, "gates", engine )

        edit <- function( name ) {
            g <- engine$by.name()[[ name %||% "" ]]
            if ( is.null( g ) ) return( form( NULL ) )
            form( c( gate.form.values( g, rv$model$application$mode.per.gate[[ name ]] %||% "fixed" ), old.name = name ) )
        }
        # The editor follows the selected gate and every change to it.
        observeEvent( list( rv$selected, rv$model ), edit( rv$selected ), ignoreNULL = FALSE )

        # ---- The tree ----
        observeEvent( input$new, {
            if ( is.null( rv$model ) ) return( engine$run.step( "Gates", engine$need.experiment() ) )
            v <- gate.form.values( NULL )
            g <- engine$by.name()[[ rv$selected %||% "" ]]
            if ( !is.null( g ) ) {
                pops <- names( effective.gate.def( g, engine$by.name() )$populations )
                if ( length( pops ) ) v$parent <- population.key( g$gate.name, pops[ length( pops ) ] )
            }
            form( v )
        } )
        observeEvent( input$delete, if ( !is.null( rv$selected ) ) confirm.delete( session, engine, rv$selected ) )
        observeEvent( input$confirm_delete, delete.selected( engine ) )
        observeEvent( input$recalculate, if ( !is.null( rv$selected ) ) engine$run.step( "Gates", {
            model <- rv$model
            model$trained.boundaries <- engine$without.calculated( model, rv$selected )
            engine$recompute( model )
        } ) )

        # ---- Figures ----
        output$figure <- renderPlot( {
            validate( need( rv$selected, "Select a gate in the hierarchy." ) )
            fig <- engine$figure( rv$selected )
            validate( need( !is.null( fig ), sprintf( "Gate '%s' has no boundary on the training events. %s", rv$selected,
                                                      rv$result$status[[ rv$selected ]]$message %||% "" ) ) )
            fig
        }, res = 88 )
        gate <- reactive( engine$by.name()[[ rv$selected %||% "" ]] )
        output$as_drawn <- reactive( identical( gate()$algorithm, "imported" ) )
        output$converted <- reactive( !is.null( gate() ) && !identical( gate()$algorithm, "imported" ) && !is.null( gate.as.drawn( gate() ) ) )
        for ( name in c( "as_drawn", "converted" ) ) outputOptions( output, name, suspendWhenHidden = FALSE )
        output$drawn <- renderPlot( {
            req( rv$selected, rv$result )
            fig <- engine$figure.as.drawn( rv$selected )
            validate( need( !is.null( fig ), "The drawn shapes cannot be shown on these events." ) )
            fig
        }, res = 80 )
        observeEvent( input$use_drawn, engine$run.step( "Gates", {
            model <- rv$model
            at <- match( rv$selected, vapply( engine$defs(), `[[`, "", "gate.name" ) )
            model$gate.definitions[[ at ]] <- gate.as.drawn( model$gate.definitions[[ at ]] )
            model$trained.boundaries <- engine$without.calculated( model, rv$selected )
            engine$recompute( model )
            message( sprintf( "Gate '%s' is applied as drawn.", rv$selected ) )
        } ) )
        observeEvent( input$convert, engine$run.step( "Gates", {
            name <- rv$selected
            if ( !( name %in% rv$proposals$table$gate ) ) engine$propose()
            engine$accept( name )
        } ) )

        threshold.type <- function( f ) !is.null( f$old.name ) && f$type %in% ag.threshold.types
        output$click_note <- renderText( if ( threshold.type( form() ) )
            "Click the figure to set a threshold by hand, then Apply; clear the field to calculate it again." else "" )
        observeEvent( input$click, {
            f <- form()
            click <- input$click
            if ( !threshold.type( f ) || !identical( f$old.name, rv$selected ) || identical( gate()$algorithm, "imported" ) ) return()
            eff <- effective.gate.def( gate(), engine$by.name() )
            two <- identical( eff$gate.type, "2dsep" )
            v <- if ( !two && separation.axis( eff ) == "y" ) click$y else click$x
            updateNumericInput( session, "ed_fixed_threshold_x", value = signif( v, 5 ) )
            if ( two ) updateNumericInput( session, "ed_fixed_threshold_y", value = signif( click$y, 5 ) )
        } )

        # ---- Editor ----
        collect.form <- function() {
            f <- form()
            val <- function( id, default ) { x <- input[[ id ]]; if ( is.null( x ) ) default else x }
            type <- val( "ed_type", f$type )
            regions <- form.regions( type )
            v <- list(
                name = val( "ed_name", f$name ), type = type, parent = val( "ed_parent", f$parent ),
                x = val( "ed_x", f$x ), y = val( "ed_y", f$y ), sep.axis = val( "ed_sep", f$sep.axis ),
                algorithm = val( "ed_alg", f$algorithm ), algorithm.x = val( "ed_alg_x", f$algorithm.x ),
                algorithm.y = val( "ed_alg_y", f$algorithm.y ),
                populations = stats::setNames( vapply( regions, function( r )
                    as.character( val( paste0( "ed_pop_", region.id( r ) ), f$populations[ r ] %||% "" ) ),
                    character( 1 ) ), regions ),
                width.sd = val( "ed_width", f$width.sd ), debris.algorithm = val( "ed_debris", f$debris.algorithm ),
                edge.density = val( "ed_edge", f$edge.density ),
                debris.fsc.weight = val( "ed_fsc_weight", f$debris.fsc.weight ),
                debris.majority = val( "ed_debris_majority", f$debris.majority ), origin = val( "ed_origin", f$origin ),
                mode = val( "ed_mode", f$mode ) )
            for ( axis in c( "x", "y" ) ) {
                for ( key in c( "axis.lo", "axis.hi", "tail.fraction", "threshold.factor", "fixed.threshold" ) ) {
                    id <- paste0( "ed_", sub( ".", "_", key, fixed = TRUE ), "_", axis )
                    v[[ paste0( key, ".", axis ) ]] <- val( id, f[[ paste0( key, ".", axis ) ]] )
                }
                v[[ paste0( "replicate.", axis ) ]] <- val( paste0( "ed_rep_", axis ), f[[ paste0( "replicate.", axis ) ]] )
                v[[ paste0( "boundary.shape.", axis ) ]] <-
                    val( paste0( "ed_shape_", axis ), f[[ paste0( "boundary.shape.", axis ) ]] )
                v[[ paste0( "replicate.algorithm.", axis ) ]] <-
                    val( paste0( "ed_repalg_", axis ), f[[ paste0( "replicate.algorithm.", axis ) ]] )
                v[[ paste0( "mixture.", axis ) ]] <-
                    val( paste0( "ed_mixture_", axis ), f[[ paste0( "mixture.", axis ) ]] )
            }
            v$slope.negatives <- val( "ed_slope_neg", f$slope.negatives )
            c( v, list( old.name = f$old.name ) )
        }

        observeEvent( input$ed_type, {
            f <- form()
            if ( is.null( f ) || identical( input$ed_type, f$type ) ) return()
            v <- collect.form()
            type <- input$ed_type
            v$type <- type
            v$populations <- gate.form.values( list( gate.type = type, populations = default.populations.for.type( type ) ) )$populations
            v$algorithm <- v$algorithm.x <- v$algorithm.y <- default.algorithm[[ type ]]
            form( v )
        }, ignoreInit = TRUE )

        threshold.fields <- function( f, axis, title ) {
            ids <- function( key ) ns( paste0( "ed_", key, "_", axis ) )
            value <- function( key ) f[[ paste0( key, ".", axis ) ]]
            gates <- vapply( Filter( function( g ) g$gate.type %in% ag.threshold.types && !identical( g$gate.name, f$old.name ),
                                     engine$defs() ), function( g ) g$gate.name, character( 1 ) )
            sources <- c( "Choose" = "",
                          stats::setNames( paste0( "gate:", gates ), paste( "Gate", gates ) ),
                          stats::setNames( paste0( "population:", population.keys( engine$defs() ) ),
                                           paste( "Population", population.keys( engine$defs() ) ) ) )
            tags$details(
                tags$summary( title ),
                radioButtons( ids( "shape" ), "Boundary", c( "Straight" = "straight", "Sloped" = "sloped" ),
                              value( "boundary.shape" ), inline = TRUE ),
                numericInput( ids( "fixed_threshold" ), "Manual threshold (display units)", value( "fixed.threshold" ), step = 0.001 ),
                numericInput( ids( "axis_lo" ), "Search from (display units)", value( "axis.lo" ), min = 0, max = 1, step = 0.01 ),
                numericInput( ids( "axis_hi" ), "Search to (display units)", value( "axis.hi" ), min = 0, max = 1, step = 0.01 ),
                numericInput( ids( "tail_fraction" ), "Tail fraction of this gate (tail, robust_tail, positive_tail, blend, upper_edge, sloped boundary)",
                              value( "tail.fraction" ), min = 0, max = 0.5, step = 1e-4 ),
                hint( sprintf( "0.01 is 1%%. Empty: the value of the whole model, %s now (Train page).",
                               percent.text( rv$model$application$tail.fraction %||% ag.defaults$tail.fraction ) ) ),
                selectInput( ids( "mixture" ), "Populations in the mixture (mixture algorithm)",
                             c( "2" = "2", "3, cut above the lowest" = "3.lower", "3, cut below the highest" = "3.upper",
                                "3, cut between lowest and highest" = "3.outer",
                                "2, dim and bright cells" = "2.separate", "2, naive and memory cells" = "2.naive" ), value( "mixture" ) ),
                numericInput( ids( "threshold_factor" ), "Threshold factor (raw units)", value( "threshold.factor" ), min = 0, step = 0.05 ),
                selectInput( ids( "rep" ), "Replicate from (replicate algorithm)", sources, value( "replicate" ) ),
                selectInput( ids( "repalg" ), "Algorithm on the population", setdiff( ag.threshold.algorithms, "replicate" ),
                             value( "replicate.algorithm" ) ) )
        }

        output$editor <- renderUI( {
            f <- form()
            if ( is.null( f ) ) return( hint( "Select a gate, or add a new one." ) )
            all.defs <- engine$defs()
            excluded <- if ( is.null( f$old.name ) ) character( 0 ) else drop.gate( rv$model, f$old.name )$removed
            others <- Filter( function( g ) !( g$gate.name %in% excluded ), all.defs )
            parents <- c( "All events" = "", population.keys( others ) )
            chans <- engine$channels()
            type <- f$type
            algorithms <- function( current ) {
                a <- ag.algorithms.by.type[[ type ]]
                if ( !identical( current, "imported" ) ) a <- setdiff( a, "imported" )
                a
            }
            pop.inputs <- lapply( form.regions( type ), function( r )
                textInput( paste0( ns( "ed_pop_" ), region.id( r ) ), region.labels[[ r ]], f$populations[[ r ]] %||% "" ) )
            tagList(
                tags$b( if ( is.null( f$old.name ) ) "New gate" else f$old.name ),
                textInput( ns( "ed_name" ), "Name", f$name ),
                selectInput( ns( "ed_type" ), "Type", gate.type.choices(), type ),
                selectInput( ns( "ed_parent" ), "Parent population", parents, f$parent ),
                if ( type == "replicate" ) selectInput( ns( "ed_origin" ), "Copy of gate",
                    setdiff( vapply( others, function( g ) g$gate.name, character( 1 ) ), f$old.name ), f$origin )
                else tagList(
                    selectInput( ns( "ed_x" ), if ( type == "1dsep" ) "Threshold channel" else "X channel", chans, f$x ),
                    selectInput( ns( "ed_y" ), if ( type == "1dsep" ) "Shown against (optional)" else "Y channel",
                                 if ( type %in% c( "1dsep", "free" ) ) c( "None" = "", chans ) else chans, f$y ),
                    if ( type == "1dsep" ) radioButtons( ns( "ed_sep" ), "Threshold channel on the", c( "x axis" = "x", "y axis" = "y" ),
                                                         f$sep.axis, inline = TRUE ),
                    if ( type == "2dsep" ) tagList(
                        selectInput( ns( "ed_alg_x" ), "Algorithm, X", algorithms( f$algorithm.x ), f$algorithm.x ),
                        selectInput( ns( "ed_alg_y" ), "Algorithm, Y", algorithms( f$algorithm.y ), f$algorithm.y ) )
                    else selectInput( ns( "ed_alg" ), "Algorithm", algorithms( f$algorithm ), f$algorithm ),
                    tags$label( "Populations" ),
                    if ( type == "2dsep" ) p( class = "row-editor-hint",
                        "Give quadrants the same name to join them; leave a name empty to leave the quadrant out." ),
                    pop.inputs,
                    if ( type == "1dsep" ) threshold.fields( f, "x", "Threshold settings" ),
                    if ( type == "2dsep" ) tagList( threshold.fields( f, "x", "X threshold settings" ),
                                                    threshold.fields( f, "y", "Y threshold settings" ) ),
                    if ( type %in% ag.threshold.types ) radioButtons( ns( "ed_slope_neg" ), "Sloped boundary traces",
                        c( "Main population" = "main", "Rare population" = "rare",
                           "Each side of the other marker" = "split",
                           "Each side, or the gap where one side lacks the negatives" = "auto",
                           "Along the gap between the populations" = "gap" ), f$slope.negatives, inline = TRUE ),
                    if ( type == "singlets" ) numericInput( ns( "ed_width" ), "Band half-width (robust SDs)", f$width.sd, min = 0.5, step = 0.5 ),
                    if ( type == "free" ) tagList(
                        selectInput( ns( "ed_debris" ), "Debris cut algorithm (cells)",
                                     c( "Default" = "", setdiff( ag.threshold.algorithms, "replicate" ) ), f$debris.algorithm ),
                        numericInput( ns( "ed_edge" ), "Edge density (cells)", f$edge.density, min = 0, step = 0.001 ),
                        numericInput( ns( "ed_threshold_factor_x" ), "Factor on the debris cut (cells, not_debris)",
                                      f$threshold.factor.x, min = 0, step = 0.05 ),
                        numericInput( ns( "ed_fsc_weight" ), "Forward-scatter weight of the debris curve (not_debris)",
                                      f$debris.fsc.weight, min = ag.defaults$debris.fsc.weight.range[ 1 ],
                                      max = ag.defaults$debris.fsc.weight.range[ 2 ], step = 0.05 ),
                        checkboxInput( ns( "ed_debris_majority" ),
                                       "Corner population is the majority; keep the minority above it (not_debris)",
                                       isTRUE( f$debris.majority ) ) ) ),
                radioButtons( ns( "ed_mode" ), "On each sample", c( "Fixed boundary" = "fixed", "Recalculate" = "recalculate" ),
                              f$mode, inline = TRUE )
            )
        } )

        observeEvent( input$apply, engine$run.step( "Gates", {
            if ( is.null( form() ) ) stop( "Select a gate, or press New gate.", call. = FALSE )
            v <- collect.form()
            old <- if ( !is.null( v$old.name ) ) engine$by.name()[[ v$old.name ]]
            g <- give.landmarks( gate.from.form( v, old ), rv$model$channel.map, rv$fcs.setup$fcs.panel,
                                 rv$model$metadata$species %||% rv$species )
            engine$recompute( put.gate( rv$model, g, v$old.name, mode = v$mode ) )
            rv$proposals <- NULL
            rv$selected <- g$gate.name
            message( sprintf( "Gate '%s' %s.", g$gate.name, if ( is.null( old ) ) "added" else "changed" ) )
        } ) )
        observeEvent( input$recommend, engine$run.step( "Recommended algorithm", {
            if ( is.null( form() ) ) stop( "Select a gate, or press New gate.", call. = FALSE )
            v <- collect.form()
            if ( !( v$type %in% ag.threshold.types ) ) stop( "Algorithms are recommended for threshold gates only.", call. = FALSE )
            for ( key in c( "algorithm", "algorithm.x", "algorithm.y" ) )
                if ( v[[ key ]] %in% c( "replicate", "imported" ) ) v[[ key ]] <- "blend"
            old <- if ( !is.null( v$old.name ) ) engine$by.name()[[ v$old.name ]]
            chosen <- recommend.algorithm( gate.from.form( v, old ), engine$defs(), rv$model$channel.map,
                                           species = rv$model$metadata$species %||% rv$species )
            form( c( gate.form.values( chosen$gate.def, v$mode ), list( old.name = v$old.name ) ) )
            text <- paste( "Press Apply to use:", paste( chosen$reason, collapse = "; " ) )
            message( text )
            showNotification( text, type = "message", duration = 10 )
        } ) )
    } )
}
