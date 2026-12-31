# setup_page.R
#
# Setup page: four ways to make gates, chosen with the switch at the top.
#   Auto     populations the panel can gate, from the cell type database, and
#            populations of the user's own (setup_auto.R)
#   Draw     polygons, rectangles and quadrants on the training events
#            (setup_draw.R)
#   Convert  the gates of a FlowJo workspace (setup_convert.R)
#   Load     an .agmodel file (setup_load.R)
# Below them, whichever is chosen: the gates so far with a figure of the
# selected one, and the calculated gates proposed for those drawn or
# imported.

setup.modes <- list(
    auto    = c( "Auto", "Gate every population the panel allows, and add your own" ),
    draw    = c( "Draw", "Draw polygons, rectangles and quadrants" ),
    convert = c( "Convert", "Turn a FlowJo workspace into calculated gates" ),
    load    = c( "Load", "Open an .agmodel file" ) )

setup.page.ui <- function( id, saved = NULL ) {
    ns <- NS( id )
    panel <- function( mode, ui ) conditionalPanel( sprintf( "input.mode == '%s'", mode ), ns = ns, ui )
    div( class = "ag-main",
         div( class = "ag-card ag-switch",
              radioButtons( ns( "mode" ), NULL, inline = TRUE, selected = saved$mode %||% "auto",
                            choiceValues = names( setup.modes ),
                            choiceNames = unname( lapply( setup.modes, function( m ) tagList( tags$b( m[ 1L ] ), tags$small( m[ 2L ] ) ) ) ) ) ),
         panel( "auto", setup.auto.ui( ns( "auto" ), saved$species, saved$sample, saved$tissue, saved$separator ) ),
         panel( "draw", setup.draw.ui( ns( "draw" ), saved$species ) ),
         panel( "convert", setup.convert.ui( ns( "convert" ), saved$convert, saved$species ) ),
         panel( "load", setup.load.ui( ns( "load" ), saved$load ) ),
         div( class = "ag-columns",
              div( class = "ag-wide",
                   page.card( "Gates", dot = "dot-green",
                              div( class = "tbl-toolbar",
                                   actionButton( ns( "delete" ), "Delete the selected gate", class = "btn-tool-danger" ),
                                   actionButton( ns( "clear" ), "Delete all", class = "btn-tool-danger" ),
                                   actionButton( ns( "propose" ), "Propose conversions", class = "btn-tool",
                                                 title = "Find a calculated gate for each gate that is still as drawn" ) ),
                              table.frame( ns( "gates" ), "ag-resizable-tall" ) ),
                   conditionalPanel( "output.proposed", ns = ns,
                       page.card( "Proposed conversions", dot = "dot-amber",
                                  div( class = "tbl-toolbar",
                                       actionButton( ns( "accept_all" ), "Convert all", class = "btn-ag-primary btn-inline" ),
                                       actionButton( ns( "accept" ), "Convert selected", class = "btn-tool" ),
                                       actionButton( ns( "keep" ), "Keep selected as drawn", class = "btn-tool" ) ),
                                  table.frame( ns( "proposals" ) ),
                                  hint( paste( "Agreement is the overlap (F1 score, 1 is identical) between the cells the drawn gate selects and those",
                                               "the calculated gate selects. Rows below 0.8 are marked: look at both figures before converting." ) ) ) ) ),
              div( class = "ag-side",
                   page.card( "Selected gate",
                              plotOutput( ns( "figure" ), height = "390px" ),
                              conditionalPanel( "output.has_proposal", ns = ns,
                                                div( class = "ag-subhead", "Proposed instead" ),
                                                plotOutput( ns( "figure_proposed" ), height = "390px" ),
                                                textOutput( ns( "reason" ) ) ) ) ) )
    )
}

setup.page.server <- function( id, engine, saved = NULL, kept = NULL ) {
    moduleServer( id, function( input, output, session ) {
        rv <- engine$rv
        ns <- session$ns
        gate.list.server( input, output, session, "gates", engine )

        # Puts new gates in the model: after those there, or in their place.
        put <- function( gate.defs, replace ) {
            if ( replace ) engine$replace.gates( new.agmodel( gate.defs ) ) else engine$set.model( add.gates( rv$model, gate.defs ) )
            rv$selected <- gate.defs[[ 1L ]]$gate.name
        }

        auto <- setup.auto.server( "auto", engine, saved = saved$plan )
        setup.draw.server( "draw", engine, put = put )
        convert <- setup.convert.server( "convert", engine, put = put, use.plan = function( plan ) {
            auto$plan( plan )
            updateRadioButtons( session, "mode", selected = "auto" )
        } )
        load <- setup.load.server( "load", engine )
        observe( kept$setup <- list( mode = input$mode, species = rv$species, species.for = rv$species.for, tissue = rv$tissue, tissue.for = rv$tissue.for,
                                     separator = rv$separator,
                                     plan = auto$plans(), sample = auto$sample(), convert = convert(), load = load() ) )

        # ---- Gates ----
        observeEvent( input$delete, {
            if ( is.null( rv$selected ) ) return()
            confirm.delete( session, engine, rv$selected )
        } )
        observeEvent( input$confirm_delete, delete.selected( engine ) )
        observeEvent( input$clear, if ( length( engine$defs() ) ) showModal( modalDialog(
            title = "Delete every gate?", "Undo, at the top of the page, brings them back.",
            footer = tagList( modalButton( "Cancel" ), actionButton( ns( "confirm_clear" ), "Delete all", class = "btn-danger" ) ) ) ) )
        observeEvent( input$confirm_clear, {
            removeModal()
            engine$run.step( "Gates", engine$replace.gates( new.agmodel( list() ) ) )
        } )
        output$figure <- renderPlot( {
            validate( need( length( engine$defs() ) > 0L, "The gates you make appear here." ),
                      need( rv$selected, "Select a gate in the list." ) )
            fig <- engine$figure( rv$selected )
            validate( need( !is.null( fig ), sprintf( "This gate has no boundary. %s", rv$result$status[[ rv$selected ]]$message %||% "" ) ) )
            fig
        }, res = 80 )

        # ---- Proposals ----
        observeEvent( input$propose, engine$run.step( "Proposed conversions", engine$propose() ) )
        output$proposed <- reactive( !is.null( rv$proposals ) )
        output$has_proposal <- reactive( isTRUE( rv$selected %in% rv$proposals$table$gate ) )
        for ( name in c( "proposed", "has_proposal" ) ) outputOptions( output, name, suspendWhenHidden = FALSE )
        output$proposals <- DT::renderDT( {
            p <- rv$proposals$table
            req( p )
            both <- function( a, b ) ifelse( is.na( b ), a, paste( a, b, sep = " / " ) )
            agreement <- ifelse( is.na( p$agreement ), chip( "not scored", "plain" ),
                                 chip( sprintf( "%.2f", p$agreement ), ifelse( p$agreement < 0.8, "check", "good" ) ) )
            plain.table( data.frame( gate = htmltools::htmlEscape( p$gate ), `drawn as` = p$imported.type, `becomes` = p$type,
                                     algorithm = both( p$algorithm.x, p$algorithm.y ), agreement = agreement,
                                     why = htmltools::htmlEscape( both( p$reason.x, p$reason.y ) ), check.names = FALSE, stringsAsFactors = FALSE ),
                         selection = "multiple", escape = FALSE )
        } )
        chosen <- reactive( rv$proposals$table$gate[ input$proposals_rows_selected ] )
        observeEvent( input$proposals_rows_selected, {
            name <- utils::tail( chosen(), 1L )
            if ( length( name ) ) rv$selected <- name
        } )
        observeEvent( input$accept_all, engine$run.step( "Proposed conversions", engine$accept( rv$proposals$table$gate ) ) )
        observeEvent( input$accept, engine$run.step( "Proposed conversions", engine$accept( chosen() ) ) )
        observeEvent( input$keep, {
            p <- rv$proposals
            p$table <- p$table[ !( p$table$gate %in% chosen() ), , drop = FALSE ]
            rv$proposals <- if ( nrow( p$table ) ) p
        } )
        output$figure_proposed <- renderPlot( {
            req( rv$selected %in% rv$proposals$table$gate )
            fig <- engine$figure( rv$selected, rv$proposals$definitions, rv$proposals$result )
            validate( need( !is.null( fig ), "The proposed gate could not be calculated on these events; keep this one as drawn." ) )
            fig
        }, res = 80 )
        output$reason <- renderText( {
            p <- rv$proposals$table
            p <- p[ p$gate %in% rv$selected, , drop = FALSE ]
            req( nrow( p ) == 1L )
            paste( stats::na.omit( c( p$reason.x, p$reason.y ) ), collapse = " / " )
        } )
    } )
}

# ---- Species ----
# The species of the samples, shown wherever cell type definitions are used;
# every place shows and sets the same value (`rv$species`).

species.choices <- c( human = "Human", mouse = "Mouse" )

species.field <- function( ns, selected = NULL, label = NULL )
    radioButtons( ns( "species" ), label, inline = TRUE, selected = selected %||% "human",
                  choiceValues = names( species.choices ), choiceNames = unname( species.choices ) )

species.server <- function( input, session, engine ) {
    rv <- engine$rv
    observeEvent( input$species, if ( !identical( input$species, rv$species ) ) rv$species <- input$species, ignoreInit = TRUE )
    observeEvent( rv$species, if ( !identical( isolate( input$species ), rv$species ) )
        updateRadioButtons( session, "species", selected = rv$species ) )
}

# What the markers say about the species, in a sentence.
species.reason <- function( detected ) {
    if ( is.null( detected ) ) return( "" )
    if ( is.na( detected$species ) ) return( "The markers do not tell the species: please choose it." )
    markers <- detected[[ detected$species ]]
    sprintf( "The markers look %s: %s%s.", detected$species, paste( utils::head( markers, 6L ), collapse = ", " ),
             if ( length( markers ) > 6L ) sprintf( " and %d more", length( markers ) - 6L ) else "" )
}

# ---- Tissues ----
# The tissues of the samples decide which tissue-resident cell types are listed
# (`rv$tissue`).

tissue.choices <- function() stats::setNames( c( names( ag.tissue.words ), "Tissue" ), c( names( ag.tissue.words ), "Other tissue" ) )

# Where the file and sample names mention a tissue, in a sentence.
tissue.reason <- function( found ) {
    if ( length( found ) == 0L ) return( "The file names mention no tissue." )
    sprintf( "Named in the files: %s.", paste( sprintf( "%s (%s%s)", names( found ), vapply( found, `[`, "", 1L ),
                                                        ifelse( lengths( found ) > 1L, sprintf( " and %d more", lengths( found ) - 1L ), "" ) ), collapse = ", " ) )
}

# ---- Deleting a gate ----
# Shared by the Setup and Hierarchy pages.

confirm.delete <- function( session, engine, name ) {
    d <- drop.gate( engine$rv$model, name )
    showModal( modalDialog(
        title = "Delete the gate?",
        p( sprintf( "%s will be deleted.", paste( d$removed, collapse = ", " ) ) ),
        if ( length( d$broken ) )
            p( sprintf( "These gates take their threshold from a deleted one and will not be calculated: %s.", paste( d$broken, collapse = ", " ) ) ),
        footer = tagList( modalButton( "Cancel" ), actionButton( session$ns( "confirm_delete" ), "Delete", class = "btn-danger" ) ) ) )
}

delete.selected <- function( engine ) {
    removeModal()
    engine$run.step( "Gates", {
        d <- drop.gate( engine$rv$model, engine$rv$selected )
        engine$rv$proposals <- NULL
        engine$recompute( d$model )
        message( sprintf( "Deleted %s.", paste( d$removed, collapse = ", " ) ) )
    } )
}

# ---- Channel matching ----
# The table that matches the channels of a workspace or model to the panel,
# with a drop-down in each row.

match.table.ui <- function( ns )
    tagList( div( class = "tbl-toolbar",
                  checkboxInput( ns( "only_open" ), "Show only the rows to check", FALSE ),
                  actionButton( ns( "drop_open" ), "Drop all unmatched", class = "btn-tool" ) ),
             table.frame( ns( "matches" ) ) )

# `matches`: reactive data.frame with name, label, match, method and note;
# `sure`: the methods that need no check.  Returns a reactive of the chosen
# antigens (named by `name`, NA for a dropped channel, "" while open).
match.table.server <- function( input, output, session, engine, matches, sure ) {
    chosen <- reactiveVal( character( 0 ) )
    shown <- reactiveVal( 0L )
    observeEvent( matches(), {
        m <- matches()
        chosen( stats::setNames( ifelse( is.na( m$match ), "", m$match ), m$name ) )
        shown( shown() + 1L )
    }, ignoreNULL = FALSE )
    output$matches <- DT::renderDT( {
        m <- matches()
        shown()
        req( m )
        now <- isolate( chosen() )[ m$name ]
        open <- !is.na( now ) & ( now == "" | ( now == m$match & !( m$method %in% sure ) ) ) %in% TRUE
        rows <- if ( isTRUE( input$only_open ) ) which( open ) else seq_len( nrow( m ) )
        esc <- htmltools::htmlEscape
        options <- engine$gated.channels()
        select <- vapply( rows, function( i ) {
            value <- if ( is.na( now[ i ] ) ) "(drop)" else now[ i ]
            values <- c( "", unname( options ), "(drop)" )
            labels <- c( "(choose)", names( options ), "(drop: leave out its gates)" )
            sprintf( "<select onchange=\"Shiny.setInputValue('%s', {row: %d, value: this.value}, {priority: 'event'})\">%s</select>",
                     session$ns( "match" ), i, paste( sprintf( "<option value=\"%s\"%s>%s</option>", esc( values, TRUE ),
                                                              ifelse( values == value, " selected", "" ), esc( labels ) ), collapse = "" ) )
        }, character( 1 ) )
        state <- ifelse( is.na( now ), "dropped", ifelse( now == "", "no match", ifelse( open, "check", "matched" ) ) )
        kind <- c( dropped = "plain", `no match` = "bad", check = "check", matched = "good" )[ state ]
        plain.table( data.frame( channel = esc( m$name[ rows ] ), label = esc( m$label[ rows ] ), `channel here` = select,
                                 match = chip( state, kind )[ rows ], note = esc( m$note[ rows ] ),
                                 check.names = FALSE, stringsAsFactors = FALSE ), escape = FALSE, options = list( dom = "ft" ) )
    }, server = FALSE )
    observeEvent( input$match, {
        now <- chosen()
        value <- input$match$value
        now[ as.integer( input$match$row ) ] <- if ( identical( value, "(drop)" ) ) NA_character_ else value
        chosen( now )
    } )
    observeEvent( input$drop_open, {
        now <- chosen()
        now[ now %in% "" ] <- NA_character_
        chosen( now )
        shown( shown() + 1L )
    } )
    chosen
}

match.problems <- function( chosen, unique.channels = FALSE ) {
    open <- names( chosen )[ chosen %in% "" ]
    twice <- unique( chosen[ !is.na( chosen ) & nzchar( chosen ) & duplicated( chosen ) ] )
    c( if ( length( open ) ) sprintf( "Choose a channel for, or drop: %s.", paste( open, collapse = ", " ) ),
       if ( unique.channels && length( twice ) ) sprintf( "Chosen more than once: %s.", paste( twice, collapse = ", " ) ) )
}
