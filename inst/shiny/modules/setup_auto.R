# setup_auto.R
#
# Auto: the populations of the cell type database that the panel can gate, for
# the species and tissues of the samples, are put in a gating plan, together with
# those they are gated from; the user adds populations of their own below any of
# them, and the plan is built into gates with the algorithm each marker's
# expected expression calls for.

# Signs offered between the markers of a channel that carries several.
separator.choices <- c( "_", "/", "+", ",", ";", "|", "-" )
names( separator.choices ) <- sprintf( "%s   (CD4%sIgM)", separator.choices, separator.choices )

# Each species has a plan of its own, so changing the species and back loses
# nothing.

setup.auto.ui <- function( id, species = NULL, sample = NULL, tissue = NULL, separator = NULL ) {
    ns <- NS( id )
    tagList(
        page.card( "Species, tissues and stacked markers", species.field( ns, species ),
                   hint( textOutput( ns( "species_reason" ), inline = TRUE ) ),
                   hint( "Chooses the cell type definitions and the marker expression expected of them. The two species have separate plans." ),
                   selectizeInput( ns( "tissue" ), "Tissues of the samples", tissue.choices(), selected = tissue, multiple = TRUE,
                                   width = "100%", options = list( placeholder = "None chosen" ) ),
                   hint( textOutput( ns( "tissue_reason" ), inline = TRUE ) ),
                   hint( "Cell types that live in one tissue, such as microglia in the brain, are listed only when it is chosen." ),
                   selectInput( ns( "separator" ), "Stacked markers written with", choices = separator.choices, selected = separator %||% "_",
                                width = "220px", selectize = FALSE ),
                   hint( textOutput( ns( "stacked" ), inline = TRUE ) ),
                   hint( "For panels with several markers on one fluorophore, told apart by the cells they are on. Choose the sign between them in the antigen names. Names such as PD-1 and F4/80 stay whole." ),
                   conditionalPanel( "input.species == 'human'", ns = ns,
                       radioButtons( ns( "sample" ), "Sample type", inline = TRUE, selected = sample %||% "default",
                                     choiceValues = c( "default", "whole blood" ), choiceNames = c( "PBMC or other", "Whole blood" ) ),
                       hint( "Whole blood keeps granulocytes in the Cells gate, also those smaller than lymphocytes. In other samples this lets debris in." ) ) ),
        div( class = "ag-columns",
             div( class = "ag-wide",
                  page.card( textOutput( ns( "can_title" ), inline = TRUE ),
                             div( class = "tbl-toolbar",
                                  actionButton( ns( "add_all" ), "Add all", class = "btn-ag-primary btn-inline" ),
                                  actionButton( ns( "add" ), "Add selected", class = "btn-tool" ) ),
                             conditionalPanel( "output.has_presets", ns = ns,
                                 div( class = "ag-form-row",
                                      selectizeInput( ns( "preset" ), "Presets for the tissues", NULL, multiple = TRUE, width = "360px",
                                                      options = list( placeholder = "Pick one or more" ) ),
                                      actionButton( ns( "add_preset" ), "Add presets", class = "btn-ag-primary btn-inline", style = "margin-bottom: 8px" ) ),
                                 hint( textOutput( ns( "preset_text" ), inline = TRUE ) ) ),
                             table.frame( ns( "can" ) ),
                             hint( "Definitions come from the cell type database shared with Honeychrome. The populations they are gated from are added with them." ) ) ),
             div( class = "ag-wide",
                  page.card( textOutput( ns( "plan_title" ), inline = TRUE ), dot = "dot-green",
                             div( class = "tbl-toolbar",
                                  actionButton( ns( "build" ), "Build the gates", class = "btn-ag-primary btn-inline" ),
                                  actionButton( ns( "remove" ), "Remove selected", class = "btn-tool-danger" ),
                                  actionButton( ns( "clear" ), "Empty the plan", class = "btn-tool-danger" ) ),
                             table.frame( ns( "plan" ) ),
                             hint( "Double-click the markers to change a definition: + above the threshold, - below it, hi the brighter part of the positive cells, dim below that part." ),
                             div( class = "ag-subhead", "Add a population of your own" ),
                             div( class = "ag-form-row",
                                  textInput( ns( "name" ), "Name", width = "180px" ),
                                  selectizeInput( ns( "parent" ), "Gated from", NULL, width = "220px" ),
                                  selectizeInput( ns( "positive" ), "Positive (+)", NULL, multiple = TRUE, width = "170px" ),
                                  selectizeInput( ns( "negative" ), "Negative (-)", NULL, multiple = TRUE, width = "170px" ),
                                  selectizeInput( ns( "high" ), "Bright (hi)", NULL, multiple = TRUE, width = "140px" ),
                                  selectizeInput( ns( "dim" ), "Dim (dim)", NULL, multiple = TRUE, width = "140px" ),
                                  actionButton( ns( "add_own" ), "Add to the plan", class = "btn-tool", style = "margin-bottom: 8px" ) ) ) )
         )
    )
}

# The channels read as carrying several markers, in a sentence.
stacked.text <- function( stacked ) {
    if ( length( stacked ) == 0L ) return( "No channel with several markers." )
    sprintf( "%d channel%s with several markers: %s.", length( stacked ), if ( length( stacked ) == 1L ) "" else "s", paste( stacked, collapse = ", " ) )
}

# What the chosen presets add, and what the panel lacks markers for.
preset.text <- function( presets ) {
    populations <- function( column ) unique( unlist( strsplit( presets[[ column ]], ";", fixed = TRUE ) ) )
    out <- sprintf( "Adds %s.", paste( populations( "populations" ), collapse = ", " ) )
    left <- populations( "not.gated" )
    if ( length( left ) ) out <- sprintf( "%s No markers for %s.", out, paste( left, collapse = ", " ) )
    sprintf( "%s Source: %s.", out, paste( unique( unlist( strsplit( presets$source, "; ", fixed = TRUE ) ) ), collapse = ", " ) )
}

setup.auto.server <- function( id, engine, saved = NULL ) {
    moduleServer( id, function( input, output, session ) {
        rv <- engine$rv
        plans <- reactiveVal( stats::setNames( as.list( saved )[ names( species.choices ) ], names( species.choices ) ) )
        plan <- function( value ) {
            if ( missing( value ) ) return( plans()[[ rv$species ]] )
            all <- plans()
            all[ rv$species ] <- list( value )
            plans( all )
        }
        species.server( input, session, engine )
        output$species_reason <- renderText( species.reason( rv$detected ) )
        observeEvent( input$tissue, if ( !identical( input$tissue, rv$tissue ) ) rv$tissue <- input$tissue, ignoreInit = TRUE, ignoreNULL = FALSE )
        observeEvent( rv$tissue, if ( !setequal( isolate( input$tissue ), rv$tissue ) )
            updateSelectizeInput( session, "tissue", selected = rv$tissue %||% character( 0 ) ), ignoreNULL = FALSE )
        output$tissue_reason <- renderText( if ( !is.null( rv$fcs.setup ) ) tissue.reason( rv$named.tissues ) )
        map <- engine$channel.map
        panel <- function() rv$fcs.setup$fcs.panel

        observeEvent( input$separator, if ( !identical( input$separator, rv$separator ) )
            engine$run.step( "Stacked markers", engine$use.separator( input$separator ) ), ignoreInit = TRUE )
        observeEvent( rv$separator, if ( !identical( isolate( input$separator ), rv$separator ) )
            updateSelectInput( session, "separator", choices = c( separator.choices, setdiff( rv$separator, separator.choices ) ), selected = rv$separator ) )
        output$stacked <- renderText( if ( !is.null( rv$fcs.setup ) ) stacked.text( several.markers( map(), panel() ) ) )

        can <- reactive( {
            req( rv$fcs.setup )
            tbl <- gateable.populations( map(), panel(), species = rv$species, tissue = rv$tissue )
            db <- gating.database( rv$species )
            tbl[ order( match( tbl$cell_type, db$cell_type ) ), , drop = FALSE ]
        } )
        output$can_title <- renderText(
            if ( is.null( rv$fcs.setup ) ) "Populations this panel can gate" else sprintf( "Populations this panel can gate (%d)", nrow( can() ) ) )
        output$can <- DT::renderDT( {
            validate( need( !is.null( rv$fcs.setup ), "Load an experiment on the Data page." ) )
            tbl <- can()
            validate( need( nrow( tbl ) > 0L, if ( nrow( gating.database( rv$species ) ) )
                sprintf( "This panel can gate none of the %s populations of the cell type database. Add your own to the plan.", rv$species ) else
                sprintf( "The cell type database has no gating definitions for %s yet. Add your own populations to the plan.", rv$species ) ) )
            planned <- tbl$cell_type %in% plan()$cell_type
            plain.table( data.frame( population = htmltools::htmlEscape( tbl$cell_type ), `gated from` = htmltools::htmlEscape( tbl$parent ),
                                     markers = tbl$gate_markers, plan = chip( ifelse( planned, "in the plan", "" ), "good" ),
                                     check.names = FALSE, stringsAsFactors = FALSE ),
                         escape = FALSE, selection = "multiple", options = list( dom = "ft" ) )
        }, server = FALSE )

        add <- function( types ) engine$run.step( "Gating plan", {
            engine$need.experiment()
            if ( length( types ) == 0L ) stop( "Select the populations or presets to add.", call. = FALSE )
            plan( plan.add.populations( plan(), types, map(), panel(), species = rv$species ) )
        } )
        observeEvent( input$add_all, add( if ( !is.null( rv$fcs.setup ) ) can()$cell_type ) )
        observeEvent( input$add, add( can()$cell_type[ input$can_rows_selected ] ) )

        # ---- Presets of the tissues ----
        presets <- reactive( {
            if ( is.null( rv$fcs.setup ) || length( rv$tissue ) == 0L ) return( NULL )
            tissue.presets( map(), panel(), species = rv$species, tissue = rv$tissue )
        } )
        output$has_presets <- reactive( NROW( presets() ) > 0L )
        outputOptions( output, "has_presets", suspendWhenHidden = FALSE )
        observeEvent( presets(), {
            p <- presets()
            if ( is.null( p ) ) p <- data.frame( preset = character( 0 ), tissue = character( 0 ) )
            kept <- intersect( isolate( input$preset ), p$preset )
            # The first preset of a tissue is the general one.
            new <- p$preset[ !duplicated( p$tissue ) & !( p$tissue %in% p$tissue[ p$preset %in% kept ] ) ]
            updateSelectizeInput( session, "preset", choices = lapply( split( p$preset, p$tissue ), as.list ), selected = c( kept, new ) )
        }, ignoreNULL = FALSE )
        output$preset_text <- renderText( {
            p <- presets()
            p <- p[ p$preset %in% input$preset, , drop = FALSE ]
            if ( NROW( p ) == 0L ) "Published strategies for the macrophages and other myeloid cells of the tissues chosen above." else preset.text( p )
        } )
        observeEvent( input$add_preset, {
            p <- presets()
            add( unique( unlist( strsplit( p$populations[ p$preset %in% input$preset ], ";", fixed = TRUE ) ) ) )
        } )

        output$plan_title <- renderText( sprintf( "Gating plan (%d populations)", NROW( plan() ) ) )
        output$plan <- DT::renderDT( {
            p <- plan()
            validate( need( NROW( p ) > 0L, "Add populations from the list, or your own." ) )
            depth <- lengths( strsplit( p$path, plan.sep, fixed = TRUE ) ) - 1L
            esc <- htmltools::htmlEscape
            DT::datatable( data.frame( population = sprintf( "<span style=\"padding-left: %.1fem\">%s</span>", depth, esc( p$population ) ),
                                       markers = esc( ifelse( is.na( p$gate_markers ), "", p$gate_markers ) ), note = esc( p$note ), stringsAsFactors = FALSE ),
                           rownames = FALSE, escape = FALSE, class = "stripe hover compact", selection = "multiple",
                           editable = list( target = "cell", disable = list( columns = c( 0L, 2L ) ) ),
                           options = list( dom = "ft", paging = FALSE, ordering = FALSE ) )
        }, server = FALSE )
        observeEvent( input$plan_cell_edit, engine$run.step( "Gating plan", {
            e <- input$plan_cell_edit
            p <- plan()
            text <- gsub( "[,[:space:]]*;[,[:space:]]*|,[[:space:]]*", ";", trimws( e$value ) )
            if ( !nzchar( text ) ) stop( "A population needs its markers.", call. = FALSE )
            if ( !grepl( "^(scatter:(cells|singlets|lymphocytes)|not .+|same)$", text ) ) parse.signs( sub( "^any ", "", text ) )
            p$gate_markers[ e$row ] <- text
            p$note[ e$row ] <- ""
            plan( p )
        } ) )
        observeEvent( input$remove, {
            p <- plan()
            if ( length( input$plan_rows_selected ) ) plan( plan.remove( p, p$path[ input$plan_rows_selected ] ) )
        } )
        observeEvent( input$clear, plan( NULL ) )

        # ---- The user's own populations ----
        observe( {
            p <- plan()
            choices <- c( "(all events)" = "(all events)", stats::setNames( p$path, p$path ) )
            at <- isolate( input$parent )
            picked <- p$path[ input$plan_rows_selected ]
            updateSelectizeInput( session, "parent", choices = choices, selected = if ( length( picked ) == 1L ) picked else
                if ( isTRUE( at %in% choices ) ) at else utils::tail( choices, 1L ) )
        } )
        observeEvent( rv$fcs.setup, {
            markers <- map()[ panel()$antigen[ panel()$type %in% c( "lineage", "activation" ) ] ]
            markers <- unique( unlist( strsplit( markers, "_", fixed = TRUE ), use.names = FALSE ) )
            for ( f in c( "positive", "negative", "high", "dim" ) ) updateSelectizeInput( session, f, choices = markers, selected = character( 0 ) )
        } )
        observeEvent( input$add_own, {
            ok <- engine$run.step( "Gating plan", {
                engine$need.experiment()
                parent <- if ( identical( input$parent, "(all events)" ) ) "" else input$parent
                plan( plan.add.own( plan(), input$name, parent, marker.signs( input$positive, input$negative, input$high, input$dim ) ) )
            } )
            if ( !ok ) return()
            updateTextInput( session, "name", value = "" )
            for ( f in c( "positive", "negative", "high", "dim" ) ) updateSelectizeInput( session, f, selected = character( 0 ) )
        } )

        # ---- Building ----
        build <- function() engine$run.step( "Building the gates", {
            engine$need.experiment()
            if ( NROW( plan() ) == 0L ) stop( "The plan is empty.", call. = FALSE )
            p <- plan()
            p$note <- ""
            model <- withProgress( message = "Choosing the algorithms", value = 0.3, build.gating.model( p, map(), panel(), species = rv$species,
                                                       sample = if ( rv$species == "human" ) input$sample %||% "default" else "default" ) )
            built <- attr( model, "plan" )
            attr( model, "plan" ) <- attr( model, "reason" ) <- NULL
            engine$replace.gates( model )
            plan( built[ , names( built ) != "gate" ] )
            rv$selected <- engine$defs()[[ 1L ]]$gate.name
            left <- built[ is.na( built$gate ), , drop = FALSE ]
            if ( nrow( left ) ) engine$note( "Not built", sprintf( "%s: %s", left$path, left$note ), "warning" )
        } )
        observeEvent( input$build, {
            n <- length( engine$defs() )
            if ( n == 0L || NROW( plan() ) == 0L ) return( build() )
            showModal( modalDialog( title = "Replace the gates?",
                sprintf( "Building the plan replaces the %d gate(s) there are now, with any change made to them. Undo brings them back.", n ),
                footer = tagList( modalButton( "Cancel" ), actionButton( session$ns( "confirm_build" ), "Build", class = "btn-ag-primary btn-inline" ) ) ) )
        } )
        observeEvent( input$confirm_build, { removeModal(); build() } )

        list( plan = plan, plans = plans, sample = reactive( input$sample ) )
    } )
}
