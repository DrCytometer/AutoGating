# gating_engine.R
#
# The state shared by the pages and the functions that change it: the
# experiment (fcs.setup), the parameters (ap), the pooled training events
# (ts), the gating model, the gating result of the model on the training
# events, the gate selected and the proposed conversions of drawn or
# imported gates, the species of the samples, with the marker list it was
# set for and what the markers say of it, the sign written between the markers of
# a channel that carries several, and their tissues, with the files they
# were set for and what the file names say of them, and the decisions on second
# cuts of time QC, with the folder they were made for.  The gates calculated in
# each batch belong to the model they were made from, and are dropped when it
# changes.  Every change to the model
# calculates the gates without a stored boundary on the training events; the
# previous models are kept for Undo.

# `note`: the notes panel's function; `saved`: the last session, whose model
# and transforms are taken up when the experiment is loaded.
gating.engine <- function( note, saved = list() ) {
    rv <- reactiveValues( fcs.setup = NULL, ap = NULL, ts = NULL, model = NULL, result = NULL,
                          batch.models = NULL, history = list(), selected = NULL, proposals = NULL,
                          species = saved$setup$species %||% "human", species.for = saved$setup$species.for,
                          detected = NULL, tissue = unlist( saved$setup$tissue ), tissue.for = unlist( saved$setup$tissue.for ),
                          named.tissues = NULL, second.cuts = saved$second.cuts, separator = saved$setup$separator %||% "_" )
    pending <- list( model = saved$model, transforms = saved$transforms )

    # Runs `expr`; its messages and warnings go to the notes and an error stops
    # only this step.  Returns whether it worked.
    run.step <- function( source, expr ) {
        lines <- character( 0 )
        warned <- FALSE
        ok <- withCallingHandlers(
            tryCatch( { expr; TRUE }, error = function( e ) {
                if ( !inherits( e, "shiny.silent.error" ) ) note( source, conditionMessage( e ), "error" )
                FALSE
            } ),
            message = function( m ) { lines <<- c( lines, conditionMessage( m ) ); invokeRestart( "muffleMessage" ) },
            warning = function( w ) {
                lines <<- c( lines, conditionMessage( w ) )
                warned <<- TRUE
                invokeRestart( "muffleWarning" )
            } )
        note( source, lines, if ( warned ) "warning" else "message" )
        invisible( ok )
    }

    need.experiment <- function()
        if ( is.null( rv$fcs.setup ) ) stop( "Load an experiment on the Data page first.", call. = FALSE )

    defs <- function() rv$model$gate.definitions %||% list()
    by.name <- function() gates.by.name( defs() )
    data.transforms <- function() { p <- rv$fcs.setup$ap$transform.params; p[ lengths( p ) > 0L ] }

    # Status flags recorded in the model shown with the gating result.
    with.flags <- function( result, model ) {
        for ( g in names( result$status ) ) {
            st <- model$training.summary$gate_status[[ g ]]
            if ( is.null( st ) ) next
            result$status[[ g ]]$flag <- st$flag
            result$status[[ g ]]$message <- st$message
        }
        result
    }

    recompute <- function( model, history = TRUE ) {
        # A model made from marker names is checked with its own populations
        # when all of it is trained; single gates are calculated as they are set.
        check <- isTRUE( model$metadata$backgating ) && length( model$trained.boundaries ) == 0L
        untrained <- setdiff( names( gates.by.name( model$gate.definitions ) ), names( model$trained.boundaries ) )
        model$gate.definitions <- without.control.thresholds( model$gate.definitions, untrained )
        model$boundary.corrections <- NULL
        result <- withProgress( message = if ( check ) "Calculating and checking gates" else "Calculating gates", value = 0.5, {
            if ( check ) {
                checked <- backgate( model, rv$ts$data, borrow.below = rv$ap$borrow.below %||% 0L,
                                     tissue = rv$ts$tissue, sample = rv$ts$sample )
                model <- checked$model
                report.moves( checked$moves )
                checked$result
            } else train.boundaries( model$gate.definitions, rv$ts$data, done = model$trained.boundaries,
                                     transforms = model$transforms, borrow.below = rv$ap$borrow.below %||% 0L, tissue = rv$ts$tissue,
                                     tail.fraction = model$application$tail.fraction, sample = rv$ts$sample )
        } )
        set <- apply.control.thresholds( model, result, untrained, rv$fcs.setup, rv$ap, rv$ts )
        corrected <- record.boundary.corrections( set$model, set$result, rv$ts )
        model <- corrected$model
        result <- corrected$result
        model <- suppressMessages( flag.dependents( flag.one.sided( record.training( model, result, rv$ts ), result, rv$ts$data ) ) )
        if ( history && !is.null( rv$model ) )
            rv$history <- c( utils::tail( rv$history, 19L ), list( rv$model ) )
        rv$model <- model
        rv$batch.models <- NULL
        rv$result <- with.flags( result, model )
        if ( !( ( rv$selected %||% "" ) %in% names( gates.by.name( model$gate.definitions ) ) ) ) rv$selected <- NULL
        for ( g in names( result$status ) ) {
            st <- result$status[[ g ]]
            if ( isTRUE( st$flag %in% c( "failed", "skipped" ) ) ) message( sprintf( "Gate '%s': %s", g, st$message ) )
        }
    }

    set.model <- function( model, history = TRUE ) {
        prepared <- prepare.model( model, rv$fcs.setup )
        for ( msg in prepared$messages ) message( msg )
        recompute( prepared$model, history )
        rv$proposals <- NULL
    }

    # New gates in place of all those there keep the strictness and the boundary
    # correction that were set.
    replace.gates <- function( model ) {
        for ( key in c( "tail.fraction", "boundary.correction" ) ) model$application[[ key ]] <- rv$model$application[[ key ]]
        set.model( model )
    }

    # Sets the tail fraction of every gate without one of its own.
    change.strictness <- function( tail.fraction ) {
        model <- set.tail.fraction( rv$model, tail.fraction )
        if ( identical( model, rv$model ) ) return( message( "The gates use this tail fraction already." ) )
        recompute( model )
        rv$proposals <- NULL
        shown <- gate.tail.fractions( rv$model )
        own <- unique( shown$gate[ shown$used & shown$source == "gate" ] )
        message( sprintf( "Tail fraction set to %s and every gate calculated again.", percent.text( model$application$tail.fraction ) ) )
        if ( length( own ) ) message( sprintf( "%d gate(s) keep a value of their own: %s.", length( own ), paste( own, collapse = ", " ) ) )
    }

    # Switches the correction of the cells near a lineage threshold; the thresholds stay.
    change.correction <- function( correct ) {
        recompute( set.boundary.correction( rv$model, correct ) )
        message( if ( correct ) "Boundary correction switched on." else "Boundary correction switched off." )
    }

    sample.training <- function() {
        ts <- training.set( rv$fcs.setup, rv$ap )
        for ( msg in ts$messages ) message( msg )
        rv$ts <- ts
        message( sprintf( "%s training events from %d sample(s).", format( length( ts$rows ), big.mark = "," ), length( ts$samples ) ) )
    }

    # The markers of each channel; several on one channel are joined by "_".
    channel.map <- function() rv$fcs.setup$fcs.channel.map %||% rv$fcs.setup$fcs.marker

    # Reads the panel with `separator` between the markers of a channel that
    # carries several.  The gates stay; those made next use the new reading.
    # The species follows the markers read, unless none of them tells it.
    use.separator <- function( separator ) {
        check.separator( separator )
        rv$separator <- separator
        if ( is.null( rv$fcs.setup ) ) return( invisible() )
        fs <- rv$fcs.setup
        fs$ap$stacked.separator <- separator
        fs$fcs.channel.map <- panel.channel.map( fs$fcs.marker, fs$fcs.panel, separator )
        ap <- rv$ap
        ap$stacked.separator <- separator
        rv$ap <- ap
        rv$fcs.setup <- fs
        if ( !is.null( rv$model ) ) {
            model <- rv$model
            for ( ch in names( fs$fcs.channel.map ) ) model$channel.map[[ ch ]] <- fs$fcs.channel.map[[ ch ]]
            rv$model <- model
        }
        before <- rv$detected$species
        rv$detected <- detect.species( channel.map(), fs$fcs.panel )
        found <- rv$detected$species
        if ( !is.na( found ) && !identical( found, before ) ) rv$species <- found
    }

    # The species of a panel not seen before: that of the model in use, else the
    # one its markers point to.  With the same markers a choice made stays.
    start.species <- function( model ) {
        markers <- sort( unique( as.character( unlist( rv$fcs.setup$fcs.marker ) ) ) )
        rv$detected <- detect.species( channel.map(), rv$fcs.setup$fcs.panel )
        if ( identical( markers, rv$species.for ) ) return()
        known <- if ( length( model$gate.definitions ) ) model$metadata$species
        found <- if ( isTRUE( known %in% names( species.choices ) ) ) known else rv$detected$species
        if ( !is.na( found ) ) rv$species <- found
        rv$species.for <- markers
    }

    # The tissues of files not seen before are those their names mention.
    start.tissue <- function() {
        files <- as.character( rv$fcs.setup$fcs.sample.filename )
        samples <- as.character( rv$fcs.setup$fcs.sample )
        within <- mapply( grepl, samples, files, MoreArgs = list( fixed = TRUE ) )
        files <- unname( ifelse( within, files, paste( files, samples, sep = ": " ) ) )
        rv$named.tissues <- detect.tissue( files )
        if ( identical( files, rv$tissue.for ) ) return()
        rv$tissue <- names( rv$named.tissues )
        rv$tissue.for <- files
    }

    install.data <- function( fcs.setup, ap, model = NULL ) {
        model <- model %||% rv$model %||% pending$model
        for ( ch in names( pending$transforms ) ) {
            p <- pending$transforms[[ ch ]]
            if ( length( p ) && length( fcs.setup$ap$transform.params[[ ch ]] ) && !identical( p, fcs.setup$ap$transform.params[[ ch ]] ) )
                fcs.setup <- retransform.channel( fcs.setup, ch, p )
        }
        pending <<- list()
        rv$fcs.setup <- fcs.setup
        rv$ap <- ap
        rv$separator <- ap$stacked.separator %||% rv$separator
        sample.training()
        rv$history <- list()
        rv$proposals <- NULL
        if ( !is.null( model ) && length( missing.gate.channels( model$gate.definitions, colnames( fcs.setup$fcs.expr.data ) ) ) ) {
            message( "The gates in use have channels that are not in this experiment and were left out. ",
                     "Load their .agmodel file on the Setup page to match the channels." )
            model <- NULL
        }
        start.species( model )
        start.tissue()
        set.model( model %||% new.agmodel( list() ), history = FALSE )
    }

    # Reads the training events again with the second cut of time QC made for
    # `samples`; the scales in use stay.
    use.second.cuts <- function( samples ) {
        ap <- rv$ap
        ap$time.qc.second.cut <- samples
        fs <- setup.autogating( ap )
        params <- rv$fcs.setup$ap$transform.params
        for ( ch in names( params ) )
            if ( length( params[[ ch ]] ) && !identical( params[[ ch ]], fs$ap$transform.params[[ ch ]] ) )
                fs <- retransform.channel( fs, ch, params[[ ch ]] )
        install.data( fs, ap )
    }

    undo <- function() {
        if ( length( rv$history ) == 0L ) stop( "Nothing to undo.", call. = FALSE )
        previous <- rv$history[[ length( rv$history ) ]]
        rv$history <- rv$history[ -length( rv$history ) ]
        set.model( previous, history = FALSE )
    }

    # Takes a setup that differs in its transforms only.
    use.transforms <- function( fs ) {
        ts <- rv$ts
        ts$data <- fs$fcs.expr.data[ ts$rows, , drop = FALSE ]
        rv$fcs.setup <- fs
        rv$ts <- ts
        set.model( rv$model )
    }
    change.transform <- function( channel, params ) use.transforms( retransform.channel( rv$fcs.setup, channel, params ) )
    take.scales <- function( scales ) use.transforms( import.transform( rv$fcs.setup, scales ) )
    fit.scales <- function() use.transforms( auto.transform( rv$fcs.setup, model = rv$model ) )

    # The trainable gate the events support for each gate still as drawn, and
    # the gating of the training events with all of them.
    propose <- function() {
        need.experiment()
        drawn <- vapply( defs(), function( g ) identical( g$algorithm, "imported" ), logical( 1 ) )
        if ( !any( drawn ) ) stop( "Every gate is calculated already: there is nothing to convert.", call. = FALSE )
        names <- vapply( defs()[ drawn ], `[[`, "", "gate.name" )
        parts <- split( names, ( seq_along( names ) - 1L ) %/% max( 100L, ceiling( length( names ) / 5 ) ) )
        withProgress( message = "Finding calculated gates for the drawn ones", value = 0, {
            converted <- NULL
            for ( part in parts ) {
                setProgress( detail = sprintf( "%d of %d gates", match( part[ 1L ], names ) - 1L, length( names ) ) )
                now <- convert.imported.gates( defs(), rv$ts$data, data.transforms(), rv$fcs.setup$fcs.panel, gates = part,
                                               species = rv$species, tail.fraction = rv$model$application$tail.fraction )
                if ( is.null( converted ) ) converted <- now else {
                    at <- which( vapply( defs(), `[[`, "", "gate.name" ) %in% part )
                    converted$gate.definitions[ at ] <- now$gate.definitions[ at ]
                    converted$proposals <- rbind( converted$proposals, now$proposals )
                }
                incProgress( 0.9 / length( parts ) )
            }
            setProgress( detail = "calculating them" )
            result <- train.boundaries( converted$gate.definitions, rv$ts$data, transforms = rv$model$transforms,
                                        borrow.below = rv$ap$borrow.below %||% 0L, tail.fraction = rv$model$application$tail.fraction )
        } )
        # Gates without a threshold are scored on the events they select.
        for ( i in which( is.na( converted$proposals$agreement ) ) ) {
            name <- converted$proposals$gate[ i ]
            converted$proposals$agreement[ i ] <- event.agreement( rv$result$events[[ name ]], result$events[[ name ]] )
        }
        rv$proposals <- list( table = converted$proposals, definitions = converted$gate.definitions, result = result,
                              overlaps = converted$overlaps )
        for ( i in seq_len( NROW( converted$overlaps ) ) ) {
            o <- converted$overlaps[ i, ]
            message( sprintf( "%s and %s share %.0f%% of their events.", o$population.a, o$population.b, 100 * o$share ) )
        }
        message( sprintf( "%d conversion(s) proposed.", nrow( converted$proposals ) ) )
    }

    # Takes the proposed definitions of `gates`; the other proposals stay.
    accept <- function( gates ) {
        p <- rv$proposals
        gates <- intersect( gates, p$table$gate )
        if ( length( gates ) == 0L ) stop( "Select at least one proposal.", call. = FALSE )
        model <- rv$model
        proposed <- gates.by.name( p$definitions )
        for ( i in seq_along( model$gate.definitions ) ) {
            name <- model$gate.definitions[[ i ]]$gate.name
            if ( !( name %in% gates ) ) next
            number <- model$gate.definitions[[ i ]]$gate.number
            model$gate.definitions[[ i ]] <- proposed[[ name ]]
            model$gate.definitions[[ i ]]$gate.number <- number
        }
        model$trained.boundaries <- without.calculated( model, gates )
        recompute( model )
        p$table <- p$table[ !( p$table$gate %in% gates ), , drop = FALSE ]
        rv$proposals <- if ( nrow( p$table ) ) p
        message( sprintf( "%d gate(s) converted.", length( gates ) ) )
    }

    # Stored boundaries without those of `gates` and of the calculated gates
    # that depend on them.
    without.calculated <- function( model, gates ) {
        repeat {
            more <- vapply( Filter( function( g ) !( g$gate.name %in% gates ) && any( gate.dependencies( g ) %in% gates ),
                                    model$gate.definitions ), function( g ) g$gate.name, character( 1 ) )
            if ( length( more ) == 0L ) break
            gates <- c( gates, more )
        }
        model$trained.boundaries[ setdiff( names( model$trained.boundaries ), gates ) ]
    }

    # Training events of a population, "" for all of them.
    population.rows <- function( key ) {
        if ( !has.value( key ) ) return( seq_len( nrow( rv$ts$data ) ) )
        k <- parse.population.key( key, by.name() )
        rv$result$events[[ k[ 1L ] ]][[ k[ 2L ] ]] %||% integer( 0 )
    }

    channels <- reactive( {
        req( rv$fcs.setup )
        ch <- colnames( rv$ts$data )
        labels <- rv$fcs.setup$fcs.marker.label.figure
        stats::setNames( ch, ifelse( ch %in% names( labels ), labels[ ch ], ch ) )
    } )
    gated.channels <- reactive( {
        time <- rv$fcs.setup$fcs.panel$antigen[ rv$fcs.setup$fcs.panel.time.idx ]
        channels()[ !( channels() %in% time ) ]
    } )
    axes <- reactive( {
        req( rv$fcs.setup, rv$ts )
        figure.axes( rv$fcs.setup, rv$ap, rv$ts$data )
    } )

    figure <- function( name, definitions = defs(), result = rv$result, title = NULL ) {
        gates <- gates.by.name( definitions )
        if ( is.null( gates[[ name ]] ) ) return( NULL )
        gate.figure( effective.gate.def( gates[[ name ]], gates ), result, rv$ts$data, axes(), rv$ap, title = title )
    }

    # The figure of a converted gate with its shapes as drawn, on the events
    # its parent has now.
    figure.as.drawn <- function( name ) {
        drawn <- gate.as.drawn( by.name()[[ name ]] )
        rows <- rv$result$parent.events[[ name ]]
        if ( is.null( drawn ) || is.null( rows ) ) return( NULL )
        boundary <- drawn$template
        masks <- population.masks( drawn, boundary, rv$ts$data[ rows, , drop = FALSE ] )
        for ( p in names( masks ) ) boundary[[ p ]]$fraction <- mean( masks[[ p ]] )
        result <- list( boundaries = stats::setNames( list( boundary ), name ), parent.events = stats::setNames( list( rows ), name ),
                        status = stats::setNames( list( list( source = "as drawn", flag = NA_character_, message = "" ) ), name ) )
        gate.figure( drawn, result, rv$ts$data, axes(), rv$ap )
    }

    self <- list( rv = rv, note = note, run.step = run.step, need.experiment = need.experiment, defs = defs, by.name = by.name,
                  data.transforms = data.transforms, with.flags = with.flags, recompute = recompute, set.model = set.model,
                  channel.map = channel.map, use.separator = use.separator, replace.gates = replace.gates, change.strictness = change.strictness,
                  change.correction = change.correction,
                  sample.training = sample.training, install.data = install.data, use.second.cuts = use.second.cuts, undo = undo, change.transform = change.transform, take.scales = take.scales, fit.scales = fit.scales,
                  propose = propose, accept = accept, without.calculated = without.calculated, population.rows = population.rows,
                  channels = channels, gated.channels = gated.channels, axes = axes, figure = figure, figure.as.drawn = figure.as.drawn )

    start <- app.start()
    if ( !is.null( start$fcs.setup ) )
        run.step( "Opening the experiment", isolate( {
            ap <- start$ap %||% start$fcs.setup$ap
            model <- start$model
            if ( is.null( model ) && ( !is.null( ap$model.filename ) || !is.null( ap$population.gates.filename ) ) )
                model <- model.from.files( ap, start$fcs.setup$fcs.panel )
            install.data( start$fcs.setup, ap, model )
        } ) )
    self
}

# Lowest F1 score of the populations two gatings of a gate have in common;
# NA without one.
event.agreement <- function( a, b ) {
    f1 <- vapply( intersect( names( a ), names( b ) ), function( p )
        2 * length( intersect( a[[ p ]], b[[ p ]] ) ) / ( length( a[[ p ]] ) + length( b[[ p ]] ) ), numeric( 1 ) )
    if ( length( f1 ) ) min( f1 ) else NA_real_
}

# ---- The gate list ----
# The gates in hierarchy order, indented by depth, for the pages that show
# them; `proposed`: gates with a proposed conversion.

gate.status.chip <- function( status, algorithm, proposed ) {
    flag <- sub( ":.*$", "", status )
    text <- ifelse( algorithm %in% c( "imported", "imported / imported" ), ifelse( proposed, "as drawn, proposal ready", "as drawn" ),
                    ifelse( status %in% c( "trained", "fixed", "reference", "recalculated", "" ), "trained", flag ) )
    kind <- ifelse( text == "trained", "good", ifelse( startsWith( text, "as drawn" ), "check",
                    ifelse( flag %in% c( "failed", "skipped" ), "bad", "check" ) ) )
    chip( text, kind )
}

gate.list <- function( tbl, proposed = character( 0 ) ) {
    parent <- sub( "/.*$", "", tbl$parent )
    depth <- integer( 0 )
    for ( i in seq_len( nrow( tbl ) ) )
        depth[ tbl$gate[ i ] ] <- if ( parent[ i ] %in% names( depth ) ) depth[[ parent[ i ] ]] + 1L else 0L
    esc <- htmltools::htmlEscape
    data.frame(
        gate = sprintf( "<span style=\"padding-left: %.1fem; display: block\">%s</span>", 0.9 * depth[ tbl$gate ], esc( tbl$gate ) ),
        populations = esc( tbl$populations ), channels = esc( tbl$channels ), algorithm = esc( tbl$algorithm ),
        `tail fraction` = esc( tbl$tail.fraction ),
        status = sprintf( "<span title=\"%s\">%s</span>", esc( tbl$status, attribute = TRUE ),
                          gate.status.chip( tbl$status, tbl$algorithm, tbl$gate %in% proposed ) ),
        check.names = FALSE, stringsAsFactors = FALSE )
}

# Server part of a gate list in `output[[ id ]]`, tied to the selected gate.
gate.list.server <- function( input, output, session, id, engine ) {
    rv <- engine$rv
    rows <- reactive( { req( rv$model ); gate.table( rv$model, rv$result ) } )
    output[[ id ]] <- DT::renderDT( {
        tbl <- rows()
        validate( need( nrow( tbl ) > 0L, "No gates yet." ) )
        plain.table( gate.list( tbl, rv$proposals$table$gate ), escape = FALSE,
                     selection = list( mode = "single", selected = which( tbl$gate %in% isolate( rv$selected ) ) ),
                     options = list( dom = "ft" ) )
    } )
    proxy <- DT::dataTableProxy( id, session = session )
    observeEvent( input[[ paste0( id, "_rows_selected" ) ]], {
        name <- rows()$gate[ input[[ paste0( id, "_rows_selected" ) ]] ]
        if ( length( name ) == 1L && !identical( name, rv$selected ) ) rv$selected <- name
    } )
    observeEvent( rv$selected, {
        at <- which( rows()$gate == ( rv$selected %||% "" ) )
        if ( !identical( as.integer( input[[ paste0( id, "_rows_selected" ) ]] ), at ) ) DT::selectRows( proxy, at )
    }, ignoreNULL = FALSE )
    rows
}
