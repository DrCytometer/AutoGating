# explore_page.R
#
# Explore page: every population and marker of a sample taken together.  A
# map of the samples (principal component analysis), the small set of
# features that separates two groups, and a model that predicts a number such
# as age.  All use the tables made by the statistics on the Results page.

explore.result.file <- function( what ) file.path( "explore", paste0( what, ".rds" ) )

explore.page.ui <- function( id ) {
    ns <- NS( id )
    individuals <- function( name ) conditionalPanel( "output.has_individuals", ns = ns,
        checkboxInput( ns( name ), "Keep the samples of one individual together", TRUE ) )
    div( class = "ag-outer",
         div( class = "ag-sidebar",
              section.label( "Run" ),
              div( class = "dir-display", textOutput( ns( "run" ) ) ),
              section.label( "Features" ),
              checkboxGroupInput( ns( "sources" ), NULL, c( "Population frequencies" = "frequencies", "Counts" = "counts", "Marker medians" = "markers" ), "frequencies" ),
              numericInput( ns( "seed" ), "Random seed", 42, min = 0, step = 1 ),
              page.instructions(
                  "Run the statistics on the Results page first; counts and marker medians are offered when they were tested.",
                  "Sample map: samples with similar populations lie close together. An arrow points to the samples with more of that population.",
                  "Prediction and the immune age model are judged only on samples they were not trained on. Prediction needs 10 samples in each group, the age model 20 samples.",
                  "Two populations that rise and fall together share their importance, so one that is left out of a model may still differ." ) ),
         div( class = "ag-main",
              page.card( "Map of the samples (PCA)",
                         div( class = "ag-form-row",
                              selectInput( ns( "colour" ), "Coloured by", c( "(none)" = "" ), width = "220px" ),
                              numericInput( ns( "loadings" ), "Arrows", 10, min = 1, max = 50, step = 1, width = "90px" ) ),
                         plotOutput( ns( "pca" ), height = "480px", hover = hoverOpts( ns( "pca_hover" ), delay = 80, delayType = "throttle" ) ),
                         textOutput( ns( "pca_pointed" ) ) ),
              page.card( "What separates two groups", dot = "dot-violet",
                         div( class = "ag-form-row",
                              selectInput( ns( "pair" ), "Comparison", NULL, width = "240px" ),
                              checkboxGroupInput( ns( "models" ), "Models", c( Lasso = "lasso", "Random forest" = "forest" ), c( "lasso", "forest" ), inline = TRUE ) ),
                         individuals( "predict_together" ),
                         actionButton( ns( "predict" ), "Run the prediction", class = "btn-ag-primary btn-inline" ),
                         conditionalPanel( "output.predicted", ns = ns,
                                           uiOutput( ns( "predict_text" ) ),
                                           table.frame( ns( "performance" ), "ag-resizable-short" ),
                                           div( class = "ag-pair", plotOutput( ns( "roc" ), height = "400px" ), plotOutput( ns( "panel" ), height = "400px" ) ),
                                           plotOutput( ns( "importance" ), height = "480px" ),
                                           hint( paste( "AUC: the chance that a sample of the first group scores above one of the second; 0.5 is guessing and 1 is perfect.",
                                                        "Balanced accuracy: the mean share of each group classified correctly.",
                                                        "The bars show how often the lasso kept a feature, and how much the forest relied on it." ) ) ) ),
              page.card( "Immune age model", dot = "dot-green",
                         div( class = "ag-form-row",
                              selectInput( ns( "target" ), "Number to predict", c( "(choose)" = "" ), width = "220px" ),
                              selectInput( ns( "train" ), "Learned from", c( "All samples" = "" ), width = "220px" ),
                              numericInput( ns( "shuffles" ), "Shuffles to learn what chance gives", sample.analysis.defaults$age.permutations, min = 0, max = 1000, step = 10, width = "230px" ) ),
                         individuals( "age_together" ),
                         actionButton( ns( "age" ), "Run the model", class = "btn-ag-primary btn-inline" ),
                         conditionalPanel( "output.aged", ns = ns,
                                           uiOutput( ns( "age_text" ) ),
                                           div( class = "ag-pair", plotOutput( ns( "age_predicted" ), height = "400px" ), plotOutput( ns( "age_gap" ), height = "400px" ) ),
                                           div( class = "ag-pair", plotOutput( ns( "age_features" ), height = "440px" ), plotOutput( ns( "age_chance" ), height = "440px" ) ),
                                           table.frame( ns( "age_groups" ), "ag-resizable-short" ),
                                           hint( paste( "The gap is the predicted minus the actual value. Predictions are pulled towards the middle, so the plain gap follows the number itself;",
                                                        "the corrected gap has that removed and is the one to compare between samples or groups." ) ) ) ) )
    )
}

# Returns the results shown: pca, prediction and age.
explore.page.server <- function( id, engine, run.dir, results ) {
    moduleServer( id, function( input, output, session ) {
        gating <- reactive( results$result()$gating )
        stats <- reactive( results$compared()$stats )
        output$run <- renderText( if ( is.null( run.dir() ) ) "No run opened" else if ( is.null( stats() ) ) "Run the statistics on the Results page first." else run.dir() )
        labels <- reactive( { pt <- gating()$population.table; pt <- pt[ !duplicated( pt$key ), ]; stats::setNames( pt$label, pt$key ) } )
        has <- reactive( c( if ( !is.null( stats()$frequency.values ) ) "frequencies", if ( !is.null( stats()$count.values ) ) "counts",
                            if ( length( stats()$marker.values ) ) "markers" ) )
        observeEvent( stats(), {
            all <- c( "Population frequencies" = "frequencies", "Counts" = "counts", "Marker medians" = "markers" )
            now <- intersect( input$sources, has() )
            updateCheckboxGroupInput( session, "sources", choices = all[ all %in% has() ], selected = if ( length( now ) ) now else "frequencies" )
        } )
        samples <- reactive( { tbl <- results$sample.table(); tbl[ match( stats()$samples, tbl$sample ), , drop = FALSE ] } )
        choices <- reactive( results$compared()$choices )
        individual <- reactive( { col <- choices()$pairing.column; if ( length( col ) ) stats::setNames( as.character( samples()[[ col ]] ), samples()$sample ) } )
        output$has_individuals <- reactive( !is.null( individual() ) )
        numbers <- function( tbl ) names( tbl )[ vapply( tbl, function( v ) {
            v <- suppressWarnings( as.numeric( v[ !is.na( v ) & nzchar( trimws( v ) ) ] ) )
            length( unique( v ) ) > 2L && !anyNA( v )
        }, logical( 1 ) ) ]
        observeEvent( list( stats(), gating() ), {
            if ( is.null( stats() ) ) return()
            columns <- setdiff( names( samples() ), c( "filename", "sample", "gate.calculation" ) )
            first <- c( choices()$variable, choices()$group.column, "" )[ 1L ]
            updateSelectInput( session, "colour", choices = c( "(none)" = "", columns ), selected = first )
            updateSelectInput( session, "target", choices = c( "(choose)" = "", intersect( columns, numbers( samples() ) ) ), selected = choices()$variable %||% "" )
            levels <- groups()$levels
            updateSelectInput( session, "train", choices = c( "All samples" = "", if ( length( levels ) > 1L ) stats::setNames( levels, paste( levels, "only" ) ) ) )
            pairs <- if ( length( levels ) > 1L ) utils::combn( levels, 2L, simplify = FALSE )
            updateSelectInput( session, "pair", choices = stats::setNames( seq_along( pairs ), vapply( pairs, function( p ) sprintf( "%s vs %s", p[ 2L ], p[ 1L ] ), "" ) ) )
        } )
        groups <- reactive( list( of = stats()$groups, levels = stats()$group.levels %||% stats()$settings$group.levels ) )
        shown <- reactiveValues( prediction = NULL, age = NULL )
        observeEvent( list( run.dir(), results$compared() ), {
            file <- function( what ) if ( !is.null( run.dir() ) ) file.path( run.dir(), explore.result.file( what ) )
            for ( what in c( "prediction", "age" ) ) {
                f <- file( what )
                old <- if ( !is.null( f ) && file.exists( f ) && !is.null( stats() ) && file.mtime( f ) >= file.mtime( file.path( run.dir(), comparison.result.file ) ) )
                    tryCatch( readRDS( f ), error = function( e ) NULL )
                shown[[ what ]] <- old
            }
        }, ignoreNULL = FALSE )
        keep <- function( result, what ) {
            file <- file.path( run.dir(), explore.result.file( what ) )
            dir.create( dirname( file ), showWarnings = FALSE )
            save.rds.safely( result, file )
            for ( name in intersect( c( "performance", "importance", "panel", "predictions", "by.group" ), names( result ) ) )
                utils::write.csv( result[[ name ]], file.path( dirname( file ), sprintf( "%s_%s.csv", what, gsub( ".", "_", name, fixed = TRUE ) ) ), row.names = FALSE )
            shown[[ what ]] <- result
        }
        need.statistics <- function() {
            if ( is.null( stats() ) ) stop( "Run the statistics on the Results page first.", call. = FALSE )
            if ( length( input$sources ) == 0L ) stop( "Choose at least one kind of feature.", call. = FALSE )
        }
        with.steps <- function( title, run ) withProgress( message = title, value = 0, run( function( fraction, text ) setProgress( fraction, detail = text ) ) )

        # ---- Sample map ----
        pca <- reactive( {
            validate( need( !is.null( stats() ), "Run the statistics on the Results page first." ), need( length( input$sources ) > 0L, "Choose at least one kind of feature." ) )
            sources <- intersect( input$sources, has() )
            req( length( sources ) > 0L, input$loadings )
            tryCatch( sample.pca( stats(), labels(), sources, input$loadings ), error = function( e ) validate( conditionMessage( e ) ) )
        } )
        pca.figure <- reactive( {
            p <- pca()
            col <- input$colour
            if ( !nzchar( col ) || !( col %in% names( samples() ) ) )
                return( sample.pca.figure( p, stats::setNames( rep( "samples", nrow( samples() ) ), samples()$sample ) ) )
            number <- col %in% numbers( samples() )
            v <- samples()[[ col ]]
            sample.pca.figure( p, stats::setNames( if ( number ) as.numeric( v ) else as.character( v ), samples()$sample ),
                               if ( !number && identical( col, choices()$group.column ) ) groups()$levels, col )
        } )
        output$pca <- renderPlot( pca.figure(), res = 92 )
        output$pca_pointed <- renderText( {
            near <- if ( !is.null( input$pca_hover ) ) nearPoints( pca()$scores, input$pca_hover, xvar = "PC1", yvar = "PC2", threshold = 12, maxpoints = 1 )
            if ( is.null( near ) || nrow( near ) == 0L ) "Point at a dot to see its sample." else near$sample
        } )

        # ---- Prediction ----
        observeEvent( input$predict, engine$run.step( "Prediction", {
            need.statistics()
            if ( length( input$models ) == 0L ) stop( "Choose at least one model.", call. = FALSE )
            levels <- groups()$levels
            if ( length( levels ) < 2L ) stop( "The statistics have no groups to separate.", call. = FALSE )
            pair <- utils::combn( levels, 2L )[ , as.integer( input$pair ) ]
            x <- sample.features( stats(), labels(), intersect( input$sources, has() ), log.frequencies = TRUE )
            keep( with.steps( "Prediction", function( progress ) group.prediction( x, groups()$of, pair[ 2L ], pair[ 1L ],
                individual = if ( isTRUE( input$predict_together ) ) individual(), models = input$models, seed = as.integer( input$seed ), progress = progress ) ), "prediction" )
        } ) )
        output$predicted <- reactive( !is.null( shown$prediction ) )
        output$predict_text <- renderUI( {
            s <- shown$prediction$summary
            tagList( hint( sprintf( "%s (%d samples) against %s (%d samples), %d features, %d folds repeated %d times%s.", s$positive, s$n[[ s$positive ]], s$negative,
                                    s$n[[ s$negative ]], s$n.features, s$folds, s$repeats, if ( length( s$individuals ) ) sprintf( ", %d individuals kept together", s$individuals ) else "" ) ),
                     if ( nzchar( s$note ) ) hint( s$note ) )
        } )
        output$performance <- DT::renderDT( {
            p <- shown$prediction$performance
            both <- function( a, b ) sprintf( "%.3f \u00b1 %.3f", a, b )
            plain.table( data.frame( model = p$model, `AUC (mean, spread over repeats)` = both( p$AUC, p$AUC.sd ),
                                     `balanced accuracy` = both( p$balanced.accuracy, p$balanced.accuracy.sd ), check.names = FALSE ) )
        } )
        drawn <- reactive( prediction.figures( shown$prediction ) )
        output$roc <- renderPlot( drawn()$roc, res = 88 )
        output$panel <- renderPlot( drawn()$panel, res = 88 )
        output$importance <- renderPlot( drawn()$importance, res = 88 )

        # ---- Immune age model ----
        observeEvent( input$age, engine$run.step( "Immune age model", {
            need.statistics()
            if ( !nzchar( input$target ) ) stop( "Choose the number to predict.", call. = FALSE )
            x <- sample.features( stats(), labels(), intersect( input$sources, has() ), log.frequencies = TRUE )
            target <- stats::setNames( suppressWarnings( as.numeric( samples()[[ input$target ]] ) ), samples()$sample )
            model <- with.steps( "Immune age model", function( progress ) immune.age.model( x, target, groups()$of, if ( nzchar( input$train ) ) input$train,
                individual = if ( isTRUE( input$age_together ) ) individual(), permutations = as.integer( input$shuffles ), seed = as.integer( input$seed ), progress = progress ) )
            model$variable <- input$target
            model$unit <- if ( identical( input$target, choices()$variable ) ) choices()$unit else ""
            model$group.levels <- groups()$levels
            keep( model, "age" )
        } ) )
        output$aged <- reactive( !is.null( shown$age ) )
        output$age_text <- renderUI( {
            m <- shown$age
            p <- m$performance
            tagList( hint( sprintf( "%s predicted from %d features of %d samples%s: mean error %.3g, %.3g when always guessing the mean; share explained (R-squared) %.2f; rank correlation %.2f%s.",
                                    m$variable, m$summary$n.features, m$summary$n, if ( length( m$summary$group ) ) sprintf( " of %s", m$summary$group ) else "", p$mean.error,
                                    p$mean.error.baseline, p$R2, p$correlation, if ( is.finite( p$P.Value ) ) sprintf( "; p = %.2g against chance", p$P.Value ) else "" ) ),
                     if ( nzchar( m$summary$note ) ) hint( m$summary$note ) )
        } )
        aged <- reactive( { m <- shown$age; age.model.figures( m, m$variable, m$unit, m$group.levels ) } )
        output$age_predicted <- renderPlot( aged()$predicted, res = 88 )
        output$age_gap <- renderPlot( aged()$gap, res = 88 )
        output$age_chance <- renderPlot( { validate( need( !is.null( aged()$chance ), "No shuffles were made." ) ); aged()$chance }, res = 88 )
        output$age_features <- renderPlot( { validate( need( !is.null( aged()$features ), "The model kept no feature." ) ); aged()$features }, res = 88 )
        output$age_groups <- DT::renderDT( {
            g <- shown$age$by.group
            for ( col in names( g )[ vapply( g, is.numeric, logical( 1 ) ) ] ) g[[ col ]] <- signif( g[[ col ]], 3 )
            names( g ) <- c( "group", "in the model", "samples", "mean predicted", "with a value", "mean error", "mean gap", "mean corrected gap", "rank correlation" )
            plain.table( g )
        } )
        for ( name in c( "has_individuals", "predicted", "aged" ) ) outputOptions( output, name, suspendWhenHidden = FALSE )

        list( pca = pca.figure, prediction = reactive( shown$prediction ), age = reactive( shown$age ) )
    } )
}
