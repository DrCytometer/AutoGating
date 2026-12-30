# Trains the names-only mouse model and adds the marker gates whose thresholds are checked.  Usage: Rscript 2_train.R <folder> <events per sample, 0 = all>
suppressMessages( pkgload::load_all( Sys.getenv( "AUTOGATING_DIR" ), quiet = TRUE ) )
a <- commandArgs( TRUE ); set <- a[ 1 ]; n <- as.integer( a[ 2 ] ); S <- readRDS( paste0( "setup_", set, ".rds" ) ); X <- S$fcs.expr.data; smp <- S$fcs.event.sample; tf <- S$ap$transform.params
set.seed( 1 ); i <- seq_len( nrow( X ) ); if ( n > 0 ) i <- sort( unlist( lapply( split( i, smp, drop = TRUE ), function( k ) if ( length( k ) > n ) sample( k, n ) else k ) ) ); X <- X[ i, ]; smp <- smp[ i ]
S$fcs.expr.data <- NULL; invisible( gc() ); print( dim( X ) )
g <- gateable.populations( S$fcs.marker, S$fcs.panel, species = "mouse" )$cell_type
g <- g[ !grepl( "TRM|^Th[0-9]|^Tf|exhausted|CD8 Treg|Neither|without|Th1-like", g ) ]
m <- build.gating.model( plan.populations( g, S$fcs.marker, S$fcs.panel, species = "mouse" ), S$fcs.marker, S$fcs.panel, species = "mouse" )
t0 <- Sys.time(); b <- backgate( m, X, transforms = tf, borrow.below = 1000L ); print( Sys.time() - t0 ); print( b$moves )
plan <- attr( m, "plan" ); ev <- b$result$events
plan$n <- sapply( plan$gate, function( k ) { q <- parse.population.key( k, names( ev ) ); length( ev[[ q[ 1 ] ]][[ q[ 2 ] ]] ) } ); options( width = 220 ); print( plan[ c( "path", "gate_markers", "gate", "n" ) ], right = FALSE )
z <- list( m = b$model, plan = plan, res = b$result, i = i, smp = smp ); saveRDS( z, sprintf( "model_%s_%d.rds", set, n ), compress = FALSE )
mk <- if ( set == "cd103" ) "CD103" else c( "IFNg", "IL-2", "TNF", "IL-4", "IL-5", "IL-10" )
par <- c( "T cell", "CD4 Tconv", "CD4 Treg", "CD8" ); add <- expand.grid( p = par, m = mk, stringsAsFactors = FALSE )
q <- plan[ c( "path", "population", "gate_markers", "cell_type", "note" ) ]
g <- build.gating.model( rbind( q, data.frame( path = paste0( q$path[ match( add$p, q$population ) ], " > ", add$m, "+ ", add$p ), population = paste0( add$m, "+ ", add$p ), gate_markers = paste0( add$m, "+" ), cell_type = NA, note = "" ) ), S$fcs.marker, S$fcs.panel, species = "mouse" )
nm <- function( d ) sapply( d, `[[`, "gate.name" ); pl <- attr( g, "plan" ); rs <- attr( g, "reason" ); base <- b$model$gate.definitions; defs <- c( base, g$gate.definitions[ !nm( g$gate.definitions ) %in% nm( base ) ] )
r <- train.boundaries( defs, X, done = b$result$boundaries, transforms = tf, borrow.below = 1000L ); names( defs ) <- nm( defs )
f1 <- function( v ) if ( length( v ) ) paste( unlist( v ), collapse = "," ) else ""
o <- do.call( rbind, lapply( seq_len( nrow( add ) ), function( k ) { w <- parse.population.key( pl$gate[ match( paste0( add$m[ k ], "+ ", add$p[ k ] ), pl$population ) ], names( defs ) )[ 1 ]; d <- defs[[ w ]]; v <- r$boundaries[[ w ]][[ 1 ]]
    data.frame( marker = add$m[ k ], parent = add$p[ k ], alg = f1( d$algorithm ), on = paste( f1( d$replicate.of ), f1( d$gate.param$replicate.x ) ), t = as.numeric( c( v$threshold.x, NA )[ 1 ] ), src = f1( r$status[[ w ]]$source ), reason = paste( unlist( rs[[ w ]] ), collapse = "; " ) ) } ) )
print( o, right = FALSE ); saveRDS( list( o = o, defs = defs, bounds = r$boundaries ), sprintf( "act_%s_%d.rds", set, n ) )
