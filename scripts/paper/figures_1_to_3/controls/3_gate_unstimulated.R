# Applies the gates of the stimulated samples to the unstimulated ones.
suppressMessages( pkgload::load_all( Sys.getenv( "AUTOGATING_DIR" ), quiet = TRUE ) )
S <- readRDS( "setup_cytokine.rds" ); X <- S$fcs.expr.data; z <- readRDS( "model_cytokine_0.rds" ); s <- as.character( z$smp )
pops <- c( "T cell", "CD4 Tconv", "CD4 Treg", "CD8" ); key <- setNames( z$plan$gate, z$plan$population )
events.of <- function( ev, p ) { q <- parse.population.key( key[[ p ]], names( ev ) ); ev[[ q[ 1 ] ]][[ q[ 2 ] ]] }
unstim <- grep( "unstim", read.csv( "cytokine/experiment.csv" )$sample, value = TRUE )
U <- lapply( setNames( nm = unstim ), function( u ) { x <- read.sample.events( S, u )
    r <- run.gating( z$m$gate.definitions, x, reference = z$res$boundaries, transforms = S$ap$transform.params ); lapply( setNames( nm = pops ), function( p ) x[ events.of( r$events, p ), ] ) } )
st <- lapply( setNames( nm = pops ), function( p ) { i <- events.of( z$res$events, p ); list( x = X[ i, ], s = s[ i ] ) } )
saveRDS( list( st = st, U = U ), "cyto_data.rds", compress = FALSE )
