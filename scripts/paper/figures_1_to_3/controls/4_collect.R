# Applies the calculated gates to the controls (CD103 knockout cells, unstimulated samples) and collects what Figures 1C, 2D and 2E draw.
suppressMessages( pkgload::load_all( Sys.getenv( "AUTOGATING_DIR" ), quiet = TRUE ) )
events.of <- function( ev, plan, p ) { q <- parse.population.key( plan$gate[ match( p, plan$population ) ], names( ev ) ); ev[[ q[ 1 ] ]][[ q[ 2 ] ]] }
raw <- c( -1e4, -1e3, 0, 1e3, 1e4, 1e5, 1e6 )

S <- readRDS( "setup_cd103.rds" ); z <- readRDS( "model_cd103_0.rds" ); a <- readRDS( "act_cd103_0.rds" )$o; ev <- z$res$events; x <- S$fcs.expr.data[ , "CD103" ]; s <- as.character( z$smp )
wild <- rep( FALSE, length( x ) ); wild[ ev[[ "CD45.1+ & CD45.1- (Leukocyte)" ]][[ "CD45.1+" ]] ] <- TRUE
cells <- do.call( rbind, lapply( c( "CD4 Tconv", "CD4 Treg", "CD8" ), function( p ) { i <- events.of( ev, z$plan, p )
    data.frame( parent = p, tissue = unname( S$tissue[ s[ i ] ] ), sample = s[ i ], chimera = ifelse( grepl( "WT chimera", s[ i ] ), "Wild type : CD45.1", "CD103 knockout : CD45.1" ), side = ifelse( wild[ i ], "CD45.1+", "CD45.1-" ), v = x[ i ] ) } ) )
cells$above <- cells$v > a$t[ match( cells$parent, a$parent ) ]
by <- function( f ) { r <- aggregate( above ~ ., cells[ c( f, "above" ) ], function( u ) c( n = length( u ), pct = 100 * mean( u ) ) ); cbind( r[ f ], cells = r$above[ , "n" ], pct = r$above[ , "pct" ] ) }
cd103 <- list( t = setNames( a$t, a$parent ), treg = cells[ cells$parent == "CD4 Treg", ], groups = by( c( "parent", "tissue", "chimera", "side" ) ), mice = by( c( "parent", "tissue", "sample", "chimera", "side" ) ),
               ticks = as.numeric( make.transform( S$ap$transform.params[[ "CD103" ]] )$forward( raw ) ) )

d <- readRDS( "cyto_data.rds" ); a <- readRDS( "act_cytokine_0.rds" )$o; above <- function( v, t ) 100 * mean( v > t )
cyto <- do.call( rbind, lapply( seq_len( nrow( a ) ), function( k ) { m <- a$marker[ k ]; p <- a$parent[ k ]; t <- a$t[ k ]; st <- d$st[[ p ]]; u <- lapply( d$U, function( q ) q[[ p ]][ , m ] )
    rbind( data.frame( marker = m, parent = p, alg = a$alg[ k ], t = t, sample = unique( st$s ), kind = "Stimulated", cells = as.integer( table( factor( st$s, unique( st$s ) ) ) ), pct = as.numeric( tapply( st$x[ , m ] > t, factor( st$s, unique( st$s ) ), mean ) ) * 100 ),
           data.frame( marker = m, parent = p, alg = a$alg[ k ], t = t, sample = names( u ), kind = "Unstimulated", cells = lengths( u ), pct = vapply( u, above, 0, t = t ) ) ) } ) ); rownames( cyto ) <- NULL
saveRDS( list( cd103 = cd103, cyto = cyto, raw = raw ), "control_data.rds" )
write.csv( cd103$mice, "check_cd103_knockout.csv", row.names = FALSE ); write.csv( cyto, "check_unstimulated.csv", row.names = FALSE )
print( cd103$groups ); print( cd103$ticks ); print( with( cyto[ cyto$cells >= 100, ], round( tapply( pct, list( paste( marker, parent ), ifelse( kind == "Stimulated", kind, sample ) ), median ), 2 ) ) )
