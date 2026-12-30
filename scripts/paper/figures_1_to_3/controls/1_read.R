# Reads the samples of one experiment.  Usage: Rscript 1_read.R <folder>
suppressMessages( pkgload::load_all( Sys.getenv( "AUTOGATING_DIR" ), quiet = TRUE ) )
set <- commandArgs( TRUE )[ 1 ]; f <- list.files( set, "fcs$" ); s <- sub( "[.]fcs$", "", f ); wsp <- list.files( set, "wsp$", full.names = TRUE )
panel <- read.csv( paste0( "panel_", set, ".csv" ) )
if ( set == "cd103" ) { tissue <- sub( "^\\S+ (\\S+) .*$", "\\1", s ); train <- rep( TRUE, length( s ) ) } else { tissue <- sub( "_.*$", "", s ); train <- !grepl( "unstim", s ) }
write.csv( data.frame( filename = f, sample = s, gate.calculation = train ), file.path( set, "experiment.csv" ), row.names = FALSE )
top <- if ( set == "cd103" ) 214748 else 262144
write.csv( data.frame( dye = panel$dye, scale.t = top ), file.path( set, "tf.csv" ), row.names = FALSE )
ap <- get.autogating.param( "symphony", data.dir = set, transformation.filename = file.path( set, "tf.csv" ), experiment.filename = file.path( set, "experiment.csv" ), panel.filename = paste0( "panel_", set, ".csv" ) )
ap$events.per.sample <- 1e6L
S <- auto.transform( setup.autogating( ap ) ); d <- read.display.scales( wsp ); print( d$labels ); S <- import.transform( S, d )
S$tissue <- setNames( tissue, s ); saveRDS( S, paste0( "setup_", set, ".rds" ), compress = FALSE )
print( dim( S$fcs.expr.data ) ); X <- S$fcs.expr.data; print( round( t( apply( X, 2, quantile, c( 0, .01, .25, .5, .75, .99, 1 ) ) ), 3 ) )
g <- gateable.populations( S$fcs.marker, S$fcs.panel, species = "mouse" ); print( g )
