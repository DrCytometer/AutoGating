# 17_gating_time.R
#
# Gating time of the three AutoGating models, one sample at a time in a single R
# process: every sample is read, disturbances in the flow are removed as in
# 01_gate_events.R, and all remaining events are gated.  Only run.gating() is timed.
# The order of the models changes from sample to sample.  Run it when no other program
# is busy; after a stop the same command goes on where it was.
#
# Writes in <out.dir>/automated/timing:
#   gating_time_samples.csv   seconds per sample and model
#   gating_time.csv           median and total per model
#
# Runs after run_automated_models.R:
#   Rscript 17_gating_time.R

source( "automated_functions.R" )
given <- if ( exists( "cfg" ) ) cfg else list()
cfg <- utils::modifyList( benchmark.config(), given )
out <- file.path( automated.dir( cfg ), "timing" )
dir.create( out, recursive = TRUE, showWarnings = FALSE )
library( AutoGating )
source( file.path( cfg$compare.dir, "compare_functions.R" ) )

ctx <- setup.comparison( utils::modifyList( cfg, list( out.dir = out, flowjo.workspace = "" ) ) )
files <- c( reviewed = file.path( cfg$hpap.dir, cfg$model.file ),
            stats::setNames( file.path( cfg$hpap.dir, "automated", paste0( arms, ".agmodel" ) ), arms ) )
models <- lapply( files, function( f ) remap.model( read.agmodel( f, ctx$fcs.setup$fcs.panel ), ctx$transforms )$model )

gating.seconds <- function( model, d ) system.time(
    run.gating( model$gate.definitions, d, reference = model$trained.boundaries,
                modes = model$application$mode.per.gate, default.mode = model$application$default.mode,
                drift.limit = model$application$drift.limit, drift.action = model$application$drift.action,
                transforms = ctx$transforms ) )[[ "elapsed" ]]

sample.csv <- file.path( out, "gating_time_samples.csv" )
times <- if ( file.exists( sample.csv ) ) utils::read.csv( sample.csv, stringsAsFactors = FALSE )
samples <- ctx$samples$sample
todo <- which( !samples %in% times$sample )
for ( i in todo ) {
    d <- read.sample.qc( ctx, samples[ i ] )
    # The first call of a session also compiles the functions, so it is not counted.
    if ( i == todo[ 1L ] ) for ( m in models ) gating.seconds( m, d )
    order <- ( seq_along( models ) + i - 2L ) %% length( models ) + 1L
    seconds <- vapply( order, function( j ) gating.seconds( models[[ j ]], d ), 0 )
    times <- rbind( times, data.frame( sample = samples[ i ], events = nrow( d ), model = names( models )[ order ], seconds = seconds ) )
    utils::write.csv( times, sample.csv, row.names = FALSE )
}

result <- do.call( rbind, lapply( names( models ), function( m ) {
    d <- times[ times$model == m, ]
    data.frame( model = m, gates = length( models[[ m ]]$gate.definitions ), samples = nrow( d ), events = sum( d$events ),
                median.seconds = stats::median( d$seconds ), total.seconds = sum( d$seconds ),
                seconds.per.million = 1e6 * sum( d$seconds ) / sum( d$events ),
                AutoGating = as.character( utils::packageVersion( "AutoGating" ) ) )
} ) )
utils::write.csv( result, file.path( out, "gating_time.csv" ), row.names = FALSE )
print( result, row.names = FALSE, digits = 4 )
