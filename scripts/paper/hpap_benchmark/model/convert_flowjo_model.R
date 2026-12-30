# convert_flowjo_model.R
#
# Converts the hand-set FlowJo workspace into an AutoGating model, as a user
# would, and trains it on the training samples:
#   import.flowjo.workspace()  reads the gates of the group "All Samples" as
#                              drawn and matches their parameters to the panel;
#   convert.imported.gates()   replaces each drawn gate with the calculated gate
#                              (type and threshold algorithm) that best
#                              reproduces it on the training events;
#   review.flowjo.gates()      review edits to the converted gates
#                              (flowjo_review_edits.R);
#   define.gates()             trains the reviewed model and draws every gate
#                              on the pooled training events.
#
# Training uses 60,000-event
# subsamples of the 24 training samples (_train_subsample/,
# hpap_training_experiment.csv), without time QC.
#
# Writes in this folder:
#   hpap_flowjo_import_mapping.csv    FlowJo parameter -> panel channel
#   hpap_flowjo_import_dropped.txt    populations and gates the import dropped
#   hpap_flowjo_conversion.csv        type, algorithm and agreement chosen per gate
#   hpap_flowjo_review_edits.csv      review edit made to each gate
#   hpap_flowjo_overlaps.csv          populations drawn twice (when any)
#   hpap_flowjo_converted.agmodel     converted gates before the review edits (untrained)
#   hpap_flowjo_population_map.csv    FlowJo population path -> model "gate/population"
#   hpap_flowjo_trained.agmodel
#   figures_flowjo/training/          every gate on the training events
#
# Needs AutoGating 0.5.1 or later.  Run in R from any folder:
#   source( "convert_flowjo_model.R" )

library( AutoGating )
if ( utils::packageVersion( "AutoGating" ) < "0.5.1" ) stop( "AutoGating 0.5.1 or later is needed." )

hpap.dir  <- "path/to/hpap_data/hpap"
workspace <- file.path( dirname( hpap.dir ), "HPAP_lineage_hierarchy_edited_onscreen.wsp" )

ap <- get.autogating.param(
    cytometer           = "symphony",
    data.dir            = file.path( hpap.dir, "_train_subsample" ),
    panel.filename      = file.path( hpap.dir, "hpap_panel.csv" ),
    experiment.filename = file.path( hpap.dir, "hpap_training_experiment.csv" ),
    events.per.sample   = 60000L,
    figure.dir          = file.path( hpap.dir, "figures_flowjo" )
)
fcs.setup <- setup.autogating( ap )
ap <- fcs.setup$ap

imported <- import.flowjo.workspace( workspace, fcs.setup, ap, source = "All Samples" )
utils::write.csv( imported$mapping, file.path( hpap.dir, "hpap_flowjo_import_mapping.csv" ), row.names = FALSE )
writeLines( imported$dropped, file.path( hpap.dir, "hpap_flowjo_import_dropped.txt" ) )

ts <- training.set( fcs.setup, ap )
converted <- convert.imported.gates( imported$gate.definitions, ts$data,
                                     transforms = ap$transform.params,
                                     panel      = fcs.setup$fcs.panel )
utils::write.csv( converted$proposals, file.path( hpap.dir, "hpap_flowjo_conversion.csv" ), row.names = FALSE )
if ( is.data.frame( converted$overlaps ) && nrow( converted$overlaps ) )
    utils::write.csv( converted$overlaps, file.path( hpap.dir, "hpap_flowjo_overlaps.csv" ), row.names = FALSE )
write.agmodel( new.agmodel( converted$gate.definitions ), file.path( hpap.dir, "hpap_flowjo_converted.agmodel" ),
               fcs.setup$fcs.panel )

source( file.path( hpap.dir, "flowjo_review_edits.R" ) )
review <- review.flowjo.gates( converted$gate.definitions )
utils::write.csv( review$log, file.path( hpap.dir, "hpap_flowjo_review_edits.csv" ), row.names = FALSE )

model <- define.gates( fcs.setup, ap, model = new.agmodel( review$gate.definitions ) )
write.agmodel( model, file.path( hpap.dir, "hpap_flowjo_trained.agmodel" ), fcs.setup$fcs.panel )

# FlowJo population paths and the model population each became, for the
# labels of hpap_levels.csv and hpap_activation.csv.
model.keys <- unlist( lapply( model$gate.definitions, function( g )
    paste( g$gate.name, names( g$populations ), sep = "/" ) ) )
fj.keys <- unlist( imported$populations )
moved <- fj.keys %in% names( review$key.map )
fj.keys[ moved ] <- unlist( review$key.map[ fj.keys[ moved ] ] )
pop.map <- data.frame( flowjo.path = names( fj.keys ), model.key = unname( fj.keys ),
                       present = unname( fj.keys ) %in% model.keys )
utils::write.csv( pop.map, file.path( hpap.dir, "hpap_flowjo_population_map.csv" ), row.names = FALSE )

message( sprintf( "%d gates converted and trained; %d of %d FlowJo populations found in the model.",
                  length( model$gate.definitions ), sum( pop.map$present ), nrow( pop.map ) ) )
print( table( converted$proposals$type, converted$proposals$algorithm.x ) )
