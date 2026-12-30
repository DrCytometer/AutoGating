# train_hpap_model.R
#
# Trains the HPAP lineage model (hpap_lineage.agmodel, untrained) on the
# training samples and writes hpap_lineage_trained.agmodel with figures of
# every gate on the pooled training events.
#
# Training reads 60,000-event subsamples of the 24 training samples
# (_train_subsample/, made from hpap_experiment.csv rows with
# gate.calculation = TRUE: 2 donors per disease state x head-of-pancreas LN,
# mesenteric LN, spleen and PBMC).  setup.autogating() holds every event of
# every sample in memory, so training on the full files is not practical.
#
# Run in R from this folder:
#   source( "train_hpap_model.R" )

library( AutoGating )

hpap.dir <- if ( exists( "hpap.dir" ) ) hpap.dir else getwd()

ap <- get.autogating.param(
    cytometer           = "symphony",
    data.dir            = file.path( hpap.dir, "_train_subsample" ),
    panel.filename      = file.path( hpap.dir, "hpap_panel.csv" ),
    experiment.filename = file.path( hpap.dir, "hpap_training_experiment.csv" ),
    model.filename      = file.path( hpap.dir, "hpap_lineage.agmodel" ),
    events.per.sample   = 60000L,
    figure.dir          = file.path( hpap.dir, "figures_training" )
)

fcs.setup <- setup.autogating( ap )
ap        <- fcs.setup$ap
model     <- read.agmodel( ap$model.filename, fcs.setup$fcs.panel )
model     <- define.gates( fcs.setup, ap, model = model )

write.agmodel( model, file.path( hpap.dir, "hpap_lineage_trained.agmodel" ),
               fcs.setup$fcs.panel )
