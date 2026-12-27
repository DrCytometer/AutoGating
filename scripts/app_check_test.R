# app_check_test.R
#
# Opens the AutoGating app on the simulated Aurora experiment of
# figures_check_test.R (sourced first: it builds fcs.setup, ap and model
# and writes its figures), for a check of the app by hand:
#   - Setup: build gates with Auto, draw a gate and convert it;
#   - Hierarchy: select gates, edit a population name (children follow), click
#     the CD4 x CD8 figure to set manual thresholds, add and delete a gate,
#     Undo;
#   - Transforms: change W of a fluorescence channel and Apply;
#   - Run and Results: gate every sample and look at the tables;
#   - Export: save the model, Return to R.
# The model and experiment returned are in `result`.

source( file.path( "scripts", "figures_check_test.R" ) )

result <- autogating.app( fcs.setup, ap, model )
if ( !is.null( result ) )
    cat( sprintf( "Returned a model with %d gate(s).\n", length( result$model$gate.definitions ) ) )
