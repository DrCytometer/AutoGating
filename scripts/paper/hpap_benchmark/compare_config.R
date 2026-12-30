# compare_config.R
#
# Settings shared by the scripts that compare AutoGating with clustering.  Edit the
# values here, not in the scripts; the paths have to be set first.  Override any entry
# by defining `cfg` before sourcing a script, e.g. cfg <- list( n.samples.test = 6 ).
#
# The scripts are run from their own folder.  data.dir holds the FCS files, the
# FlowJo workspace and the authors' tables, hpap.dir the panel, the experiment files
# and the gating models (see README.md).

cfg.defaults <- list(

    # ---- Paths -------------------------------------------------------------
    # Local package source; used only when install.autogating is TRUE.
    pkg.dir     = "path/to/AutoGating",
    install.autogating = FALSE,
    # GitHub repository AutoGating is installed from when this file is
    # sourced; NULL to use the installed version as is.  A private
    # repository needs a token in the GITHUB_PAT environment variable.
    autogating.github = NULL,
    hpap.dir    = "path/to/hpap_data/hpap",
    compare.dir = ".",
    data.dir    = "path/to/hpap_data",
    out.dir     = "path/to/output",

    # FlowJo workspace with the reference gates (one gate set for all
    # samples, in the group "All Samples").  NULL runs without FlowJo labels.
    flowjo.workspace = "path/to/hpap_data/HPAP_lineage_hierarchy_edited_onscreen.wsp",
    flowjo.group     = "All Samples",

    # ---- Samples -----------------------------------------------------------
    # Tissues in the comparison (hpap_samples.csv `tissue`).
    tissues = c( "Head_pLN", "Body_pLN", "Tail_pLN", "MES_mLN", "SMA_mLN",
                 "Spleen", "PBMC" ),
    # Use only the first n samples (testing); NULL for all.
    n.samples.test = NULL,

    # ---- Parallel R sessions ---------------------------------------------------
    # Relabelling (01b): each session holds one sample.
    relabel.workers = 8L,
    # Mixed models of 07_statistics.R and tests of 09 and 10: little memory each.
    test.workers = 14L,

    # ---- Gating --------------------------------------------------------------
    model.file = "hpap_flowjo_trained.agmodel",        # in hpap.dir
    # FlowJo population path -> model population (convert_flowjo_model.R), in hpap.dir.
    population.map = "hpap_flowjo_population_map.csv",
    # L1 and L2 populations, in compare.dir.
    levels.file = "hpap_levels.csv",
    # Scores of the clusterings, from an earlier 04_score.R on the same labels;
    # NULL to score them.
    clustering.scores = NULL,
    # Parallel R sessions of 04_score.R; each holds the drawn labels and calls.
    score.workers = 8L,
    # Parallel R sessions of 04c_separation.R, about 1 GB each.
    sep.workers = 4L,
    time.qc    = TRUE,
    # Source of the anchor population (viable CD45+) that defines the events
    # clustered and scored: "autogating" or "flowjo".
    anchor.source = "autogating",
    anchor.autogating = "cd45/CD45+",
    anchor.flowjo     = "Single Cells/CD45+",

    # ---- Event sets ----------------------------------------------------------
    seed = 1L,
    # Anchor events kept per sample: counts for FlowSOM, the event matrix.
    events.per.sample = 100000L,
    # Nested subset per sample: PhenoGraph, scoring and figures.
    score.per.sample = 3000L,

    # ---- Clustering ----------------------------------------------------------
    # Markers clustered on (LiveDead and the scatter/time channels excluded).
    cluster.markers = c( "CD3", "CD4", "CD8", "CD45", "CD45RA", "CCR7", "CD27",
                         "CD25", "CD127", "CXCR5", "PD1", "CD38", "CD69",
                         "HLA-DR", "CD19", "CD21", "CD56", "CD16", "CD14",
                         "CD15", "CD11c", "CD123", "CD34" ),
    flowsom.grid  = c( 5L, 7L, 10L, 15L, 20L, 30L, 40L, 50L ),
    flowsom.k     = c( 5L, 10L, 15L, 20L, 30L, 40L, 60L, 80L, 100L ),
    flowsom.seeds = 1:5,
    flowsom.rlen  = 10L,
    phenograph.k     = c( 15L, 30L, 60L ),
    phenograph.seeds = 1:5,

    # ---- Instruments -----------------------------------------------------------
    # The two main instruments (FCS keyword CYTNUM); the FlowJo gates were set on the
    # first.
    boundary.batch.template    = "R66096400089",
    boundary.batch.check       = "H66096400011",

    # ---- Figures -------------------------------------------------------------
    umap.events     = 200000L,
    umap.neighbors  = 15L,
    umap.min.dist   = 0.2,
    figure.level    = "L2",
    # Clusterings shown in the figures.
    figure.flowsom    = list( grid = 10L, k = 40L, seed = 1L ),
    figure.phenograph = list( k = 30L, seed = 1L ),

    # ---- Neighbourhood consistency (04b_knn_consistency.R) ------------------
    # Neighbours per cell (at most the k of the stored PhenoGraph search), and
    # the share of them carrying one other label that makes a cell discordant.
    knn.k = 30L,
    knn.discordant = 0.7,
    # Disagreement groups and populations smaller than this are not tested;
    # cells per side in the dip test; population cells for the distance ratio.
    island.min.cells = 100L,
    island.max.cells = 1000L,
    island.ref.max = 20000L,
    
    # ---- Statistics (07a_published_tests.R, 07_statistics.R) -------------------
    authors.csv     = "Lineage_MasterV3.csv",          # in data.dir
    # The authors' donor table (columns donor, cold_ischemia), from
    # github.com/betts-lab/hpap-tissue-citeseq, figures/greg_flow_data.
    donor.metadata  = "path/to/hpap_data/metadata/Donor_Metadata.csv",
    column.paths    = "hpap_column_paths.csv",         # in compare.dir
    published.tests = "hpap_published_tests.csv",      # in compare.dir
    # Tissue pools (hpap_samples.csv `tissue`).
    stats.pools = list( pLN = c( "Head_pLN", "Body_pLN", "Tail_pLN" ), mLN = c( "MES_mLN", "SMA_mLN" ),
                        Spleen = "Spleen", PBMC = "PBMC" ),
    # Pools in which the disease groups are compared.
    stats.disease.pools = c( "pLN", "mLN", "Spleen" ),
    # Pools compared within donor.
    stats.tissue.contrasts = list( c( "pLN", "Spleen" ), c( "pLN", "PBMC" ), c( "Spleen", "PBMC" ) ),
    # Seeds of the clusterings that are tested.
    stats.flowsom.seeds    = 1L,
    stats.phenograph.seeds = 1L,
    # Instrument (CYTNUM) as a fixed effect in the disease models: TRUE,
    # FALSE, or "auto" (when group and instrument are associated across
    # donors, Fisher's exact test p < 0.05).
    stats.batch = "auto",
    stats.alpha = 0.05,
    # A cluster matches a published population holding at least this
    # fraction of its scoring cells.
    stats.match.fraction = 0.5,
    # Features with fewer events than this over the samples of a design are not tested.
    stats.min.events = 10L,
    stats.nAGQ = 1L,
    # Test only the first n features of each method (testing); NULL for all.
    stats.features.test = NULL,

    # ---- Separation and error measures (04c_separation.R) ----------------------
    # A population is separated at oracle F1 of at least each of sep.f1, or
    # at oracle recall of at least sep.recall ("owns a cluster"), in at least
    # sep.min.seeds seeds of a configuration.
    sep.f1 = c( 0.8, 0.9 ),
    sep.recall = 0.5,
    sep.min.seeds = 3L,
    # Catch-all labels, left out of "every population".
    sep.catch.all = c( "Other", "T other", "NK other", "DC other", "B CD27-" ),
    # A cluster is batch-driven when at least this share of its scoring cells
    # comes from one donor, or when one instrument's share of it exceeds that
    # instrument's share of the cluster's reference population by this much.
    extra.donor.share = 0.25,
    extra.batch.share = 0.25,

    # ---- Permutation null and donor subsampling (08_power.R) ------------------
    power.permutations = 200L,
    # Donors per group (disease designs) or per draw (tissue designs).
    power.n = c( 3L, 4L, 5L, 6L, 8L, 10L ),
    power.draws = 100L,
    # Clusterings resampled, as named in stats/ (e.g. "flowsom_grid10_seed1");
    # NULL for every clustering tested by 07.
    power.clusterings = NULL,

    # ---- Spike-in sensitivity (09_spike_in.R) -----------------------------------
    # Each donor's own source cells added to the same donor's recipient sample.
    spike.folder    = "spike",                    # in out.dir
    spike.recipient = "Head_pLN",
    spike.source    = "Spleen",
    spike.group     = "ND",
    # Leave out donors of the model's training samples.
    spike.exclude.training = TRUE,
    # Donors (NULL: every eligible donor); first n of them only (NULL: all).
    spike.donors    = NULL,
    spike.n.donors  = NULL,
    # Added events per recipient sample.
    spike.levels    = c( 100L, 1000L, 10000L ),
    # Populations added: a FlowJo path (selected in the source sample with the
    # FlowJo gates), or list( parent, target, select ) for the target subset
    # defined by a metacluster or a neighbourhood instead of the gates.
    spike.arms      = list(
        CD45 = "Single Cells/CD45+",
        CD4  = "Single Cells/CD45+/PBMC/T cells/CD4+",
        TemPD1.gate = "Single Cells/CD45+/PBMC/T cells/CD4+/Tem/PD1+",
        TemPD1.metacluster = list( parent = "Single Cells/CD45+/PBMC/T cells/CD4+",
                                   target = "Single Cells/CD45+/PBMC/T cells/CD4+/Tem/PD1+", select = "metacluster" ),
        TemPD1.neighbourhood = list( parent = "Single Cells/CD45+/PBMC/T cells/CD4+",
                                     target = "Single Cells/CD45+/PBMC/T cells/CD4+/Tem/PD1+", select = "neighbourhood" ) ),
    # SOM that defines the metacluster arms (source parent events of every donor).
    spike.bracket.grid = 10L,
    spike.bracket.k    = 40L,
    spike.seed      = 1L,
    # Donors spiked in each split, and number of random splits.
    spike.n.spiked  = 7L,
    spike.splits    = 100L,
    spike.flowsom.grid  = c( 10L, 14L, 20L ),
    spike.flowsom.k     = c( 20L, 40L ),
    spike.flowsom.seeds = 1:3,
    # Parallel R sessions for gating the donors, and for the FlowSOM builds
    # (one arm, level and seed per task); each holds one donor's events, or
    # the build events (about 1 GB, 2 GB while they are put together).
    spike.workers = 6L,
    spike.som.workers = 8L,
    # Fraction of splits a feature must be detected in (threshold table).
    spike.power = 0.8,
    # Small first run, written to its own folder.
    spike.test = FALSE,
    spike.test.settings = list( spike.folder = "spike_test", spike.n.donors = 4L, spike.n.spiked = 2L,
                                spike.levels = c( 1000L, 10000L ), spike.flowsom.grid = 10L, spike.flowsom.seeds = 1L,
                                spike.splits = 6L ),
    # ---- Count-level spike (10_spike_counts.R) ------------------------------------
    # A target population of the recipients multiplied by each fold in the
    # spiked donors' counts; donors, splits and SOMs from spike.folder.
    counts.folder  = "spike_counts",                # in out.dir
    # Targets: FlowJo paths, or list( parent, select ) for the target named in
    # counts.bracket defined by a metacluster or a neighbourhood instead.
    counts.targets = list(
        TemHLADR     = "Single Cells/CD45+/PBMC/T cells/CD4+/Tem/HLA-DR+",
        MemHLADRCD38 = "Single Cells/CD45+/PBMC/T cells/CD4+/Memory-Exp/HLA-DR+ CD38+",
        mTfh         = "Single Cells/CD45+/PBMC/T cells/CD4+/Memory-Exp/mTfh",
        TemHLADR.metacluster   = list( parent = "Single Cells/CD45+/PBMC/T cells/CD4+", select = "metacluster" ),
        TemHLADR.neighbourhood = list( parent = "Single Cells/CD45+/PBMC/T cells/CD4+", select = "neighbourhood" ) ),
    counts.bracket = "TemHLADR",
    counts.folds   = c( 1.25, 1.5, 2, 3, 5 ),
    # Level of the spike.folder SOMs (arm CD45) whose clusterings are tested.
    counts.som.level = 100L,
    # Small first run (with spike.test = TRUE, after the spike.test run of 09).
    counts.test.settings = list( counts.folder = "spike_counts_test", counts.folds = c( 2, 5 ),
                                 counts.som.level = 1000L ),
    
    # ---- Retraining stability (11_retraining_stability.R) ---------------------------
    # AutoGating models trained on other events or other donors.
    retrain.folder = "retraining",                  # in out.dir
    # Folder and experiment file (in hpap.dir) the model.file was trained on.
    retrain.production.dir        = "_train_subsample",
    retrain.production.experiment = "hpap_training_experiment.csv",
    # Training settings of model.file: events drawn per sample, time QC.
    retrain.events.per.sample = 60000L,
    retrain.time.qc = FALSE,
    # Event draws: the training donors of model.file, another seed per model.
    retrain.seeds = c( A1 = 1L, A2 = 2L, A3 = 3L, A4 = 4L, A5 = 5L ),
    # Donor sets: six donors, both main instruments in each, no donor used
    # twice and none of the training donors of model.file.
    retrain.donors = list(
        D1 = c( "HPAP046", "HPAP099", "HPAP113", "HPAP136", "HPAP140", "HPAP049" ),
        D2 = c( "HPAP021", "HPAP041", "HPAP089", "HPAP094", "HPAP102", "HPAP141" ),
        D3 = c( "HPAP034", "HPAP047", "HPAP098", "HPAP110", "HPAP137", "HPAP055" ),
        D4 = c( "HPAP044", "HPAP104", "HPAP107", "HPAP123", "HPAP146", "HPAP149" ),
        D5 = c( "HPAP035", "HPAP114", "HPAP131", "HPAP132", "HPAP151", "HPAP050" ) ),
    retrain.tissues = c( "Head_pLN", "MES_mLN", "Spleen", "PBMC" ),
    # Models and samples used (NULL: all).
    retrain.models  = NULL,
    retrain.samples = NULL,
    # Parallel R sessions: training (one model each) and gating (one sample each).
    retrain.training.workers = 5L,
    retrain.workers = 8L,
    # Small first run, written to its own folder.
    retrain.test = FALSE,
    retrain.test.settings = list( retrain.folder = "retraining_test", retrain.models = c( "A1", "D1" ),
                                  retrain.samples = c( "HPAP028_Body_pLN", "HPAP044_MES_mLN", "HPAP104_Tail_pLN",
                                                       "HPAP122_SMA_mLN", "HPAP132_Head_pLN", "HPAP151_Head_pLN" ) ),

    # ---- Batch shift (12_batch_shift.R) ------------------------------------------------
    # Instruments compared: boundary.batch.check minus boundary.batch.template.
    # First donor acquired after PD1 moved detector, on the template instrument.
    batch.pd1.first.donor = "HPAP137",
    batch.permutations = 1000L,
    batch.bootstrap    = 2000L,
    # Largest upper confidence limit of the paired difference (logit) at which
    # AutoGating counts as no worse than FlowJo.
    batch.margin = 0.1,
    # Clusterings compared, with those chosen by 04c_separation.R at L2.
    batch.clusterings = data.frame( method = c( "FlowSOM", "FlowSOM nodes", "PhenoGraph" ),
                                    grid = c( 10L, 20L, NA ), k = c( 40L, 400L, 30L ) ),
    # Tissue pools compared within donor for the signal retained.
    batch.tissue.contrast = c( "Spleen", "pLN" ),
    # Columns of the authors' table that differed between their two main
    # researchers in ND pLN (greg_flow_minimal.R in
    # github.com/betts-lab/hpap-tissue-citeseq; Tn is Tnaive1, Tnl is Tnaive1-).
    batch.sensitive = c( "CD4 Mem PD1+", "CD4 Tcm PD1+", "CD4 Tem PD1+", "CD4 Temra PD1+", "CD4 Tnaive1 PD1+",
                         "CD4 Tnaive1- PD1+", "CD4 Tcm HLA-DR+", "CD4 Tem HLA-DR+", "CD4 Temra HLA-DR+",
                         "CD8 Temra HLA-DR+", "CD4 Tcm HLA-DR+ CD38+", "CD4 Tem HLA-DR+ CD38+",
                         "CD4 Temra HLA-DR+ CD38+", "CD8 Temra HLA-DR+ CD38+", "CD4 Tcm CD25+", "CD4 Tnaive1- CD25+" ),

    # Pre-registered populations (labels in hpap_levels.csv and
    # hpap_activation.csv).  Stem-like CD8: the flow readout in Golden et
    # al. Fig. 5a-b is CD25+ and CD38+ within CD8 Tcm, Tem and Temra.
    preregistered = c( "CD4 Treg", "CD4 Tnaive1", "CD8 Tnaive1",
                       "NK CD56briCD16-", "NK CD56briCD16+", "NK CD56dimCD16+",
                       "CD8 Tcm CD25+", "CD8 Tem CD25+", "CD8 Temra CD25+",
                       "CD8 Tcm CD38+", "CD8 Tem CD38+", "CD8 Temra CD38+" )
)

if ( !exists( "cfg" ) ) cfg <- list()
cfg <- utils::modifyList( cfg.defaults, cfg )
for ( p in c( "pkg.dir", "hpap.dir", "compare.dir", "data.dir", "out.dir" ) )
    cfg[[ p ]] <- normalizePath( path.expand( cfg[[ p ]] ), mustWork = FALSE )
dir.create( cfg$out.dir, recursive = TRUE, showWarnings = FALSE )

if ( !is.null( cfg$autogating.github ) )
    remotes::install_github( cfg$autogating.github, upgrade = FALSE, quiet = TRUE )

source( file.path( cfg$compare.dir, "compare_functions.R" ) )
