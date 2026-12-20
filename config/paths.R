# Locations of the input data and of the intermediate results used by the analysis scripts.
# Each can be overridden with an environment variable of the same name.
PROJ <- "/Users/macstudio/Projects"
SPAX_RESULTS    <- Sys.getenv("SPAX_RESULTS",    file.path(PROJ, "SpaXTalk1106/results"))   # pipeline outputs, one folder per dataset
SPAX_DATA       <- Sys.getenv("SPAX_DATA",       file.path(PROJ, "SpaXTalk1106/data"))      # raw downloads (CRC metadata etc.)
SPAX_DOWNSTREAM <- Sys.getenv("SPAX_DOWNSTREAM", file.path(PROJ, "SpaXTalk1110"))           # outputs of the dataset scripts (same layout as SpaXtalk_v3_analysis_results)
SPAX_XENIUM_RDS <- Sys.getenv("SPAX_XENIUM_RDS", file.path(PROJ, "Spxtalk/SpaXtalk_Xenium5K_5b8bad5/data/downloads/xenium_fistula/xenium5k.seurat.RDS"))
SPAX_WORK       <- Sys.getenv("SPAX_WORK",       "/datadrive/ssd1/zhouyu/work_1108")          # server working directory (2_server scripts)
SPAX_FIGURE_TABLES <- Sys.getenv("SPAX_FIGURE_TABLES", "/home/shared/SpatialCrosstalk/new")      # panel tables read by figure/ (xenium_figures, mosta_figures, crc_figures, new_benchmark)
