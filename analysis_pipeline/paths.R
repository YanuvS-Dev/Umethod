# Folders of the scripts ####
# Open Umethod.Rproj and run every script from the main folder of the repository.

# The datasets (README.md says where they come from)
data_dir <- here::here("analysis_pipeline", "data")

# The Visium HD sections of 10x Genomics: visium_hd/<section>/2um and 8um
visium_dir <- here::here("analysis_pipeline", "data", "visium_hd")

# Figures that the scripts draw. They are not a part of the repository.
figures_dir <- here::here("analysis_pipeline", "output_figures")
dir.create(figures_dir, showWarnings = FALSE)

# Other folders can be given in analysis_pipeline/my_paths.R, which git ignores
if (file.exists(here::here("analysis_pipeline", "my_paths.R"))) source(here::here("analysis_pipeline", "my_paths.R"))
