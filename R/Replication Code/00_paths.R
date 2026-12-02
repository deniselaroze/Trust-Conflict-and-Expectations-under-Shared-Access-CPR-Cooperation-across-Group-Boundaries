# ==============================================================================
# Replication package -- 00_paths.R
# The only place where folder paths are set. Sourced by run_all.R,
# 00_data_management.R and 00_setup.R.
#
# Edit section 1 for your computer (use forward slashes /):
#   path_repo   : the repository folder
#   path_datos  : folder with the raw oTree exports (all_apps_wide*.csv); the
#                 analysis files built from them are saved here too
#   path_github : outputs go to path_github/Outputs/Replication
# Section 2 builds the output folder and the analysis file names from these
# paths: do not edit it or comment it out.
# ==============================================================================

# --- 1. Folders (edit) ----------------------------------------------------------
path_repo <- "C:/Users/Denise/Documents/GitHub/Trust-Conflict-and-Expectations-under-Shared-Access-CPR-Cooperation-across-Group-Boundaries"
# Alternative that works on any computer, with the working directory set to
# R/Replication Code (the repository folder is two levels up):
# path_repo <- normalizePath("../..", winslash = "/")

path_github <- file.path(path_repo, "R")      # outputs: R/Outputs/Replication
path_datos  <- file.path(path_repo, "Data")   # raw oTree exports and analysis files

# Earlier locations (previous repository; data in Dropbox), kept for reference:
# path_github <- "C:/Users/Denise Laroze/Documents/GitHub/Multi-level-collective-action-in-small-scale-fisheries/Exptal Sessions/R/"
# path_datos  <- "C:/Users/Denise Laroze/Dropbox/CICS/Experiments/Islitas/Data/Sessions"

# --- 2. Output folder and analysis files (do not edit) --------------------------
# Trailing slashes are removed: R on Windows may not recognize a folder written with one
path_github <- sub("[/\\\\]+$", "", path_github)
path_datos  <- sub("[/\\\\]+$", "", path_datos)
if (!dir.exists(path_datos)) {
  stop("Data folder not found: ", path_datos, "\n  Edit the paths in 00_paths.R.", call. = FALSE)
}
if (!dir.exists(path_github)) {
  stop("Folder not found: ", path_github, " (outputs go to its Outputs/Replication subfolder)",
       "\n  Edit the paths in 00_paths.R.", call. = FALSE)
}

path_out <- file.path(path_github, "Outputs", "Replication")

# Analysis files written by 00_data_management.R and read by 00_setup.R
file_wide <- file.path(path_datos, "Datos_islitas_replication_wide.Rdata")  # object: df
file_long <- file.path(path_datos, "Datos_islitas_replication_long.Rdata")  # object: dfs_long
