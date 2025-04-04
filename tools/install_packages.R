## Install additional packages that are not available on DaVinci.
## This will install these packages to your project local rlib/ folder.
## Please DO NOT push this rlib folder to Gitlab.  

here::i_am("tools/install_packages.R")
library(here)
library(withr)

# Create rlib directory if it does not already exist
if (!dir.exists(here("rlib")))
  dir.create(here("rlib"))

# Install specific version of packages to rlib folder.
# NOTE: Use this approach to add additional packages.
if(!require(gittargets)) {
  
  remotes::install_version("synthpop", version = "1.8-0", upgrade = "never", 
                           lib = here::here("rlib"), 
                           repos = "https://cloud.r-project.org/")
  remotes::install_version("splitTools", version = "1.0.1", upgrade = "never", 
                           lib = here::here("rlib"), 
                           repos = "https://cloud.r-project.org/")
  remotes::install_version("tmle", version = "2.0.1.1", upgrade = "never", 
                           lib = here::here("rlib"), 
                           repos = "https://cloud.r-project.org/")
  remotes::install_version("DoubleML", version = "1.0.1", upgrade = "never", 
                           lib = here::here("rlib"), 
                           repos = "https://cloud.r-project.org/")
  remotes::install_version("mlr3verse", version = "0.3.1", upgrade = "never", 
                            lib = here::here("rlib"), 
                            repos = "https://cloud.r-project.org/")
  remotes::install_github("mlr-org/mlr3extralearners", lib = here::here("rlib"))
}

