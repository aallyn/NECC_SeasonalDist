## Record R and package versions used for the analyses (writes sessionInfo.txt at the project root)
pkgs <- c("brms", "tidybayes", "posterior", "tidyverse", "sf", "rnaturalearth", "rnaturalearthhires",
          "patchwork", "ggrepel", "gt", "gtExtras", "matrixStats", "here", "gmRi")
invisible(lapply(pkgs, library, character.only = TRUE))
info <- c(capture.output(sessionInfo()), "", "CmdStan / rstan:",
          tryCatch(paste("rstan", as.character(packageVersion("rstan"))), error = function(e) "rstan not installed"),
          tryCatch(paste("cmdstan", cmdstanr::cmdstan_version()), error = function(e) "cmdstanr not installed"))
writeLines(info, here::here("sessionInfo.txt"))
