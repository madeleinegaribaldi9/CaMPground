#This script calibrates landcover‑specific damping depth (d),
#temperature decay (k), amplitude, and phase parameters for 
#a permafrost ground‑temperature model using an MCMC approach.

## =========================================================
## Permafrost ground temperature calibration model
## =========================================================

rm(list = ls())

## ---- USER SETTINGS -------------------------------------
set.seed(123)     # for reproducibility

data_dir   <- "C:/Users/ohararuk/OneDrive - NRCan RNCan/permafrost/temperature/new_model/pub/data"
output_dir <- "C:/Users/ohararuk/OneDrive - NRCan RNCan/permafrost/temperature/new_model/pub/output"

n_iter     <- 300000
burn_in    <- 5000

## Initial amplitude & phase modifiers
amp_initial <- 2
per_initial <- 0

required_pkgs <- c(
  "dplyr", "data.table", "gtools",
  "MASS", "lmerTest", "sjPlot"
)

invisible(
  lapply(required_pkgs, function(pkg) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Package not installed: ", pkg)
    }
    library(pkg, character.only = TRUE)
  })
)


Parameters <- fread(file.path(data_dir, "Calibration_V8.csv"))
GST        <- fread(file.path(data_dir, "Air_Temp_Calibration.csv"))
GT         <- fread(file.path(data_dir, "GT.csv"))

## Keep calibrated sites only
Parameters <- Parameters[Calibration == "Y"]

## ---- n-factors -----------------------------------------
nfCal <- function(FDDS, FDDA) FDDS / FDDA
ntCal <- function(TDDS, TDDA) TDDS / TDDA

rkCal <- function(FDDS, TDDG, FDDG, TDDS) {
  (FDDS + (TDDG - FDDG)) / TDDS
}

## ---- Ground surface temperature ------------------------
GSTcal <- function(T_air, n_factor) T_air * n_factor

## ---- Amplitude ----------------------------------------
AmpCal <- function(Tmax, Tmin) abs(Tmax - Tmin)

## ---- Ground temperature model --------------------------
GTcal <- function(GST, k, depth, Amp, d, month, ampl, period) {
  ((GST + 273.15) * exp(-k * depth)) -
    ((Amp * exp(-depth / d) / ampl) *
       sin((pi * month / 6) - (depth / d) + period))
}

Parameters <- Parameters %>%
  mutate(
    nf = nfCal(FDDS, FDDA),
    nt = ntCal(TDDS, TDDA),
    rk = rkCal(FDDS, TDDG, FDDG, TDDS),
    Amp_D1 = AmpCal(Max_D1, Min_D1),
    Amp_D2 = AmpCal(Max_D2, Min_D2)
  )

GT <- GT %>%
  dplyr::left_join(
    Parameters %>% dplyr::select(Site, Year, Amp_D1),
    by = c("Site", "Year")
  )


GST <- GST %>%
  left_join(
    Parameters %>% dplyr::select(Site, Year, nt, nf),
    by = c("Site", "Year")
  ) %>%
  mutate(
    GST_Model = ifelse(
      is.na(Temp_Air),
      NA,
      ifelse(Temp_Air >= 0,
             GSTcal(Temp_Air, nt),
             GSTcal(Temp_Air, nf))
    )
  )

GST_annual <- GST %>%
  group_by(Site, Year) %>%
  summarise(
    GST_Model = mean(GST_Model, na.rm = TRUE),
    GST_Obs   = mean(Temp_GS, na.rm = TRUE),
    .groups = "drop"
  )

GT <- GT %>%
  left_join(GST_annual, by = c("Site", "Year"))

landcover_params <- tibble(
  Landcover = unique(Parameters$Landcover),
  d = c(1.5,0.7,2.5,0.5,1,1,2.5,0.7,2.5,1.2,1.2),
  k = c(0.00025,0.001,0.002,0.013,0.001,
        0.01,0.007,0.02,0.0015,0.002,0.002)
)

Parameters <- Parameters %>%
  left_join(landcover_params, by = "Landcover")

GT <- GT %>%
  left_join(landcover_params, by = "Landcover")

GT <- GT %>%
  mutate(
    GT_Model = GTcal(
      GST_Obs, k, Depth, Amp_D1, d, Month,
      amp_initial, per_initial
    )
  )

par_init <- c(
  landcover_params$d,
  landcover_params$k,
  amp_initial,
  per_initial
)

par_min <- par_init * 0.1
par_max <- par_init * 5
par_max[23] <- par_init[23] * 10
par_max[24] <-  1.5
par_min[24] <- -1.5

logLik_GT <- function(GT_df) {
  err <- (GT_df$GT_Measured + 273.15 - GT_df$GT_Model)^2
  -0.5 * sum(err / var(GT_df$GT_Measured + 273.15, na.rm = TRUE),
             na.rm = TRUE)
}

par_old   <- par_init
J_old     <- logLik_GT(GT)

par_keep  <- matrix(par_old, nrow = 1)
J_keep    <- J_old
par_chain <- matrix(par_old, nrow = 1)

n_par <- length(par_init)

## Storage for covariance adaptation
par_corr <- matrix(par_init, nrow = 1)

## Initial covariance (small diagonal noise)
Covars <- diag(1e-6, n_par)

## Scaling constant (Gelman et al. 1996)
sd_prop <- (2.38^2) / n_par

for (simu in seq_len(n_iter)) {
  
  
  repeat {
    
    if (simu <= burn_in) {
      
      ## Random-walk phase
      par_new <- par_old +
        runif(n_par, -0.5, 0.5) * (par_max - par_min) / 5
      
    } else {
      
      ## Adaptive correlated proposal
      incr <- MASS::mvrnorm(
        n = 1,
        mu = rep(0, n_par),
        Sigma = Covars
      )
      
      par_new <- par_old + incr
    }
    
    ## Boundary check
    if (all(par_new > par_min & par_new < par_max)) break
  }
  
  
  ## Update GT parameters
  landcover_params$d <- par_new[1:11]
  landcover_params$k <- par_new[12:22]
  
  ## Update d and k directly (no joins)
  for (i in seq_along(landcover_params$Landcover)) {
    
    lc <- landcover_params$Landcover[i]
    
    GT$d[GT$Landcover == lc] <- par_new[i]
    GT$k[GT$Landcover == lc] <- par_new[i + length(landcover_params$Landcover)]
  }
  
  ## Now model temperature
  GT$GT_Model <- GTcal(
    GST = GT$GST_Obs,
    k   = GT$k,
    depth = GT$Depth,
    Amp   = GT$Amp_D1,
    d     = GT$d,
    month = GT$Month,
    ampl  = par_new[23],
    period = par_new[24]
  )
  
  J_new <- logLik_GT(GT)
  
  delta <- J_new - J_old
  
  if (log(runif(1)) < delta) {
    par_old <- par_new
    J_old   <- J_new
    par_keep <- rbind(par_keep, par_new)
    J_keep  <- c(J_keep, J_new)
   
  }
  
  
  par_corr <- rbind(par_corr, par_old)
  
  ## Update covariance occasionally (important for speed + stability)
  if (simu > burn_in && simu %% 200 == 0) {
    
    empirical_cov <- cov(par_corr)
    
    ## Adaptive Metropolis covariance
    Covars <- sd_prop * empirical_cov +
      diag(1e-6, n_par)
  }
  
  
  par_chain <- rbind(par_chain, par_old)
  if (simu %% 1000 == 0) message("Iteration ", simu)
}

par_post <- par_keep[(length(J_keep) / 2):length(J_keep), ]
par_mean <- colMeans(par_post)

write.csv(
  par_post,
  file.path(output_dir, "accepted_parameters_amp_per_v8.csv"),
  row.names = FALSE
)



