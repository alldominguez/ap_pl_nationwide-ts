# -------------------------------------------------------------------------------------------- # 
# Script aim: In this script we fit a g-computation model for estimate pregnancy loss in the 
# the additive scale assuming the nationwide curve as the true-lag biological shape 
# File: 03.g_comp-lbic.R
# Author(s): Alan Domínguez, Marianthi-Anna Kioumourtzoglou, Xavier Basagaña 
# First edit: 13/08/2025 
# Last edit: 30/12/2026
# Version: 9
# -------------------------------------------------------------------------------------------- #

rm(list = ls())
library(tidyverse);library(dplyr);library(tibble);library(lubridate)
library(purrr);library(tidyr);library(dlnm);library(ggplot2);library(mvmeta)
library(tibble);library(splines);library(MASS);library(mixmeta)

##########################
### --- load data --- ###
#########################

lbic_ts_wide_all <- read.csv("adominguez/Pregnancy_loss-Early-adapt/01.data/02.processed/lbic_exp_spain_province_data.csv")
dplyr::glimpse(lbic_ts_wide_all)
names(lbic_ts_wide_all)
levels(as.factor(lbic_ts_wide_all$Provincia))
names(lbic_ts_wide_all)

##########################################
### --- Prepara data for analysis --- ### 
########################################

prov_to_ccaa <- tibble::tribble( ~Provincia, ~CCAA,
                                 "Almería", "Andalucía",
                                 "Cádiz", "Andalucía",
                                 "Córdoba", "Andalucía",
                                 "Granada", "Andalucía",
                                 "Huelva", "Andalucía",
                                 "Jaén", "Andalucía",
                                 "Málaga", "Andalucía",
                                 "Sevilla", "Andalucía",
                                 "Huesca", "Aragón",
                                 "Teruel", "Aragón",
                                 "Zaragoza", "Aragón",
                                 "Asturias", "Asturias",
                                 "Islas Baleares", "Islas Baleares",
                                 "Las Palmas", "Canarias",
                                 "Santa Cruz de Tenerife", "Canarias",
                                 "Cantabria", "Cantabria",
                                 "Albacete", "Castilla-La Mancha",
                                 "Ciudad Real", "Castilla-La Mancha",
                                 "Cuenca", "Castilla-La Mancha",
                                 "Guadalajara", "Castilla-La Mancha",
                                 "Toledo", "Castilla-La Mancha",
                                 "Ávila", "Castilla y León",
                                 "Burgos", "Castilla y León",
                                 "León", "Castilla y León",
                                 "Palencia", "Castilla y León",
                                 "Salamanca", "Castilla y León",
                                 "Segovia", "Castilla y León",
                                 "Soria", "Castilla y León",
                                 "Valladolid", "Castilla y León",
                                 "Zamora", "Castilla y León",
                                 "Barcelona", "Cataluña",
                                 "Girona", "Cataluña",
                                 "Lleida", "Cataluña",
                                 "Tarragona", "Cataluña",
                                 "Alicante", "Comunidad Valenciana",
                                 "Castellón", "Comunidad Valenciana",
                                 "Valencia", "Comunidad Valenciana",
                                 "Badajoz", "Extremadura",
                                 "Cáceres", "Extremadura",
                                 "Coruña", "Galicia",
                                 "Lugo", "Galicia",
                                 "Ourense", "Galicia",
                                 "Pontevedra", "Galicia",
                                 "Madrid", "Comunidad de Madrid",
                                 "Murcia", "Región de Murcia",
                                 "Navarra", "Navarra",
                                 "Araba/Álava", "País Vasco",
                                 "Bizkaia", "País Vasco",
                                 "Gipuzkoa", "País Vasco",
                                 "La Rioja", "La Rioja",
                                 "Ceuta", "Ceuta",
                                 "Melilla", "Melilla")

# Join dataset with CCAA variable 
lbic_ts_wide_all <- lbic_ts_wide_all %>%
  dplyr::left_join(prov_to_ccaa, by = "Provincia") %>%
  dplyr::mutate(CCAA = as.factor(CCAA))

# check if everything looks correct 
lbic_ts_wide_all %>% dplyr::filter(is.na(CCAA)) %>% dplyr::distinct(Provincia)
dplyr::glimpse(lbic_ts_wide_all)

#######################################
### --- Create time indicators --- ###
######################################

# note: Based on leung (2025) - formalization paper of the method and Leung (2003) - Bias amplification and variance inflation
lbic_ts_wide_all <- lbic_ts_wide_all %>%
  dplyr::mutate(lbic = LBICs,
                conception_week = as_date(conception_week),
                year = lubridate::year(conception_week),
                week_num = isoweek(conception_week),
                harm = sin(2*pi*week_num/52.18),
                harm2 = cos(2*pi*week_num/52.18),
                conception_month = month(conception_week),
                season = case_when(conception_month %in% c(12, 1, 2) ~ "winter",
                                   conception_month %in% c(3, 4, 5) ~ "spring",
                                   conception_month %in% c(6, 7, 8) ~ "summer",
                                   conception_month %in% c(9, 10, 11) ~ "autumn"))

dplyr::glimpse(lbic_ts_wide_all)

########################################################################################
### --- Two-stage metanalysis (pooling province levels)- without province level  --- ###
#######################################################################################

#######################################
### --- First stage - analysis --- ###
#####################################
all_ts <- lbic_ts_wide_all
dplyr::glimpse(all_ts)

### --- Fit separate models --- ### 
all_ts <- all_ts %>%
          dplyr::mutate(province  = as.factor(Provincia),
                        year   = as.factor(year),
                        season = as.factor(season),
                        month = as.factor(conception_month))

provinces <- levels(all_ts$province)
nlag <- 38 # pm25_w1:pm25_w38 -> lags 0..37
pm_lag_df <- 4  # df pm lag response
temp_var_df <- 3  # df temp exposure response
temp_lag_df <- 4  # df temp lag response
pm_contrast <- 10  # 10 ug/m3
pm_center <- 0  # centered at 0

### --- 1) Stage 1: province-specific DLNM + predictor-specific lag summary --- ###
ylag <- NULL # coef matrix (province × lag basis params)
Slag<- vector("list", length(provinces))
names(Slag) <- provinces
arglag_pm <- NULL # lag basis attributes from cb_pm

for (i in seq_along(provinces)) {
  prov <- provinces[i]
  d <- filter(all_ts, province == prov)
  
  # exposure histories
  pm_hist <- as.matrix(d %>% dplyr::select(pm25_w1:pm25_w38))
  temp_hist <- as.matrix(d %>% dplyr::select(temp_w1:temp_w38))
  
  # cross-basis PM2.5: linear exposure, spline lag
  cb_pm <- crossbasis(pm_hist,
                      argvar = list(fun = "lin"),
                      arglag = list(df = pm_lag_df))
  
  # cross-basis temperature: nonlinear exposure, spline lag
  cb_temp <- crossbasis(temp_hist,
                        argvar = list(df  = temp_var_df),
                        arglag = list(df  = temp_lag_df))
  
  # first-stage province model
  mod <- glm(lbic ~ cb_pm + cb_temp + as.factor(year) + as.factor(month),
             family = quasipoisson(link = "log"),
             data   = d)
  
  ## predictor-specific summary in lag space (extract the estimates) 
  cr_lag <- crossreduce(cb_pm, mod, type  = "var", value = pm_contrast, cen = pm_center)
  
  ylag  <- rbind(ylag, coef(cr_lag))
  rownames(ylag)[i] <- prov
  Slag[[i]]  <- vcov(cr_lag)
  
  # Retrieve lag basis from crossbasis 
  if (is.null(arglag_pm)) arglag_pm <- attr(cb_pm, "arglag")
}

############################################################################################################
### --- Hierarchical mixmeta: random effects CCAA/Provincia and  national pooled lag–response curve --- ###
##########################################################################################################

dplyr::glimpse(lbic_ts_wide_all)

## 1) Meta-data (one row per Provincia) aligned to ylag rows
meta_dat <- lbic_ts_wide_all %>%
            dplyr::distinct(Provincia, CCAA) %>%
            dplyr::transmute(province = factor(Provincia),
                             CCAA = factor(CCAA)) %>%
            dplyr::filter(province %in% rownames(ylag)) %>%
            dplyr::arrange(match(as.character(province), rownames(ylag)))

stopifnot(all(as.character(meta_dat$province) == rownames(ylag)))

## 2) Ensure S list is aligned and named correctly
S <- Slag
S <- S[rownames(ylag)]
stopifnot(all(names(S) == rownames(ylag)))

## 3) Fit hierarchical random-effects meta-analysis
# note: Full CCAA curve = fixed effects (intercept-only), with nested heterogeneity
meta_hier <- mixmeta(ylag ~ 1,
                     S = S,
                     data = meta_dat,
                     random = ~ 1 | CCAA/province,
                     method = "reml",
                     control = list(showiter = TRUE, igls.inititer = 10))

summary(meta_hier)

## 4) Build lag basis (same as in estimation) and predict NATIONAL pooled curve
lags <- 0:(nlag - 1)
blag_pm <- do.call("onebasis", c(list(x = lags), arglag_pm))

cp_nat <- crosspred(blag_pm,
                    coef = coef(meta_hier),
                    vcov = vcov(meta_hier),
                    model.link = "log")

nat_df <- tibble(week = as.numeric(cp_nat$predvar) + 3,
                 rr = cp_nat$allRRfit,
                 lci = cp_nat$allRRlow,
                 uci = cp_nat$allRRhigh)

fig_nat <- ggplot(nat_df, aes(x = week, y = rr)) +
           geom_ribbon(aes(ymin = lci, ymax = uci), alpha = 0.25) +
           geom_line(linewidth = 1.3, color = "firebrick") +
           geom_hline(yintercept = 1, linetype = "dashed") +
           scale_y_log10() +
           scale_x_continuous(breaks = seq(0, 40, 4), limits = c(1, 40)) +
           labs(x = "Gestational week", y = expression("Pooled RR per 10 "*mu*"g/"*m^3*" PM"[2.5])) + 
           theme_linedraw() +
           theme(axis.text.x = element_text(hjust = 0.5),
                 panel.grid.major = element_blank(),
                 panel.grid.minor = element_blank(),
                 strip.background = element_rect(fill = "white", color = "white"),
                 strip.text = element_text(color = "black"))

fig_nat

###############################
### --- G computation  --- ###
#############################

# note: In this version, we estimate pregnancy losses attributable to a 5 ug/m3 increase
# in observed PM2.5 levels, instead of comparing fixed exposure values.

# note: here we define some parameters 
nsim <- 1000
pm_increase <- 1 # hypothetical increase in observed PM2.5, in ug/m3
preg_weeks <- 39 # just for cumulative/impact scaling later (as in Heo and Mike's paper)
weeks_g  <- 1:38 # gestational weeks in g-computation
set.seed(123) # set de seed 

# First we build the lag basis used by the pooled model (we use 4 basis functions)
lags <- 0:(nlag - 1)
blag <- do.call("onebasis", c(list(x = lags), arglag_pm))
k <- ncol(blag)

#######################################################################################
### --- 1. Extract pooled coefficients and covariance for parametric bootstrap --- ###
#####################################################################################

b_hat <- as.numeric(coef(meta_hier))
V_fix <- as.matrix(vcov(meta_hier))
stopifnot(length(b_hat) == k, all(dim(V_fix) == c(k, k)))

## Random-effects covariance (heterogeneity) from mixmeta
Psi_list <- suppressWarnings(try(vcov(meta_hier, type = "Psi"), silent = TRUE))

Psi_total <- matrix(0, k, k)  
if (!inherits(Psi_list, "try-error")) {
  if (is.list(Psi_list)) {
    Psi_mats <- Psi_list[unlist(lapply(Psi_list, is.matrix))]
    if (length(Psi_mats) > 0) Psi_total <- Reduce(`+`, lapply(Psi_mats, as.matrix))
  } else if (is.matrix(Psi_list)) {
    Psi_total <- as.matrix(Psi_list)
  }
  if (!all(dim(Psi_total) == c(k, k))) Psi_total <- matrix(0, k, k)
}

# note: to calculate the total variance used to simulate "true curves" across provinces

################################
### --- Main assumption --- ###
##############################

# note: This was discussed with MAK and Xavier and we agree that this is the best way to estimate
# (as far as we know) the additive estimates using g-computation in a two-stage.
# note 2: we are assuming that the true biological curve should be the one estimated pooling all the results
# since it's more stable than the ones that we estimate by province. 

#  V_fix captures uncertainty in national mean curve
#  Psi_total captures real between-province heterogeneity around that mean
V_draw <- V_fix + Psi_total

# We simulate nsim sets of national PM lag-curve coefficients
B_sim <- MASS::mvrnorm(n = nsim, mu = b_hat, Sigma = V_draw)

## function for increasing one gestational week’s observed PM2.5 exposure
make_increased_hist_oneweek <- function(pm_hist_df, increase, w) {
  out <- pm_hist_df
  out[[paste0("pm25_w", w)]] <- out[[paste0("pm25_w", w)]] + increase
  out
}

# exporting simulated lag-basis coefficients for plotting/reconstruction  
#rio::export(B_sim, "03.outputs/models/sim_basis_lag_nationwide.csv")

# this is only for plotting purpose
#B_sim_mat <- as.matrix(B_sim)
#storage.mode(B_sim_mat) <- "double"
#blag_mat <- as.matrix(blag)
#storage.mode(blag_mat) <- "double"
#reconstructed_curves <- exp(B_sim_mat %*% t(blag_mat))

# exporting reconstructed curves 
#rio::export(reconstructed_curves, "03.outputs/models/reconstructed_curves_sim_basis_nationwide.csv")
#rio::export(meta_hier, "03.outputs/models/g_comp_hier.rds")
#rio::export(blag_mat, "03.outputs/models/blag_gcomp.rds")

##################################################################################
### --- 3. Built a g-computation for ONE province and ONE simulated curve --- ###
################################################################################

gcomp_prov_one_draw <- function(d_prov, b_draw) {
  
  # exposure histories
  pm_hist_df  <- d_prov %>% dplyr::select(pm25_w1:pm25_w38)
  temp_hist_m <- as.matrix(d_prov %>% dplyr::select(temp_w1:temp_w38))
  
  # temperature basis (province-specific nuisance)
  cb_temp <- crossbasis(temp_hist_m,
                        argvar = list(df = temp_var_df),
                        arglag = list(df = temp_lag_df))
  
  # nuisance model (same structure as stage-1, but WITHOUT PM)
  # Assumption: confounding control lives here (temp + year + month)
  mod_nuis <- glm(lbic ~ cb_temp + as.factor(year) + as.factor(month),
                  family = quasipoisson(link = "log"),
                  data = d_prov)
  
  # province-specific nuisance linear predictor
  eta_nuis <- as.numeric(model.matrix(mod_nuis) %*% coef(mod_nuis))
  
  # observed PM2.5 exposure history
  cb_obs <- crossbasis(as.matrix(pm_hist_df),
                       argvar = list(fun = "lin"),
                       arglag = arglag_pm)
  
  # expected LBIC under observed PM2.5
  mu_obs <- exp(eta_nuis + as.numeric(cb_obs %*% b_draw))
  
  # Following Mike-approach: for each week w, intervene on that lag only
  # Here, the intervention is a 1 ug/m3 increase in observed PM2.5 at week w
  res_w <- lapply(weeks_g, function(w) {
    
    pm_increased_df <- make_increased_hist_oneweek(pm_hist_df,
                                                   increase = pm_increase,
                                                   w = w)
    
    # here we need to use SAME basis definition as the observed data
    cb_increased <- crossbasis(as.matrix(pm_increased_df),
                               argvar = list(fun = "lin"),
                               arglag = arglag_pm)
    
    # counterfactual expected LBIC under observed vs increased PM2.5 at week w
    mu_increased <- exp(eta_nuis + as.numeric(cb_increased %*% b_draw))
    
    # average over time (same as Mike: mean over observed rows)
    cd <- mean(mu_increased - mu_obs, na.rm = TRUE)  # change in expected LBIC
    
    # losses are positive when increased PM2.5 decreases expected LBIC
    loss <- -cd
    
    tibble(week = w,
           cd = cd,
           loss = loss)
  }) %>% bind_rows()
  
  res_w %>% mutate(loss_cum_1_38 = cumsum(loss))
}

#################################################################
### --- 4. Fit g-computation all provinces x nsim curves --- ###
###############################################################

# note: this will take a while (52 provinces*1000 curves) 
provinces <- levels(all_ts$province)

gcomp_long <- purrr::map_dfr(seq_len(nsim), function(s) {
  
  b_draw <- B_sim[s, ]  # reconstructed "true biological shape" from simulated basis
  
  purrr::map_dfr(provinces, function(prov) {
    
    d_prov <- all_ts %>% filter(province == prov)
    
    out <- gcomp_prov_one_draw(d_prov, b_draw)
    
    out %>% mutate(sim = s, Provincia = as.character(prov))
  })
})

dplyr::glimpse(gcomp_long)
rio::export(gcomp_long, "adominguez/Pregnancy_loss-Early-adapt - coauthors/03.outputs/tables/gcomp_long_v4.csv")

