# ----------------------------------------------------------------------------------------------- # 
# Script aim 1: In this script we fit a two-stage model for the association between pm25 and LBIC
# File: 02.main_analysis_two-stage_dlnm-lbic.R
# Author(s): Alan Domínguez , Xavier Basagaña
# Reviewer(s): Blanca Paniello-Castillo
# First edit: 13/08/2025 
# Last edit: 30/12/2026
# Version: 9
# --------------------------------------------------------------------------------------------- #

### --- packages --- ###
rm(list = ls())
library(dplyr);library(lubridate);library(purrr)
library(tidyr);library(ggplot2);library(ggtext)
library(dlnm);library(mvmeta);library(mixmeta)

##########################
### --- load data --- ###
#########################
lbic_ts_wide_all <- read.csv("01.data/02.processed/lbic_exp_spain_province_data.csv") # obtained in scipt 02.assign_lbic_exposure_provinces.R
dplyr::glimpse(lbic_ts_wide_all) # 41,873
names(lbic_ts_wide_all)
levels(as.factor(lbic_ts_wide_all$Provincia))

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

# note: Based on leung (2025) - formalization paper of the method
lbic_ts_wide_all <- lbic_ts_wide_all %>%
                    dplyr::mutate(lbic = LBICs,
                                  conception_week = as_date(conception_week),
                                  year = lubridate::year(conception_week),
                                  week_num = isoweek(conception_week),
                                  harm = sin(2 * pi * week_num / 52.18),
                                  harm2 = cos(2 * pi * week_num / 52.18),
                                  conception_month = month(conception_week),
                                  season = case_when(conception_month %in% c(12, 1, 2) ~ "winter",
                                                     conception_month %in% c(3, 4, 5) ~ "spring",
                                                     conception_month %in% c(6, 7, 8) ~ "summer",
                                                     conception_month %in% c(9, 10, 11) ~ "autumn"))

dplyr::glimpse(lbic_ts_wide_all)

############################
### --- Grid search --- ###
##########################
all_ts <- lbic_ts_wide_all
all_ts <- all_ts %>%
          dplyr::mutate(province  = as.factor(Provincia),
                        year  = as.factor(year),
                        season = as.factor(season),
                        month = as.factor(conception_month))

provinces <- levels(all_ts$province)

# defined grid search (based in previous LBIC-pregnancy loss studies)
grid <- expand.grid(pm_lag_df = 4:6,
                    temp_var_df = 3,
                    temp_lag_df = 4:6)

best_by_province <- vector("list", length(provinces))
names(best_by_province) <- provinces

for (i in seq_along(provinces)) {
  
  prov <- provinces[i]
  d <- dplyr::filter(all_ts, province == prov)
  
  pm_hist   <- as.matrix(d %>% dplyr::select(pm25_w1:pm25_w40))
  temp_hist <- as.matrix(d %>% dplyr::select(temp_w1:temp_w40))
  
  aic_vec <- rep(Inf, nrow(grid))
  
  for (g in seq_len(nrow(grid))) {
    
    cb_pm <- crossbasis(pm_hist,
                        argvar = list(fun = "lin"),
                        arglag = list(df = grid$pm_lag_df[g]))
    
    cb_temp <- crossbasis(temp_hist,
                          argvar = list(df = grid$temp_var_df[g]),
                          arglag = list(df = grid$temp_lag_df[g]))
    
    mod <- try(glm(lbic ~ cb_pm + cb_temp + year + month,
                   family = poisson(link = "log"),
                   data   = d), silent = TRUE)
    
    if (inherits(mod, "try-error")) next
    
    aic_vec[g] <- AIC(mod)
  }
  
  best_g <- which.min(aic_vec)
  
  best_by_province[[i]] <- tibble(province = prov,
                                  pm_lag_df = grid$pm_lag_df[best_g],
                                  temp_var_df = grid$temp_var_df[best_g],
                                  temp_lag_df = grid$temp_lag_df[best_g],
                                  AIC = aic_vec[best_g])
  
  cat("Province:", prov,
      "| best pm_lag_df =", grid$pm_lag_df[best_g],
      "| best temp_var_df =", grid$temp_var_df[best_g],
      "| best temp_lag_df =", grid$temp_lag_df[best_g], "\n")
}

best_by_province_df <- dplyr::bind_rows(best_by_province)

# export 
rio::export(best_by_province_df, "03.outputs/tables/results_grid_search.xlsx")
best_by_province_df <- readxl::read_xlsx("03.outputs/tables/results_grid_search.xlsx")

# most repeated selected combination for dlnm paramatrization across spanish provinces
mode_df_aic <- best_by_province_df %>%
               dplyr::count(pm_lag_df, temp_var_df, temp_lag_df, name = "n_provinces") %>%
               dplyr::arrange(desc(n_provinces)) %>%
               dplyr::slice(1)

best_by_province_df # selected parametrization by province
mode_df_aic # selected parametrization for dlnm

######################################################################################
### --- Two-stage metanalysis (pooling province levels)- without province level  --- ########################################################################################## 
######################################################################################

#######################################
### --- First stage - analysis --- ###
#####################################
all_ts <- lbic_ts_wide_all
dplyr::glimpse(all_ts)

### --- Fit separate models --- ### 
all_ts <- all_ts %>%
          dplyr::mutate(province = as.factor(Provincia),
                        year = as.factor(year),
                        season = as.factor(season),
                        month = as.factor(conception_month))

provinces <- levels(all_ts$province)
nlag <- 38 # pm25_w1:pm25_w40
pm_lag_df <- mode_df_aic$pm_lag_df  # df pm lag response
temp_var_df <- mode_df_aic$temp_var_df  # df temp exposure response
temp_lag_df <- mode_df_aic$temp_lag_df  # df temp lag response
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
  
  # cross-basis PM2.5: linear exposure
  cb_pm <- crossbasis(pm_hist,
                      argvar = list(fun = "lin"),
                      arglag = list(df = pm_lag_df))
  
  # cross-basis temperature: nonlinear exposure
  cb_temp <- crossbasis(temp_hist,
                        argvar = list(df  = temp_var_df),
                        arglag = list(df  = temp_lag_df))
  
  # first-stage province model
  mod <- glm(lbic ~ cb_pm + cb_temp + as.factor(year) + as.factor(month),
             family = quasipoisson(link = "log"),
             data   = d)
  
  ## ---- Predictor-specific summary in lag space (extract the estimates) ----
  cr_lag <- crossreduce(cb_pm, mod, type  = "var", value = pm_contrast, cen = pm_center)
  
  ylag  <- rbind(ylag, coef(cr_lag))
  rownames(ylag)[i] <- prov
  Slag[[i]]  <- vcov(cr_lag)
  
  # Retrieve lag basis from crossbasis 
  if (is.null(arglag_pm)) arglag_pm <- attr(cb_pm, "arglag")
}

####################################################################
### --- Hierarchical mixmeta: random effects CCAA/Provincia --- ###
###################################################################

### --- 1. Meta-data (one row per Provincia) aligned to ylag rows --- ###
meta_dat <- all_ts %>%
            distinct(Provincia, CCAA) %>%
            transmute(province  = factor(Provincia),
                      CCAA = factor(CCAA)) %>%
            filter(province %in% rownames(ylag)) %>%
            arrange(match(as.character(province), rownames(ylag)))

stopifnot(all(as.character(meta_dat$province) == rownames(ylag)))

### --- 2. Ensure S list is aligned and named correctly --- ###
S <- Slag
S <- S[rownames(ylag)]
stopifnot(all(names(S) == rownames(ylag)))

### --- 3. Fit hierarchical random-effects meta-analysis --- ###
# Full CCAA curve = fixed effects (intercept-only), with nested heterogeneity
meta_hier <- mixmeta(ylag ~ 1,
                     S = S,
                     data = meta_dat,
                     random = ~ 1|CCAA/province,
                     method = "reml",
                     control = list(showiter = TRUE, igls.inititer = 10))

summary(meta_hier)

# export meta model
rio::export(meta_hier, "03.outputs/models/meta_hier.rds")
meta_hier <- readRDS("03.outputs/models/meta_hier.rds")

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

nat_df

fig_nat <- ggplot(nat_df, aes(x = week, y = rr)) +
           geom_ribbon(aes(ymin = lci, ymax = uci), alpha = 0.25) +
           geom_line(linewidth = 1.3, color = "firebrick") +
           geom_hline(yintercept = 1, linetype = "dashed") +
           geom_vline(xintercept = 2, linetype = "dotted") +
           annotate("text", x = 1.5, y = Inf,
                    label = "Conception", angle = 90, vjust = 0.1, hjust = 1.1) +
           scale_y_log10() +
           scale_x_continuous(breaks = seq(0, 40, 2),
                              labels = function(x) ifelse(x == 0, "LMP (0)", x),
                              limits = c(0, 40)) +
          labs(x = "Gestational week",
               y = expression("RR per 10 "*mu*"g/"*m^3*" PM"[2.5])) + 
          theme_linedraw() +
          theme(axis.text.x = element_text(angle = 45, hjust = 1),
                panel.grid.major = element_blank(),
                panel.grid.minor = element_blank(),
                strip.background = element_rect(fill = "white", color = "white"),
                strip.text = element_text(color = "black"))

fig_nat

### --- export lag-response --- ##
rio::export(nat_df, "03.outputs/tables/lag_response_pm_national.csv")

###############################################################
### --- Province BLUP curves from hierarchical mixmeta --- ###
#############################################################

# lag basis
lags <- 0:(nlag - 1)
blag_pm <- do.call("onebasis", c(list(x = lags), arglag_pm))
k <- ncol(blag_pm)

prov_names <- rownames(ylag)
nprov <- length(prov_names)

# 1. Get BLUP object
bl_all <- mixmeta::blup(meta_hier, vcov = TRUE)

is_blup_list <- function(x, n_expected = NULL) {
  if (!is.list(x)) return(FALSE)
  if (!is.null(n_expected) && length(x) != n_expected) return(FALSE)
  if (length(x) == 0) return(FALSE)
  ok1 <- is.list(x[[1]]) && all(c("blup","vcov") %in% names(x[[1]]))
  ok2 <- ok1 && length(x[[1]]$blup) == k
  ok2
}

# 2.Identify province-level BLUP list
if (is_blup_list(bl_all, n_expected = nprov)) {
  bl_prov <- bl_all
} else {
  cand <- NULL
  if (is.list(bl_all)) {
    idx <- which(vapply(bl_all, is_blup_list, logical(1), n_expected = nprov))
    if (length(idx) >= 1) cand <- bl_all[[idx[1]]]
  }
  if (is.null(cand)) {
    stop("Could not locate a province-level BLUP list. Run: str(bl_all, max.level=2)")
  }
  bl_prov <- cand
}

# 3. Assign province names by ORDER (since BLUPs are unnamed)
names(bl_prov) <- prov_names

# 4. Build province BLUP curves
prov_curves <- imap_dfr(bl_prov, ~{
  if (length(.x$blup) != k) stop("Coef length mismatch for ", .y, ": ", length(.x$blup), " vs ", k)
  cp <- crosspred(blag_pm,
                  coef = .x$blup,
                  vcov = .x$vcov,
                  model.link = "log")
  tibble(province = .y,
         week = as.numeric(cp$predvar) + 3,
         rr = cp$allRRfit,
         lci = cp$allRRlow,
         uci = cp$allRRhigh)
})

cat("Province curves built:", n_distinct(prov_curves$province), "\n")
dplyr::glimpse(prov_curves)
prov_curves

# 5. Province BLUP curves + national pooled curve 
fig_prov_spaghetti <- ggplot() +
                      geom_line(data = prov_curves,
                                aes(x = week, y = rr, group = province),
                                alpha = 0.25, linewidth = 0.6, color = "gray40") +
                      geom_ribbon(data = nat_df,
                                  aes(x = week, ymin = lci, ymax = uci),
                                  alpha = 0.25, fill = "firebrick") +
                      geom_line(data = nat_df,
                                aes(x = week, y = rr),
                                linewidth = 1.3, color = "firebrick") +
                      geom_hline(yintercept = 1, linetype = "dashed") +
                      scale_y_log10() +
                      scale_x_continuous(breaks = seq(0, 40, 4), limits = c(1, 40)) +
                      labs(x = "Gestational week",
                           y = expression("RR per 10 "*mu*"g/"*m^3*" PM"[2.5]))  + 
                      theme_linedraw() +
                      theme(axis.text.x = element_text(hjust = 0.5),
                            panel.grid.major = element_blank(),
                            panel.grid.minor = element_blank(),
                            strip.background = element_rect(fill = "white", color = "white"),
                            strip.text = element_text(color = "black"))
  
library(patchwork)
fig_prov_spaghetti|fig_nat 

########################################
### --- Create final main figure --- ###
#######################################
library(RColorBrewer)

# Provinces to display
levels(as.factor(prov_curves$province))

# select provinces
prov_sel <- c("Asturias", "Barcelona", 
              "Bizkaia", "Córdoba", 
              "Madrid", "Murcia",
              "Valencia", "Zaragoza")

prov_curves_sel <- prov_curves %>%
                   filter(province %in% prov_sel) %>%
                   mutate(province = factor(province, levels = prov_sel)) 


fig_prov_selected <- ggplot() + 
                     geom_line(data = prov_curves_sel, 
                               aes(x = week, y = rr, color = province, group = province),
                               linewidth = 1.1, alpha = 0.95) +
                     geom_hline(yintercept = 1, linetype = "dashed") +
                     scale_color_brewer(palette = "Reds", direction = -1) +
                     geom_hline(yintercept = 1, linetype = "dashed") +
                     geom_vline(xintercept = 2, linetype = "dotted") +
                     annotate("text", x = 1.5, y = Inf,
                              label = "Conception", angle = 90, vjust = 0.1, hjust = 1.1) +
                     scale_y_log10() +
                     scale_x_continuous(breaks = seq(0, 40, 2),
                                        labels = function(x) ifelse(x == 0, "LMP(0)", x),
                                        limits = c(0, 40)) +
                     labs(x = "Gestational week",
                          y = expression("RR per 10 "*mu*"g/"*m^3*" PM"[2.5])) + 
                     theme_linedraw() +
                     theme(axis.text.x = element_text(angle = 45, hjust = 1),
                           panel.grid.major = element_blank(),
                           panel.grid.minor = element_blank(),
                           strip.background = element_rect(fill = "white", color = "white"),
                           strip.text = element_text(color = "black"))

fig_prov_selected

### --- export curve --- ###
ggsave(filename = "03.outputs/figures/fig2_BLUPS.png", plot = fig_prov_selected,
       width = 7, height = 3, 
       units = "in", dpi = 600)

rio::export(prov_curves, "03.outputs/tables/BLUPS_provinces.csv")
names(prov_curves)

#############################################
### --- export list with all objects --- ###
###########################################
results_pm_main <- vector("list")
results_pm_main <- list(pm_lag_df = pm_lag_df,
                        ylag = ylag,
                        Slag = Slag,
                        S = S,
                        arglag_pm = arglag_pm,
                        blag_pm = blag_pm,
                        meta_dat = meta_dat,
                        mixmeta_model = meta_hier,
                        mixmeta_summary = summary(meta_hier),
                        nat_df = nat_df,
                        fig_nat = fig_nat)

rio::export(results_pm_main, "03.outputs/results/main_results.rds")

#################################
### --- combined figures --- ###
###############################
fig2_combined <- (fig_nat/fig_prov_selected)
fig2_combined

ggsave(filename = "03.outputs/figures/fig2_combined.png", plot = fig2_combined ,
       width = 7, height = 6, units = "in",dpi = 600)

fig2_combined_v2 <- (fig_nat|fig_prov_selected)
fig2_combined_v2

ggsave(filename = "03.outputs/figures/fig2_combined_v2.png", plot = fig2_combined_v2,
       width = 12, height = 4, units = "in",dpi = 600)


# Build lag basis exactly as before
lags <- 0:(nlag - 1)
B <- do.call("onebasis", c(list(x = lags), arglag_pm))
B <- as.matrix(B)

# Pooled meta-analysis coefficients
beta <- coef(meta_hier)
V    <- vcov(meta_hier)

# Create cumulative design matrix:
# row i = sum of basis rows from lag 0 up to lag i
S <- t(vapply(seq_len(nrow(B)),
  function(i) colSums(B[1:i, , drop = FALSE]),
  numeric(ncol(B))))

# Cumulative log-RR and SE
cum_eta <- drop(S %*% beta)
cum_se  <- sqrt(diag(S %*% V %*% t(S)))

# Convert to RR scale
nat_cum_df <- tibble(week = lags + 3,   # keep your same alignment
                     rr   = exp(cum_eta),
                     lci  = exp(cum_eta - 1.96 * cum_se),
                     uci  = exp(cum_eta + 1.96 * cum_se))

view(nat_cum_df)


fig_nat_cum <- ggplot(nat_cum_df, aes(x = week, y = rr)) +
               geom_ribbon(aes(ymin = lci, ymax = uci), alpha = 0.25, fill = "gray40") +
               geom_line(linewidth = 1.3, color = "firebrick") +
               geom_hline(yintercept = 1, linetype = "dashed") +
               geom_vline(xintercept = 2, linetype = "dotted") +
               annotate("text", x = 1.5, y = Inf,
                        label = "Conception", angle = 90, vjust = 0.1, hjust = 3.3) +
               scale_x_continuous(breaks = seq(0, 40, 2),
                                  labels = function(x) ifelse(x == 0, "LMP (0)", x),
                                  limits = c(0, 40)) +
              labs(x = "Gestational week",
                   y = expression("Cumulative RR per 10 "*mu*"g/"*m^3*" PM"[2.5])) +
              theme_linedraw() +
              theme(axis.text.x = element_text(angle = 45, hjust = 1),
                    panel.grid.major = element_blank(),
                    panel.grid.minor = element_blank())

fig_nat/fig_nat_cum
rio::export(nat_cum_df, "03.outputs/tables/nat_cum_df.csv")
