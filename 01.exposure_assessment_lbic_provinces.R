# -------------------------------------------------------------------------------------------------- # 
# Script aim : In this script we assign exposure to each province/autonomous-city (52 spatial units)
# File: 01.exposure_assesment_lbic_provinces.R
# Author(s): Alan Domínguez 
# Reviewer(s): Blanca Paniello-Castillo
# First edit: 21/08/2025 
# Last edit: 30/12/2026
# Version: 4
# -------------------------------------------------------------------------------------------------- #

##########################
### --- load data --- ###
#########################

### --- Packages --- ###
library(dplyr);library(lubridate);library(tidyr);library(stringr);library(purrr);library(rio)

###############################################
### --- Lbic weekly Spain by provinces --- ###
#############################################
lbic_weekly_spain <- read.csv("01.data/02.processed/lbic_weekly_spain.csv") 
dplyr::glimpse(lbic_weekly_spain)
view(lbic_weekly_spain)

#####################################
### --- Spain province codes --- ###
###################################
province_codes <- readxl::read_xlsx("01.data/03.GIS/province_codes.xlsx")
dplyr::glimpse(province_codes)

##########################
### --- Exposures --- ###
#########################

### --- Air pollution exposures --- ###
ap_exposure <- readRDS("01.data/01.raw/exposure/AP_es.Rdata")
dplyr::glimpse(ap_exposure)

levels(as.factor(ap_exposure$location))

### --- Temperature exposures --- ###
temp_exposure <- read.csv("01.data/01.raw/exposure/spain_nuts3_era5land_2003_2018_daily_temp_agg_poarwei.csv")
dplyr::glimpse(temp_exposure)

levels(as.factor(lbic_weekly_spain$Provincia))

##################################################
### ---- Assing exposure to each Province --- ###
################################################

# PROVINCE NUTS3  (52 provinces) 
# note: Discussed with Raúl 
nuts3_to_prov <- tibble::tribble(~nuts3, ~Provincia,
  "ES111","Coruña","ES112","Lugo","ES113","Ourense","ES114","Pontevedra",
  "ES120","Asturias","ES130","Cantabria",
  "ES211","Araba/Álava","ES212","Gipuzkoa","ES213","Bizkaia",
  "ES220","Navarra","ES230","La Rioja",
  "ES241","Huesca",
  "ES242","Teruel",
  "ES243","Zaragoza",
  "ES300","Madrid",
  "ES411","Ávila","ES412","Burgos","ES413","León","ES414","Palencia",
  "ES415","Salamanca","ES416","Segovia","ES417","Soria",
  "ES418","Valladolid","ES419","Zamora",
  "ES421","Albacete","ES422","Ciudad Real","ES423","Cuenca",
  "ES424","Guadalajara","ES425","Toledo",
  "ES431","Badajoz","ES432","Cáceres",
  "ES511","Barcelona","ES512","Girona","ES513","Lleida","ES514","Tarragona",
  "ES521","Alicante","ES522","Castellón","ES523","Valencia",
  "ES531","Islas Baleares","ES532","Islas Baleares","ES533","Islas Baleares",
  "ES620","Murcia",
  "ES611","Almería","ES612","Cádiz","ES613","Córdoba","ES614","Granada",
  "ES615","Huelva","ES616","Jaén","ES617","Málaga","ES618","Sevilla",
  "ES630","Ceuta","ES640","Melilla",
  "ES701","Las Palmas",
  "ES702","Las Palmas",
  "ES703","Las Palmas",
  "ES704","Las Palmas",
  "ES705","Las Palmas",
  "ES706","Santa Cruz de Tenerife",
  "ES707","Santa Cruz de Tenerife",
  "ES708","Santa Cruz de Tenerife",
  "ES709","Santa Cruz de Tenerife")

### --- LBIC from 2003, ordered, with study_week --- ###
lbic_all <- lbic_weekly_spain %>%
            dplyr::mutate(conception_week = as_date(conception_week)) %>%
            dplyr::filter(conception_week >= as_date("2003-01-01")) %>%
            dplyr::arrange(Provincia, conception_week) %>%
            dplyr::group_by(Provincia) %>% 
            dplyr::mutate(study_week = row_number()) %>% ungroup()

# Use SUNDAY as the weekly anchor 
week_anchor <- 7L

### --- compute weekly exposures at NUTS3 level --- ###
ap_weekly <- ap_exposure %>%
             dplyr::mutate(date = as_date(date)) %>%
             dplyr::filter(str_detect(location, "^ES[0-9A-Z]{3}$"), location %in% nuts3_to_prov$nuts3) %>%
             dplyr::mutate(week_start = floor_date(date, "week", week_start = week_anchor)) %>%
             dplyr::group_by(location, week_start) %>%
             dplyr::summarise(pm25 = mean(pm25v0,    na.rm = TRUE),
                              .groups = "drop")

# Temperature: same Sunday anchor; filter to predifined NUTS3 provinces
temp_weekly <- temp_exposure %>%
               dplyr::mutate(date = as_date(date),
                             temp = if (mean(temp, na.rm = TRUE) > 200) temp - 273.15 else temp,
                             week_start = floor_date(date, "week", week_start = week_anchor)) %>%
               dplyr::filter(location %in% nuts3_to_prov$nuts3) %>%
               dplyr::group_by(location, week_start) %>%
               dplyr::summarise(temp = mean(temp, na.rm = TRUE), .groups = "drop")

# Merge AP + Temp weekly
exp_weekly <- ap_weekly %>% dplyr::full_join(temp_weekly, by = c("location","week_start"))
dplyr::glimpse(exp_weekly)

### --- collapse nuts3/Provincia --- ###
exp_weekly_prov <- exp_weekly %>%
                   dplyr::left_join(nuts3_to_prov, by = c("location" = "nuts3")) %>%
                   dplyr::group_by(Provincia, week_start) %>%
                   dplyr::summarise(across(c(pm25, temp), ~ mean(.x, na.rm = TRUE)),
                                   .groups = "drop")

dplyr::glimpse(exp_weekly_prov)
names(exp_weekly_prov)

################################################################################
### --- create expsoure histories from conception to 40 weeks gestation --- ###
##############################################################################

# note: we will run a forward dlnm (as defined by Wilson (2017))

# note: this is a forward process
make_forward <- function(df, vars, W = 40) {
  out <- arrange(df, week_start)
  for (k in 1:W) {
    out <- out %>% mutate(across(all_of(vars), ~ dplyr::lead(.x, k - 1),
                                 .names = "{.col}_w{k}"))
  }
  out %>% select(week_start, matches("_w\\d+$"))
}

### --- exposure in wide format --- ###
exp_wide_prov <- exp_weekly_prov %>%
                 dplyr::group_by(Provincia) %>%
                 dplyr::group_modify(~ make_forward(.x, vars = c("pm25","temp"), W = 40)) %>%
                 ungroup()

dplyr::glimpse(exp_wide_prov)

### --- Outcome (LBICs) with exposure data during 40 weeks of gestation --- ###
lbic_ts_wide_all <- lbic_all %>%
                    dplyr::left_join(exp_wide_prov,
                                     by = c("Provincia", "conception_week" = "week_start")) %>%
                    dplyr::arrange(Provincia, study_week)

dplyr::glimpse(lbic_ts_wide_all)

### --- Reorder weeks --- ###
id_cols <- c("PROREM", "conception_week", "LBICs", "Provincia", "study_week")

# find all exposure columns and sort by pollutant then week
exposure_cols <- names(lbic_ts_wide_all)[str_detect(names(lbic_ts_wide_all), "^(pm25|temp)_w\\d+$")]

# reorder
ord <- tibble(col = exposure_cols) %>%
       dplyr::mutate(pollutant = str_extract(col, "^(pm25|temp)"),
                     week  = as.integer(str_extract(col, "\\d+$")),
                     pollutant = factor(pollutant, levels = c("pm25","temp"))) %>%
        dplyr::arrange(pollutant, week)

# reselect 
lbic_ts_wide_all <- lbic_ts_wide_all %>% dplyr::select(all_of(id_cols), all_of(ord$col))
dplyr::glimpse(lbic_ts_wide_all)

### --- Export dataset --- ### 
rio::export(lbic_ts_wide_all, "01.data/02.processed/lbic_exp_spain_province_data.csv")

