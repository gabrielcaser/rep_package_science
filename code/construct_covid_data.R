### Creating Outcome Variables ----------------------------------------------

# Open parquet
sivep_full <- arrow::read_parquet(paste0(data_dir, "/intermediary/covid_day.parquet"))

# Load population data (outside the loop to avoid reloading)
df_population <- read.csv2(paste0(data_dir, "/raw/populacao.csv"), sep = ",") # source: https://iepsdata.org.br/data-downloads

## merging year of population with coorte
df_population <- df_population %>%
  mutate(coorte = recode(ano, '2020' = '2016', '2021' = '2020')) %>% 
  summarise(coorte = as.double(coorte), populacao, id_municipio = as.character(id_municipio), sigla_uf)

# Load general municipality deaths from SIM for 2015 as placebo
# Source: Ministry of Health, Mortality Information System (SIM), obtained via Base dos Dados
# (BigQuery table `basedosdados.br_ms_sim.municipio`, ano = 2015, id_municipio truncated to its first 6 digits).
# The extract is stored locally, so no BigQuery access is needed to run this script.
df_general_deaths_2015 <- read.csv(paste0(data_dir, "/raw/sim_general_deaths_2015.csv"),
                                   colClasses = c(id_municipio = "character")) %>%
  mutate(general_deaths_2015 = as.numeric(numero_obitos)) %>%
  select(id_municipio, general_deaths_2015)

# Define date adjustments to create different datasets
date_adjustments <- c(-30, -15, 0, 15, 30)

# Loop through each date adjustment
for (days_adjustment in date_adjustments) {
  
  # Calculate adjusted end date for cohort 2016
  end_date_adjusted <- as.Date(end_date_covid_2016) + days_adjustment
  
  # Print progress
  print(paste0("Processing dataset with ", days_adjustment, " days adjustment. End date: ", end_date_adjusted))
  
  # Filter data for cohort 2016 (2020)
  sivep_2020 <- sivep_full %>%
    filter((CLASSI_FIN == "SRAG COVID-19" | CLASSI_FIN == "SRAG não especificado") & 
             DT_SIN_PRI >= start_date_covid_2016 & DT_SIN_PRI <= end_date_adjusted) %>%
    group_by(id_municipio) %>%
    summarise(deaths = sum(EVOLUCAO == "Óbito", na.rm = TRUE),
              hosp = sum(HOSPITAL == "Sim", na.rm = TRUE),
              coorte = 2016) %>%
    arrange(desc(deaths)) 
  
  # Filter data for cohort 2020 (2021)
  sivep_2021 <- sivep_full %>%
    filter((CLASSI_FIN == "SRAG COVID-19") & DT_SIN_PRI > end_date_adjusted & DT_SIN_PRI <= end_date_covid_2020) %>% 
    group_by(id_municipio) %>%
    summarise(deaths = sum(EVOLUCAO == "Óbito", na.rm = TRUE),
              hosp = sum(HOSPITAL == "Sim", na.rm = TRUE),
              coorte = 2020) %>%
    arrange(desc(deaths)) 
  
  # Join cohorts
  sivep <- bind_rows(sivep_2020, sivep_2021)
  rm(sivep_2020, sivep_2021)
  
  # Rename columns
  sivep <- sivep %>% 
    rename(deaths_sivep = deaths, hosp_sivep = hosp)
  
  # Create delta outcomes
  sivep <- sivep %>%
    group_by(id_municipio) %>% 
    arrange(coorte) %>% 
    mutate(delta_deaths_sivep = deaths_sivep - lag(deaths_sivep, n = 1, default = NA),
           delta_hosp_sivep = hosp_sivep - lag(hosp_sivep, n = 1, default = NA)) %>% 
    arrange(desc(coorte))
  
  # Merge with population data
  sivep <- sivep %>% 
    ungroup()
  
  sivep <- left_join(sivep, df_population, by = c("id_municipio", "coorte"))
  
  # Merge general deaths 2015 from SIM
  sivep <- left_join(sivep, df_general_deaths_2015, by = "id_municipio")
  
  # Create outcome variables per 100k inhabitants
  sivep <- sivep %>% 
    dplyr::group_by(id_municipio, coorte) %>%
    dplyr::mutate(hosp_per_100k_inhabitants = (hosp_sivep / populacao) * 100000,
                  deaths_sivep_per_100k_inhabitants = (deaths_sivep / populacao) * 100000,
                  general_deaths_2015 = replace_na(general_deaths_2015, 0),
                  general_deaths_2015_per_100k = (general_deaths_2015 / populacao) * 100000) %>% 
    ungroup()
  
  # Save with appropriate filename
  if (days_adjustment < 0) {
    filename <- paste0(data_dir, "/intermediary/covid_data_minus_", abs(days_adjustment), "days.rds")
  } else if (days_adjustment > 0) {
    filename <- paste0(data_dir, "/intermediary/covid_data_plus_", days_adjustment, "days.rds")
  } else {
    filename <- paste0(data_dir, "/intermediary/covid_data.rds")
  }
  
  saveRDS(sivep, filename)
  print(paste0("Saved: ", filename))
}

# Clean up
rm(sivep_full, sivep)

# Process 2015 data for placebo
# Source: SINAN SRAG/influenza surveillance microdata for 2015, obtained via Base dos Dados
# (BigQuery table `basedosdados.br_ms_sinan.microdados_influenza_srag`, ano = 2015).
# The local file holds the municipality-level counts of notified SRAG cases: deaths (evolucao_caso == 2)
# and hospitalizations (internacao == 1) among cases that ended in death or were hospitalized, all classifications.
# Municipalities with no such case in 2015 are absent (set to zero in the regressions).
sivep_2015 <- read.csv(paste0(data_dir, "/raw/sinan_srag_2015_by_municipality.csv"),
                       colClasses = c(id_municipio = "character")) %>%
  mutate(coorte = 2016) %>%  # Assign to 2016 for placebo
  arrange(desc(deaths_sivep))

# Create delta outcomes (though not used for placebo)
sivep_2015 <- sivep_2015 %>%
  mutate(delta_deaths_sivep = deaths_sivep,
         delta_hosp_sivep = hosp_sivep)

# Merge with population data (use 2020 population for 2015, as approximation)
df_population_2015 <- df_population %>% filter(coorte == 2016)  # Use 2016 population
sivep_2015 <- left_join(sivep_2015, df_population_2015, by = c("id_municipio", "coorte"))

# Create outcome variables per 100k inhabitants
sivep_2015 <- sivep_2015 %>% 
  mutate(hosp_per_100k_inhabitants_2015 = (hosp_sivep / populacao) * 100000,
         deaths_sivep_per_100k_inhabitants_2015 = (deaths_sivep / populacao) * 100000)

# Save
saveRDS(sivep_2015, paste0(data_dir, "/intermediary/2015_data.rds"))

# Clean up
rm(sivep_2015, df_population_2015)