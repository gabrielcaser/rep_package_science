# Description: This program creates sum stats

# Producing Mean between groups along time

## Opening main dataset
df <- readRDS(paste(data_dir, "/final/", data, sep = ""))
df_all_cohorts <- readRDS(paste(data_dir, "/final/", data_all_cohorts, sep = ""))

## Mantaining main vars
df_aux <- df_all_cohorts %>%
  dplyr::select(
    id_municipio,
    stem_background,
    coorte,
    X,
    tenure,
    idade,
    reeleito,
    mulher,
    instrucao,
    ideology_party

  )

## Opening covid day data

df_mean <- readRDS(paste(data_dir, "/intermediary/covid_day_data.rds", sep = ""))

df_mean <- df_mean %>%
  filter(EVOLUCAO == "Óbito")

df_mean <- df_mean %>% 
  mutate(coorte = case_when(as.numeric(format(df_mean$DT_SIN_PRI, "%Y")) == 2020 ~ as.factor(2016),
                            as.numeric(format(df_mean$DT_SIN_PRI, "%Y")) == 2021 ~ as.factor(2020)),
         month = as.numeric(format(df_mean$DT_SIN_PRI, "%m")))

df_mean <- df_mean %>%
reframe(id_municipio,
deaths = EVOLUCAO,
date_sintoms = DT_SIN_PRI,
month,
coorte,
srag_class = CLASSI_FIN)

df_mean <- df_mean %>%
  filter(!is.na(coorte))

df_mean <- merge(df_mean, df_aux, by = c("id_municipio", "coorte"), all.x = TRUE)

# getting sigla_uf

df_population <- read.csv2(paste0(data_dir, "/raw/populacao.csv"), sep = ",") # source: https://iepsdata.org.br/data-downloads

## merging year of population with coorte
df_population <- df_population %>%
  mutate(coorte = recode(ano, '2020' = '2016', '2021' = '2020')) %>% 
  summarise(coorte = as.factor(coorte), populacao, id_municipio = as.character(id_municipio), sigla_uf)


df_mean  <- left_join(df_mean, df_population, by = c("id_municipio", "coorte"))

# Replaceing null stem_backgroun for 0
df_mean <- df_mean %>%
  mutate(teste = as.numeric(stem_background))

df_mean <- df_mean %>%
  mutate(teste = ifelse(teste == 2, 1, 0))

df_mean <- df_mean %>% 
mutate(teste = ifelse(is.na(teste), 0, teste))

df_mean <- df_mean %>%
  mutate(stem_background = teste)

# Counting the number of unique id_municipio
n_distinct(df_mean$id_municipio)

# Droping the ones without population data
df_mean <- df_mean %>%
  filter(!is.na(populacao))
  # Aggregating to month level (only municipalities in the RDD sample, as in the paper)
  df_plot <- df_mean %>%
    filter(!is.na(X)) %>%
    group_by(id_municipio, coorte, month, stem_background, X) %>%
    summarise(deaths = n(), population = first(populacao)) %>%
    mutate(deaths_100k = (deaths / population) * 100000)

  # Aggregating to mean and then cumulative deaths (2020 only, mayors elected in 2016)
  df_plot <- df_plot %>%
    filter(coorte == 2016) %>%
    group_by(month, stem_background) %>%
    summarise(mean_deaths = mean(deaths)) %>%
    group_by(stem_background) %>%
    mutate(cum_deaths = cumsum(mean_deaths))

  month_labels <- c("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")
  p <- ggplot(df_plot, aes(x = month, y = cum_deaths, shape = as.factor(stem_background), group = stem_background)) +
    geom_line(aes(linetype = as.factor(stem_background)), linewidth = 0.5) +
    geom_point(size = 2.5) +
    scale_shape_manual(values = c("0" = 17, "1" = 15), labels = c("Non-STEM", "STEM")) +
    scale_linetype_manual(values = c("0" = "solid", "1" = "solid"), labels = c("Non-STEM", "STEM")) +
    scale_x_continuous(breaks = 1:12, labels = month_labels, expand = expansion(mult = 0.04)) +
    scale_y_continuous(breaks = seq(0, 70, by = 10), expand = expansion(mult = 0.04)) +
    labs(x = NULL, y = "Deaths", shape = "Background", linetype = "Background") +
    theme_classic(base_size = 10) +
    theme(
      panel.background     = element_rect(fill = "#fafafa", colour = NA),
      axis.text            = element_text(size = 9, colour = "black"),
      axis.line            = element_line(colour = "black", linewidth = 0.3),
      axis.ticks           = element_line(colour = "black", linewidth = 0.3),
      legend.position      = c(0.03, 0.98),
      legend.justification = c("left", "top"),
      legend.background    = element_blank(),
      legend.key           = element_blank()
    )

  ggsave(
    filename = paste0(output_dir, "/figures/mean_cumulative_deaths_stem_background_", 2016, ".png"),
    plot = p,
    height = 4.0,
    width = 5.5,
    dpi = 600
  )

  # Alternative versions of Figure 2: cumulative deaths per 100k inhabitants
  # Every municipality enters every month (zero when there is no death); cumulative deaths per 100k
  # are computed by municipality (2020 population) and then averaged by group
  deaths_month_2020 <- df_mean %>%
    filter(coorte == 2016) %>%
    count(id_municipio, month, name = "deaths")

  sample_2016 <- df %>%
    transmute(id_municipio, populacao, X, stem_background = as.numeric(as.character(stem_background)))

  plot_cum_deaths_100k <- function(sample_df, file_name) {
    n_group      <- table(sample_df$stem_background)
    group_labels <- c(paste0("Non-STEM (n = ", n_group[["0"]], ")"), paste0("STEM (n = ", n_group[["1"]], ")"))

    df_100k <- sample_df %>%
      tidyr::crossing(month = 1:12) %>%
      left_join(deaths_month_2020, by = c("id_municipio", "month")) %>%
      mutate(deaths = coalesce(deaths, 0L)) %>%
      arrange(id_municipio, month) %>%
      group_by(id_municipio) %>%
      mutate(cum_deaths_100k = cumsum(deaths) / populacao * 100000) %>%
      group_by(month, stem_background) %>%
      summarise(cum_deaths = mean(cum_deaths_100k), .groups = "drop")

    p <- ggplot(df_100k, aes(x = month, y = cum_deaths, shape = as.factor(stem_background), group = stem_background)) +
      geom_line(aes(linetype = as.factor(stem_background)), linewidth = 0.5) +
      geom_point(size = 2.5) +
      scale_shape_manual(values = c("0" = 17, "1" = 15), labels = group_labels) +
      scale_linetype_manual(values = c("0" = "solid", "1" = "solid"), labels = group_labels) +
      scale_x_continuous(breaks = 1:12, labels = month_labels, expand = expansion(mult = 0.04)) +
      scale_y_continuous(breaks = seq(0, 100, by = 10), expand = expansion(mult = 0.04)) +
      labs(x = NULL, y = "Deaths per 100k inhabitants", shape = "Background", linetype = "Background") +
      theme_classic(base_size = 10) +
      theme(
        panel.background     = element_rect(fill = "#fafafa", colour = NA),
        axis.text            = element_text(size = 9, colour = "black"),
        axis.line            = element_line(colour = "black", linewidth = 0.3),
        axis.ticks           = element_line(colour = "black", linewidth = 0.3),
        legend.position      = c(0.03, 0.98),
        legend.justification = c("left", "top"),
        legend.background    = element_blank(),
        legend.key           = element_blank()
      )

    ggsave(filename = paste0(output_dir, "/figures/", file_name), plot = p, height = 4.0, width = 5.5, dpi = 600)
  }

  # All 413 municipalities of the 2016 sample
  plot_cum_deaths_100k(sample_2016, "mean_cumulative_deaths_100k_stem_background_2016.png")

  # Only the 109 municipalities within the optimal bandwidth (|X| < 8.2 p.p.)
  plot_cum_deaths_100k(sample_2016 %>% filter(abs(X) < 0.082), "mean_cumulative_deaths_100k_stem_background_2016_bw.png")

# Regressions
df_regs <- df_mean %>%
    group_by(id_municipio, sigla_uf, coorte, stem_background, tenure, X, idade, mulher, reeleito, instrucao, ideology_party) %>%
    summarise(deaths = n(), population = first(populacao)) %>%
    mutate(deaths_100k = (deaths / population) * 100000)

  df_regs_month <- df_mean %>%
    group_by(id_municipio, sigla_uf, coorte, stem_background, month, tenure, X, idade, mulher, reeleito, instrucao, ideology_party) %>%
    summarise(deaths = n(), population = first(populacao)) %>%
    mutate(deaths_100k = (deaths / population) * 100000)

  # Average Population per stem_background
  df_regs_month %>%
    group_by(coorte, stem_background, X) %>%
    summarise(mean_population = mean(population, na.rm = FALSE))
# Replace missing tenure with 0
df_regs$tenure[is.na(df_regs$tenure)] <- 0

df_regs <- df_regs %>%
  ungroup() 

# Saving as .dta

haven::write_dta(df_regs, path = paste0(data_dir, "/intermediary/data_ols.dta"))
saveRDS(df_regs, paste0(data_dir, "/intermediary/data_ols.rds"))
haven::write_dta(df_regs_month, path = paste0(data_dir, "/intermediary/data_ols_month.dta"))
saveRDS(df_regs_month, paste0(data_dir, "/intermediary/data_ols_month.rds"))
skim(df_regs)

# Merging
df_population <- read.csv2(paste0(data_dir, "/raw/populacao.csv"), sep = ",") # source: https://iepsdata.org.br/data-downloads
df_population <- df_population %>%
  mutate(coorte = recode(ano, '2020' = '2016', '2021' = '2020')) %>% 
  reframe(coorte = as.factor(coorte), populacao, id_municipio = as.character(id_municipio))


# Cleaning NPI data
df <- df %>% # Removing NPI data from municipalities in 2020 chort (since this data only regards mayors elected in 2016)
  mutate(
    total_nfi = ifelse(coorte == 2020, NA, total_nfi),
    barreiras_sanitarias = ifelse(coorte == 2020, NA, barreiras_sanitarias),
    mascaras = ifelse(coorte == 2020, NA, mascaras),
    restricao_atv_nao_essenciais = ifelse(coorte == 2020, NA, restricao_atv_nao_essenciais),
    restricao_circulacao = ifelse(coorte == 2020, NA, restricao_circulacao),
    restricao_transporte_publico = ifelse(coorte == 2020, NA, restricao_transporte_publico)
  )

# Sum stats ---------------------------------------------------------------

# keeping only relevant variables
dat <- df[c(
  "stem_background",
  "tenure",
  "X",
  "mulher",
  "idade",
  "instrucao",
  "reeleito",
  "ideology_party",
  "populacao",
  "densidade",
  "idhm",
  "renda_pc",
  "per_populacao_urbana",
  "per_populacao_homens",
  "tx_med",
  "pct_desp_recp_saude_mun",
  "cob_esf",
  "tx_leito_sus",
  "ideology_municipality",
  "Y_deaths_sivep",
  "Y_hosp",
  "barreiras_sanitarias",
  "mascaras",
  "restricao_atv_nao_essenciais",
  "restricao_circulacao",
  "restricao_transporte_publico",
  "total_nfi"
)]

dat <- dat %>%
  summarise(
    "STEM Background" = as.numeric(stem_background) - 1,
    "Scientific Intensity (years in STEM)" = tenure,
    "Female" = as.numeric(mulher),
    "Age" = idade,
    "Education" = instrucao,
    "Incumbent when elected" = as.numeric(reeleito),
    "Party ideology" = ideology_party,
    "Deaths per 100k inhabitants" = Y_deaths_sivep,
    "Cordon sanitaire" = barreiras_sanitarias,
    "Face covering required" = mascaras,
    "Closure of non-essential activities" = restricao_atv_nao_essenciais,
    "Gathering prohibition" = restricao_circulacao,
    "Public transport restriction" = restricao_transporte_publico,
    "Number of Non-Pharma. Interventions" = total_nfi,
    "Log of population in 2010" = log(populacao),
    "Human Development Index" = idhm,
    "Per capita income" = renda_pc,
    "Population density" = densidade,
    "Urban population rate" = per_populacao_urbana,
    "Men population rate" = per_populacao_homens,
    "Physicians per 1k inhabitants" = tx_med,
    "Health municipal spending rate" = pct_desp_recp_saude_mun,
    "Community health agency coverage rate" = cob_esf,
    "Hospital beds per 100k population" = tx_leito_sus
  )



## creating table without groups

tab <- datasummary(All(data.frame(dat)) ~ N  + Min + Mean + Max + SD,
                   data = dat,
                   fmt = 2)
tab

datasummary(
  All(data.frame(dat)) ~ N  + Min + Mean + Max + SD,
  data = dat,
  fmt = 2,
  align = "lrrrrr",
  title = "Summary Statistics",
  output = paste0(output_dir, "/tables/table_sum_stats.tex")
)


## creating table with groups

dat$stem_background <- ifelse(dat[["STEM Background"]] == 1, "STEM", "Non-STEM")

datasummary_balance(
  ~ stem_background,
  dinm_statistic = "p.value",
  data = dat,
  fmt = 2,
  align = "lrrrrrr",
  title = "Summary Statistics by Group",
  output = paste0(output_dir, "/tables/table_sum_stats_groups.tex")
)

# ANCHOR Creating McCrary test figure
mctest  <- rddensity::rddensity(X = df$X, c = 0)
mc_plot <- rddensity::rdplotdensity(mctest, df$X)
png(file.path(output_dir, "figures", "mccrary_density_rddensity.png"),
    width = 1600, height = 1200, res = 200)
rddensity::rdplotdensity(mctest, df$X)
dev.off()

## Figures for STEM candidates ---------------------------------------------------------

### ANCHOR Main occupations (RAIS occupations)

profi <- df %>% 
  filter(stem_background == 1) %>%
  group_by(cbo_agregado_nome_caser.laverde.rothwell) %>%
  summarise(number = n(), .groups = "drop") %>%
  mutate(percentage = 100 * number / sum(number)) %>%
  slice_max(order_by = percentage, n = 10) %>%
  arrange(desc(percentage))

library(forcats)

profi <- profi %>%
  mutate(cbo_agregado_nome_caser.laverde.rothwell = fct_reorder(
    cbo_agregado_nome_caser.laverde.rothwell, percentage, .desc = FALSE
  ))

p <- ggplot(profi, aes(y = cbo_agregado_nome_caser.laverde.rothwell, x = percentage)) +
  geom_bar(pattern = "occupation", stat = "identity") +
  geom_text(aes(label = sprintf("%.0f%%", percentage)), 
            hjust = -0.1, 
            size = 5) +   
  theme_minimal(base_size = 16) +
  xlab("") +  
  ylab("Occupations") +
  xlim(0, 70) + 
  scale_fill_discrete(name = "occupation") +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_blank(),  
    axis.ticks.x = element_blank(),  
    axis.title = element_blank() 
  )

p

ggsave(
  filename = paste0(output_dir, "/figures/barplot_stem_cbos_stem_ocupacao.png"),
  plot = p,  
  height = 4.0,
  width = 10,
  dpi = 600 
)


### ANCHOR Main occupations (TSE occupations)

# Ensure variable exists and non-missing values
if(!"ocupacao" %in% names(df)) stop("A variável 'ocupacao' não existe em df")

# Compute shares by STEM status
# Translate occupation labels to English (manual mapping for common Portuguese terms)
occupation_mapper <- c(
  "prefeito" = "Mayor",
  "engenheiro" = "Engineer",
  "médico" = "Doctor",
  "professor" = "Teacher",
  "professor de ensino medio" = "High School Teacher",
  "servidor publico municipal" = "Municipal Public Servant",
  "servidor publico estadual" = "State Public Servant",
  "advogado" = "Lawyer",
  "administrador" = "Administrator",
  "empresario" = "Businessperson",
  "técnico" = "Technician",
  "agricultor" = "Farmer",
  "pecuarista" = "Rancher",
  "aposentado (exceto servidor publico)" = "Retired"
)

translate_occupation <- function(oc) {
  oc_lower <- tolower(oc)
  oc_trans <- occupation_mapper[oc_lower]
  oc_trans[is.na(oc_trans)] <- oc[is.na(oc_trans)]
  oc_trans
}

df_ocup <- df %>%
  filter(!is.na(ocupacao)) %>%
  group_by(stem_background, ocupacao) %>%
  summarise(number = n(), .groups = "drop") %>%
  group_by(stem_background) %>%
  mutate(percentage = 100 * number / sum(number)) %>%
  ungroup() %>%
  mutate(ocupacao_en = translate_occupation(ocupacao))

# Optional: verify all top labels are translated for debugging
untranslated_ocup <- df_ocup %>%
  distinct(ocupacao, ocupacao_en) %>%
  filter(ocupacao == ocupacao_en)
if(nrow(untranslated_ocup) > 0) {
  message("Untranslated occupations detected (objects kept in Portuguese):")
  print(untranslated_ocup)
}

# Top 5 STEM occupations
top5_stem <- df_ocup %>%
  filter(stem_background == 1) %>%
  slice_max(order_by = percentage, n = 5) %>%
  arrange(desc(percentage))

# Top 5 non-STEM occupations
top5_non_stem <- df_ocup %>%
  filter(stem_background == 0) %>%
  slice_max(order_by = percentage, n = 5) %>%
  arrange(desc(percentage))

# Plot function for top 5
plot_top5 <- function(df_plot, title, file, fill_color = "steelblue") {
  df_plot <- df_plot %>%
    mutate(ocupacao_en = fct_reorder(ocupacao_en, percentage, .desc = FALSE))

  # Title: passed in `title` argument, but not displayed in chart (removed per request)
  p <- ggplot(df_plot, aes(y = ocupacao_en, x = percentage)) +
    geom_col(fill = fill_color) +
    geom_text(aes(label = sprintf("%.1f%%", percentage)),
              hjust = -0.1,
              size = 4,
              fontface = "bold") +
    labs(x = NULL, y = NULL) +
    # original title for reference:
    # title = title
    theme_minimal(base_size = 14) +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank()) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.1)))

  ggsave(filename = file,
         plot = p,
         height = 4.5,
         width = 10,
         dpi = 600)
}

plot_top5(top5_stem,
          "Top 5 Occupations of STEM Candidates",
          paste0(output_dir, "/figures/barplot_ocupacao_stem_top5.png"),
          fill_color = "steelblue")

plot_top5(top5_non_stem,
          "Top 5 Occupations of Non-STEM Candidates",
          paste0(output_dir, "/figures/barplot_ocupacao_nonstem_top5.png"),
          fill_color = "grey70")

# Combined plot: união das principais ocupações de ambos os grupos
top_ocupacoes <- union(top5_stem$ocupacao, top5_non_stem$ocupacao)

df_combined <- df_ocup %>%
  filter(ocupacao %in% top_ocupacoes) %>%
  mutate(stem_group = ifelse(stem_background == 1, "STEM", "Non-STEM"))

# Order occupations by STEM share asc (smallest STEM at top of the plot)
stem_order <- df_combined %>%
  filter(stem_group == "STEM") %>%
  arrange(percentage) %>%
  pull(ocupacao_en)

# Ensure all occupations appear; put STEM-ranked first, then any remaining
total_levels <- c(unique(stem_order), setdiff(unique(df_combined$ocupacao_en), stem_order))

df_combined <- df_combined %>%
  mutate(
    stem_group = factor(stem_group, levels = c("Non-STEM", "STEM")),
    ocupacao_en = factor(ocupacao_en, levels = total_levels)
  )

p_combined <- ggplot(df_combined, aes(y = ocupacao_en, x = percentage, fill = stem_group)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = sprintf("%.1f%%", percentage)),
            position = position_dodge(width = 0.8),
            hjust = -0.1,
            size = 3.5,
            fontface = "bold") +
  # Title removed (for clean output as requested); keep in code comment below
  # Title would be: "Side by side comparison (STEM vs Non-STEM)"
  labs(x = NULL, y = NULL, fill = "Group") +
  theme_minimal(base_size = 14) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.title = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.y = element_text(size = 11, color = "black"),
        axis.ticks.y = element_blank()) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.1))) +
  scale_fill_manual(
    values = c("STEM" = "steelblue", "Non-STEM" = "grey70"),
    breaks = c("Non-STEM", "STEM")
  ) +
  coord_cartesian(clip = "off")

ggsave(filename = paste0(output_dir, "/figures/barplot_ocupacao_stem_vs_nonstem.png"),
       plot = p_combined,
       height = 5.5,
       width = 12,
       dpi = 600)


### getting all Brazilian municipalities

df_cities <- read.csv("data/raw/cities_and_states.csv")
df_cities$id_municipio <- as.character(df_cities$id_municipio)

df_boxplots <- merge(df_cities, df, by = c("id_municipio", "sigla_uf"), all = TRUE) # creating a dataset with all municipalities


### ploting

states <- df_boxplots %>%
  group_by(sigla_uf) %>% 
  dplyr::summarise(perc_stem = sum(stem_background == 1, na.rm = TRUE) / length(id_municipio)) %>% 
  arrange(desc(perc_stem))

box2 <- ggplot(states, aes(y = perc_stem * 100)) + 
  geom_boxplot() + 
  theme_minimal(base_size = 16) + 
  scale_y_continuous(labels = function(x) paste0(x, "%")) + # Adiciona o símbolo de %
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_blank()
  )


box2 

ggsave(
  filename = paste0(output_dir, "/figures/sumstats_boxplot.png"),
  plot = box2,  # Replace with the actual ggplot object
  height = 3.0,
  width = 2.5,
  dpi = 600
)

# ANCHOR Creating map  ---------------------------------------------------------

## states
#utils::remove.packages('geobr')
#devtools::install_github("ipeaGIT/geobr", subdir = "r-package")

clear_geobr_cache <- function() {
  cache_dir <- fs::path_temp("geobr")
  if (dir.exists(cache_dir)) {
    unlink(cache_dir, recursive = TRUE, force = TRUE)
  }
}

clear_geobr_cache()

# Maps saved from geobr 2015 files (same as read_state(year = 2015, simplified = FALSE)), to avoid depending on IPEA's server
dados_mapa <- readRDS(paste0(data_dir, "/raw/geobr_states_2015.rds"))

sf2 <- states 

dados_mapa <- dados_mapa %>% 
  rename(sigla_uf = abbrev_state)

sf2 <- left_join(dados_mapa, sf2, by = c("sigla_uf"))
dim(df)

sf2$perc_stem = sf2$perc_stem * 100

sf2 %>%
  ggplot() +
  geom_sf(aes(fill = perc_stem), alpha = 0.9, color = NA) +
  viridis::scale_fill_viridis(
    direction = 1,
    name="% of STEM mayors",
    na.value = "white"
  ) +
  theme_minimal(base_size = 16) + 
  theme(axis.title = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank())

ggsave(
  filename = paste0(output_dir, "/figures/mapa_stem_estados.png"),
 # plot = box2,  # Replace with the actual ggplot object
  height = 5.0,
  width = 10
)

## municipios

clear_geobr_cache()

# Same as read_municipality(year = 2015, simplified = TRUE)
mun <- readRDS(paste0(data_dir, "/raw/geobr_municipalities_2015_simplified.rds"))

mun <- mun %>% 
  rename(id_municipio = code_muni)

mun$id_municipio = substr(mun$id_municipio,1,6)

sf3 <- df %>% 
  filter(coorte == 2016)

sf3 <- left_join(mun, sf3, by = c("id_municipio"))

sf3 %>%
  ggplot() +
  geom_sf(data = subset(dados_mapa)) +
  geom_sf(aes(fill = stem_background), alpha = .7, color = NA) +
  scale_fill_manual(values = c("red", "blue"),
                    name = "STEM candidate",
                    na.value = "grey90",
                    labels = c("Lost","Won", "Not in top 3")) +
  theme_minimal(base_size = 16) +
  theme(axis.title = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank())

ggsave(
  filename = paste0(output_dir, "/figures/mapa_stem_municipios_2016.png"),
  # plot = box2,  # Replace with the actual ggplot object
  height = 5.0,
  width = 10,
  dpi = 600
)

# ANCHOR Plots - Discontinuity  ----------------------------------------------

## outcomes

### running regressions to get bandwidths

amostra <- cbind()

state.f = factor(df$sigla_uf)
state.d = model.matrix( ~ state.f + 0) # creating fixed effects

year.f = factor(df$coorte) # creating dummies
if (cohort_filter == "") {
  year.d = model.matrix(~year.f+0)
}
if (cohort_filter == "2016_") {
  year.d = 1
}

covsZ  = cbind(
    state.d,
    year.d,
    df$mulher,
    df$ideology_party,
    df$instrucao,
    df$reeleito,
    df$idade,
    df$idade * df$idade) # Controls

r4 = rdrobust(
  df$Y_deaths_sivep,
  df$X,
  p      = poli,
  kernel = k,
  h      = 0.082,
  subset = amostra,
  covs   = covsZ
)
r5 = rdrobust(
  df$Y_hosp,
  df$X,
  kernel = k,
  #h      = janela,
  p      = poli,
  subset = amostra,
  covs   = covsZ
)

summary(r4)
summary(r5)

### hosp 

df_plots <- df[abs(df$X) < r4$bws[1], ]

state.f = factor(df_plots$sigla_uf)
state.d = model.matrix( ~ state.f + 0) # creating fixed effects

year.f = factor(df_plots$coorte) # creating dummies
if (cohort_filter == "") {
  year.d = model.matrix(~year.f+0)
}
if (cohort_filter == "2016_") {
  year.d = 1
}

covsZ  = cbind(state.d,
               year.d,
               df_plots$mulher,
               df_plots$ideology_party,
               df_plots$instrucao,
               df_plots$reeleito,
               df_plots$idade,
               df_plots$idade * df_plots$idade) # Controls

hosp <- rdplot(df_plots$Y_hosp, df_plots$X,
               covs = covsZ,
               p = poli,
               binselect = "esmv",
               kernel = k,
               x.label = "STEM candidate's margin of victory",
               y.label = "",
               title = "(A) Impact of Treatment on Hospitalizations"
               )


### deaths


death <- rdplot(df_plots$Y_deaths_sivep , df_plots$X,
                covs = covsZ,
                p = poli,
                scale = 2,
                binselect = "esmv",
                kernel = k,
                x.label = "STEM candidate's margin of victory",
                y.label = "Deaths per 100k inhabitants",
                title = ""
               )

death <- death$rdplot

death <- death +
  theme_minimal(base_size = 15) +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.title = element_text(size = 10, face = "plain"),
    title = element_text(size = 12),
    panel.grid = element_blank(),
    line = element_line(size = 1.5)
  ) +
  geom_line(size = 2)

death

hosp <- hosp$rdplot

hosp <- hosp +
  theme_minimal(base_size = 15) +
  theme(plot.title = element_text(hjust = 0.5)) +
  theme(
    axis.title = element_text(size = 10, face = "plain"),
    title = element_text(size = 12),
    panel.grid = element_blank()
  )

hosp

plots <- death

plots

ggsave(paste0(output_dir, "/figures/bigsample_plots_outcomes.png"), plot = plots,
       width = 8.0,
       height = 5,
       units = "in")

# ANCHOR Presentation Discontinuity Plots

fit_full <- lm.fit(cbind(covsZ, 1), df_plots$Y_deaths_sivep)
df_plots$Y_adj <- fit_full$residuals + mean(df_plots$Y_deaths_sivep)

# ── FILTER TO BANDWIDTH WINDOW ─────────────────────────────────────────────
#df_plot       <- df[abs(df$X) < h_plot, ]
df_plots$side  <- ifelse(df_plots$X < 0, "Non-STEM wins", "STEM wins")

# ── BIN MEANS (14 per side, evenly spaced) ─────────────────────────────────
n_bins <- 14      # bins per side (matches paper's scale=2, esmv)
  make_bins <- function(x, y, n = n_bins) {
    breaks <- seq(min(x), max(x), length.out = n + 1)
    do.call(rbind, lapply(seq_len(n), function(i) {
      idx <- x >= breaks[i] & x < breaks[i + 1]
      if (sum(idx) < 2) return(NULL)
      data.frame(x_mid  = (breaks[i] + breaks[i + 1]) / 2,
                y_mean = mean(y[idx]),
                n_obs  = sum(idx))
    }))
  }

bins_l <- make_bins(df_plots$X[df_plots$X <  0], df_plots$Y_adj[df_plots$X <  0])
bins_r <- make_bins(df_plots$X[df_plots$X >= 0], df_plots$Y_adj[df_plots$X >= 0])
bins_l$side <- "Non-STEM wins"
bins_r$side <- "STEM wins"
df_bins <- rbind(bins_l, bins_r)

# ── FITTED LINES ───────────────────────────────────────────────────────────
fit_l <- lm(Y_adj ~ X, data = df_plots[df_plots$X <  0, ])
fit_r <- lm(Y_adj ~ X, data = df_plots[df_plots$X >= 0, ])

xl <- data.frame(X = seq(min(df_plots$X[df_plots$X <  0]), 0,                        length.out = 300))
xr <- data.frame(X = seq(0,                               max(df_plots$X[df_plots$X >= 0]), length.out = 300))

df_lines <- rbind(
  data.frame(X = xl$X, Y = predict(fit_l, xl), side = "Non-STEM wins"),
  data.frame(X = xr$X, Y = predict(fit_r, xr), side = "STEM wins")
)

# ── COLOURS ────────────────────────────────────────────────────────────────
col_left       <- "#2166ac"
col_right      <- "#d6604d"
col_left_faint <- "#92c5de"
col_right_faint<- "#f4a582"

# ── FIGURE ─────────────────────────────────────────────────────────────────
fig2b <- ggplot() +

  # Layer 1: faint individual municipality dots (background)
  geom_point(data = df_plots[df_plots$X <  0, ],
             aes(x = X, y = Y_adj),
             colour = col_left_faint, size = 1.8, alpha = 0.45, shape = 16) +
  geom_point(data = df_plots[df_plots$X >= 0, ],
             aes(x = X, y = Y_adj),
             colour = col_right_faint, size = 1.8, alpha = 0.45, shape = 16) +

  # Layer 2: fitted lines
  geom_line(data = df_lines,
            aes(x = X, y = Y, colour = side),
            linewidth = 2.0) +

  # Layer 3: bin means as solid diamonds (foreground)
  geom_point(data = df_bins,
             aes(x = x_mid, y = y_mean, colour = side),
             size = 3.5, shape = 18) +

  # Cutoff line
  geom_vline(xintercept = 0, linetype = "dashed",
             colour = "black", linewidth = 0.8, alpha = 0.6) +

  # Scales and labels
  scale_colour_manual(
    values = c("Non-STEM wins" = col_left, "STEM wins" = col_right),
    name   = NULL
  ) +
  scale_x_continuous(
    breaks = seq(-0.08, 0.08, by = 0.02),
    limits = c(-0.085, 0.085),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_y_continuous(
    breaks = seq(0, 260, by = 50),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    x     = "STEM candidate's margin of victory",
    y     = "Deaths per 100k inhabitants",
    title = ""
  ) +

  # Paper theme
  theme_minimal(base_size = 16) +
  theme(
    plot.title      = element_text(hjust = 0.5, size = 14),
    axis.title      = element_text(size = 14, face = "plain"),
    axis.text       = element_text(size = 12, color = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = c(0.98, 0.98),
    legend.justification = c("right", "top"),
    legend.background = element_rect(fill = NA, colour = NA),
    legend.key = element_rect(fill = NA, colour = NA),
    legend.text     = element_text(size = 12),
    legend.title    = element_blank(),
    axis.line       = element_line(colour = "black", linewidth = 0.4)
  )

ggsave(
  filename = "outputs/figures/fig2b_combined.png",
  plot     = fig2b,
  width    = 8.0,
  height   = 5.0,
  units    = "in",
  dpi      = 300
)