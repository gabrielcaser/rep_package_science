# This program run moderation analysis
set.seed(1234)

# Oppening ----------------------------------------------------------------
df <- readRDS(paste(data_dir, "/final/", data, sep = ""))

# Creating vars
df_subset <- df
df_subset$inter_tenure_stem  <- df_subset$tenure  * (as.double(df_subset$stem_background) - 1)


# Samples
pdata_top3 <- pdata.frame(df_subset, c("sigla_uf"))
pdata_top1 <- pdata_top3[pdata_top3$stem_background == 1, ]
pdata_top2 <- pdata_top3[pdata_top3$stem_position %in% c("eleito","segundo") , ]

# Final table

top3 <- plm(
  Y_deaths_sivep ~ stem_background + inter_tenure_stem ,
  data = pdata_top3,
  index = c("sigla_uf"),
  model = "within" ,
  effect = "twoways"
)

top3_controls <- plm(
  Y_deaths_sivep ~ stem_background + inter_tenure_stem + mulher + ideology_party + reeleito + instrucao,
  data = pdata_top3,
  index = c("sigla_uf"),
  model = "within" ,
  effect = "twoways"
)

top2 <- plm(
  Y_deaths_sivep ~  stem_background + inter_tenure_stem ,
  data = pdata_top2,
  index = c("sigla_uf"),
  model = "within" ,
  effect = "twoways"
)
top2_controls <- plm(
  Y_deaths_sivep ~  stem_background + inter_tenure_stem + mulher + ideology_party + reeleito + instrucao ,
  data = pdata_top2,
  index = c("sigla_uf"),
  model = "within"  ,
  effect = "twoways"
)

top1 <- plm(
  Y_deaths_sivep ~  tenure,
  data = pdata_top1,
  index = c("sigla_uf"),
  model = "within" ,
  effect = "twoways"
)
top1_controls <- plm(
  Y_deaths_sivep ~  tenure + mulher + ideology_party + reeleito + instrucao ,
  data = pdata_top1,
  index = c("sigla_uf"),
  model = "within"  ,
  effect = "twoways"
)


models <- list(
  "STEM Top 3" = top3,
  "STEM Top 3" = top3_controls,
  "STEM Top 2" = top2,
  "STEM Top 2" = top2_controls,
  "STEM Top 1" = top1,
  "STEM Top 1" = top1_controls
)

modelsummary(
  models,
  vcov = function(x) vcovHC(x, type = "HC1", cluster = "group"),
  output = paste(output_dir, "/tables/moderation_tenure.tex", sep = ""),
  title = "Moderating effects of scientific intensity on the impact of STEM background",
  stars = TRUE,
 coef_map = c(
   "stem_background1" = "STEM Background",
   "inter_tenure_stem" = "STEM x Sci. Intensity",
   "tenure" = "Scientific Intensity",
   "mulherTRUE" = "Woman Mayor",
   "ideology_party" = "Ideology of the Party",
   "reeleitoTRUE" = "Reelected",
   "instrucao" = "Education Level"
 ),
 gof_omit = "IC|Log|Adj|Within|Between|R2|RMSE|Std.Errors",
  add_rows = data.frame(
    term = c("Mayor Controls", "State FE"),
    `Model 1` = c("No", "Yes"),
    `Model 2` = c("Yes", "Yes"),
    `Model 3` = c("No", "Yes"),
    `Model 4` = c("Yes", "Yes"),
    `Model 5` = c("No", "Yes"),
    `Model 6` = c("Yes", "Yes"),
    check.names = FALSE
  )
)

# Table S12 (appendix layout) ----------------------------------------------
# Same six models and the same HC1 standard errors (clustered by state) as above.
# CAUTION: `index = c("sigla_uf")` has a single index, so plm builds the second ("time")
# dimension from the row order inside each state, and effect = "twoways" then adds fixed
# effects for that within-state row position. The estimates therefore depend on the order of
# the rows in the dataset and are not state-fixed-effects-only estimates (use
# effect = "individual" for state FE only).
s12_ct    <- lapply(models, function(m) coeftest(m, vcov = vcovHC(m, type = "HC1", cluster = "group")))
s12_stars <- function(p) ifelse(p < 0.01, "***", ifelse(p < 0.05, "**", ifelse(p < 0.10, "*", "")))
s12_num   <- function(x) gsub("-", "$-$", sprintf("%.3f", x), fixed = TRUE)
s12_est   <- function(ct, term) if (term %in% rownames(ct)) paste0(s12_num(ct[term, 1]), s12_stars(ct[term, 4])) else ""
s12_se    <- function(ct, term) if (term %in% rownames(ct)) paste0("(", sprintf("%.3f", ct[term, 2]), ")") else ""
s12_terms <- c(stem_background1 = "STEM Background",
               inter_tenure_stem = "STEM $\\times$ Scientific Intensity",
               tenure = "Scientific Intensity")
s12_rows <- unlist(lapply(names(s12_terms), function(tm) c(
  paste0(s12_terms[[tm]], " & ", paste(sapply(s12_ct, s12_est, term = tm), collapse = " & "), " \\\\"),
  paste0(" & ", paste(sapply(s12_ct, s12_se, term = tm), collapse = " & "), " \\\\"))))
s12_nobs <- sapply(models, function(m) length(m$residuals))
writeLines(c(
  "\\begin{table}[htbp]", "\\centering",
  "\\caption{Duration of prior STEM occupational experience and cumulative COVID-19 deaths per 100,000 inhabitants}",
  "\\label{tab:si_tenure_moderation}",
  "\\footnotesize",
  "\\resizebox{\\ifdim\\width>0.95\\textwidth 0.95\\textwidth\\else\\width\\fi}{!}{%",
  "\\begin{tabular}{lcccccc}", "\\toprule",
  " & Top 3 & Top 3 & Top 2 & Top 2 & Top 1 & Top 1 \\\\",
  paste0(" & ", paste0("(", 1:6, ")", collapse = " & "), " \\\\"),
  "\\midrule", s12_rows, "\\midrule",
  paste0("Num. Obs. & ", paste(s12_nobs, collapse = " & "), " \\\\"),
  "Leader Controls & No & Yes & No & Yes & No & Yes \\\\",
  "State FE & Yes & Yes & Yes & Yes & Yes & Yes \\\\",
  "\\bottomrule", "\\end{tabular}}", "\\par\\vspace{2pt}",
  "\\parbox{0.95\\textwidth}{\\footnotesize Note: Ordinary least squares regressions, not regression discontinuity estimates. Years of prior STEM occupational experience are measured over 2003--2015; SD = 2.91 years. Three nested election samples: ``Top 3'' (any STEM candidate among the top three), ``Top 2'' (STEM candidate among the top two), ``Top 1'' (STEM candidate won). Leader controls: gender, ideology, incumbency status, education. State fixed effects included. Heteroskedasticity-robust (HC1) standard errors clustered by state in parentheses. Stars: * p $<$ 0.10, ** p $<$ 0.05, *** p $<$ 0.01. These estimates are supportive heterogeneity evidence; causal identification rests on the regression discontinuity design in Table 1 of the main text.}",
  "\\end{table}"),
  paste(output_dir, "/tables/table_S12_tenure_moderation.tex", sep = ""))
