#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
library(tidyverse)
library(brms)
library(posterior)
library(bayesplot)

theme_set(theme_light())

decl <- read_csv(
  "data/Ven_Declaratives_data.csv"
)

#to make decl parallel to the data structure of interrogative
decl <- decl |>
  mutate(modality = "declarative") 

inter <- read_csv(
  "data/Ven_Interrogatives_data.csv"
)

#combine them into one dataset
f0_raw <- bind_rows(decl, inter)

#
#
#
#
#
#| label: tbl-recording-counts
#| tbl-cap: "Number of recordings by sentence modality and voice type."

recording_counts <- f0_raw |>
  distinct(modality, token_id, voice_type) |>
  count(modality, voice_type) |>
  pivot_wider(names_from = voice_type, values_from = n) |>
  select(modality, human, synthetic)

recording_counts |>
  mutate(modality = str_to_sentence(modality)) |>
  knitr::kable(col.names = c("Sentence modality", "Human", "Synthetic"))
#
#
#
#
#
#
#
#
#
#
#
#
#
#this function takes in a list of time points and a list of f0 points. "model" records 3 variables: beta0, beta1 and epsilon. We only need beta1 (slope), so return "coef(model)[2]"
get_slope <- function(time, f0) {
  model <- lm(f0 ~ time)

  unname(coef(model)[2]) #without "unname", it would be something like "time:4"; with unname, just return "4"
}
#
#
#
#
#
f0_slopes <- f0_raw |>
  group_by(
    modality,
    token_id, #each audio has a unique token_id
    voice_type,
    model
  ) |>
  summarise(
    duration_s = first(duration_s), 

    global_slope = get_slope(  #call the defined function here
      t_norm,
      f0_st #semitone
    ),

    final_slope = get_slope(
      t_norm[t_norm >= 0.8],  #align with the original study, take the last three time steps
      f0_st[t_norm >= 0.8]
    ),

    .groups = "drop"
  )
#
#
#
#
#
#| label: tbl-slope-summary
#| tbl-cap: "Mean F0 slopes by sentence modality and voice type. Slopes are expressed in semitones per unit of normalized time."

f0_slopes |>
  group_by(modality, voice_type) |>
  summarise(
    n = n(),
    mean_global = mean(global_slope),
    mean_final = mean(final_slope),
    .groups = "drop"
  ) |>
  knitr::kable(
    digits = 2,
    col.names = c("Sentence modality", "Voice type", "N",
                  "Mean global slope", "Mean sentence-final slope")
  )
#
#
#
#
#
f0_slopes <- f0_slopes |>
  mutate(
    source_token = str_extract(
      token_id,
      "ve[fm]_[0-9]{5}_[0-9]{11}"
    )
  )
#
#
#
#
#
f0_slopes |>
  count(modality, source_token, voice_type) |>
  pivot_wider(names_from = voice_type, values_from = n, values_fill = 0L) |>
  count(human, synthetic, name = "n_sets")
#
#
#
#
#
#
#
#
#
f0_long <- f0_slopes |>
  pivot_longer(
    cols = c(global_slope, final_slope),
    names_to = "slope_type",
    values_to = "slope"
  )

#
#
#
#
#
#| label: fig-f0-slopes
#| fig-cap: "Global and sentence-final F0 slopes by voice type and sentence modality."
#| fig-align: center

ggplot(
  f0_long,
  aes(x = voice_type, y = slope, fill = voice_type)
) +
  geom_violin(
    alpha = 0.4,
    trim = FALSE
  ) +
  geom_boxplot(
    width = 0.15,
    alpha = 0.6,
    outlier.shape = NA
  ) +
  facet_grid(
    slope_type ~ modality,
    scales = "free_y"
  ) +
  labs(
    x = "Speech source",
    y = "F0 slope (semitones / normalized time)",
    title = "F0 slopes by speech source and sentence modality"
  ) +
  theme_light() +
  theme(
    legend.position = "none"
  )
#
#
#
#
#
#
#
#
#
#
#
#
#| label: fig-f0-slope-histograms
#| fig-cap: "F0 slope distributions by sentence modality and voice type."
#| fig-align: center
#| fig-width: 7
#| fig-height: 6

slope_histogram_data <- f0_long |>
  mutate(
    slope_type = factor(
      slope_type,
      levels = c("global_slope", "final_slope"),
      labels = c("Global", "Sentence-final")
    ),
    modality = str_to_sentence(modality),
    voice_type = str_to_sentence(voice_type)
  )

ggplot(
  slope_histogram_data,
  aes(x = slope, y = after_stat(density))
) +
  geom_histogram(
    bins = 20,
    fill = "steelblue",
    colour = "white"
  ) +
  facet_grid(
    rows = vars(modality, voice_type),
    cols = vars(slope_type),
    scales = "free"
  ) +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 4)) +
  scale_y_continuous(n.breaks = 3) +
  labs(
    x = "F0 slope (semitones per unit of normalized time)",
    y = "Probability density"
  ) +
  theme_light() +
  theme(panel.grid.minor = element_blank())
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#set reference levels first
f0_slopes <- f0_slopes |>
  mutate(
    voice_type = relevel(
      factor(voice_type),
      ref = "human"
    ),

    modality = relevel(
      factor(modality),
      ref = "declarative"
    ),

    source_token = factor(source_token)
  )
#
#
#
#
#


priors_global <- c(
  prior(normal(-5, 10), class = "Intercept"), 

  prior(normal(0, 5), class = "b"),  # b: fixed-effects coefficients

  prior(exponential(0.2), class = "sd"), #sd: random effects' standard deviation

  prior(exponential(0.2), class = "sigma")
)
#
#
#
#
#
fit_global <- brm(
  formula = global_slope ~
    voice_type * modality +
    (1 | source_token), #optional random intercept for source token, because each set of 8+1 audios might be highly correlated

  data = f0_slopes,

  family = gaussian(),

  prior = priors_global,

  chains = 4,
  iter = 2000,
  warmup = 1000,
  cores = 4,
  file='cache/Global_F0',
  seed = 123
)
#
#
#
#
#
summary(fit_global)
#
#
#
#
#
#
#
#
#
#
#
#
draws <- as_draws_df(fit_global)
contrasts <- data.frame(
  synthetic_vs_human_declarative =
    draws[["b_voice_typesynthetic"]],

  synthetic_vs_human_interrogative =
    draws[["b_voice_typesynthetic"]] +
    draws[["b_voice_typesynthetic:modalityinterrogative"]],

  interrogative_vs_declarative_human =
    draws[["b_modalityinterrogative"]],

  interrogative_vs_declarative_synthetic =
    draws[["b_modalityinterrogative"]] +
    draws[["b_voice_typesynthetic:modalityinterrogative"]]
)
contrast_summary <- data.frame(
  contrast = names(contrasts),  #get column names

  mean = sapply(contrasts, mean), #get the mean for each column

  lower = sapply(
    contrasts,
    quantile,
    probs = 0.025
  ),

  upper = sapply(
    contrasts,
    quantile,
    probs = 0.975
  )
)

print(contrast_summary)
#
#
#
#
#
#
#
#
#
#
#
pp_check(fit_global, ndraws = 100)
#
#
#
#
#
#
#
mcmc_trace(fit_global, regex_pars = "^b_|sigma|sd_")
#
#
#
#
#
#
#
mcmc_areas(
  as.array(fit_global),
  pars = c(
    "b_Intercept",
    "b_voice_typesynthetic",
    "b_modalityinterrogative",
    "b_voice_typesynthetic:modalityinterrogative"
  ),
  prob = 0.95
)
#
#
#
#
#
#
#
#
#
#
#
effects_global <- conditional_effects(
  fit_global,
  effects = "modality:voice_type",
  robust = FALSE,
  prob = 0.95
)

plot(effects_global, plot = FALSE)[[1]]
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
#
draws <- draws |> 
  mutate(
    human_declarative = b_Intercept,
    synthetic_declarative = b_Intercept + b_voice_typesynthetic,
    human_interrogative = b_Intercept + b_modalityinterrogative,
    synthetic_interrogative = b_Intercept + b_voice_typesynthetic +
      b_modalityinterrogative +
      `b_voice_typesynthetic:modalityinterrogative`
  )

draws_long <- draws |>
  select(
    human_declarative, synthetic_declarative,
    human_interrogative, synthetic_interrogative
  ) |>
  pivot_longer(
    cols = everything(),
    names_to = c("voice_type", "modality"),
    names_sep = "_",
    values_to = "slope"
  )

#
#
#
#
#
posterior_summary <- draws_long |>
  group_by(voice_type, modality) |>
  summarise(
    posterior_mean = mean(slope),
    lower = quantile(slope, 0.025),
    upper = quantile(slope, 0.975),
    .groups = "drop"
  )
posterior_summary
#
#
#
#
#
#
#
observed_summary <- f0_slopes |>
  group_by(voice_type, modality) |>
  summarise(
    n = n(),
    observed_mean = mean(global_slope),
    observed_sd = sd(global_slope),
    .groups = "drop"
  )
observed_summary
#
#
#
#
#
comparison <- observed_summary |>
  left_join(
    posterior_summary,
    by = c("voice_type", "modality")
  ) |>
  mutate(
    difference = posterior_mean - observed_mean
  )

comparison
#
#
#
#
#
#
#
#
#

priors_final <- c(
  prior(normal(0, 30), class = "Intercept"), 

  prior(normal(0, 10), class = "b"),  # b: fixed-effects coefficients

  prior(exponential(0.05), class = "sd"),  #as lambda for exponential becomes smaller, allows higher sd and sigma

  prior(exponential(0.05), class = "sigma")
)
#
#
#
#
#
fit_final <- brm(
  formula = final_slope ~
    voice_type * modality +
    (1 | source_token), #optional random slope for source token, because each set of 8+1 audios might be highly correlated

  data = f0_slopes,

  family = gaussian(),

  prior = priors_final,

  chains = 4,
  iter = 2000,
  warmup = 1000,
  cores = 4,
  file='cache/Final_F0',
  seed = 123
)
#
#
#
#
#
summary(fit_final)
#
#
#
#
#
#
#
draws_final <- as_draws_df(fit_final)
contrasts_final <- data.frame(
  synthetic_vs_human_declarative =
    draws_final[["b_voice_typesynthetic"]],

  synthetic_vs_human_interrogative =
    draws_final[["b_voice_typesynthetic"]] +
    draws_final[["b_voice_typesynthetic:modalityinterrogative"]],

  interrogative_vs_declarative_human =
    draws_final[["b_modalityinterrogative"]],

  interrogative_vs_declarative_synthetic =
    draws_final[["b_modalityinterrogative"]] +
    draws_final[["b_voice_typesynthetic:modalityinterrogative"]]
)
contrast_summary_final <- data.frame(
  contrast = names(contrasts_final),  #get column names

  mean = sapply(contrasts_final, mean), #get the mean for each column

  lower = sapply(
    contrasts_final,
    quantile,
    probs = 0.025
  ),

  upper = sapply(
    contrasts_final,
    quantile,
    probs = 0.975
  )
)

print(contrast_summary_final)
#
#
#
#
#
pp_check(fit_final, ndraws = 100)
#
#
#
#
#
#
#
#
#
mcmc_trace(fit_final, regex_pars = "^b_|sigma|sd_")
#
#
#
#
#
#
#

mcmc_areas(
  as.array(fit_final),
  pars = c(
    "b_Intercept",
    "b_voice_typesynthetic",
    "b_modalityinterrogative",
    "b_voice_typesynthetic:modalityinterrogative"
  ),
  prob = 0.95
)
#
#
#
#
#
#
#
effects_final <- conditional_effects(
  fit_final,
  effects = "modality:voice_type",
  robust = FALSE,
  prob = 0.95
)

plot(effects_final, plot = FALSE)[[1]]
#
#
#
#
#
#
#
#
#
draws_final <- draws_final |> 
  mutate(
    human_declarative = b_Intercept,
    synthetic_declarative = b_Intercept + b_voice_typesynthetic,
    human_interrogative = b_Intercept + b_modalityinterrogative,
    synthetic_interrogative = b_Intercept + b_voice_typesynthetic +
      b_modalityinterrogative +
      `b_voice_typesynthetic:modalityinterrogative`
  )

draws_final_long <- draws_final |>
  select(
    human_declarative, synthetic_declarative,
    human_interrogative, synthetic_interrogative
  ) |>
  pivot_longer(
    cols = everything(),
    names_to = c("voice_type", "modality"),
    names_sep = "_",
    values_to = "slope"
  )
#
#
#
#
#
posterior_summary_final <- draws_final_long |>
  group_by(voice_type, modality) |>
  summarise(
    posterior_mean = mean(slope),
    lower = quantile(slope, 0.025),
    upper = quantile(slope, 0.975),
    .groups = "drop"
  )
posterior_summary_final
#
#
#
#
#
observed_summary_final <- f0_slopes |>
  group_by(voice_type, modality) |>
  summarise(
    n = n(),
    observed_mean = mean(final_slope),
    observed_sd = sd(final_slope),
    .groups = "drop"
  )
observed_summary_final
#
#
#
#
#
comparison_final <- observed_summary_final |>
  left_join(
    posterior_summary_final,
    by = c("voice_type", "modality")
  ) |>
  mutate(
    difference = posterior_mean - observed_mean
  )

comparison_final
#
#
#
#
#
#
#
#
#
comparison_all <- bind_rows(
  comparison |> mutate(slope_type = "Global"),
  comparison_final |> mutate(slope_type = "Final")
)
#
#
#
#
#
ggplot(
  comparison_all,
  aes(
    x = modality,
    y = posterior_mean,
    colour = voice_type,
    group = voice_type
  )
) +
  geom_line() +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = lower, ymax = upper),
    width = 0.1
  ) +
  facet_wrap(~ slope_type) +
  labs(
    x = "Modality",
    y = "F0 slope (ST / normalized time)",
    colour = "Voice type"
  ) +
  theme_minimal()
#
#
#
#
#
#
#
#
#
#
#
contrast_all <- bind_rows(
  contrast_summary |> mutate(slope_type = "Global"),
  contrast_summary_final |> mutate(slope_type = "Final")
)
#
#
#
#
#
ggplot(
  contrast_all,
  aes(
    x = mean,
    y = contrast,
    colour = slope_type
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey50"
  ) +
  geom_errorbar(
    aes(xmin = lower, xmax = upper),
    orientation = "y",
    width = 0.15,
    position = position_dodge(width = 0.5)
  ) +
  geom_point(
    size = 3,
    position = position_dodge(width = 0.5)
  ) +
  labs(
    x = "Posterior mean difference (95% CrI)",
    y = NULL,
    colour = "Slope type"
  ) +
  theme_minimal()
#
#
#
#
#
#
#
#
#
#
