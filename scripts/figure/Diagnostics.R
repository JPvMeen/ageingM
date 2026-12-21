# packages
packages <- c(
  "ggplot2", "dplyr", "tidyr", "readr", "cowplot",
  "grid", "latex2exp", "showtext", "sysfonts", "tidyverse", "ggnewscale"
)

# Install only missing packages (grid comes with R).
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing) > 0L) {
  install.packages(missing, repos = "https://cloud.r-project.org")
}

# Load all packages.
lapply(packages, library, character.only = TRUE)

source("functions/format_PLOS.R")

# extract mortality heatmap
# mortality results for influenza A
df_mort <- read_csv("output/mortality_influenza_2025_v50_f005_coverage80_20261020.csv") %>%
  rename(vac_start = first_age, mortality_abs = total_mortality)

  # prep function (relative mortality)
prep_for_plot_nu <- function(df, value_col) {
  keep_imm <- c(5, 2, 1, 0.5)   # vaccine-induced immunity (years)

  df %>%
    mutate(
      R0            = as.numeric(R0),
      vac_start_num = as.numeric(vac_start),
      imm_years     = as.numeric(nu_duration_years),
      is_no_vacc    = vac_start_num >= 130
    ) %>%
    filter(imm_years %in% keep_imm) %>%
    group_by(imm_years, R0) %>%
    mutate(
      baseline = if (any(is_no_vacc)) .data[[value_col]][which(is_no_vacc)[1]] else NA_real_
    ) %>%
    ungroup() %>%
    filter(!is_no_vacc, dplyr::between(vac_start_num, 0, 100)) %>%
    tidyr::drop_na(baseline) %>%
    mutate(
      rel       = .data[[value_col]] / baseline,
      R0_factor = factor(sprintf("%g", R0),
                         levels = sprintf("%g", sort(unique(R0)))),
      imm_label = factor(paste0("Immunity: ", imm_years, " yr"),
                         levels = paste0("Immunity: ", rev(keep_imm), " yr"))
    )
}

mortality_df <- prep_for_plot_nu(df_mort, "mortality_abs")

mortality_df %>% 
    filter(
        R0 <= 2, 
        imm_years == 1
        ) %>% 
    arrange(desc(rel), R0) %>% 
    select(vac_start_num, mortality_abs, rel, R0)

mortality_df %>% 
    filter(
        R0 == 1.75, 
        nu %in% c(0.5,1)
        ) %>% 
    arrange(desc(vac_start_num)) %>% 
    select(vac_start_num, mortality_abs, nu, rel)

mortality_df %>% select(nu, nu_duration_years, imm_years) %>% unique()

selected_RO <- 1.75

sets_of_interest <- mortality_df %>% 
    filter(
        R0 == selected_RO, 
        nu %in% c(0.5,1),
        vac_start_num %in% c(91,92,93,94,95,96,97,98,99)
        ) %>% 
    arrange(desc(vac_start_num)) %>% 
    select(vac_start_num, R0, nu, nu, rel, mortality_abs)

sets_of_interest

sets_of_interest %>% filter(nu == 0.5)
###### 
# compare timeseries
######

# packages
packages <- c(
  "ggplot2", "dplyr", "tidyr", "readr", "cowplot",
  "grid"
)

# Install only missing packages (grid comes with R).
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing) > 0L) {
  install.packages(missing, repos = "https://cloud.r-project.org")
}

# Load all packages.
lapply(packages, library, character.only = TRUE)

source("functions/format_PLOS.R")

sci_fmt <- function(x) {
  fmt <- format(x, scientific = TRUE)
  gsub("e\\+0?", "e", fmt)
}

#################################################
# Time plots for influenza A scenario #
#################################################

diagnostics_dir <- "output/diagnostics"
output_tag <- "figure4_baseline"

files <- list.files(
  path = diagnostics_dir,
  pattern = "\\.csv$",
  full.names = TRUE
)

read_scenarios <- function(type) {

  pattern <- paste0(
    "^", type, "_", output_tag,
    "_fva([0-9p]+)_R0_([0-9p]+)_nu_([0-9p]+)\\.csv$"
  )

  tibble(file = files) %>%
    mutate(filename = basename(file)) %>%
    filter(str_detect(filename, pattern)) %>%
    extract(
      filename,
      into = c("fva", "R0", "nu"),
      regex = pattern
    ) %>%
    mutate(
      across(
        c(fva, R0, nu),
        ~ as.numeric(str_replace_all(.x, "p", "."))
      ),
      nu_duration_years = 1 / nu,
      data = map(file, ~ read_csv(.x, show_col_types = FALSE))
    ) %>%
    select(-file) %>%
    unnest(data)
}

# Read and combine all available scenarios
df_ts <- read_scenarios("time_series") 

df_ta <- read_scenarios("time_age") %>%
  left_join(
    sets_of_interest %>%
      select(vac_start_num, R0, nu, rel),
    by = c("fva" = "vac_start_num", "R0", "nu")
  )

t_ref <- 150

df_ts <- df_ts %>%
  left_join(
    sets_of_interest %>%
      select(vac_start_num, R0, nu, rel),
    by = c("fva" = "vac_start_num", "R0", "nu")
  ) %>%
  mutate(t_rel = t - t_ref)

# colours
col_low    <- "#56B4E9"
col_mid    <- "#E69F00"
col_high   <- "red"
col_low_w  <- "white" # "#c7e4fb"

# time-series theme

remove_x_all <- theme(
  axis.title.x = element_blank(),
  axis.text.x  = element_blank(),
  axis.ticks.x = element_blank()
)

# top panel: compartments over time
df_top <- df_ts %>%
  select(t_rel, S, I, R, V) %>%
  pivot_longer(-t_rel, names_to = "compartment", values_to = "value") %>%
  mutate(
    compartment = factor(compartment, levels = c("S", "I", "R", "V"))
  )

p_top <- ggplot() +
  geom_line(
    data = dplyr::filter(df_top, compartment != "I"),
    aes(x = t_rel, y = value, colour = compartment),
    linewidth = 0.4
  ) +
  geom_line(
    data = dplyr::filter(df_top, compartment == "I"),
    aes(x = t_rel, y = value, colour = compartment),
    linewidth = 0.4
  ) +
  scale_colour_manual(
    values = c(
      S = col_low,
      I = col_mid,
      R = "grey20",
      V = "grey70"
    ),
    breaks = c("S", "I", "R", "V"),  # <- force legend order
    name = NULL
  ) +
  scale_x_continuous(
    limits = c(0, 100),
    expand = c(0, 0),
    breaks = seq(0, 100, 20)
  ) +
  scale_y_continuous(labels = sci_fmt) +
  labs(
    x = NULL,
    y = "Number"
  ) +
  theme_pub +
  remove_x_all +
  theme(
    legend.position      = c(0.02, 0.97),
    legend.justification = c(0, 1),
    legend.background    = element_rect(fill = "white", colour = "grey80"),
    legend.margin        = margin(t = 1, r = 5, b = 2, l = 2),
    legend.key.width     = unit(0.6, "lines"),
    legend.key.height    = unit(0.6, "lines")
  )

#
# Mortality colour palette
#

rel_min <- 0.8
rel_max <- 1.2
alpha_min <- 0.1

mortality_colour <- function(rel) {

  # Blue for <= 1, vermilion for > 1
  hue <- ifelse(rel <= 1, "#0072B2", "#D55E00")

  # Opacity based on absolute distance from 1
  opacity <- scales::rescale(
    pmin(abs(rel - 1), 0.2),
    from = c(0, 0.2),
    to = c(alpha_min, 1)
  )

  scales::alpha(hue, opacity)
}

# Generate matching continuous colour bar
eps <- 1e-6

pal_breaks <- c(rel_min, 1, 1 + eps, rel_max)

pal_colours <- mortality_colour(pal_breaks)

pal_values <- scales::rescale(
  pal_breaks,
  from = c(rel_min, rel_max)
)

#
# Mortality plotting function
#

plot_mortality <- function(nu_value, R0_value = selected_RO) {

  # Filter data and determine line layering
  df_plot <- df_ts %>%
    filter(nu == nu_value, R0 == R0_value) %>%
    arrange(fva) %>%
    mutate(fva = factor(fva, levels = unique(fva)))

  # Assign FVA colours based on relative mortality
  fva_colours <- df_plot %>%
  distinct(fva, rel) %>%
  transmute(
    fva,
    colour = mortality_colour(rel)
  ) %>%
  deframe()

  ggplot(
    df_plot,
    aes(x = t_rel, y = M_inc, group = fva)
  ) +

    # Scenario-specific lines and discrete legend
    geom_line(aes(color = fva), linewidth = 0.4) +

    scale_color_manual(
      values = fva_colours,
      breaks = names(fva_colours),
      name = "First vaccination age (yr)",
      guide = guide_legend(
        order = 2,
        override.aes = list(linewidth = 1.2),
        ncol = 2
      )
    ) +

    # Introduce a second, independent colour scale
    ggnewscale::new_scale_color() +

    # Invisible layer to generate continuous colour legend
    geom_point(
      data = df_plot %>% distinct(rel),
      aes(x = 50, y = 0, color = rel),
      inherit.aes = FALSE,
      alpha = 0,
      show.legend = TRUE
    ) +

  scale_color_gradientn(
    colours = pal_colours,
    values = pal_values,
    limits = c(rel_min, rel_max),
    breaks = seq(0.8, 1.2, by = 0.1),
    oob = scales::squish,
    name = "Relative mortality",
    guide = guide_colorbar(
      order = 1,
      direction = "horizontal",
      barwidth = unit(3, "cm"),
      barheight = unit(0.3, "cm")
    )
  ) +

    scale_x_continuous(
      limits = c(0, 100),
      breaks = seq(0, 100, 10),
      expand = c(0, 0)
    ) +

    scale_y_continuous(
      breaks = c(0, 1e4, 2e4),
      labels = sci_fmt
    ) +

    labs(
      x = "Time (yr)",
      y = expression(
        plain(Mort) ~ plain("(") * yr^{-1} * plain(")")
      ),
      title = paste0("R0=", R0_value, ", nu=", nu_value)
    ) +

    theme_pub +

    theme(
      legend.position = "inside",
      legend.position.inside = c(0.02, 0.98),
      legend.justification = c(0, 1),
      legend.box = "vertical",
      legend.box.just = "left",
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.title = element_text(size = 9),
      legend.text = element_text(size = 8),
      plot.margin = margin(t = 6, r = 10, b = 2, l = 6)
    ) +

    coord_cartesian(
      xlim = c(40, 100),
      expand = FALSE
    )
}

#
# Generate individual panels
#

p_bottom_nu1  <- plot_mortality(nu_value = 1)
p_bottom_nu05 <- plot_mortality(nu_value = 0.5)

save_plos(
  plot     = p_bottom_nu1,
  filename = paste0("figures/diagnostics_timeseries_nu1,R0_", selected_RO)
)

save_plos(
  plot     = p_bottom_nu05,
  filename = paste0("figures/diagnostics_timeseries_nu05,R0_", selected_RO)
)
