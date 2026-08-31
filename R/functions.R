years <- function(data){
  range(data$year) |> unique() |> paste0(collapse = "-")
}



#' Seal health report plotting and trend utilities
#'
#' Helper functions used to produce figures and summary tables for annual
#' seal-health reports. The functions expect data frames with the standard
#' variables used in the reporting workflow (for example, `year`, `species`,
#' `age_years`, and health-indicator columns).
#'
#' @importFrom broom tidy
#' @importFrom dplyr across all_of any_of case_when filter left_join mutate n nest_by select summarise transmute ungroup
#' @importFrom ggplot2 aes after_stat coord_cartesian element_blank expansion facet_wrap geom_bar geom_boxplot geom_point geom_sf geom_smooth ggplot labs scale_size_continuous scale_x_continuous scale_x_discrete scale_y_continuous theme theme_bw theme_minimal
#' @importFrom ggspatial annotation_scale
#' @importFrom glue glue
#' @importFrom mgcv gam s
#' @importFrom rnaturalearth ne_countries
#' @importFrom scales percent pretty_breaks pvalue
#' @importFrom sf st_as_sf st_coordinates st_crop st_transform
#' @importFrom tidyr pivot_longer unnest
#' @keywords internal
"_PACKAGE"

#' Plot age and sex distribution
#'
#' Produces a bar chart of the age distribution of examined seals, with bars
#' filled by sex. The title is generated from the species and year range found
#' in `data`.
#'
#' @param data A data frame containing at least `age_years`, `sex`, `species`,
#'   and `year`.
#'
#' @return A [ggplot2::ggplot()] object.
#' @export
plot_age_sex <- function(data) {
  fig_species <- unique(data$species) |> paste0(collapse = ", ")
  fig_years <- data$year |> range() |> unique() |> paste(collapse = "-")

  data |>
    ggplot(aes(x = age_years, fill = sex)) +
    geom_bar() +
    scale_y_continuous(
      breaks = scales::pretty_breaks(),
      expand = expansion(c(0, .05))
    ) +
    scale_x_continuous(breaks = 0:max(data$age_years, na.rm = TRUE)) +
    coord_cartesian(xlim = c(0, max(data$age_years, na.rm = TRUE))) +
    theme_bw() +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank()
    ) +
    labs(
      x = "Age",
      y = "Number of individuals",
      fill = "",
      title = glue::glue(
        "Age and sex distribution among examined {fig_species}s in {fig_years}"
      )
    )
}

#' Plot sampling locations
#'
#' Maps seal sampling locations. Nearby
#' observations are grouped by hierarchical clustering using a 100-km cut-off,
#' and each plotted point represents the median location of a cluster within a
#' species and collection method. Point size is proportional to the number of
#' individuals in the cluster.
#'
#' @param data A data frame containing at least `longitude`, `latitude`,
#'   `species`, `collection_method`, and `year`. Coordinates must be longitude
#'   and latitude in WGS84 (EPSG:4326).
#'
#' @return A [ggplot2::ggplot()] object containing an `sf` map.
#' @export
plot_map <- function(data) {
  fig_years <- data$year |> range() |> unique() |> paste(collapse = "-")

  scandmap <- rnaturalearth::ne_countries(
    scale = 50,
    continent = "europe",
    returnclass = "sf"
  ) |>
    st_transform(crs = 3006) |>
    st_crop(c(
      xmin = 100000,
      xmax = 935000,
      ymin = 6050000,
      ymax = 7500000
    )) |>
    mutate(swe = ifelse(name == "Sweden", 0, 1))

  tree <- data |>
    st_as_sf(coords = c("longitude", "latitude"), crs = 4326) |>
    st_transform(crs = 3006) |>
    st_coordinates() |>
    dist() |>
    hclust()

  clustering <- cutree(tree, h = 100000)

  data |>
    mutate(group = clustering) |>
    summarise(
      latitude = median(latitude),
      longitude = median(longitude),
      n = n(),
      .by = c("species", "collection_method", "group")
    ) |>
    st_as_sf(coords = c("longitude", "latitude"), crs = 4326) |>
    st_transform(crs = 3006) |>
    ggplot() +
    geom_sf(data = scandmap, fill = "lightgrey", color = "white") +
    geom_sf(aes(size = n, fill = species), pch = 21, alpha = .5) +
    facet_wrap(~collection_method) +
    theme_minimal() +
    ggspatial::annotation_scale() +
    scale_y_continuous(expand = expansion(mult = c(0, 0))) +
    scale_x_continuous(expand = expansion(mult = c(0, 0))) +
    scale_size_continuous(range = c(3, 10), breaks = c(1, 5, 15, 30)) +
    labs(
      title = glue::glue("Sampling locations of seals examined in {fig_years}"),
      x = "",
      y = "",
      size = "Number of individuals",
      fill = "Species"
    )
}

#' Plot temporal trends in binary health indicators
#'
#' Converts selected binary indicator columns to long format, calculates annual
#' observed proportions and sample sizes, and overlays either a binomial GLM or
#' a binomial GAM fitted to individual-level observations.
#'
#' Missing values for each indicator are excluded, so annual proportions use
#' the number of non-missing observations for that indicator as their
#' denominator.
#'
#' @param data A data frame containing `year`, `species`, the columns named in
#'   `variables$name`, and optionally a `Group` column.
#' @param variables A data frame containing at least `name`, giving the names of
#'   binary indicator columns in `data`, and `label`, giving display labels.
#' @param fit_method Character string specifying the fitted trend. One of
#'   `"glm"` for a linear effect of year on the log-odds scale or `"gam"` for
#'   a smooth effect of year using [mgcv::gam()] with `k = 5`.
#'
#' @return A [ggplot2::ggplot()] object. Faceting, if desired, can be added to
#'   the returned plot by the caller.
#' @export
plot_binary_trend <- function(data, variables, fit_method = c("glm", "gam")) {
  fit_method <- match.arg(fit_method)

  if (fit_method == "glm") {
    fit_formula <- y ~ x
    fit_fun <- stats::glm
  } else {
    fit_formula <- y ~ s(x, k = 5)
    fit_fun <- mgcv::gam
  }

  long_data <- data |>
    select(year, species, all_of(variables$name), any_of("Group")) |>
    pivot_longer(all_of(variables$name)) |>
    na.omit() |>
    left_join(variables, by = "name") |>
    mutate(
      fit_ok = (n() > 2) & (n_distinct(value) > 1)& (n_distinct(year) > 2),
      .by = any_of(c("label", "Group"))
    )

  agg_data <- long_data |>
    summarise(
      p = mean(value, na.rm = TRUE),
      n = n(),
      .by = any_of(c("year", "label", "Group"))
    )

  long_data |>
    ggplot(aes(x = year)) +
    geom_point(
      data = agg_data,
      aes(y = p, size = n),
      pch = 21,
      color = "steelblue"
    ) +
    geom_smooth(
      data = long_data |> filter(fit_ok),
      aes(y = as.numeric(value)),
      method = fit_fun,
      formula = fit_formula,
      method.args = list(family = "binomial"),
      color = "steelblue"
    ) +
    theme_bw() +
    labs(
      x = "",
      y = "Proportion of individuals",
      size = "Number of individuals"
    ) +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
    scale_x_continuous(
      breaks = seq(min(data$year), max(data$year), by = 2)
    ) +
    theme(legend.position = "bottom")
}

#' Plot distributions of ordinal severity scores
#'
#' Stacks selected score variables into long format and plots the observed
#' distribution of score levels as proportions. Unused factor levels are
#' retained on the x-axis.
#'
#' @param data A data frame containing `year`, `species`, and the score columns
#'   named in `variables$name`.
#' @param variables A data frame containing at least `name`, giving score-column
#'   names in `data`, and `label`, giving display labels.
#'
#' @return A [ggplot2::ggplot()] object. Faceting can be added by the caller.
#' @export
plot_scores <- function(data, variables) {
  plot_data <- data |>
    select(year, species, all_of(variables$name)) |>
    pivot_longer(all_of(variables$name)) |>
    na.omit() |>
    left_join(variables, by = "name") |>
    summarise(
      n = n(),
      .by = c(label, value)
    ) |>
    mutate(
      p = n / sum(n),
      .by = label
    )

  plot_data |>
    ggplot(aes(x = value, y = p)) +
    geom_col() +
    geom_text(
      aes(label = n),
      vjust = -0.3
    ) +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(
      labels = scales::percent,
      expand = expansion(c(0, .12))
    ) +
    theme_bw() +
    theme(panel.grid.major.x = element_blank()) +
    labs(
      x = "Severity score",
      y = "Proportion of individuals"
    )
}

#' Plot annual blubber-thickness distributions and trend
#'
#' Shows annual boxplots of blubber thickness and overlays an unadjusted linear
#' regression of blubber thickness on year.
#'
#' @param data A data frame containing `year` and `blubber_thickness_mm`.
#'
#' @return A [ggplot2::ggplot()] object.
#' @export
plot_blubber <- function(data) {
  data |>
    ggplot(aes(x = year, y = blubber_thickness_mm)) +
    geom_boxplot(aes(group = year), color = "darkgrey", fill = "grey95") +
    geom_smooth(method = "lm", formula = y ~ x, color = "steelblue") +
    scale_y_continuous(limits = c(0, NA)) +
    scale_x_continuous(
      breaks = seq(min(data$year), max(data$year), by = 2)
    ) +
    theme_bw() +
    labs(x = "", y = "Blubber thickness (mm)")
}

#' Summarise temporal trends in binary health indicators
#'
#' Fits a separate binomial logistic regression, `value ~ year`, for each
#' species and indicator (and for each `Group`, when present). The year
#' coefficient is exponentiated and returned as a yearly odds ratio with a
#' 95% confidence interval.
#'
#' Missing indicator values are excluded before model fitting.
#'
#' @param data A data frame containing `year`, `species`, the binary columns
#'   named in `variables$name`, and optionally `Group`.
#' @param variables A data frame containing at least `name`, giving binary
#'   indicator-column names in `data`, and `label`, giving display labels.
#'
#' @return A tibble with one row per fitted species/indicator/group combination
#'   and columns `Species`, `Variable`, `Yearly OR`, `Conf. lower`,
#'   `Conf. upper`, and `P-value`.
#' @export
table_binary_trend <- function(data, variables) {
  long_data <- data |>
    select(year, species, all_of(variables$name), any_of("Group")) |>
    pivot_longer(all_of(variables$name)) |>
    na.omit() |>
    left_join(variables, by = "name")

  long_data |>
    nest_by(species, label, across(any_of("Group"))) |>
    mutate(fit_ok = (nrow(data) > 2) & (dplyr::n_distinct(data$value) > 1) & (dplyr::n_distinct(data$year) > 2),
           result = list(
             if (fit_ok) {
               glm(value ~ year, data = data, family = binomial()) |>
                 broom::tidy(conf.int = TRUE, exponentiate = TRUE)
             } else {
               tibble(
                 term = "year",
                 estimate = NA_real_,
                 conf.low = NA_real_,
                 conf.high = NA_real_,
                 p.value = NA_real_
               )
             }
           )
    ) |>
    select(-data) |>
    unnest(result) |>
    ungroup() |>
    filter(term == "year") |>
    transmute(
      Species = species,
      across(any_of("Group")),
      Variable = label,
      `Yearly OR` = estimate,
      `Conf. lower` = conf.low,
      `Conf. upper` = conf.high,
      `P-value` = scales::pvalue(p.value)
    )
}

#' Summarise temporal trends in continuous health indicators
#'
#' Fits a separate ordinary linear regression, `value ~ year`, for each species
#' and indicator (and for each `Group`, when present). The fitted year
#' coefficient is returned with a 95% confidence interval.
#'
#' Missing indicator values are excluded before model fitting.
#'
#' @param data A data frame containing `year`, `species`, the continuous columns
#'   named in `variables$name`, and optionally `Group`.
#' @param variables A data frame containing at least `name`, giving continuous
#'   indicator-column names in `data`, and `label`, giving display labels.
#'
#' @return A tibble with one row per fitted species/indicator/group combination
#'   and columns `Species`, `Variable`, `Yearly trend`, `Conf. lower`,
#'   `Conf. upper`, and `P-value`.
#' @export
table_linear_trend <- function(data, variables) {
  long_data <- data |>
    select(year, species, all_of(variables$name), any_of("Group")) |>
    pivot_longer(all_of(variables$name)) |>
    na.omit() |>
    left_join(variables, by = "name")

  long_data |>
    nest_by(species, label, across(any_of("Group"))) |>
    mutate(
      fit = list(stats::lm(value ~ year, data = data)),
      result = list(broom::tidy(fit, conf.int = TRUE))
    ) |>
    select(-fit, -data) |>
    unnest(result) |>
    ungroup() |>
    filter(term == "year") |>
    transmute(
      Species = species,
      across(any_of("Group")),
      Variable = label,
      `Yearly trend` = estimate,
      `Conf. lower` = conf.low,
      `Conf. upper` = conf.high,
      `P-value` = scales::pvalue(p.value)
    )
}
