#' Import and clean seal pathology data
#'
#' Reads the main seal pathology dataset and a temporary pathology dataset,
#' harmonises their column names using a column-definition workbook, combines
#' the datasets, and converts selected variables to appropriate numeric,
#' logical, factor, ordered-factor, and date formats.
#'
#' Column names and coding conventions are defined in a table named
#' `sealReport::column_definitions`. `Old_name` and
#' `New_name` are used to rename variables, while text in `Column` is used to
#' identify variables with standard coding conventions such as `(0/x)`,
#' `(0-3)`, and `(0/x/x1/x2/x3/Not ex.)`.
#'
#' Both Excel datasets are initially read as character data to avoid automatic
#' type guessing. Numeric measurements, dates, categorical variables, binary
#' indicators, and severity scores are subsequently converted explicitly.
#'
#' For variables coded `(0-3)`, an ordered severity score is retained and an
#' additional binary variable is created by removing the `_score` suffix, with
#' scores greater than zero interpreted as presence.
#'
#' For variables coded `(0/x/x1/x2/x3/Not ex.)`, the original variable is
#' converted to a logical presence/absence indicator and an additional
#' `_severity` variable is created. Values `x1`, `x2`, and `x3` correspond to
#' severity levels 1--3, while an unqualified `x` indicates presence with
#' unknown severity.
#'
#' The function also performs several variable-specific recodings, including
#' species, sex, age class, Peyer's plaque score, large nematode abundance
#' categories, periodontitis score, cadaverous-change score, and presence of
#' \emph{Corynosoma} in the colon.
#'
#' As a final safeguard, longitude and latitude columns are swapped when their
#' dataset-wide medians suggest that the two coordinate columns have been
#' reversed.
#'
#' @param pathology_file Character scalar giving the path to the main pathology
#'   Excel workbook. Data are read from the sheet `"SÄLDATA"`.
#' @param temp_pathology_file Character scalar giving the path to the temporary
#'   pathology Excel workbook.
#' @param temp_pathology_sheet Character scalar giving the sheet name to read
#'   from `temp_pathology_file`.
#'
#' @return A tibble containing the combined and cleaned pathology data.
#'
#' @details
#' 
#' The temporary pathology workbook is assumed to contain several
#' column names that differ from the corresponding names in the main pathology
#' workbook; these are harmonised before applying the general renaming scheme.
#'
#' Numeric variables include year, month, day, age, longitude, latitude, and
#' variables whose names end in `_kg`, `_g`, `_cm`, or `_mm`. Decimal commas
#' are converted to decimal points before numeric conversion.
#'
#' The coordinate check is intended to detect a complete interchange of the
#' longitude and latitude columns. It does not identify individually swapped
#' coordinates.
#'
#'
#' @section Dependencies:
#' The function uses `dplyr`, `stringr`, `readxl`, and `janitor`.
#'
#' @export
#'
#' @importFrom dplyr across all_of bind_rows case_when matches mutate rename
#'   select starts_with
#' @importFrom stringr fixed str_detect str_extract str_replace str_to_title
#' @importFrom readxl read_excel
#' @importFrom janitor excel_numeric_to_date
#'
#' @examples
#' \dontrun{
#' data <- import_data(
#'   pathology_file = "SÄLPATOLOGI DATA.xlsx",
#'   temp_pathology_file = "TILLFÄLLIG PATOLOGIDATAFIL.xlsx",
#'   temp_pathology_sheet = "2024-2026"
#' )
#' }
import_data <- function(pathology_file,
                        temp_pathology_file,
                        temp_pathology_sheet) {
  
  rename_vec <- setNames(
    column_definitions$Old_name,
    column_definitions$New_name
  )
  
  pathology <- readxl::read_excel(
    pathology_file,
    sheet = "SÄLDATA",
    guess_max = 20000,
    col_types = "text"
  ) |>
    select(-starts_with("...")) |>
    rename(all_of(rename_vec))
  
  temp_pathology <- readxl::read_excel(
    temp_pathology_file,
    sheet = temp_pathology_sheet,
    guess_max = 20000,
    col_types = "text"
  ) |>
    rename(
      `Ocean basin` = `Ocean basin (BV BH EÖ VH)`,
      `Whole body` = `Whole body (0/x)`,
      `Claw changes` = `Claw changes (0/x)`,
      `Skin changes` = `Skin changes (0/x)`
    ) |>
    select(-starts_with("...")) |>
    rename(all_of(rename_vec))
  
  data <- bind_rows(pathology, temp_pathology) |>
    mutate(
      across(
        c(
          year, month, day, age_years, longitude, latitude,
          matches("_(kg|g|cm|mm)$")
        ),
        function(x) str_replace(x, ",", ".") |> as.numeric()
      ),
      across(
        all_of(
          column_definitions$New_name[
            str_detect(column_definitions$Column, fixed("(0/x)"))
          ]
        ),
        function(x) case_when(
          x == "0" ~ FALSE,
          x == "x" ~ TRUE
        )
      ),
      across(
        all_of(
          column_definitions$New_name[
            str_detect(column_definitions$Column, fixed("(0-3)"))
          ]
        ),
        function(x) ordered(x, levels = c("0", "1", "2", "3"))
      ),
      across(
        all_of(
          column_definitions$New_name[
            str_detect(column_definitions$Column, fixed("(0-3)"))
          ]
        ),
        function(x) !(x == 0),
        .names = "{sub('_score$', '', .col)}"
      ),
      across(
        all_of(
          column_definitions$New_name[
            str_detect(
              column_definitions$Column,
              fixed("(0/x/x1/x2/x3/Not ex.)")
            )
          ]
        ),
        function(x) {
          str_extract(x, "[0-3]") |>
            ordered(levels = c("0", "1", "2", "3"))
        },
        .names = "{.col}_severity"
      ),
      across(
        all_of(
          column_definitions$New_name[
            str_detect(
              column_definitions$Column,
              fixed("(0/x/x1/x2/x3/Not ex.)")
            )
          ]
        ),
        function(x) case_when(
          x == "0" ~ FALSE,
          str_detect(x, "x") ~ TRUE
        )
      ),
      species = factor(
        species,
        levels = c("Grey seal", "Harbour seal", "Ringed seal")
      ),
      county = str_to_title(county),
      sex = factor(sex, levels = c("Female", "Male")),
      age_class = factor(
        age_class,
        levels = c("Fetus", "Young of the year", "Juvenile", "Adult")
      ),
      necropsy_date = as.numeric(necropsy_date) |>
        janitor::excel_numeric_to_date(),
      peyers_plaques = ordered(
        tolower(peyers_plaques),
        levels = c(
          "not visible",
          "not reactive",
          "slightly reactive",
          "moderately reactive",
          "severely reactive"
        )
      ),
      thymus = tolower(thymus),
      large_nematodes_n = str_replace(large_nematodes_n, "--", "-") |>
        str_replace("^(Inga|0)$", "None") |>
        str_replace("50-100", "51-100") |>
        ordered(
          levels = c(
            "None", "1-10", "11-20",
            "21-50", "51-100", ">100"
          )
        ),
      periodontitis_score = ordered(
        periodontitis_score,
        levels = c("0", "1", "2")
      ),
      claw_rings = as.numeric(claw_rings),
      cadaverous_changes_score = ordered(
        cadaverous_changes_score,
        levels = c("0", "1", "2", "3", "4", "5")
      ),
      corynosoma_colon_n = as.numeric(corynosoma_colon),
      corynosoma_colon = corynosoma_colon_n > 0
    )
  
  # Detect and correct dataset-wide interchange of latitude and longitude.
  if (
    median(data$latitude, na.rm = TRUE) <
    median(data$longitude, na.rm = TRUE)
  ) {
    coordinates <- data |>
      select(latitude, longitude)
    
    data$latitude <- coordinates$longitude
    data$longitude <- coordinates$latitude
  }
  
  data
}

