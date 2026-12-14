library(dplyr)
library(readr)
library(tibble)


# assign directory
dir <- here::here()
# Persistent seed registry
seed_file <- paste0(dir, "/results/tables/seed_registry.csv")

# Create registry if it doesn't exist
if (!file.exists(seed_file)) {
  tibble(
    seed = numeric(),
    project = character(),
    model = character(),
    date_used = as.Date(character())
  ) |>
    write_csv(seed_file)
}

# Function to generate and register a new seed
get_seed <- function(project = "general",
                     model = "unspecified",
                     start_seed = 123) {
  
  # Read existing seeds
  registry <- read_csv(seed_file,
                       col_types = cols(
                         seed = col_integer(),
                         project = col_character(),
                         model = col_character(),
                         date_used = col_date()
                       ))
  
  # Increment until an unused seed is found
  new_seed <- start_seed
  
  while (new_seed %in% registry$seed) {
    new_seed <- new_seed + 1
  }
  
  # Register seed
  new_entry <- tibble(
    seed = as.numeric(new_seed),
    project = project,
    model = model,
    date_used = Sys.Date()
  )
  
  bind_rows(registry, new_entry) |>
    write_csv(seed_file)
  
  message("Registered seed: ", new_seed)
  
  return(new_seed)
}
