create_indicator_lists_flexible <- function(data_df, col_names, model_formula_list) {
  # Check if the input data frame is NULL or empty
  if (is.null(data_df) || nrow(data_df) == 0) {
    warning("Input data frame is empty or NULL. Returning an empty list.")
    return(list())
  }

  # Check if col_names is a named list with the required names
  required_col_names <- c("id_col", "district_col", "study_col")
  if (!is.list(col_names) || length(col_names) != 3 || is.null(names(col_names)) || !all(names(col_names) == required_col_names) || !all(unlist(col_names) %in% names(data_df))) {
    stop(paste0("col_names must be a named list with three elements: 'id_col', 'district_col', and 'study_col'. Each element should be a string specifying the corresponding column name in the data frame. The specified columns must exist in the data frame."))
  }

  # Check if model_formula_list is a named list of length 3
  if (!is.list(model_formula_list) || length(model_formula_list) != 3 || is.null(names(model_formula_list)) || !all(names(model_formula_list) == c("all_studies", "by_district", "by_study"))) {
    stop("model_formula_list must be a named list with three elements: 'all_studies', 'by_district', and 'by_study'. Each element should be a formula.")
  }

  # Get the actual column names from the col_names list
  id_var <- col_names$id_col
  district_var <- col_names$district_col
  study_var <- col_names$study_col

  # Using unique IDs ensures we process each ID only once and in sorted order.
  unique_ids <- sort(unique(data_df[[id_var]]))

  # Split the data frame by ID first.
  split_by_id <- split(data_df, data_df[[id_var]])

  # Use lapply to iterate over the data frames for each unique ID.
  # We iterate over unique_ids (as characters for indexing the named list)
  # to ensure the final list is sorted by ID.
  result_list <- lapply(as.character(unique_ids), function(current_id_char) {
    # Get the subset data frame for the current ID
    id_data <- split_by_id[[current_id_char]]

    # --- Create Element 1: Matrix based on formula for all studies in this ID ---
    matrix_all_studies <- model.matrix(model_formula_list$all_studies, data = id_data)
    element1 <- list(matrix_all_studies)

    # --- Create Element 2: List of matrices (based on formula), one per district ---
    unique_districts_sorted <- sort(unique(id_data[[district_var]]))
    element2 <- lapply(unique_districts_sorted, function(dist_val) {
      district_data <- id_data[id_data[[district_var]] == dist_val, , drop = FALSE]
      matrix_dist <- model.matrix(model_formula_list$by_district, data = district_data)
      return(matrix_dist)
    })

    # --- Create Element 3: List of matrices (based on formula), one per study ---
    studies_for_id_sorted <- sort(unique(id_data[[study_var]]))
    element3 <- lapply(studies_for_id_sorted, function(study_val) {
      study_data <- id_data[id_data[[study_var]] == study_val, , drop = FALSE]
      matrix_study <- model.matrix(model_formula_list$by_study, data = study_data)
      return(matrix_study)
    })

    # Combine the three elements into the list for the current ID
    result_for_id <- list(element1, element2, element3)
    return(result_for_id)
  })

  # 'unname' the final list to remove the ID names from the top level.
  final_result <- unname(result_list)

  return(final_result)
}
