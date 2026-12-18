#' Save a data frame as a publication-style table image
#'
#' @param df A data frame, tibble, or table object.
#' @param path Output path (.png).
#' @param title Optional title line added above the header.
#' @param rowname_col If supplied, rownames are moved into a column of this name.
#' @param digits Digits for double columns. Integer columns are left alone.
#' @param pretty_header Replace underscores in column names with spaces.
#' @param theme_fn A flextable theme function.
#' @keywords tables
#' @export
save_table_png <- function(df, path, title = NULL, rowname_col = NULL,
                           digits = 3, pretty_header = TRUE,
                           theme_fn = flextable::theme_vanilla) {

  if (!requireNamespace("flextable", quietly = TRUE) ||
      !requireNamespace("webshot2",  quietly = TRUE)) {
    warning("flextable and webshot2 are needed to save table images; skipping ", path)
    return(invisible(NULL))
  }

  if (inherits(df, "table")) df <- as.data.frame(df, stringsAsFactors = FALSE)
  df <- as.data.frame(df, check.names = FALSE)
  if (!is.null(rowname_col)) df <- tibble::rownames_to_column(df, rowname_col)

  dbl_cols <- names(df)[vapply(df, is.double, logical(1))]
  p_cols   <- grep("^(Pr\\(|p[_.]?val)", names(df), value = TRUE, ignore.case = TRUE)
  dbl_cols <- setdiff(dbl_cols, p_cols)

  ft <- flextable::flextable(df)

  if (pretty_header) {
    ft <- flextable::set_header_labels(
      ft, values = setNames(as.list(gsub("_", " ", names(df))), names(df)))
  }

  ft <- theme_fn(ft)
  if (length(dbl_cols)) ft <- flextable::colformat_double(ft, j = dbl_cols, digits = digits)
  if (length(p_cols))   ft <- flextable::colformat_double(ft, j = p_cols,   digits = 4)

  ft <- ft %>%
    flextable::align(part = "all", align = "center") %>%
    flextable::align(j = 1, part = "all", align = "left") %>%
    flextable::bold(part = "header") %>%
    flextable::autofit()

  if (!is.null(title)) {
    ft <- flextable::add_header_lines(ft, values = title)
    ft <- flextable::align(ft, i = 1, part = "header", align = "left")
    ft <- flextable::bold(ft, i = 1, part = "header")
  }

  flextable::save_as_image(ft, path = path, webshot = "webshot2")
  invisible(ft)
}
