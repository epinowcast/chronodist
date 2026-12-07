#' Keep the `chronodist_delay_draws` class through `dplyr` verbs
#'
#' Base subsetting, renaming and the `dplyr` verbs keep the
#' `chronodist_delay_draws` class, and with it the
#' [plot()][plot.chronodist_delay_draws] method.
#'
#' @param x,.data,data A `chronodist_delay_draws` object.
#' @param template,i,cols,value,...,.add,.drop Passed to the underlying
#'   method.
#' @return The modified object with the `chronodist_delay_draws` class.
#' @name chronodist_delay_draws
#' @family postprocess
NULL

#' @rdname chronodist_delay_draws
#' @method [ chronodist_delay_draws
#' @export
`[.chronodist_delay_draws` <- function(x, ...) {
  out <- NextMethod()
  return(.cd_restore_delay_draws(out))
}

#' @rdname chronodist_delay_draws
#' @method names<- chronodist_delay_draws
#' @export
`names<-.chronodist_delay_draws` <- function(x, value) {
  out <- NextMethod()
  return(.cd_restore_delay_draws(out))
}

#' @rdname chronodist_delay_draws
#' @exportS3Method dplyr::dplyr_reconstruct
dplyr_reconstruct.chronodist_delay_draws <- function(data, template) {
  out <- NextMethod()
  return(.cd_restore_delay_draws(out))
}

# The `data.frame` and `grouped_df` methods already reconstruct the object,
# so calling the generic without the class avoids restoring it twice.

#' @rdname chronodist_delay_draws
#' @exportS3Method dplyr::dplyr_row_slice
dplyr_row_slice.chronodist_delay_draws <- function(data, i, ...) {
  out <- dplyr::dplyr_row_slice(.cd_drop_delay_draws_class(data), i, ...)
  return(.cd_restore_delay_draws(out))
}

#' @rdname chronodist_delay_draws
#' @exportS3Method dplyr::dplyr_col_modify
dplyr_col_modify.chronodist_delay_draws <- function(data, cols) {
  out <- dplyr::dplyr_col_modify(.cd_drop_delay_draws_class(data), cols)
  return(.cd_restore_delay_draws(out))
}

#' @rdname chronodist_delay_draws
#' @exportS3Method dplyr::group_by
group_by.chronodist_delay_draws <- function(.data, ..., .add = FALSE,
                                            .drop = TRUE) {
  out <- NextMethod()
  return(.cd_restore_delay_draws(out))
}

#' @rdname chronodist_delay_draws
#' @exportS3Method dplyr::ungroup
ungroup.chronodist_delay_draws <- function(x, ...) {
  out <- NextMethod()
  return(.cd_restore_delay_draws(out))
}

# The class does not inherit from `epidist_delay_draws`, which records one
# delay family for the whole object, as each delay can have its own family.

#' Mark draws as `chronodist` delay draws
#' @param x A data frame of delay draws.
#' @return `x` as a `tibble` with the `chronodist_delay_draws` class, which
#'   gives it [plot()][plot.chronodist_delay_draws] and `autoplot()` methods.
#' @keywords internal
.cd_new_delay_draws <- function(x) {
  return(.cd_restore_delay_draws(tibble::as_tibble(x)))
}

#' Put the `chronodist_delay_draws` class back on a data frame
#' @param data The result of a `dplyr` verb or subset.
#' @return `data` with `chronodist_delay_draws` first among its classes, or
#'   `data` unchanged when it is not a data frame.
#' @keywords internal
.cd_restore_delay_draws <- function(data) {
  if (!is.data.frame(data)) {
    return(data)
  }
  class(data) <- unique(c("chronodist_delay_draws", class(data)))
  return(data)
}

#' Drop the `chronodist_delay_draws` class
#' @param data A `chronodist_delay_draws` object.
#' @return `data` without the class.
#' @keywords internal
.cd_drop_delay_draws_class <- function(data) {
  class(data) <- setdiff(class(data), "chronodist_delay_draws")
  return(data)
}
