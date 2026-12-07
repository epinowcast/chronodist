#' Keep the `chronodist_delay_draws` class through `dplyr` verbs
#'
#' The `chronodist_delay_draws` class gives delay draws their
#' [plot()][plot.chronodist_delay_draws] and `autoplot()` methods. As for
#' `epidist`'s delay draws, most `dplyr` verbs and base subsetting build a new
#' object and would drop the class, so these methods put it back. A result
#' that is no longer a data frame, or that is grouped, keeps the classes
#' `dplyr` gives it, with `chronodist_delay_draws` first.
#'
#' The class does not inherit from `epidist_delay_draws`, which records one
#' delay family for the whole object, as each delay can have its own family.
#'
#' @param x,.data,data An object with the `chronodist_delay_draws` class.
#' @param template The object `data` was built from.
#' @param value New names.
#' @param i Rows to keep.
#' @param cols Columns to change.
#' @param ...,.add,.drop Passed to the `dplyr` or base method.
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

# The `dplyr` methods for `data.frame` and `grouped_df` already reconstruct
# the object, so these call the generic without the class and put it back
# once, as `epidist` does for its delay draws.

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
