#' Say which way the patient lies in a map
#'
#' Mapping systems keep a map in axes of their own. The orientation says which
#' way the patient's left, head and front are in those axes, so that a viewer
#' can look at the map from the front. An EnSite export states it, and importing
#' keeps it. A CARTO export does not; it can be set here.
#'
#' The coordinates of the map are not changed. Importing the same export again
#' over the bundle keeps an orientation that a person set.
#'
#' @param x A [CommonMesh()], [MappingCase()], or [ElectroAnatomicalMap()].
#' @param orientation A 3 by 3 matrix whose rows are the directions of the
#'   patient's left, head and front in the map's axes, such as `diag(3)` when x,
#'   y and z are exactly those. `NULL` forgets what is there.
#' @param map_id Map identifier. May be omitted for a single-map bundle.
#' @return `x`, invisibly.
#' @export
mesh_orient <- function(x, orientation, map_id = NULL) {
  data <- if (is.null(orientation)) {
    data.frame()
  } else {
    turn <- .mesh_as_rotation(orientation)
    if (is.null(turn)) {
      stop("`orientation` must be a 3 by 3 matrix of three directions at ",
           "right angles, in the order left, head, front.", call. = FALSE)
    }
    .mesh_orientation_table(turn, "user")
  }
  .mesh_write_edit(x, "orientation", data, map_id)
  invisible(x)
}

.mesh_orientation_table <- function(turn, source) {
  data.frame(
    direction = c("left", "superior", "anterior"),
    x = turn[, 1], y = turn[, 2], z = turn[, 3], source = source
  )
}

# As mesh_shell() gives it, or NULL when the map does not say
.mesh_orientation <- function(table) {
  if (NROW(table) != 3L) return(NULL)
  table <- table[match(c("left", "superior", "anterior"), table$direction), ]
  list(directions = unname(as.matrix(table[c("x", "y", "z")])),
       source = table$source[[1L]])
}

# Three directions at right angles and right-handed, made exactly so, or NULL.
# A mirrored map would show left as right, so it is refused and not repaired.
.mesh_as_rotation <- function(turn, tolerance = 0.01) {
  if (!is.numeric(turn) || !identical(dim(turn), c(3L, 3L)) ||
        any(!is.finite(turn))) {
    return(NULL)
  }
  long <- sqrt(rowSums(turn^2))
  if (any(long == 0)) return(NULL)
  turn <- unname(turn / long)
  if (max(abs(tcrossprod(turn) - diag(3))) > tolerance || det(turn) < 0) {
    return(NULL)
  }
  parts <- svd(turn)
  parts$u %*% t(parts$v)
}
