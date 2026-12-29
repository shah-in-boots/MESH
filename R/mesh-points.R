#' Choose the points a map is made from
#'
#' A mapping system does not use every point it holds. This applies the same
#' kind of rules again, so that the limits can be changed after the procedure.
#' Nothing is written: the answer is one `TRUE` or `FALSE` per point.
#'
#' A point decided by hand with [mesh_decide_points()] keeps that decision
#' whatever the limits say.
#'
#' With the vendor's own limits and `spacing = NULL`, the answer is the vendor's
#' own choice wherever the export recorded one.
#'
#' @param shell A map read by [mesh_shell()].
#' @param inside,outside Furthest a point may be from the shell, in mm, on
#'   either side of it. The default is the limit the map was made with, or no
#'   limit when the export does not say. Points whose distance is unknown stay.
#' @param spacing Two points closer together on the shell than this, in mm, are
#'   duplicates, and only the first counts. Points the vendor used come first,
#'   then the order they were taken in. `NULL` keeps the vendor's own choice of
#'   duplicates; points it had left out for their distance alone are then held
#'   1 mm apart.
#' @return A logical vector, one value per row of `shell$points`.
#' @export
mesh_accept_points <- function(shell, inside = NULL, outside = NULL,
                               spacing = NULL) {
  points <- shell$points
  made_with <- mesh_point_limits(shell)
  inside <- inside %||% made_with[["inside"]]
  outside <- outside %||% made_with[["outside"]]
  for (limit in list(inside, outside, spacing %||% 0)) {
    if (!is.numeric(limit) || length(limit) != 1L || is.na(limit) ||
          limit < 0) {
      stop("Limits must be single numbers of 0 mm or more.", call. = FALSE)
    }
  }
  distance <- points$signed_distance %||% rep(NA_real_, nrow(points))
  within <- function(inside, outside) {
    is.na(distance) | (distance >= -inside & distance <= outside)
  }
  is <- function(flag, value) {
    (points[[flag]] %||% rep(NA, nrow(points))) %in% value
  }
  shown <- !is("vendor_displayed", FALSE)
  near <- within(inside, outside) & shown
  used <- is("vendor_used", TRUE)
  place <- .mesh_shell_positions(points)
  # a decision by hand wins over every rule, and an accepted point takes its
  # place before others are held apart from it
  kept <- is("decision", "accept")
  near <- (near & !is("decision", "reject")) | kept

  if (is.null(spacing)) {
    if (all(is.na(points$vendor_used))) {
      return(near)
    }
    # out for its distance, so nothing is known of it as a duplicate
    reopened <- near & !used & !kept &
      !within(made_with[["inside"]], made_with[["outside"]])
    chosen <- near & (used | kept)
    return(.mesh_keep_apart(place, which(reopened), chosen, 1))
  }
  if (spacing == 0) {
    return(near)
  }
  starred <- is("vendor_starred", TRUE)
  turn <- order(!starred, !used, seq_along(used))
  .mesh_keep_apart(place, turn[(near & !kept)[turn]], kept, spacing)
}

#' Accept or reject points by hand
#'
#' Writes a person's decision into the bundle. It wins over the distance and
#' duplicate limits of [mesh_accept_points()], and over the vendor's choice.
#' The point itself, its values, and the vendor's choice stay as they are, so a
#' decision can always be taken back. Importing the same export again over the
#' bundle keeps the decisions.
#'
#' @param x A [CommonMesh()], [MappingCase()], or [ElectroAnatomicalMap()].
#' @param point_id One or more `point_id`s of the map.
#' @param decision `"accept"`, `"reject"`, or `"clear"` to leave the points to
#'   the limits again.
#' @param map_id Map identifier. May be omitted for a single-map bundle.
#' @return `x`, refreshed. [mesh_shell()] gives the decisions as the column
#'   `decision` of `points`, `NA` where there is none.
#' @export
mesh_decide_points <- function(x, point_id,
                               decision = c("accept", "reject", "clear"),
                               map_id = NULL) {
  decision <- match.arg(decision)
  known <- as.data.frame(arrow::read_parquet(
    mesh_table_path(x, "mapping_points", map_id = map_id),
    col_select = "point_id"
  ))$point_id
  point_id <- unique(as.character(point_id))
  if (!length(point_id) || !all(point_id %in% known)) {
    stop("The map has no point ",
         paste(setdiff(point_id, known), collapse = ", "), ".", call. = FALSE)
  }
  table <- .mesh_read_edit(x, "point_decisions", map_id)
  table <- table[!table$point_id %in% point_id, ]
  if (decision != "clear") {
    table <- rbind(table, data.frame(point_id = point_id, decision = decision))
  }
  .mesh_write_edit(x, "point_decisions", table, map_id)
  x
}

#' The distance limits a map was made with
#'
#' @inheritParams mesh_accept_points
#' @return A named numeric vector in mm: `inside` and `outside`, how far a point
#'   could be from the shell, and `interpolation`, how far a point colours the
#'   shell around it. The first two are `Inf` and the third is 10 when the
#'   export does not give them.
#' @export
mesh_point_limits <- function(shell) {
  filters <- shell$filters
  value <- function(id, other) {
    found <- filters$value[filters$filter_id == id]
    if (length(found) == 1L && !is.na(found)) found else other
  }
  c(
    inside = value("interior_projection_distance", Inf),
    outside = value("exterior_projection_distance", Inf),
    interpolation = value("interpolation_distance", 10)
  )
}

#' Colour a shell from chosen points
#'
#' Each vertex takes the average of the points around it, the nearer the more.
#' This is MESH's own interpolation. It resembles what a vendor draws from the
#' same points but does not equal it.
#'
#' @inheritParams mesh_accept_points
#' @param accepted One `TRUE` or `FALSE` per point, as [mesh_accept_points()]
#'   gives.
#' @param fields Which of `shell$fields` to colour again. Those the points have
#'   no value for are left out.
#' @param distance How far from a point, in mm, the shell still takes its
#'   colour. Defaults to the map's own interpolation distance.
#' @return A data frame with one row per vertex and one column per field, `NA`
#'   where no accepted point is near enough.
#' @export
mesh_color_shell <- function(shell, accepted, fields = names(shell$fields),
                             distance = NULL) {
  points <- shell$points
  if (!is.logical(accepted) || length(accepted) != nrow(points) ||
        anyNA(accepted)) {
    stop("`accepted` must be TRUE or FALSE for every point.", call. = FALSE)
  }
  distance <- distance %||% mesh_point_limits(shell)[["interpolation"]]
  fields <- intersect(fields, names(points))
  place <- .mesh_shell_positions(points)
  usable <- accepted & !is.na(rowSums(place))
  place <- place[usable, , drop = FALSE]
  values <- as.matrix(points[usable, fields, drop = FALSE])
  known <- is.finite(values)
  values[!known] <- 0
  vertices <- shell$vertices
  colored <- matrix(NA_real_, nrow(vertices), length(fields),
                    dimnames = list(NULL, fields))
  if (nrow(place) && length(fields)) {
    # neighbours in memory together, so few points matter to each block
    order <- order(vertices[, 1])
    for (rows in split(order, ceiling(seq_along(order) / 500))) {
      block <- vertices[rows, , drop = FALSE]
      reach <- which(place[, 1] >= min(block[, 1]) - distance &
                       place[, 1] <= max(block[, 1]) + distance)
      if (!length(reach)) next
      around <- place[reach, , drop = FALSE]
      squared <- outer(rowSums(block^2), rowSums(around^2), `+`) -
        2 * tcrossprod(block, around)
      # a point on the vertex itself outweighs the rest without dividing by 0
      weight <- 1 / pmax(squared, 0.01)^2
      weight[squared > distance^2] <- 0
      total <- weight %*% known[reach, , drop = FALSE]
      average <- weight %*% values[reach, , drop = FALSE] / total
      average[total == 0] <- NA
      colored[rows, ] <- average
    }
  }
  as.data.frame(colored)
}

# Where a point acts on the shell, which is not where the electrode was
.mesh_shell_positions <- function(points) {
  on <- c("surface_x", "surface_y", "surface_z")
  place <- unname(as.matrix(points[c("x", "y", "z")]))
  if (all(on %in% names(points))) {
    surface <- unname(as.matrix(points[on]))
    known <- !is.na(rowSums(surface))
    place[known, ] <- surface[known, ]
  }
  place
}

# Accept the candidates in turn, each only if none accepted yet is too near
.mesh_keep_apart <- function(place, candidates, accepted, spacing) {
  kept <- matrix(NA_real_, 3L, nrow(place))
  count <- sum(accepted)
  if (count) kept[, seq_len(count)] <- t(place[accepted, , drop = FALSE])
  for (i in candidates) {
    if (count && !anyNA(place[i, ])) {
      near <- colSums(
        (kept[, seq_len(count), drop = FALSE] - place[i, ])^2
      ) < spacing^2
      if (any(near, na.rm = TRUE)) next
    }
    accepted[[i]] <- TRUE
    count <- count + 1L
    kept[, count] <- place[i, ]
  }
  accepted
}

# The nearest place on the shell's triangles to each point, how far it is, and
# whether the point is inside. A shell with openings has no strict inside; a
# point counts as inside when the shell surrounds more than half of its view.
.mesh_shell_distance <- function(points, vertices, faces) {
  a <- vertices[faces[, 1], , drop = FALSE]
  b <- vertices[faces[, 2], , drop = FALSE]
  c <- vertices[faces[, 3], , drop = FALSE]
  middle <- (a + b + c) / 3
  size <- sqrt(pmax(rowSums((a - middle)^2), rowSums((b - middle)^2),
                    rowSums((c - middle)^2)))
  corners <- t(vertices)
  found <- vapply(seq_len(nrow(points)), function(i) {
    p <- points[i, ]
    if (anyNA(p) || !nrow(faces)) {
      return(rep(NA_real_, 5))
    }
    # no triangle can beat the nearest vertex unless it reaches that close
    bound <- sqrt(min(colSums((corners - p)^2)))
    away <- sqrt(rowSums(sweep(middle, 2, p)^2))
    close <- which(away - size <= bound + 1e-9)
    at <- .mesh_nearest_on_triangles(
      p, a[close, , drop = FALSE], b[close, , drop = FALSE],
      c[close, , drop = FALSE]
    )
    c(at, sqrt(sum((at - p)^2)), .mesh_surrounded(p, a, b, c))
  }, numeric(5))
  list(
    surface = t(found[1:3, , drop = FALSE]),
    distance = found[4, ],
    inside = abs(found[5, ]) > 0.5
  )
}

# Nearest place on any of the triangles: on the face where the point is above
# it, otherwise on one of the edges
.mesh_nearest_on_triangles <- function(p, a, b, c) {
  onto <- function(from, to) {
    along <- to - from
    share <- rowSums(sweep(-from, 2, p, `+`) * along) /
      pmax(rowSums(along^2), 1e-12)
    from + along * pmin(pmax(share, 0), 1)
  }
  normal <- .mesh_cross(b - a, c - a)
  area <- rowSums(normal^2)
  offset <- rowSums(sweep(-a, 2, p, `+`) * normal) / pmax(area, 1e-12)
  flat <- sweep(-normal * offset, 2, p, `+`)
  same_side <- function(from, to) {
    rowSums(.mesh_cross(to - from, flat - from) * normal) >= 0
  }
  above <- area > 1e-12 & same_side(a, b) & same_side(b, c) & same_side(c, a)
  places <- rbind(flat[above, , drop = FALSE], onto(a, b), onto(b, c),
                  onto(c, a))
  places[which.min(rowSums(sweep(places, 2, p)^2)), ]
}

# The share of the view from a point that the shell fills: 1 inside a closed
# one and 0 outside, negative when its triangles are wound inwards
.mesh_surrounded <- function(p, a, b, c) {
  a <- sweep(a, 2, p)
  b <- sweep(b, 2, p)
  c <- sweep(c, 2, p)
  la <- sqrt(rowSums(a^2))
  lb <- sqrt(rowSums(b^2))
  lc <- sqrt(rowSums(c^2))
  above <- rowSums(a * .mesh_cross(b, c))
  below <- la * lb * lc + rowSums(a * b) * lc + rowSums(b * c) * la +
    rowSums(c * a) * lb
  sum(2 * atan2(above, below)) / (4 * pi)
}

.mesh_cross <- function(u, v) {
  cbind(
    u[, 2] * v[, 3] - u[, 3] * v[, 2],
    u[, 3] * v[, 1] - u[, 1] * v[, 3],
    u[, 1] * v[, 2] - u[, 2] * v[, 1]
  )
}
