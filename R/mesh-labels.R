#' Name a part of the heart on a map
#'
#' A label is one of three kinds. A `"spot"` is a single place, such as the tip
#' of a vein. A `"ring"` runs along the shell through the places given, in
#' their order, and closes on itself, such as the mitral annulus. A `"region"`
#' is an area of the shell, such as the left atrial appendage.
#'
#' Labels are kept in small tables of their own. The shell is not changed, and
#' importing the same export again over the bundle keeps them.
#'
#' @param x A [CommonMesh()], [MappingCase()], or [ElectroAnatomicalMap()].
#' @param name What to call it. Any text; [mesh_label_names()] has the usual
#'   ones.
#' @param kind `"spot"`, `"ring"`, or `"region"`.
#' @param vertices Rows of the `vertices` of [mesh_shell()]: one for a spot, at
#'   least three for the others.
#' @param map_id Map identifier. May be omitted for a single-map bundle.
#' @param label_id A label to remove, as `labels` of [mesh_shell()] gives it.
#' @return `mesh_label()` returns the new label's identifier. `mesh_unlabel()`
#'   returns `x`, invisibly.
#' @export
mesh_label <- function(x, name, kind = c("spot", "ring", "region"), vertices,
                       map_id = NULL) {
  kind <- match.arg(kind)
  name <- if (is.character(name) && length(name) == 1L) trimws(name) else NA
  if (is.na(name) || !nzchar(name) || nchar(name) > 80L) {
    stop("`name` must be one text of 1 to 80 characters.", call. = FALSE)
  }
  read <- function(table) .mesh_read_edit(x, table, map_id)
  shell <- as.data.frame(arrow::read_parquet(
    mesh_table_path(x, "vertices", map_id = map_id)
  ))
  position <- as.matrix(shell[c("x", "y", "z")])
  vertices <- as.integer(vertices)
  if (kind != "ring") vertices <- unique(vertices)
  if (!length(vertices) || anyNA(vertices) || any(vertices < 1L) ||
        any(vertices > nrow(shell))) {
    stop("`vertices` must be rows of the map's vertices.", call. = FALSE)
  }
  if (kind == "spot" && length(vertices) != 1L) {
    stop("A spot has exactly one vertex.", call. = FALSE)
  }
  if (kind != "spot" && length(unique(vertices)) < 3L) {
    stop("A ", kind, " needs at least three places.", call. = FALSE)
  }
  if (kind == "ring") {
    faces <- as.data.frame(arrow::read_parquet(
      mesh_table_path(x, "faces", map_id = map_id)
    ))
    corners <- vapply(1:3, function(k) {
      match(faces[[paste0("vertex_id_", k)]], shell$vertex_id)
    }, integer(nrow(faces)))
    vertices <- .mesh_ring(unname(position), matrix(corners, ncol = 3L), vertices)
  }

  labels <- read("labels")
  used <- as.integer(sub("^l", "", labels$label_id))
  id <- paste0("l", max(0L, used, na.rm = TRUE) + 1L)
  .mesh_write_edit(
    x, "label_points",
    rbind(read("label_points"), data.frame(
      label_id = id, position = seq_along(vertices),
      vertex_id = shell$vertex_id[vertices], x = position[vertices, 1],
      y = position[vertices, 2], z = position[vertices, 3]
    )),
    map_id
  )
  .mesh_write_edit(
    x, "labels",
    rbind(labels, data.frame(label_id = id, name = name, kind = kind)), map_id
  )
  id
}

#' @rdname mesh_label
#' @export
mesh_unlabel <- function(x, label_id, map_id = NULL) {
  labels <- .mesh_read_edit(x, "labels", map_id)
  if (!all(label_id %in% labels$label_id)) {
    stop("The map has no such label.", call. = FALSE)
  }
  for (table in c("labels", "label_points")) {
    data <- .mesh_read_edit(x, table, map_id)
    .mesh_write_edit(x, table, data[!data$label_id %in% label_id, ], map_id)
  }
  invisible(x)
}

#' The labels of one map
#'
#' The same list as `labels` of [mesh_shell()], without reading the rest of the
#' map again.
#'
#' @inheritParams mesh_label
#' @return A list with one entry per label.
#' @export
mesh_labels <- function(x, map_id = NULL) {
  read <- function(table) {
    as.data.frame(arrow::read_parquet(mesh_table_path(x, table, map_id = map_id)))
  }
  labels <- .mesh_read_edit(x, "labels", map_id)
  if (!NROW(labels)) return(list())
  vertices <- read("vertices")
  faces <- read("faces")
  corners <- vapply(1:3, function(k) {
    match(faces[[paste0("vertex_id_", k)]], vertices$vertex_id)
  }, integer(nrow(faces)))
  .mesh_shell_labels(
    labels, .mesh_read_edit(x, "label_points", map_id), vertices$vertex_id,
    unname(as.matrix(vertices[c("x", "y", "z")])), matrix(corners, ncol = 3L)
  )
}

#' The usual names for parts of a chamber
#'
#' @return A named list of character vectors, one per chamber.
#' @export
mesh_label_names <- function() {
  list(
    `Left atrium` = c(
      "Left superior pulmonary vein", "Left inferior pulmonary vein",
      "Right superior pulmonary vein", "Right inferior pulmonary vein",
      "Left common pulmonary vein", "Right middle pulmonary vein",
      "Left atrial appendage", "Mitral annulus", "Fossa ovalis"
    ),
    `Right atrium` = c(
      "Superior vena cava", "Inferior vena cava", "Tricuspid annulus",
      "Coronary sinus ostium", "Right atrial appendage", "Crista terminalis",
      "His bundle", "Cavotricuspid isthmus"
    ),
    Ventricles = c(
      "Mitral annulus", "Aortic annulus", "Tricuspid annulus",
      "Pulmonic annulus", "Apex", "Anterolateral papillary muscle",
      "Posteromedial papillary muscle", "Outflow tract", "Septum"
    )
  )
}

# Labels as a viewer needs them: each with its rows of the shell, and how long
# a ring (mm) or how large a region (square mm) is
.mesh_shell_labels <- function(labels, places, vertex_id, vertices, faces) {
  lapply(seq_len(NROW(labels)), function(i) {
    own <- places[places$label_id == labels$label_id[[i]], ]
    own <- own[order(own$position), ]
    rows <- match(own$vertex_id, vertex_id)
    at <- unname(as.matrix(own[c("x", "y", "z")]))
    size <- switch(
      labels$kind[[i]],
      ring = sum(sqrt(rowSums((at - at[c(seq_len(nrow(at))[-1], 1L), ,
                                       drop = FALSE])^2))),
      region = {
        # `faces` is a matrix, so this asks for whole triangles
        whole <- faces[rowSums(matrix(faces %in% rows, ncol = 3L)) == 3L, ,
                       drop = FALSE]
        a <- vertices[whole[, 1], , drop = FALSE]
        sum(sqrt(rowSums(.mesh_cross(
          vertices[whole[, 2], , drop = FALSE] - a,
          vertices[whole[, 3], , drop = FALSE] - a
        )^2))) / 2
      },
      NA_real_
    )
    list(label_id = labels$label_id[[i]], name = labels$name[[i]],
         kind = labels$kind[[i]], vertices = rows, positions = at, size = size)
  })
}

# The closed way along the shell's edges through the places given
.mesh_ring <- function(position, faces, stops) {
  stops <- stops[c(TRUE, stops[-1] != stops[-length(stops)])]
  if (stops[[1]] == stops[[length(stops)]]) stops <- stops[-length(stops)]
  edges <- rbind(faces[, 1:2], faces[, 2:3], faces[, c(3, 1)])
  edges <- unique(rbind(edges, edges[, 2:1]))
  edges <- edges[order(edges[, 1]), ]
  long <- sqrt(rowSums((position[edges[, 1], ] - position[edges[, 2], ])^2))
  first <- match(seq_len(nrow(position)), edges[, 1])
  count <- tabulate(edges[, 1], nrow(position))
  ends <- c(stops[-1], stops[[1]])
  unlist(lapply(seq_along(stops), function(i) {
    way <- .mesh_way(edges, long, first, count, stops[[i]], ends[[i]])
    if (is.null(way)) {
      stop("Two of the places lie on separate pieces of the shell.",
           call. = FALSE)
    }
    # the last place begins the next stretch
    way[-length(way)]
  }))
}

# Shortest way between two vertices. Whole fronts of vertices are improved at a
# time, which in R is far quicker than taking the nearest one by one.
.mesh_way <- function(edges, long, first, count, from, to) {
  reached <- rep(Inf, length(first))
  before <- integer(length(first))
  reached[[from]] <- 0
  front <- from
  while (length(front)) {
    # nothing further away than the goal can shorten the way to it
    front <- front[reached[front] < reached[[to]] & count[front] > 0]
    if (!length(front)) break
    out <- sequence(count[front], first[front])
    ahead <- edges[out, 2]
    total <- reached[edges[out, 1]] + long[out]
    best <- order(ahead, total)
    best <- best[!duplicated(ahead[best])]
    best <- best[total[best] < reached[ahead[best]] - 1e-9]
    front <- ahead[best]
    reached[front] <- total[best]
    before[front] <- edges[out[best], 1]
  }
  if (!is.finite(reached[[to]])) {
    return(NULL)
  }
  way <- to
  while (way[[1]] != from) way <- c(before[[way[[1]]]], way)
  way
}

# What a person adds is kept in small tables, apart from what was imported.
# They are read and written on their own, without checking the whole bundle
# again, so that an edit is saved as fast as it is made.
.mesh_read_edit <- function(x, table, map_id = NULL) {
  path <- mesh_table_path(x, table, map_id = map_id, must_exist = FALSE)
  if (file.exists(path)) as.data.frame(arrow::read_parquet(path))
}

.mesh_write_edit <- function(x, table, data, map_id = NULL) {
  path <- mesh_table_path(x, table, map_id = map_id, must_exist = FALSE)
  if (!nrow(data)) {
    unlink(path)
    return(invisible())
  }
  # beside its target, so the exchange is a rename and never half done
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(".mesh-edit-", dirname(path), ".parquet")
  on.exit(unlink(temporary))
  rownames(data) <- NULL
  arrow::write_parquet(data, temporary)
  if (!file.rename(temporary, path)) {
    stop("Could not save `", table, "`.", call. = FALSE)
  }
  invisible()
}
