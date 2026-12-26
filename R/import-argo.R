# One ARGO patient folder: https://physionet.org/content/argo/1.0.0/
# Geometry is CARTO 3 geometry saved as text; every mapped point is its own
# 15-channel WFDB record (one bipolar, two unipolar, twelve surface leads).

.mesh_read_argo <- function(root, maps, signals, say) {
  csv <- function(file) {
    path <- file.path(root, file)
    if (file.exists(path)) utils::read.csv(path, na.strings = "NaN") else NULL
  }
  say("Reading the ARGO surface")
  vertices <- as.matrix(csv("XYZmesh.txt"))
  faces <- as.matrix(csv("ConnectivityList.txt"))
  colors <- csv("MESHcoloring.txt")
  points <- csv("POS_POINTS.txt")
  lesions <- csv("AblationPoints.txt")
  name <- basename(normalizePath(root))
  if (!is.null(maps) && !name %in% maps) {
    return(list(system = "CARTO 3", deidentification = "deidentified", maps = list()))
  }

  shell <- .mesh_compact(
    unname(vertices), unname(faces),
    data.frame(bipolar_voltage = colors$Voltage, lat = colors$LAT)
  )
  records <- paste0("P", points$Point)
  labels <- lapply(records, function(record) .mesh_argo_label(root, record))

  if (signals && !requireNamespace("EGM", quietly = TRUE)) {
    stop("Reading ARGO signals needs the EGM package.", call. = FALSE)
  }
  # The dataset gives no times, so points are not known to share a recording
  recordings <- list(
    time = rep(NA_real_, length(records)),
    rate = 1000,
    read = if (signals) function(k) {
      signal <- as.data.frame(EGM::read_signal(
        records[[k]], record_dir = root, units = "physical"
      ))[-1]
      as.matrix(signal[c(names(signal)[1:3], .mesh_surface_leads)])
    }
  )
  traces <- if (signals) {
    do.call(rbind, lapply(seq_along(records), function(i) {
      header <- EGM::read_header(records[[i]], record_dir = root)
      data.frame(
        point = i, role = c("MAP BI", "MAP UNI1", "MAP UNI2"),
        channel = as.character(header$label)[1:3]
      )
    }))
  }
  list(
    system = "CARTO 3",
    deidentification = "deidentified",
    maps = list(list(
      name = name,
      vertices = shell$vertices, faces = shell$faces, fields = shell$fields,
      units = c(bipolar_voltage = "mV", lat = "ms"),
      points = data.frame(
        vendor_id = records,
        x = points$X, y = points$Y, z = points$Z,
        recording = seq_along(records)
      ),
      annotations = do.call(rbind, labels),
      measurements = NULL,
      traces = traces
    )),
    recordings = recordings,
    lesions = if (!is.null(lesions)) {
      stats::setNames(lesions, c("x", "y", "z"))
    }
  )
}

# The experts' consensus: P physiological, A abnormal (with onset and end), U
# unknown. Samples of 9999 are the dataset's "not delineated".
.mesh_argo_label <- function(root, record) {
  empty <- data.frame(
    label = NA_character_, onset_sample = NA_real_, end_sample = NA_real_
  )
  if (!requireNamespace("EGM", quietly = TRUE) ||
      !file.exists(file.path(root, paste0(record, ".annotation_consensus")))) {
    return(empty)
  }
  # EGM keeps only marks inside the record, and here a label that was not
  # delineated sits at sample 9999 of 2500; say the record is longer
  header <- EGM::read_header(record, record_dir = root)
  line <- attr(header, "record_line")
  line$samples <- 10000L
  attr(header, "record_line") <- line
  marks <- as.data.frame(EGM::read_annotation(
    record, "annotation_consensus", record_dir = root, header = header
  ))
  at <- function(type) {
    sample <- marks$sample[marks$type == type]
    if (length(sample) && sample[[1]] != 9999) as.double(sample[[1]]) else NA_real_
  }
  code <- marks$aux[nzchar(marks$aux) & !is.na(marks$aux)]
  names <- c(P = "physiological", A = "abnormal", U = "unknown")
  data.frame(
    label = if (length(code)) unname(names[code[[1]]]) else NA_character_,
    onset_sample = at("("), end_sample = at(")")
  )
}
