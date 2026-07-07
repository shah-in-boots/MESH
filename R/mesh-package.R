#' mesh: Mapping Electrophysiology Shells
#'
#' mesh stores converted electrophysiology mapping studies as disk-backed case
#' bundles. The in-memory R objects are deliberately lightweight S7 objects:
#' they point to validated files on disk and hold only small manifest/index
#' metadata.
#'
#' @keywords internal
#' @rawNamespace if (getRversion() < "4.3.0") importFrom("S7", "@")
#' @import S7
"_PACKAGE"
