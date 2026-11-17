#' @importFrom Rcpp evalCpp
#' @importFrom rlang .data
NULL
#' @useDynLib GISnetwork3D, .registration = TRUE
NULL

# Internal validation helpers for GISnetwork3D
# (kept in R/Validation.R)

#' @keywords internal
#' @noRd
.abort <- function(message) {
  stop(message, call. = FALSE)
}

#' @keywords internal
#' @noRd
`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0L) y else x
}

#' @keywords internal
#' @noRd
validate_sf <- function(x, arg = "x") {
  if (!inherits(x, "sf")) {
    .abort(sprintf("%s must be an <sf> object.", arg))
  }
  invisible(x)
}

#' @keywords internal
#' @noRd
validate_sfc_or_sf <- function(x, arg = "x") {
  if (!inherits(x, c("sf", "sfc"))) {
    .abort(sprintf("%s must be an <sf> or <sfc> object.", arg))
  }
  invisible(x)
}

#' @keywords internal
#' @noRd
validate_single_logical <- function(x, arg = "x") {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    .abort(sprintf("%s must be a single TRUE/FALSE value.", arg))
  }
  invisible(x)
}

#' @keywords internal
#' @noRd
validate_single_string <- function(x, arg = "x") {
  if (!is.character(x) || length(x) != 1L || is.na(x)) {
    .abort(sprintf("%s must be a single character value.", arg))
  }
  invisible(x)
}

#' @keywords internal
#' @noRd
validate_nonneg_numeric1 <- function(x, arg = "x") {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 0) {
    .abort(sprintf("%s must be a single non-negative numeric value.", arg))
  }
  invisible(x)
}

#' @keywords internal
#' @noRd
validate_same_crs <- function(x, y, x_arg = "x", y_arg = "y") {
  validate_sfc_or_sf(x, x_arg)
  validate_sfc_or_sf(y, y_arg)

  cx <- sf::st_crs(x)
  cy <- sf::st_crs(y)
  if (is.na(cx) || is.na(cy)) {
    .abort(sprintf("%s and %s must both have a valid CRS.", x_arg, y_arg))
  }
  if (cx != cy) {
    .abort(sprintf("%s and %s must have the same CRS.", x_arg, y_arg))
  }
  invisible(TRUE)
}

#' @keywords internal
#' @noRd
validate_nonneg_integer1 <- function(x, arg = "x") {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) ||
      x < 0 || x != as.integer(x)) {
    .abort(sprintf("%s must be a single non-negative integer.", arg)) }
  invisible(as.integer(x)) }

#' @keywords internal
#' @noRd
validate_pos_integer1 <- function(x, arg = "x") {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) ||
      x <= 0 || x != as.integer(x)) {
    .abort(sprintf("%s must be a single positive integer.", arg)) }
  invisible(as.integer(x)) }


#' @keywords internal
#' @noRd
validate_projected_metre_crs <- function(x, arg = "x") {
  validate_sfc_or_sf(x, arg)

  crs <- sf::st_crs(x)
  if (is.na(crs)) {
    .abort(sprintf("%s must have a valid CRS.", arg))
  }

  if (isTRUE(sf::st_is_longlat(x))) {
    .abort(sprintf("%s must use a projected CRS (not longitude/latitude).", arg))
  }

  u <- tolower(trimws(crs$units_gdal %||% ""))
  if (!u %in% c("metre", "meter", "metres", "meters", "m")) {
    .abort(sprintf(
      "The horizontal CRS units in %s must be metres. Transform coordinates before using this function.",
      arg
    ))
  }

  invisible(x)
}

#' @keywords internal
#' @noRd
validate_geom_type <- function(x, type = c("POINT", "LINESTRING"), arg = "x") {
  validate_sf(x, arg)
  type <- match.arg(type)

  geom <- sf::st_geometry(x)
  if (length(geom) == 0L) {
    .abort(sprintf("%s must contain at least one geometry.", arg))
  }
  if (any(sf::st_is_empty(geom), na.rm = TRUE)) {
    .abort(sprintf("%s must not contain empty geometries.", arg))
  }

  gtype <- as.character(sf::st_geometry_type(geom, by_geometry = TRUE))
  if (!all(gtype == type)) {
    .abort(sprintf("%s must contain only %s geometries.", arg, type))
  }

  invisible(x)
}

#' @keywords internal
#' @noRd
validate_points_2d <- function(x, arg = "x") {
  validate_geom_type(x, "POINT", arg)

  geom <- sf::st_geometry(x)
  ok <- vapply(geom, function(g) {
    if (!inherits(g, "POINT")) return(FALSE)
    v <- unclass(g)
    is.numeric(v) && length(v) == 2L && all(is.finite(v))
  }, logical(1))

  if (!all(ok)) {
    .abort(sprintf(
      "%s must contain only XY POINT geometries with finite X and Y coordinates.",
      arg
    ))
  }

  invisible(x)
}

#' @keywords internal
#' @noRd
validate_lines_2d <- function(x, arg = "x") {
  validate_geom_type(x, "LINESTRING", arg)

  geom <- sf::st_geometry(x)
  ok <- vapply(geom, function(g) {
    if (!inherits(g, "LINESTRING")) return(FALSE)
    m <- unclass(g)
    is.matrix(m) && nrow(m) >= 2L && ncol(m) == 2L && all(is.finite(m))
  }, logical(1))

  if (!all(ok)) {
    .abort(sprintf(
      "%s must contain only XY LINESTRING geometries with at least two vertices and finite X/Y coordinates.",
      arg
    ))
  }

  invisible(x)
}

#' @keywords internal
#' @noRd
validate_points_3d <- function(x, arg = "x") {
  validate_geom_type(x, "POINT", arg)

  geom <- sf::st_geometry(x)
  ok <- vapply(geom, function(g) {
    if (!inherits(g, c("POINT", "XYZ"))) return(FALSE)
    v <- unclass(g)
    is.numeric(v) && length(v) == 3L && all(is.finite(v))
  }, logical(1))

  if (!all(ok)) {
    .abort(sprintf(
      "%s must contain only XYZ POINT geometries with finite X, Y, Z coordinates.",
      arg
    ))
  }

  validate_projected_metre_crs(x, arg)
  invisible(x)
}

#' @keywords internal
#' @noRd
validate_lines_3d <- function(x, arg = "x") {
  validate_geom_type(x, "LINESTRING", arg)

  geom <- sf::st_geometry(x)
  ok <- vapply(geom, function(g) {
    if (!inherits(g, c("LINESTRING", "XYZ"))) return(FALSE)
    m <- unclass(g)
    is.matrix(m) && nrow(m) >= 2L && ncol(m) == 3L && all(is.finite(m))
  }, logical(1))

  if (!all(ok)) {
    .abort(sprintf(
      "%s must contain only XYZ LINESTRING geometries with at least two vertices and finite X, Y, Z coordinates.",
      arg
    ))
  }

  validate_projected_metre_crs(x, arg)
  invisible(x)
}

#' @keywords internal
#' @noRd
validate_network_3d <- function(x, arg = "x") {
  if (!inherits(x, "network_3d")) {
    .abort(sprintf("%s must be a 'network_3d' object.", arg))
  }

  if (!is.list(x) || !all(c("nodes", "edges") %in% names(x))) {
    .abort(sprintf("%s must be a list-like object containing 'nodes' and 'edges'.", arg))
  }

  validate_points_3d(x$nodes, arg = sprintf("%s$nodes", arg))
  validate_lines_3d(x$edges, arg = sprintf("%s$edges", arg))
  validate_same_crs(x$nodes, x$edges,
                    x_arg = sprintf("%s$nodes", arg),
                    y_arg = sprintf("%s$edges", arg))

  if (!"nID" %in% names(x$nodes)) {
    .abort(sprintf("%s$nodes must contain column 'nID'.", arg))
  }
  if (!all(c("FROM", "TO", "eID") %in% names(x$edges))) {
    .abort(sprintf("%s$edges must contain columns 'FROM', 'TO', and 'eID'.", arg))
  }

  nid <- as.character(x$nodes$nID)
  if (anyNA(nid) || anyDuplicated(nid)) {
    .abort(sprintf("%s$nodes$nID must be unique and non-missing.", arg))
  }

  from <- as.character(x$edges$FROM)
  to <- as.character(x$edges$TO)

  if (anyNA(from) || anyNA(to)) {
    .abort(sprintf("%s$edges$FROM and %s$edges$TO must not contain missing values.", arg, arg))
  }
  if (!all(from %in% nid) || !all(to %in% nid)) {
    .abort(sprintf("All values in %s$edges$FROM and %s$edges$TO must exist in %s$nodes$nID.", arg, arg, arg))
  }

  invisible(x)
}


#' @keywords internal
#' @noRd
validate_weight_in_network_3d <- function(
    net, weight, arg_net = "net", arg_weight = "weight",
    require_numeric = TRUE, require_finite = FALSE) {

  # Validate network object first
  validate_network_3d(net, arg = arg_net)

  # Validate weight argument format
  validate_single_string(weight, arg = arg_weight)

  # Check field existence in edge table
  if (!weight %in% names(net$edges)) {
    .abort(sprintf("%s '%s' is not found in %s$edges.",
                   arg_weight, weight, arg_net)) }

  # Optional: enforce numeric edge cost
  if (isTRUE(require_numeric) && !is.numeric(net$edges[[weight]])) {
    .abort(sprintf("%s '%s' in %s$edges must be numeric.",
                   arg_weight, weight, arg_net)) }

  # Optional: enforce finite values for routing stability
  if (isTRUE(require_finite)) {
    w <- net$edges[[weight]]
    if (anyNA(w) || any(!is.finite(w))) {
      .abort(sprintf(
        "%s '%s' in %s$edges must not contain NA/Inf values.",
        arg_weight, weight, arg_net)) } }

  invisible(weight) }

