#' @importFrom Rcpp evalCpp
NULL
#' @useDynLib GISnetwork3D, .registration = TRUE
NULL

##_____________________________________________________________________________
#' Find the Nearest Feature in 3D Space
#'
#' Identifies the nearest feature in `y` for each XYZ point in `x`.
#'
#' @param x An `sf` object with XYZ `POINT` geometry (query points).
#' @param y An `sf` object with XYZ `POINT` or XYZ `LINESTRING` geometry
#'   (target features).
#'
#' @details
#' Supports:
#' \itemize{
#'   \item POINT-to-POINT nearest neighbour
#'   \item POINT-to-LINESTRING nearest neighbour (minimum 3D distance to line)
#' }
#' Inputs must have the same CRS.
#'
#' @return Integer vector of length `nrow(x)` with nearest feature index in `y`.
#'
#' @examples
#' \donttest{
#' library(sf)
#' x <- st_sf(geometry = st_sfc(
#'   st_point(c(0,0,0), dim = "XYZ"),
#'   st_point(c(1,0,0), dim = "XYZ"),
#'   crs = 3857
#' ))
#' y <- st_sf(geometry = st_sfc(
#'   st_point(c(0,0,1), dim = "XYZ"),
#'   st_point(c(5,5,5), dim = "XYZ"),
#'   crs = 3857
#' ))
#' nearest_3d(x, y)
#' }
#' @export

nearest_3d = function(x, y){
  # --- Input validation ---
  validate_points_3d(x, "x")
  y_type <- .validate_point_or_line_3d(y, "y")
  validate_same_crs(x, y, "x", "y")

  # --- Main function implementation ---
  # Convert x to data.frame
  x <- sf::st_coordinates(x)[, c("X", "Y", "Z"), drop = FALSE]

  ## Y as POINT
  if (identical(y_type, "POINT")) {
    y <- sf::st_coordinates(y)[, c("X", "Y", "Z"), drop = FALSE]
    return(nearest3d_p2p_cpp(x, y)) }

  ## Y as LINESTRING
  if (identical(y_type, "LINESTRING")) {
    y       <- segmentise_cpp(as.data.frame(sf::st_coordinates(y)))
    from_id <- seq(1, length(y$L1), 2)
    to_id   <- seq(2, length(y$L1), 2)
    y       <- data.frame(from_x = y$X[from_id],  from_y = y$Y[from_id],
                          from_z = y$Z[from_id],
                          to_x   = y$X[to_id],    to_y   = y$Y[to_id],
                          to_z   = y$Z[to_id],
                          L1     = y$L1[from_id], L2     = y$L2[from_id]) }
    return(nearest3d_p2l_cpp(x, y))
  }

##_____________________________________________________________________________
#' Closest Projected Point on 3D Lines for Paired 3D Points
#'
#' Computes the closest projected point on each paired XYZ linestring.
#'
#' @param x An `sf` object with XYZ `POINT` geometry.
#' @param y An `sf` object with XYZ `LINESTRING` geometry.
#' @param output `"df"` (default) for coordinates, or `"sf"` for XYZ `sf` points.
#'
#' @details
#' Uses one-to-one pairing by row (`x[i]` with `y[i]`), so `x` and `y` must
#' have the same number of features and identical CRS.
#'
#' @return A `data.frame` (`X`,`Y`,`Z`) or an `sf` object (XYZ `POINT`).
#'
#' @examples
#' \donttest{
#' library(sf)
#' pts <- st_sf(geometry = st_sfc(
#'   st_point(c(1,1,1), dim = "XYZ"),
#'   st_point(c(7,7,2), dim = "XYZ"),
#'   crs = 3857
#' ))
#' ln <- st_sf(geometry = st_sfc(
#'   st_linestring(matrix(c(0,0,0, 2,0,0, 2,2,2), ncol=3, byrow=TRUE), dim = "XYZ"),
#'   st_linestring(matrix(c(5,5,0, 8,8,0), ncol=3, byrow=TRUE), dim = "XYZ"),
#'   crs = 3857
#' ))
#' closest_point_3d(pts, ln, output = "df")
#' }
#' @export

closest_point_3d <- function(x, y, output = c("df", "sf")) {
  # --- Input validation ---
  output <- match.arg(output)

  validate_points_3d(x, "x")
  validate_lines_3d(y, "y")
  validate_same_crs(x, y, "x", "y")

  if (nrow(x) != nrow(y)) {
    .abort("x and y must have the same number of features.")
  }

  # --- Main function implementation ---
  output_crs <- sf::st_crs(x) # Define crs

  # Extract coordinates from x and y
  x <- sf::st_coordinates(x)[, c("X", "Y", "Z"), drop = FALSE]
  y <- sf::st_coordinates(y)

  # Result
  result <- closestPT3d_cpp(x,y)

  # Export data frame
  if (identical(output, "df")) return(result)

  # Export sf point
  if (identical(output, "sf")) {
    result         <- sfheaders::sf_point(result, x = "X", y = "Y", z = "Z")
    sf::st_crs(result) <- output_crs
    return(result) }
  }


##_____________________________________________________________________________
#' Detect Feature Pairs Within a 3D Distance Threshold
#'
#' Finds geometry pairs within a maximum 3D Euclidean distance.
#'
#' @param x An `sf` object with XYZ `POINT` or XYZ `LINESTRING` geometry.
#' @param y `NULL` or an `sf` object with XYZ `POINT` or XYZ `LINESTRING`
#'   geometry.
#' @param dist Non-negative numeric scalar threshold.
#'
#' @details
#' Supported modes:
#' \itemize{
#'   \item `x` POINT, `y = NULL`: point-to-point within `x` (self excluded)
#'   \item POINT to POINT
#'   \item LINESTRING to POINT
#'   \item POINT to LINESTRING
#' }
#' LINESTRING-to-LINESTRING is not supported.
#'
#' @return `data.frame` with columns `id1`, `id2`, `dist`.
#'
#' @examples
#' \donttest{
#' library(sf)
#' p1 <- st_sf(geometry = st_sfc(
#'   st_point(c(0,0,0), dim = "XYZ"),
#'   st_point(c(1,0,0), dim = "XYZ"),
#'   st_point(c(0,2,0), dim = "XYZ"),
#'   crs = 3857
#' ))
#' within_distance_3d(p1, dist = 1.5)
#' }
#' @export

within_distance_3d <- function(x, y = NULL, dist){
  # --- Input validation ---
  x_type <- .validate_point_or_line_3d(x, "x")
  validate_nonneg_numeric1(dist, "dist")

  # --- Main function implementation ---
  # ## x = POINT & y = NULL
  if (is.null(y)) {
    if (!identical(x_type, "POINT")) {
      .abort("If y is NULL, x must contain POINT geometry.")}
    return(withinDist3d_p_self_cpp(sf::st_coordinates(x), dist = dist)) }

  if (!is.null(y)) {
    # Ensure correct inputs
    y_type <- .validate_point_or_line_3d(y, "y")
    validate_same_crs(x, y, "x", "y")

    if (identical(x_type, "LINESTRING") && identical(y_type, "LINESTRING")) {
      .abort("LINESTRING-to-LINESTRING is not supported.") }

    # ## x = POINT & y = POINT
    if (identical(x_type, "POINT") && identical(y_type, "POINT")) {
      return(withinDist3d_p2p_cpp(sf::st_coordinates(x),
                                  sf::st_coordinates(y),
                                  dist = dist)) }

    # ## x = LINESTRING & y = POINT
    if (identical(x_type, "LINESTRING") && identical(y_type, "POINT")) {
      result        <- withinDist3d_l2p_cpp(sf::st_coordinates(x),
                                            sf::st_coordinates(y),
                                            dist = dist)
      names(result) <- c("id1", "id2", "dist")
      return(result) }

    # ## x = POINT & y = LINESTRING
    if (identical(x_type, "POINT") && identical(y_type, "LINESTRING")) {
      result <- withinDist3d_l2p_cpp(sf::st_coordinates(y),
                                     sf::st_coordinates(x),
                                     dist = dist)
      result <- result[order(result$PTid), , drop = FALSE]
      return(data.frame(id1 = result$PTid,
                        id2 = result$L1,
                        dist = result$dist)) } }
  }


##_____________________________________________________________________________
#' Find k-Nearest Neighbours in 3D Space
#'
#' Returns k nearest neighbours for each XYZ point in `x`.
#'
#' @param x An `sf` object with XYZ `POINT` geometry (query points).
#' @param y `NULL` or an `sf` object with XYZ `POINT` or XYZ `LINESTRING`
#'   geometry (targets). If `NULL`, neighbours are searched within `x`.
#' @param k Positive integer number of neighbours.
#'
#' @details
#' Supported modes:
#' \itemize{
#'   \item `y = NULL`: POINT-to-POINT within `x` (self excluded)
#'   \item POINT to POINT
#'   \item POINT to LINESTRING
#' }
#'
#' @return `data.frame` with columns `id1`, `id2`, `dist`.
#'
#' @examples
#' \donttest{
#' library(sf)
#' pts <- st_sf(geometry = st_sfc(
#'   st_point(c(0,0,0), dim = "XYZ"),
#'   st_point(c(1,0,0), dim = "XYZ"),
#'   st_point(c(0,1,1), dim = "XYZ"),
#'   crs = 3857
#' ))
#' knn_3d(pts, k = 2)
#' }
#' @export

knn_3d <- function(x, y = NULL, k) {

  # --- Input validation ---
  validate_points_3d(x, "x")
  if (!is.numeric(k)||length(k) != 1L||is.na(k)||k <= 0||k!= as.integer(k)) {
    .abort("k must be a positive integer.") }
  k <- as.integer(k)

  # --- Main function implementation ---
  # ## x = POINT & y = NULL
  if (is.null(y)) {
    if (nrow(x) < 2L) .abort("x must contain at least 2 points when y is NULL.")
    if (k > (nrow(x) - 1L)) .abort("k must be <= nrow(x) - 1 when y is NULL.")

    out <- knn3d_p2p_cpp(sf::st_coordinates(x), sf::st_coordinates(x), k + 1L)
    out <- out[out$id1 != out$id2, , drop = FALSE]
    out <- out[order(out$id1, out$dist), , drop = FALSE]
    return(out) }

  if (!is.null(y)) {
    y_type <- .validate_point_or_line_3d(y, "y")
    validate_same_crs(x, y, "x", "y")
    if (k > nrow(y)) .abort("k must be <= nrow(y).")

    # ## x = POINT & y = POINT
    if (identical(y_type, "POINT")) {
      result <- knn3d_p2p_cpp(sf::st_coordinates(x),
                              sf::st_coordinates(y),
                              k)
      return(result[order(result$id1, result$dist), , drop = FALSE]) }

    # ## x = POINT & y = LINESTRING
    if (identical(y_type, "LINESTRING")) {
      # Distance Matrix
      dm  <- GISnetwork3D::distance_3d_matrix(x, y)
      dm  <- split(dm, 1:nrow(dm))

      # Find the knn
      result <- purrr::map2(dm, 1:nrow(x),
                            function(d, id1, id2){
                              id2 <- id2[order(d)][1:k]
                              id1 <- rep(id1, length(id2))
                              d   <- d[id2]
                              return(list(id1 = id1,
                                          id2 = id2,
                                          dist = d))
                            }, id2 = 1:nrow(y))
      result <- data.frame(id1  = unlist(purrr::map(result, ~ .x$id1)),
                           id2  = unlist(purrr::map(result, ~ .x$id2)),
                           dist = unlist(purrr::map(result, ~ .x$dist)))

      return(result)} }
  }

##_____________________________________________________________________________
# Internal helpers

#' @keywords internal
#' @noRd
.validate_point_or_line_3d <- function(x, arg = "x") {
  validate_sf(x, arg)
  gtype <- unique(as.character(sf::st_geometry_type(x, by_geometry = TRUE)))
  if (length(gtype) != 1L || !gtype %in% c("POINT", "LINESTRING")) {
    .abort(sprintf("%s must contain only POINT or only LINESTRING geometry.", arg))
  }
  if (gtype == "POINT") {
    validate_points_3d(x, arg)
  } else {
    validate_lines_3d(x, arg)
  }
  invisible(gtype)
}
