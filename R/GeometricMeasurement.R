#' @importFrom Rcpp evalCpp
NULL
#' @useDynLib GISnetwork3D, .registration = TRUE
NULL

##_____________________________________________________________________________
#' 3D Distance Matrix: Points to Points or Lines
#'
#' Computes a many-to-many 3D distance matrix from each point in `x` to each
#' feature in `y`.
#'
#' @param x An `sf` object with XYZ `POINT` geometry.
#' @param y An `sf` object with XYZ `POINT` or XYZ `LINESTRING` geometry.
#'
#' @details
#' If `y` is `POINT`, this function returns pairwise 3D Euclidean distances.
#' If `y` is `LINESTRING`, this function returns the shortest 3D distance from
#' each point in `x` to each linestring in `y`.
#'
#' Inputs must share the same CRS.
#'
#' @return A numeric matrix with `nrow(x)` rows and `nrow(y)` columns.
#'
#' @examples
#' \donttest{
#' library(sf)
#'
#' x <- st_sf(
#'   geometry = st_sfc(
#'     st_point(c(0, 0, 0), dim = "XYZ"),
#'     st_point(c(2, 0, 2), dim = "XYZ"),
#'     crs = 3857
#'   )
#' )
#'
#' y_pt <- st_sf(
#'   geometry = st_sfc(
#'     st_point(c(0, 1, 0), dim = "XYZ"),
#'     st_point(c(2, 2, 2), dim = "XYZ"),
#'     crs = 3857
#'   )
#' )
#' distance_3d_matrix(x, y_pt)
#'
#' y_ln <- st_sf(
#'   geometry = st_sfc(
#'     st_linestring(matrix(c(0,0,0, 2,2,2, 4,0,2), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'     crs = 3857
#'   )
#' )
#' distance_3d_matrix(x, y_ln)
#' }
#' @export

distance_3d_matrix <- function(x,y){
  # --- Input validation ---
  validate_points_3d(x, "x")
  validate_sf(y, "y")
  validate_same_crs(x, y, "x", "y")

  y_type <- unique(as.character(sf::st_geometry_type(y, by_geometry = TRUE)))

  if (length(y_type) != 1L || !y_type %in% c("POINT", "LINESTRING")) {
    .abort("y must contain only POINT or only LINESTRING geometry.") }

  # --- Main function implementation ---
  x <- sf::st_coordinates(x)[, c("X", "Y", "Z"), drop = FALSE]

  if (y_type == "POINT") {
    validate_points_3d(y, "y")
    y = sf::st_coordinates(y)[, c("X", "Y", "Z"), drop = FALSE]
    return(dist3d_pt2pt_cpp(x, y)) }

  if (y_type == "LINESTRING"){
    validate_lines_3d(y, "y")
    y = sf::st_coordinates(y)[, c("X", "Y", "Z", "L1"), drop = FALSE]
    return(dist3d_pt2line_cpp(x,y)) }
  }

##_____________________________________________________________________________
#' 3D Distance for Paired Features
#'
#' Computes 3D distance between corresponding pairs of features in `x` and `y`.
#'
#' @param x An `sf` object with XYZ `POINT` geometry.
#' @param y An `sf` object with XYZ `POINT` or XYZ `LINESTRING` geometry.
#'
#' @details
#' Row `i` in `x` is paired with row `i` in `y`.
#' Therefore, `x` and `y` must have the same number of features.
#'
#' If `y` is `POINT`, output is point-to-point Euclidean distance.
#' If `y` is `LINESTRING`, output is shortest point-to-linestring distance.
#'
#' Inputs must share the same CRS.
#'
#' @return A numeric vector of length `nrow(x)`.
#'
#' @examples
#' \donttest{
#' library(sf)
#'
#' x <- st_sf(
#'   geometry = st_sfc(
#'     st_point(c(0, 0, 0), dim = "XYZ"),
#'     st_point(c(2, 0, 1), dim = "XYZ"),
#'     crs = 3857
#'   )
#' )
#'
#' y_pt <- st_sf(
#'   geometry = st_sfc(
#'     st_point(c(1, 1, 1), dim = "XYZ"),
#'     st_point(c(2, 1, 2), dim = "XYZ"),
#'     crs = 3857
#'   )
#' )
#' distance_3d_pair(x, y_pt)
#' }
#' @export

distance_3d_pair <- function(x, y) {
  # --- Input validation ---
  validate_points_3d(x, "x")
  validate_sf(y, "y")
  validate_same_crs(x, y, "x", "y")

  if (nrow(x) != nrow(y)) {
    .abort("x and y must have the same number of features.") }

  y_type <- unique(as.character(sf::st_geometry_type(y, by_geometry = TRUE)))
  if (length(y_type) != 1L || !y_type %in% c("POINT", "LINESTRING")) {
    .abort("y must contain only POINT or only LINESTRING geometry.") }

  # --- Main function implementation ---
  x <- sf::st_coordinates(x)[, c("X", "Y", "Z"), drop = FALSE]

  if (y_type == "POINT") {
    validate_points_3d(y, "y")
    y <- sf::st_coordinates(y)[, c("X", "Y", "Z"), drop = FALSE]
    return(dist3d_pt2pt_pair_cpp(x, y))
  }

  if (y_type == "LINESTRING") {
    validate_lines_3d(y, "y")
    y <- sf::st_coordinates(y)
    return(dist3d_pt2line_pair_cpp(x, y)) }
  }



##_____________________________________________________________________________
#' 3D Length of Linestrings
#'
#' Computes the 3D length of each XYZ `LINESTRING` in an `sf` object.
#'
#' @param x An `sf` object with XYZ `LINESTRING` geometry.
#'
#' @details
#' Length is the sum of Euclidean distances between consecutive vertices in 3D
#' space.
#'
#' @return A numeric vector of lengths, one value per linestring.
#'
#' @examples
#' \donttest{
#' library(sf)
#'
#' l <- st_sf(
#'   geometry = st_sfc(
#'     st_linestring(matrix(c(0,0,0, 0,0,1, 0,0,5), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'     st_linestring(matrix(c(1,1,1, 3,1,2, 5,2,4), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'     crs = 3857
#'   )
#' )
#'
#' length_3d(l)
#' }
#' @export

length_3d <- function(x) {
  # --- Input validation ---
  validate_lines_3d(x, "x")
  # --- Main function implementation ---
  return(len3d_cpp(sf::st_coordinates(x)))
  }


##_____________________________________________________________________________
#' Slope Between Start and End Nodes of 3D Linestrings
#'
#' Computes slope between the first and last node of each XYZ `LINESTRING`.
#'
#' @param x An `sf` object with XYZ `LINESTRING` geometry.
#' @param unit Output unit for slope: `"percent"`, `"degrees"`, or `"gradient"`.
#'
#' @details
#' Slope is computed from start and end nodes (not cumulative over intermediate
#' segments). For highly curved linestrings, this is an endpoint-based summary.
#'
#' @return A numeric vector of slope values, one per linestring.
#'
#' @examples
#' \donttest{
#' library(sf)
#'
#' l <- st_sf(
#'   geometry = st_sfc(
#'     st_linestring(matrix(c(0,0,0, 2,0,1, 4,0,2), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'     st_linestring(matrix(c(0,0,0, 1,1,2, 2,2,4), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'     crs = 3857
#'   )
#' )
#'
#' slope_3d(l, unit = "percent")
#' slope_3d(l, unit = "degrees")
#' slope_3d(l, unit = "gradient")
#' }
#' @export
slope_3d = function(x, unit = c("percent", "degrees", "gradient")){

  # --- Input validation ---
  validate_lines_3d(x, "x")
  unit <- match.arg(unit)

  # --- Main function implementation ---
  first_nodes <- sf::st_coordinates(get_node_3d(x, as_sf = TRUE, position = "first"))[, c("X", "Y", "Z"), drop = FALSE]
  last_nodes  <- sf::st_coordinates(get_node_3d(x, as_sf = TRUE, position = "last"))[, c("X", "Y", "Z"), drop = FALSE]

  return(calSlope_net3d_cpp(first_nodes, last_nodes, seq_len(nrow(first_nodes)), unit))
  }






