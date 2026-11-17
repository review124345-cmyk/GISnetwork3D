#' @importFrom Rcpp evalCpp
NULL
#' @useDynLib GISnetwork3D, .registration = TRUE
NULL

##_____________________________________________________________________________
#' Add Z (Elevation) Values to 2D POINT or LINESTRING Geometries
#'
#' Adds Z values to each point/vertex of an `sf` object containing XY `POINT`
#' or XY `LINESTRING` geometry. If `y` is provided, Z is extracted from raster
#' values; otherwise Z is set to 0.
#'
#' @param x An `sf` object with XY `POINT` or XY `LINESTRING` geometry.
#' @param y `NULL` or a single-layer `RasterLayer`.
#'
#' @details
#' For `POINT` geometry, one Z value is assigned per point.
#' For `LINESTRING` geometry, one Z value is assigned per vertex.
#'
#' If `y` is supplied, extraction is performed with [raster::extract()].
#' Vertices/points outside raster extent (or over `NA` cells) will receive `NA`
#' Z values, and a warning is issued.
#'
#' @return An `sf` object with XYZ geometry of the same feature type as `x`.
#'
#' @examples
#' \donttest{
#' library(sf)
#' library(raster)
#'
#' # XY point
#' p <- st_sf(id = 1L, geometry = st_sfc(st_point(c(1, 1)), crs = 3857))
#'
#' # 1) Add constant Z = 0
#' p0 <- add_z(p)
#'
#' # 2) Add Z from raster
#' r <- raster(matrix(1:100, 10, 10), xmn = 0, xmx = 10, ymn = 0, ymx = 10)
#' pz <- add_z(p, r)
#'
#' # XY linestring
#' l <- st_sf(
#'   id = 1L,
#'   geometry = st_sfc(st_linestring(matrix(c(1,1, 2,2, 3,1), ncol = 2, byrow = TRUE)), crs = 3857)
#' )
#' lz <- add_z(l, r)
#' }
#' @export

add_z <- function(x, y = NULL){
  # --- Input validation ---
  validate_sf(x, "x")

  gtype <- unique(as.character(sf::st_geometry_type(x, by_geometry = TRUE)))
  if (length(gtype) != 1L || !gtype %in% c("POINT", "LINESTRING")) {
    .abort("x must contain only POINT or only LINESTRING geometries.")
  }

  if (!is.null(y) && !inherits(y, "RasterLayer")) {
    .abort("y must be NULL or a RasterLayer.")
  }

  # --- Main function implementation ---
  # ## Point Operation
  if (gtype == "POINT") {
    validate_points_2d(x, "x")
    result_crs  <- sf::st_crs(x)
    z           <- if (is.null(y)) rep(0, nrow(x)) else raster::extract(y, x)
    x           <- x |> sfheaders::sf_to_df(fill = TRUE)
    x$z         <- z
    x           <- sfheaders::sf_point(x, x = "x", y = "y", z = "z", keep = TRUE)
    sf::st_crs(x)   <- result_crs

    if (!is.null(y) && anyNA(z)) {
      warning("Some extracted Z values are NA (outside raster extent or NA cells).",
              call. = FALSE) }

    return(x |> dplyr::select(-dplyr::any_of(c("sfg_id", "point_id"))))}

  # ## Line Operation
  if (gtype == "LINESTRING") {
    validate_lines_2d(x, "x")
    result_crs = sf::st_crs(x)
    # Without DEM
    if (is.null(y)){
      x         <- x |> sfheaders::sf_to_df(fill = TRUE)
      x$z       <- 0 # Assign 0 to Z coordinate
      x         <- sfheaders::sf_linestring(x, x = "x", y = "y", z = "z",
                                       linestring_id = "linestring_id",
                                       keep = TRUE)
      sf::st_crs(x) <- result_crs
      return(x |> dplyr::select(-dplyr::any_of(c("linestring_id", "sfg_id"))))}

    # With DEM
    if (!is.null(y)){
      x <- x |> sfheaders::sf_to_df(fill = TRUE)

      x <- sfheaders::sf_point(
        x, x = "x", y = "y", keep = TRUE) |>
        dplyr::select(-dplyr::any_of("sfg_id"))

      z <- raster::extract(y, x)

      x$z <- z

      x <- x |> sfheaders::sf_to_df(fill = TRUE) |>
        dplyr::select(-dplyr::any_of(c("sfg_id", "point_id")))

      x <- sfheaders::sf_linestring(
        x, x = "x", y = "y", z = "z",
        linestring_id = "linestring_id", keep = TRUE)

      x <- x |> dplyr::select(-dplyr::any_of("linestring_id"))
      sf::st_crs(x) <- result_crs} }

  if (!is.null(y) && anyNA(z)) {
    warning("Some extracted Z values are NA (outside raster extent or NA cells).",
            call. = FALSE)
  }

  return(x)}

##_____________________________________________________________________________
#' Segmentise 3D Linestrings into Two-Vertex Segments
#'
#' Splits each XYZ `LINESTRING` into individual two-vertex XYZ segments.
#'
#' @param x An `sf` object containing only XYZ `LINESTRING` geometries.
#' @param keep Logical; if `TRUE`, original attributes are joined to each
#'   generated segment.
#'
#' @details
#' Each input linestring with `n` vertices produces `n - 1` output segments.
#' Output includes:
#' \itemize{
#'   \item `L1`: source linestring index
#'   \item `L2`: unique segment index
#' }
#'
#' @return An `sf` object with XYZ `LINESTRING` segments and IDs `L1`, `L2`.
#'
#' @examples
#' \donttest{
#' library(sf)
#'
#' x <- st_sf(
#'   id = 1L,
#'   geometry = st_sfc(
#'     st_linestring(matrix(c(0,0,0, 1,1,1, 2,1,2), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'     crs = 3857
#'   )
#' )
#'
#' seg <- segmentise_line_3d(x, keep = TRUE)
#' seg
#' }
#' @export

segmentise_line_3d <- function(x, keep = FALSE){
  # --- Input validation ---
  validate_lines_3d(x, "x")
  validate_single_logical(keep, "keep")

  # --- Main function implementation ---
  # Extract points from line and then convert to data.frame
  result <- as.data.frame(sf::st_coordinates(x)) # Convert sf to data.frame
  result <- as.data.frame(segmentise_cpp(result)) # Segmentise each linestring

  # ## Prepare the output geometry
  if (isTRUE(keep)) {
    # Join attribute to the output
    x$L1               <- 1:nrow(x)
    result             <- dplyr::left_join(result, sf::st_drop_geometry(x), by = "L1")

    # Convert df to sf
    result             <- sfheaders::sf_linestring(obj = result,
                                       x = "X", y = "Y", z = "Z",
                                       linestring_id = "L2", keep = TRUE)
    sf::st_crs(result) <- sf::st_crs(x) } # Define crs

  if (isFALSE(keep)) {
    # Convert df to sf
    result             <- sfheaders::sf_linestring(obj = result,
                                                   x = "X", y = "Y", z = "Z",
                                                   linestring_id = "L2",
                                                   keep = TRUE)
    sf::st_crs(result) <- sf::st_crs(x) } # Define crs

  # ## Export Result
  return(result) # <---- OUTPUT: sf LINESTRING feature
}

##_____________________________________________________________________________
#' Extract Start or End Nodes from 3D Linestrings
#'
#' Extracts either the first or last vertex (node) from each XYZ `LINESTRING`
#' feature in an `sf` object.
#'
#' @param x An `sf` object containing only XYZ `LINESTRING` geometries.
#' @param as_sf Logical; if `TRUE` (default), return an `sf` object of XYZ
#'   `POINT` geometries. If `FALSE`, return a `data.frame`.
#' @param position Character string indicating which node to extract:
#'   `"first"` or `"last"`.
#'
#' @details
#' One node is extracted per input linestring, preserving feature order in `x`.
#'
#' If `as_sf = FALSE`, the output columns are:
#' \describe{
#'   \item{`X`, `Y`, `Z`}{Numeric coordinates of extracted node.}
#'   \item{`id`}{Sequential row identifier (1..n), aligned to input feature order.}
#' }
#'
#' @return
#' If `as_sf = TRUE`, an `sf` object with XYZ `POINT` geometry and columns
#' `X`, `Y`, `Z`, `id`.
#'
#' If `as_sf = FALSE`, a `data.frame` with columns `X`, `Y`, `Z`, `id`.
#'
#' @examples
#' \donttest{
#' library(sf)
#'
#' x <- st_sf(
#'   geometry = st_sfc(
#'     st_linestring(
#'       matrix(c(0,0,0, 1,1,1, 2,2,2), ncol = 3, byrow = TRUE),
#'       dim = "XYZ"
#'     ),
#'     st_linestring(
#'       matrix(c(10,10,5, 11,11,6, 12,12,7), ncol = 3, byrow = TRUE),
#'       dim = "XYZ"
#'     ),
#'     crs = 3857
#'   )
#' )
#'
#' first_pt <- get_node_3d(x, as_sf = TRUE,  position = "first")
#' last_df  <- get_node_3d(x, as_sf = FALSE, position = "last")
#' first_pt
#' last_df
#' }
#' @export

get_node_3d = function(x, as_sf = TRUE, position = "first"){

  # --- Input validation ---
  validate_lines_3d(x, "x")
  validate_single_logical(as_sf, "as_sf")
  validate_single_string(position, "position")
  if (!position %in% c("first", "last")) {
    .abort("position must be either 'first' or 'last'.") }

  # --- Main function implementation ---
  outputCRS <- sf::st_crs(x) # Get the CRS of the input
  x         <- as.data.frame(sf::st_coordinates(x)) # Convert from sf to data.frame

  # ## Extract nodes
  x <- if (position == "first") {as.data.frame(getFirstNode_cpp(x))
    } else {
      as.data.frame(getLastNode_cpp(x)) }

  names(x) <- c("X","Y","Z")
  x$id     <- 1:nrow(x) # Assign ID

  # ## Export Result
  if(as_sf == T){
    x         <- sfheaders::sf_point(obj = x, x = "X", y = "Y", z = "Z", keep = TRUE)
    sf::st_crs(x) <- outputCRS
    return(x) }

  if (isFALSE(as_sf)) {
    return(x)} }

##_____________________________________________________________________________
#' Connect Paired 3D Points with 3D Segments
#'
#' Connects the i-th point in `x` to the i-th point in `y` using XYZ
#' `LINESTRING` segments.
#'
#' @param x An `sf` object containing only XYZ `POINT` geometries.
#' @param y An `sf` object containing only XYZ `POINT` geometries.
#'
#' @details
#' `x` and `y` must have:
#' \itemize{
#'   \item identical CRS
#'   \item equal number of features
#' }
#' The output has one segment per row pair.
#'
#' @return An `sf` object of XYZ `LINESTRING` geometries.
#'
#' @examples
#' \donttest{
#' library(sf)
#'
#' x <- st_sf(geometry = st_sfc(
#'   st_point(c(0,0,0), dim = "XYZ"),
#'   st_point(c(1,1,1), dim = "XYZ"),
#'   crs = 3857
#' ))
#' y <- st_sf(geometry = st_sfc(
#'   st_point(c(1,0,2), dim = "XYZ"),
#'   st_point(c(2,2,3), dim = "XYZ"),
#'   crs = 3857
#' ))
#'
#' seg <- connect_pair_3d(x, y)
#' seg
#' }
#' @export

connect_pair_3d = function(x, y){
  # --- Input validation ---
  validate_points_3d(x, "x")
  validate_points_3d(y, "y")
  validate_same_crs(x, y, "x", "y")

  if (nrow(x) != nrow(y)) {
    .abort("x and y must have the same number of features.")}

  # --- Main function implementation ---
  OutputCRS <- sf::st_crs(x) # Define the output coordinate reference system

  # Connect each pair of points
  result <- connect3d_pair_cpp(
    as.data.frame(sf::st_coordinates(x)[, c("X", "Y", "Z"), drop = FALSE]),
    as.data.frame(sf::st_coordinates(y)[, c("X", "Y", "Z"), drop = FALSE]))

  # Convert data frame to sf LINESTRING
  result <- sfheaders::sf_linestring(
    result, x = "X", y = "Y", z = "Z", linestring_id = "id")
  sf::st_crs(result) <- OutputCRS # Assign the original CRS
  return(result)
}

##_____________________________________________________________________________
#' Connect All Pairs of 3D Points (Many-to-Many)
#'
#' Creates XYZ `LINESTRING` segments for all combinations of points in `x` and
#' `y`.
#'
#' @param x An `sf` object containing only XYZ `POINT` geometries.
#' @param y An `sf` object containing only XYZ `POINT` geometries.
#'
#' @details
#' If `nrow(x) = n` and `nrow(y) = m`, output has `n * m` segments.
#' CRS must match between inputs.
#'
#'
#' @return An `sf` object of XYZ `LINESTRING` geometries.
#'
#' @examples
#' \donttest{
#' library(sf)
#'
#' x <- st_sf(geometry = st_sfc(
#'   st_point(c(0,0,0), dim = "XYZ"),
#'   st_point(c(1,0,1), dim = "XYZ"),
#'   crs = 3857
#' ))
#' y <- st_sf(geometry = st_sfc(
#'   st_point(c(0,1,2), dim = "XYZ"),
#'   st_point(c(1,1,3), dim = "XYZ"),
#'   crs = 3857
#' ))
#'
#' seg_all <- connect_m2m_3d(x, y)
#' nrow(seg_all) # 4
#' }
#' @export

connect_m2m_3d <- function(x, y){
  # --- Input validation ---
  validate_points_3d(x, "x")
  validate_points_3d(y, "y")
  validate_same_crs(x, y, "x", "y")

  # --- Main function implementation ---
  OutputCRS <- sf::st_crs(x) # Define the output coordinate reference system

  # Generate all pairwise connections
  result <- connect3d_ManyToMany_cpp(
    as.data.frame(sf::st_coordinates(x)[, c("X", "Y", "Z"), drop = FALSE]),
    as.data.frame(sf::st_coordinates(y)[, c("X", "Y", "Z"), drop = FALSE]) )

  # Assign identifiers for each segment
  result$L1 <- rep(1:(nrow(result)/2), each = 2)

  # Convert data frame to sf LINESTRING
  result <- sfheaders::sf_linestring(
    result, x = "X", y = "Y", z = "Z",
    linestring_id = "L1", keep = TRUE )

  # Set the coordinate reference system
  sf::st_crs(result) <- OutputCRS
  return(result)
  }


##_____________________________________________________________________________
#' Snap 3D Points to 3D Linestrings
#'
#' Snaps XYZ points to reference XYZ linestrings using one of three rules:
#' nearest node, nearest vertex, or orthogonal projection.
#'
#' @param x An `sf` object containing only XYZ `POINT` geometries.
#' @param y An `sf` object containing only XYZ `LINESTRING` geometries.
#' @param tolerance Non-negative numeric scalar. Only points within this
#'   distance are snapped.
#' @param rule Character string: `"node"`, `"vertex"`, or `"project"`.
#'
#' @details
#' Snapping modes:
#' \itemize{
#'   \item `"node"`: snap to start/end nodes of `y`
#'   \item `"vertex"`: snap to all vertices of `y`
#'   \item `"project"`: snap to projected location on line segments of `y`
#' }
#'
#' Points outside `tolerance` remain unchanged.
#' CRS must match between inputs.
#'
#' @return An `sf` object of XYZ `POINT` geometries with updated coordinates.
#'
#' @examples
#' \donttest{
#' library(sf)
#'
#' y <- st_sf(
#'   geometry = st_sfc(
#'     st_linestring(matrix(c(0,0,0, 2,0,0, 4,0,1), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'     crs = 3857
#'   )
#' )
#' x <- st_sf(
#'   geometry = st_sfc(
#'     st_point(c(2,0.3,0), dim = "XYZ"),
#'     st_point(c(3,2,2), dim = "XYZ"),
#'     crs = 3857
#'   )
#' )
#'
#' snap1 <- snap_p2l_3d(x, y, tolerance = 1, rule = "node")
#' snap2 <- snap_p2l_3d(x, y, tolerance = 1, rule = "vertex")
#' snap3 <- snap_p2l_3d(x, y, tolerance = 1, rule = "project")
#' }
#' @export

snap_p2l_3d = function(x, y, tolerance, rule = "node"){
  # --- Input validation ---
  validate_points_3d(x, "x")
  validate_lines_3d(y, "y")
  validate_same_crs(x, y, "x", "y")
  validate_nonneg_numeric1(tolerance, "tolerance")
  validate_single_string(rule, "rule")
  if (!rule %in% c("node", "vertex", "project")) {
    .abort("rule must be one of 'node', 'vertex', or 'project'.") }

  # --- Main function implementation ---
  # Define the output coordinate
  OutputCRS <- sf::st_crs(x)

  ## # Snapping
  if(rule == "node"){
    # Snap the point to line if it is within tolerance distance
    result <- snap3d_p2p_cpp(
      as.data.frame(sf::st_coordinates(x)[, c("X", "Y", "Z"), drop = FALSE]),
      as.data.frame(unique(rbind(get_node_3d(y, as_sf = FALSE, position = "first"),
                                 get_node_3d(y, as_sf = FALSE, position = "last")))),
                             tolerance) }

  if(rule == "vertex"){
    # Snap the point to line if it is within tolerance distance
    result <- snap3d_p2p_cpp(
      as.data.frame(sf::st_coordinates(x)[, c("X", "Y", "Z"), drop = FALSE]),
      unique(as.data.frame(sf::st_coordinates(y)[, c("X", "Y", "Z"), drop = FALSE])),
      tolerance) }

  if(rule == "project"){

    # Segmentise line
    y        <- segmentise_cpp(as.data.frame(sf::st_coordinates(y)))
    from_idx <- seq(1, length(y$L1), 2)
    to_idx   <- seq(2, length(y$L1), 2)
    y        <- data.frame(from_x = y$X[from_idx], from_y = y$Y[from_idx],
                           from_z = y$Z[from_idx],
                           to_x   = y$X[to_idx],   to_y   = y$Y[to_idx],
                           to_z   = y$Z[to_idx],
                           L1     = y$L1,          L2     = y$L2)

    # Snap the point to line if it is within tolerance distance
    result   <- snap3d_p2l_cpp(
      as.data.frame(sf::st_coordinates(x)[, c("X", "Y", "Z"), drop = FALSE]),
      unique(y),
      tolerance) }

  ## # Export Result
  result             <- sfheaders::sf_point(result, x = "X", y = "Y", z = "Z")
  sf::st_crs(result) <- OutputCRS
  sf::st_geometry(x) <- sf::st_geometry(result)
  return(x) }


##_____________________________________________________________________________
#' Snap 3D Linestring Vertices to a Reference 3D Linestring
#'
#' Snaps vertices of XYZ linestrings in `x` to reference XYZ linestrings `y`,
#' using node-, vertex-, or projection-based snapping.
#'
#' @param x An `sf` object containing only XYZ `LINESTRING` geometries.
#' @param y An `sf` object containing only XYZ `LINESTRING` geometries.
#' @param tolerance Non-negative numeric scalar.
#' @param rule Character string: `"node"`, `"vertex"`, or `"project"`.
#'
#' @details
#' Snapping is performed per vertex of `x`.
#' Vertices farther than `tolerance` from eligible snap targets are unchanged.
#'
#' CRS must match between inputs. Feature attributes from `x` are preserved.
#'
#' @return An `sf` object of XYZ `LINESTRING` geometries with snapped vertices.
#'
#' @examples
#' \donttest{
#' library(sf)
#'
#' y <- st_sf(
#'   geometry = st_sfc(
#'     st_linestring(matrix(c(0,0,0, 2,0,0, 4,0,0), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'     crs = 3857
#'   )
#' )
#' x <- st_sf(
#'   geometry = st_sfc(
#'     st_linestring(matrix(c(0,0,1, 2,0.2,1, 4,0,1), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'     crs = 3857
#'   )
#' )
#'
#' out <- snap_l2l_3d(x, y, tolerance = 1.5, rule = "project")
#' out
#' }
#' @export

snap_l2l_3d = function(x, y, tolerance, rule = "node"){
  # --- Input validation ---
  validate_lines_3d(x, "x")
  validate_lines_3d(y, "y")
  validate_same_crs(x, y, "x", "y")
  validate_nonneg_numeric1(tolerance, "tolerance")
  validate_single_string(rule, "rule")
  if (!rule %in% c("node", "vertex", "project")) {
    .abort("rule must be one of 'node', 'vertex', or 'project'.") }

  # --- Main function implementation ---
  # Define the output coordinate
  OutputCRS <- sf::st_crs(x)
  L1 = as.data.frame(sf::st_coordinates(x))$L1

  ## # Snapping
  if(rule == "node"){
    # Snap the point to line if it is within tolerance distance
    result <- snap3d_p2p_cpp(
      as.data.frame(sf::st_coordinates(x)[, c("X", "Y", "Z"), drop = FALSE]),
      as.data.frame(unique(rbind(get_node_3d(y, as_sf = FALSE, position = "first"),
                                 get_node_3d(y, as_sf = FALSE, position = "last")))),
      tolerance) }

  if(rule == "vertex"){
    # Snap the point to line if it is within tolerance distance
    result <- snap3d_p2p_cpp(
      as.data.frame(sf::st_coordinates(x)[, c("X", "Y", "Z"), drop = FALSE]),
      unique(as.data.frame(sf::st_coordinates(y)[, c("X", "Y", "Z"), drop = FALSE])),
      tolerance) }

  if(rule == "project"){

    # Segmentise line
    y        <- segmentise_cpp(as.data.frame(sf::st_coordinates(y)))
    from_idx <- seq(1, length(y$L1), 2)
    to_idx   <- seq(2, length(y$L1), 2)
    y        <- data.frame(from_x = y$X[from_idx], from_y = y$Y[from_idx],
                           from_z = y$Z[from_idx],
                           to_x = y$X[to_idx], to_y = y$Y[to_idx],
                           to_z = y$Z[to_idx],
                           L1 = y$L1[from_idx], L2 = y$L2[from_idx])

    # Snap the point to line if it is within tolerance distance
    result   <- snap3d_p2l_cpp(
      as.data.frame(
        sf::st_coordinates(x)[, c("X", "Y", "Z"), drop = FALSE]),
      unique(y),
      tolerance) }

  ## # Export Result
  result$L1 <- L1
  result <- sfheaders::sf_linestring(
    result, x = "X", y = "Y", z = "Z", linestring_id = "L1")
  sf::st_crs(result) <- OutputCRS
  sf::st_geometry(x) <- sf::st_geometry(result)
  return(x)
  }
