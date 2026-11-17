
##_____________________________________________________________________________
#' Set Directionality of 3D Linestrings
#'
#' Modifies the direction of each 3D linestring according to a user-supplied
#' direction vector.
#'
#' @param l An `sf` object with XYZ `LINESTRING` geometry.
#' @param direction Numeric/integer vector of length `nrow(l)` with values in
#'   `c(-1, 0, 1)` (`NA` allowed).
#'
#' @details
#' Direction behavior:
#' \itemize{
#'   \item `-1`: reverse geometry.
#'   \item `0`: keep original and add a reversed duplicate.
#'   \item `1`: keep original geometry.
#' }
#' The output includes:
#' \itemize{
#'   \item `reversed`: 1 if geometry is reversed, else 0.
#'   \item `pathseq`: sequence flag for original/duplicated paths.
#' }
#'
#' @return An `sf` object with XYZ `LINESTRING` geometry.
#'
#' @examples
#' \donttest{
#' library(sf)
#' l <- st_sf(
#'   geometry = st_sfc(
#'     st_linestring(matrix(c(0,0,0, 1,1,1), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'     st_linestring(matrix(c(1,1,1, 2,2,2), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'     crs = 3857
#'   )
#' )
#' set_line_direction_3d(l, direction = c(-1, 0))
#' }
#' @export
set_line_direction_3d <- function(l, direction) {

  # --- Input validation ---
  validate_lines_3d(l, "l")

  if (!is.numeric(direction) || length(direction) != nrow(l)) {
    .abort("direction must be numeric/integer and have length nrow(l).")}

  if (!all(stats::na.omit(direction) %in% c(-1, 0, 1))) {
    .abort("direction values must be in {-1, 0, 1} (or NA).")}

  # --- Main function implementation ---
  # ## Reverse line if direction == 1 is presented
  l$reversed <- 0L
  rev_idx    <- which(direction == -1)

  if(length(rev_idx) > 0L ) {
    l[rev_idx, ]        <- sf::st_reverse(l[rev_idx, ])
    l$reversed[rev_idx] <- 1L }

  # ## Duplicate line if direction == 0 is presented
  dup_idx <- which(direction == 0)
  if (length(dup_idx) > 0L) {
    # Reverse duplicated copy
    dup         <- sf::st_reverse(l[dup_idx, , drop = FALSE])

    # Assign sequence flags:
    # original = 1, duplicated reverse = 2
    l$pathseq   <- 1L
    dup$pathseq <- 2L

    # Mark duplicated copy as reversed
    dup$reversed <- 1L

    # Stable ordering key
    l$.idtmp    <- seq_len(nrow(l))
    dup$.idtmp  <- l$.idtmp[dup_idx]

    l           <- rbind(l, dup)
    l           <- l[order(l$.idtmp, l$pathseq), , drop = FALSE]
    l$.idtmp    <- NULL
  } else {
    # ## No Duplication
    l$pathseq   <- 1L }

  return(l)
}

##_____________________________________________________________________________
#' Mitigate Overshoot and Undershoot in a 3D Linestring Network
#'
#' Repairs misallignment in 3D lines using snapping or connector creation.
#'
#' @param x An `sf` object with XYZ `LINESTRING` geometry.
#' @param tolerance Non-negative numeric tolerance distance.
#' @param behaviour Either `1` (snap end nodes to start nodes) or `2`
#' (create new connecting lines by k-NN).
#' @param k Positive integer; used only when `behaviour = 2`.
#'
#' @details
#' \itemize{
#'   \item `behaviour = 1`: snap end nodes to nearest start nodes within
#'   `tolerance`.
#'   \item `behaviour = 2`: add new connector lines between k-nearest nodes
#'   within `tolerance` if not already connected.
#' }
#'
#' @return An `sf` object with XYZ `LINESTRING` geometry. For behaviour 2,
#'   added links are flagged by `snapped = 1`.
#'
#' @examples
#' \donttest{
#' library(sf)
#' l <- st_sf(
#'   geometry = st_sfc(
#'     st_linestring(matrix(c(0,0,0, 3,3,0), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'     st_linestring(matrix(c(3,3,1, 6,6,1), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'     crs = 3857
#'   )
#' )
#' fix_line_3d(l, tolerance = 1, behaviour = 1)
#' }
#' @export
fix_line_3d <- function(x, tolerance, behaviour = 1, k = 1) {

  # --- Input validation ---
  validate_lines_3d(x, "x")
  validate_nonneg_numeric1(tolerance, "tolerance")

  if (!is.numeric(behaviour) || length(behaviour) != 1L ||
      !behaviour %in% c(1, 2)) {
    .abort("behaviour must be either 1 or 2.") }

  if (!is.numeric(k) || length(k) != 1L ||
      is.na(k) || k <= 0 || k != as.integer(k)) {
    .abort("k must be a positive integer.") }
  k <- as.integer(k)

  # --- Main function implementation ---

  # ## Behaviour 1: snap end nodes to nearest start nodes
  if (behaviour == 1) {
    # Get vertice list
    v         <- as.data.frame(sf::st_coordinates(x))

    # Identify the first and last nodes
    start_idx <- match(unique(v$L1), v$L1)
    end_idx   <- which(!duplicated(v$L1, fromLast = TRUE))

    # Snap nodes
    snapped <- snap3d_p2p_cpp(
      v[end_idx, c("X", "Y", "Z"), drop = FALSE],
      v[start_idx, c("X", "Y", "Z"), drop = FALSE],
      tolerance )

    n_snap  <- sum(snapped$dist > 0 & snapped$dist <= tolerance, na.rm = TRUE)
    message(sprintf("Number of end nodes snapped: %d", n_snap))

    # Modify the geometry of end nodes
    v[end_idx, c("X", "Y", "Z")] <- snapped[, c("X", "Y", "Z"), drop = FALSE]

    # Export Result
    geom <- sfheaders::sf_linestring(v, x = "X", y = "Y", z = "Z", linestring_id = "L1")
    sf::st_crs(geom)   <- sf::st_crs(x)
    sf::st_geometry(x) <- sf::st_geometry(geom)
    return(x) }

  # ## Behaviour 2: connect k-nearest endpoint nodes within tolerance
  if (behaviour == 2){

    # ## Create network
    net <- sf_to_net_3d(x)

    # ## Find KNN and retained neighbours within tolerance distance
    snappedL <- knn_3d(net$nodes, k = k)
    snappedL <- snappedL[snappedL$dist <= tolerance, , drop = FALSE]

    # ## END if no node is found
    if (nrow(snappedL) == 0L) {
      if (!"snapped" %in% names(x)) x$snapped <- 0L
      message("Number of connections created: 0")
      return(x) }

    # ## Get the nodes sets
    id1_node <- net$nodes$nID[snappedL$id1]
    id2_node <- net$nodes$nID[snappedL$id2]

    # ## Identify connections
    key      <- function(a, b) paste(pmin(a, b), pmax(a, b), sep = "||")
    existing <- key(net$edges$FROM, # Existing Connection
                    net$edges$TO)
    keep     <- !(key(id1_node, id2_node) %in% existing) # To be connected
    snappedL <- snappedL[keep, ,
                         drop = FALSE] # Retain nodes requring connection

    # ## END if no connection is needed
    if (nrow(snappedL) == 0L) {
      if (!"snapped" %in% names(x)) x$snapped <- 0L
      message("Number of connections created: 0")
      return(x)
    }

    # ## Create Connection
    # Connect nodes
    snappedL <- connect_pair_3d(net$nodes[snappedL$id1, , drop = FALSE],
                                net$nodes[snappedL$id2, , drop = FALSE])

    # ## Join connection to x
    if (!"snapped" %in% names(x)) x$snapped <- 0L
    extra                  <- x[(nrow(x)+1):(nrow(x)+nrow(snappedL)), ,
                                drop = FALSE]
    sf::st_geometry(extra) <- sf::st_geometry(snappedL)
    extra$snapped          <- 1L
    x = rbind(x, extra)
    message(sprintf("Number of connections created: %d", nrow(extra)))
    return(x)
  }
  }
##_____________________________________________________________________________
#' Blend 3D Points into 3D Linestrings
#'
#' Projects points to nearest line segments and inserts projected points as new
#' vertices.
#'
#' @param x An `sf` object with XYZ `POINT` geometry.
#' @param y An `sf` object with XYZ `LINESTRING` geometry.
#' @param split Logical; if `TRUE`, split lines at inserted/blended locations.
#' @param restriction `NULL` or a field name in `y` containing 0/1 flags
#'   (`1` = restricted / do not modify).
#'
#' @details
#' The function:
#' \enumerate{
#'   \item finds nearest eligible lines for points,
#'   \item segmentises those lines,
#'   \item projects points to nearest segments,
#'   \item inserts projected points as vertices,
#'   \item optionally splits lines at selected locations.
#' }
#'
#' @return An `sf` object with updated XYZ `LINESTRING` geometry.
#'
#' @examples
#' \donttest{
#' library(sf)
#' y <- st_sf(
#'   geometry = st_sfc(
#'     st_linestring(matrix(c(0,0,0, 5,0,0), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'     st_linestring(matrix(c(5,0,0, 10,0,1), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'     crs = 3857
#'   )
#' )
#' y$restriction <- c(0, 1)
#' x <- st_sf(
#'   geometry = st_sfc(
#'     st_point(c(2,1,0), dim = "XYZ"),
#'     st_point(c(6,1,1), dim = "XYZ"),
#'     crs = 3857
#'   )
#' )
#' blend_point_3d(x, y, split = FALSE, restriction = "restriction")
#' }
#' @export

blend_point_3d <- function(x, y, split = FALSE, restriction = NULL) {

  # --- Input validation ---
  validate_points_3d(x, "x")
  validate_lines_3d(y, "y")
  validate_same_crs(x, y, "x", "y")
  validate_single_logical(split, "split")

  if (!is.null(restriction)) {
    if (!is.character(restriction) || length(restriction) != 1L ||
        !restriction %in% names(y)) {
      .abort("restriction must be a valid field name in y.") }
    rv <- y[[restriction]]
    if (!all(stats::na.omit(unique(rv)) %in% c(0, 1))) {
      .abort("restriction values must be 0 or 1.")}
  }

  # --- Main function implementation ---
  # Lines eligible for blending
  allowed <- if (is.null(restriction)) {
    seq_len(nrow(y))
  } else {which(y[[restriction]] == 0)}
  if (length(allowed) == 0L) return(y)

  # Keep only lines nearest to x among eligible lines
  # notes: allowed = index of eligible lines in the original linestrings
  allowed <- unique(allowed[nearest_3d(x, y[allowed, , drop = FALSE])])

  # Segmentise selected lines
  seg_line     <- y[allowed, 0, drop = FALSE]
  seg_line$.ID <- allowed
  seg_line     <- segmentise_line_3d(seg_line, keep = TRUE)

  # Find nearest segment for each x
  nearest_seg_idx <- nearest_3d(x, seg_line)

  # Project x onto nearest segments
  nearest_pt       <- closest_point_3d(x,
                                       seg_line[nearest_seg_idx, , drop = FALSE],
                                       output = "df")
  nearest_pt$segID <- nearest_seg_idx
  nearest_pt       <- unique(nearest_pt[order(nearest_pt$segID), , drop = FALSE])

  # Blend projected points into segments
  use_seg <- unique(nearest_pt$segID) # Index of segments to be blended
  first_n <- get_node_3d(seg_line[use_seg, , drop = FALSE], as_sf = FALSE,
                         position = "first")[, 1:3, drop = FALSE]
  last_n  <- get_node_3d(seg_line[use_seg, , drop = FALSE], as_sf = FALSE,
                         position = "last")[, 1:3, drop = FALSE]
  blended <- blendPT3d_cpp(nearest_pt, first_n, last_n, use_seg)
  blended <- blended[order(blended$sid, blended$dist), , drop = FALSE]
  blended <- sfheaders::sf_linestring(blended,
                                      x = "X", y = "Y", z = "Z",
                                      linestring_id = "sid")

  # Replace blended segment geometries
  sf::st_crs(blended)                    <- sf::st_crs(x)
  sf::st_geometry(seg_line)[blended$sid] <- sf::st_geometry(blended)

  # Convert to df for vertex dedup / reassembly
  seg_df       <- sfheaders::sf_to_df(seg_line, fill = TRUE)
  seg_df$order <- seq_len(nrow(seg_df))

  # Identify the start and end nodes and vertices
  ends         <- which(!duplicated(seg_df$.ID, fromLast = TRUE))
  starts       <- match(unique(seg_df$.ID), seg_df$.ID)

  seg_df$nodePos         <- 0L
  seg_df$nodePos[starts] <- 1L
  seg_df$nodePos[ends]   <- 1L

  # Deduplicate vertices per line
  seg_df <- rbind(
    seg_df[seg_df$nodePos == 1L, , drop = FALSE],
    dplyr::distinct(
      seg_df[seg_df$nodePos == 0L, , drop = FALSE],
      .data$x, .data$y, .data$z, .data$.ID,
      .keep_all = TRUE) )

  seg_df <- seg_df[order(seg_df$order), , drop = FALSE]

  # Optional split at vertices closest to x
  if (isTRUE(split)) {
    # Locate the split point
    split_idx <- nearest3d_p2p_cpp(
      sf::st_coordinates(x)[, c("X", "Y", "Z"), drop = FALSE],
      data.frame(X = seg_df$x, Y = seg_df$y, Z = seg_df$z))

    split_idx <- unique(split_idx)
    seg_df$.splitPT            <- 0
    seg_df$.splitPT[split_idx] <- 1

    # Split line based on original line geometry
    split_l <- splitLineV3d_cpp(x     = seg_df$x,
                                y     = seg_df$y,
                                z     = seg_df$z,
                                L1    = seg_df$.ID,
                                split = seg_df$.splitPT)
    # Convert from df to sf line
    split_l <- sfheaders::sf_linestring(split_l,
                                        x = "X", y = "Y", z = "Z",
                                        linestring_id = "NewL1", keep = T)
    sf::st_crs(split_l)  <- sf::st_crs(y)

    # Update the geometry of y
    rm_idx <- unique(split_l$L1) # List of lines to be removed and updated
    y$.final_order <- seq_len(nrow(y)) # Preserve original order of line
    split_l <- sf::st_set_geometry(y[split_l$L1, , drop = FALSE],
                                   sf::st_geometry(split_l))
    y <- rbind(y[-rm_idx, , drop = FALSE], split_l)
    y <- y[order(y$.final_order), , drop = FALSE]
    y$.final_order <- NULL
    return(y) }

  # ## Export without split
  seg_df <- sfheaders::sf_linestring(seg_df,
                                     x = "x", y = "y", z = "z",
                                     linestring_id = ".ID")
  # Assign CRS
  sf::st_crs(seg_df)             <- sf::st_crs(x)
  sf::st_geometry(y)[seg_df$.ID] <- sf::st_geometry(seg_df) # Modify geometries
  return(y)
}



##_____________________________________________________________________________
#' Split 3D Linestrings at Nearest Vertices to 3D Points
#'
#' Splits lines at vertices nearest to supplied points.
#'
#' @param x An `sf` object with XYZ `POINT` geometry.
#' @param y An `sf` object with XYZ `LINESTRING` geometry.
#' @param restriction `NULL` or field name in `y` with 0/1 values
#'   (`1` = do not split).
#'
#' @details
#' For each point in `x`, the nearest vertex in eligible lines of `y` is found.
#' Lines are split at unique selected vertices.
#'
#' @return An `sf` object with XYZ `LINESTRING` geometry.
#'
#' @examples
#' \donttest{
#' library(sf)
#' y <- st_sf(
#'   geometry = st_sfc(
#'     st_linestring(matrix(c(0,0,0, 2,1,1, 4,0,2), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'     crs = 3857
#'   )
#' )
#' x <- st_sf(
#'   geometry = st_sfc(
#'     st_point(c(2,1,1.2), dim = "XYZ"),
#'     crs = 3857
#'   )
#' )
#' split_nearest_vertex_3d(x, y)
#' }
#' @export
split_nearest_vertex_3d <- function(x, y, restriction = NULL) {
  # --- Input validation ---
  validate_points_3d(x, "x")
  validate_lines_3d(y, "y")
  validate_same_crs(x, y, "x", "y")

  if (!is.null(restriction)) {
    if (!is.character(restriction) || length(restriction) != 1L ||
        !restriction %in% names(y)) {
      .abort("restriction must be a valid field name in y.") }
    rv <- y[[restriction]]
    if (!all(stats::na.omit(unique(rv)) %in% c(0, 1)))
      .abort("restriction values must be 0 or 1.") }

  # --- Main function implementation ---
  y$.ID = 1:nrow(y) # Assign index for each linestring

  # Lines eligible for blending
  allowed <- if (is.null(restriction)) {
    seq_len(nrow(y))
  } else {which(y[[restriction]] == 0)}
  if (length(allowed) == 0L) return(y)

  # Extract the nearest unrestricted lines for each x
  near_idx  <- unique(allowed[nearest_3d(x, y[allowed, , drop = FALSE])])
  split_l   <- sfheaders::sf_to_df(y[near_idx, ".ID", drop = FALSE],
                                   fill = TRUE)
  # Locate the split point on linestring
  split_idx                <- nearest3d_p2p_cpp(sf::st_coordinates(x),
                                                data.frame(X = split_l$x,
                                                           Y = split_l$y,
                                                           Z = split_l$z))
  split_l$split            <- 0L
  split_l$split[split_idx] <- 1L

  # Split Linestrings
  split_l <- splitLineV3d_cpp(x = split_l$x, y = split_l$y, z = split_l$z,
                              L1 = split_l$.ID, split = split_l$split)

  split_l <- sfheaders::sf_linestring(obj = split_l,
                                      x = "X", y = "Y", z = "Z",
                                      linestring_id = "NewL1", keep = TRUE)
  sf::st_crs(split_l) <- sf::st_crs(y)

  # Update the geometry of y
  rm_idx  <- unique(split_l$L1) # List of lines to be removed and updated
  split_l <- sf::st_set_geometry(y[split_l$L1, , drop = FALSE],
                                 sf::st_geometry(split_l))
  y       <- rbind(y[-rm_idx, , drop = FALSE], split_l)
  y       <- y[order(y$.ID), , drop = FALSE]
  y$.ID   <- NULL
  return(y)
}


##_____________________________________________________________________________
#' Calculate Travel Cost Attributes for 3D Linestrings
#'
#' Computes travel time, energy, 3D length, and slope-specific summaries.
#'
#' @param l An `sf` object with XYZ `LINESTRING` geometry.
#' @param CF Cost function: `"Tobler"` or `"Campbell"`.
#' @param p_slope Numeric slope threshold (percent) for slope-specific summaries.
#' @param a,b,c,d,e Numeric parameters for Campbell model.
#'
#' @details
#' Each linestring is segmentised. Segment-level costs are computed with the
#' selected model and aggregated back to line level. This function includes the
#' following two time-based costs functions:
#' \itemize{
#'   \item \code{"Tobler"}: Uses Tobler's Hiking Function for travel time.
#'   \item \code{"Campbell"}: Uses the Campbell et al. (2022) model for travel time,
#'   parameterised by \code{a}, \code{b}, \code{c}, \code{d}, and \code{e}.
#' }
#' Energy expenditure is computed using the LCDA function from Looney et al. (2019).
#' The 'p_slope' argument is used to identify segments with an absolute percent
#' slope at or above the specified threshold, and their travel time, energy
#' expenditure, and 3D length are summed to produce `slope.time`, `slope.energy`,
#' and `slope.len3d`, respectively.
#'
#' @return Input `sf` with additional columns:
#' `time`, `energy`, `len3d`, `slope.time`, `slope.energy`, `slope.len3d`.
#'
#' @examples
#' \donttest{
#' library(sf)
#' l <- st_sf(
#'   geometry = st_sfc(
#'     st_linestring(matrix(c(0,0,0, 1,0,0, 1,1,0), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'     crs = 3857
#'   )
#' )
#' calculate_cost_line_3d(l, CF = "Tobler")
#' }
#' @export
calculate_cost_line_3d <- function(l, CF = "Campbell", p_slope = 8,
                                   a = -1.4579, b = 22.0787, c = 76.3271,
                                   d = 0.0525, e = -3.2002e-4){

  # --- Input validation ---
  validate_lines_3d(l, "l")
  CF <- match.arg(CF, c("Tobler", "Campbell"))

  if (!is.numeric(p_slope) || length(p_slope) != 1L || is.na(p_slope)) {
    .abort("p_slope must be a numeric scalar.")}
  pars <- c(a, b, c, d, e)
  if (!is.numeric(pars) || anyNA(pars)) .abort("a, b, c, d, e must be numeric scalars.")

  # --- Main function implementation ---
  ## Segmentise linestring
  seg      <- segmentise_cpp(sf::st_coordinates(l)) # Segmentise line
  from_idx <- seq(1, length(seg$L1), 2) # Index of the start node
  to_idx   <- seq(2, length(seg$L1), 2) # Index of the end node

  # Prepare input for cost calculation
  seg <- data.frame(from_x = seg$X[from_idx],
                    from_y = seg$Y[from_idx],
                    from_z = seg$Z[from_idx],
                    to_x   = seg$X[to_idx],
                    to_y   = seg$Y[to_idx],
                    to_z   = seg$Z[to_idx],
                    L1     = seg$L1[from_idx],
                    L2.    = seg$L2[from_idx])

  # Calculate costs
  cost <- if (CF == "Tobler") {
    calCost_net3d_THF_cpp(seg, seq_len(nrow(l)), p_slope)
  } else {
    calCost_net3d_CHF_cpp(seg, seq_len(nrow(l)), p_slope, a, b, c, d, e)
  }

  # Export
  return(cbind(l, cost[, -1, drop = FALSE]))
  }

##_____________________________________________________________________________
#' Identify and Filter Clusters in a 3D Linestring Network
#'
#' Finds connected components in a linestring network and optionally filters
#' selected cluster IDs.
#'
#' @param l An `sf` object with XYZ `LINESTRING` geometry.
#' @param filter `NULL` or positive integer vector of cluster IDs to keep.
#'
#' @details
#' Converts lines to a graph representation and computes connected components.
#' Adds cluster membership as column `cluster`.
#'
#' @return An `sf` object with column `cluster`.
#'
#' @examples
#' \donttest{
#' library(sf)
#' l <- st_sf(geometry = st_sfc(
#'   st_linestring(matrix(c(0,0,0, 1,1,1), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'   st_linestring(matrix(c(1,1,1, 2,0,0), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'   st_linestring(matrix(c(10,10,0, 11,11,1), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'   crs = 3857
#' ))
#' net_cluster_3d(l)
#' }
#' @export

net_cluster_3d <- function(l, filter = NULL) {
  # --- Input validation ---
  validate_lines_3d(l, "l")

  if (!is.null(filter)) {
    if (!is.numeric(filter) || anyNA(filter) ||
        any(filter <= 0) || any(filter != as.integer(filter))) {
      .abort("filter must be a vector of positive integers.") }
    filter <- as.integer(unique(filter)) }

  if ("cluster" %in% names(l)) l$cluster <- NULL

  # --- Main function implementation ---
  # Create network graph
  net        <- sf_to_net_3d(l)
  from_nodes <- net$edges$FROM
  net        <- igraph::graph_from_data_frame(
    d        = sf::st_drop_geometry(net$edges)[, c("FROM", "TO"), drop = FALSE],
    directed = FALSE,
    vertices = sf::st_drop_geometry(net$nodes)[, "nID", drop = FALSE])

  # Extract Components
  comp      <- igraph::components(net)
  l$cluster <- as.integer(comp$membership[from_nodes])

  # Export without filtering
  message(sprintf("Number of clusters: %d", comp$no))
  if (is.null(filter)) return(l)

  # Export with filtering
  message(sprintf("Clusters retained: %s", paste(filter, collapse = ", ")))
  l <- l[l$cluster %in% filter, , drop = FALSE]
  return(l)
  }


##_____________________________________________________________________________
#' Convert 3D Linestrings to a Network Object
#'
#' Converts lines to a `network_3d` object with node and edge tables.
#'
#' @param l An `sf` object with XYZ `LINESTRING` geometry.
#' @param direction `NULL`, a column name in `l`, or a direction vector
#' (`-1/0/1` values).
#'
#' @details
#' Creates:
#' \itemize{
#'   \item `edges`: lines with `FROM`, `TO`, `eID`.
#'   \item `nodes`: unique XYZ points with `nID`.
#' }
#'
#' @return A `network_3d` object:
#' `structure(list(nodes = ..., edges = ...), class = "network_3d")`.
#'
#' @examples
#' \donttest{
#' library(sf)
#' l <- st_sf(geometry = st_sfc(
#'   st_linestring(matrix(c(0,0,0, 1,1,1), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'   st_linestring(matrix(c(1,1,1, 2,2,2), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'   crs = 3857
#' ))
#' net <- sf_to_net_3d(l)
#' net$nodes
#' net$edges
#' }
#' @export

sf_to_net_3d = function(l, direction = NULL){
  # --- Input validation ---
  validate_lines_3d(l, "l")

  if (!is.null(direction)) {
    dir_vec <- if (is.character(direction) && length(direction) == 1L) {
      if (!direction %in% names(l)) .abort("direction field not found in l.")
      l[[direction]]
      } else {direction}
    l <- set_line_direction_3d(l, dir_vec) }

  # --- Main function implementation ---
  # Extract nodes from each linestring
  first_n <- get_node_3d(l, as_sf = FALSE, position = "first")
  last_n  <- get_node_3d(l, as_sf = FALSE, position = "last")

  # Get the unique node list
  nodes     <- unique(data.frame(X = c(first_n$X, last_n$X),
                                    Y = c(first_n$Y, last_n$Y),
                                    Z = c(first_n$Z, last_n$Z)))
  nodes$nID <- paste0("n", seq_len(nrow(nodes)))

  # Create function to locate nodes for each edges
  key     <- function(df) paste(df$X, df$Y, df$Z, sep = "||")
  map     <- stats::setNames(nodes$nID, key(nodes))

  # Get the first and last nodes
  first_n <- map[key(first_n)]
  last_n  <- map[key(last_n)]

  # Get edges
  edges   <- cbind(FROM = first_n, TO = last_n,
                   eID = paste0("e", seq_len(nrow(l))), l)

  # Convert nodes from df to sf
  nodes   <- sfheaders::sf_point(nodes, x = "X", y = "Y", z = "Z",
                                 keep = TRUE)
  sf::st_crs(nodes) <- sf::st_crs(l)

  # ## network metadata
  # Direction flag
  directed_flag <- !is.null(direction)

  # Count of cluster
  n_cluster <- igraph::graph_from_data_frame(
    d = sf::st_drop_geometry(edges)[, c("FROM", "TO"), drop = FALSE],
    directed = FALSE,
    vertices = sf::st_drop_geometry(nodes)[, "nID", drop = FALSE])
  n_cluster <- as.integer(igraph::components(n_cluster)$no)

  # Z range
  z_range <- sf::st_z_range(edges)

  # Extent
  extent <- sf::st_bbox(nodes)

  # ## Create `network_3d` class
  result <- structure(
    list(edges = edges, nodes = nodes),
    class = "network_3d",
    network_3d_info = list(
      is_directed = directed_flag,
      n_cluster = n_cluster,
      z_range = z_range,
      extent = extent,
      cost_function = NA_character_,
      n_edges_force_pace = NA_integer_,
      n_edges_add_time = NA_integer_))

  return(result)
  }


##_____________________________________________________________________________
#' Print a `network_3d` object
#' @param x A network_3d object.
#' @param ... Unused.
#' @method print network_3d
#' @export
print.network_3d <- function(x, ...) {
  # validate_network_3d(x)
  cat("<network_3d>\n")
  cat("  Nodes:", nrow(x$nodes), "\n")
  cat("  Edges:", nrow(x$edges), "\n")
  crs_in <- sf::st_crs(x$nodes)$input
  if (is.null(crs_in) || length(crs_in) == 0L || is.na(crs_in)) crs_in <- "NA"
  cat("  CRS:  ", crs_in, "\n")

  info <- attr(x, "network_3d_info")
  if (!is.null(info) && is.list(info)) {
    cat("  Directed:", if (!is.null(info$is_directed)) info$is_directed else NA, "\n")
    cat("  Clusters:", if (!is.null(info$n_cluster)) info$n_cluster else NA, "\n")

    zr <- info$z_range; if (is.null(zr) || length(zr) != 2L) zr <- c(NA, NA)
    cat("  Z range: [", zr[1], ", ", zr[2], "]\n", sep = "")

    ex <- info$extent
      if (!is.null(ex)) {
        cat("  Extent: xmin=", unname(ex["xmin"]),
            ", ymin=", unname(ex["ymin"]),
            ", xmax=", unname(ex["xmax"]),
            ", ymax=", unname(ex["ymax"]), "\n", sep = "")}

    if (!is.null(info$cost_function) && !is.na(info$cost_function)) {
      cat("  Cost function:", info$cost_function, "\n") }

    if (!is.null(info$n_edges_force_pace) && !is.na(info$n_edges_force_pace)) {
      cat("  Edges with force.pace specified:", info$n_edges_force_pace, "\n") }

    if (!is.null(info$n_edges_add_time) && !is.na(info$n_edges_add_time)) {
      cat("  Edges with add.time specified:", info$n_edges_add_time, "\n") }
    }
  invisible(x) }

##_____________________________________________________________________________
#' Convert 3D Linestrings to a Directed `network_3d` with Travel-Cost Attributes
#'
#' Builds a directed 3D network object from XYZ linestrings and computes edge-level
#' travel metrics (time, energy, length, and slope-filtered summaries).
#'
#' @param l An `sf` object with XYZ `LINESTRING` geometry. Each row represents one
#'   edge candidate in the network.
#' @param direction `NULL`, a field name in `l`, or a numeric/integer vector
#'   (`-1`, `0`, `1`) with length `nrow(l)`.
#'   \itemize{
#'   \item `1`: keep digitised direction.
#'   \item `-1`: reverse direction.
#'   \item `0`: treat as bidirectional (duplicate with reversed geometry).
#'   \item `NULL`: use digitised direction as-is.
#'   }
#' @param CF Character scalar selecting the travel-time model:
#'   `"Tobler"` or `"Campbell"`.
#' @param force.pace `NULL` or a field name in `l` containing numeric pace values.
#'   For non-missing rows, time is recalculated as `len3d * force.pace`.
#' @param add.time `NULL` or a field name in `l` containing numeric additional
#'   time values (e.g., waiting, delays), added to computed travel time.
#' @param p_slope Numeric scalar; slope threshold (percent) used to aggregate
#'   slope-specific metrics.
#' @param a,b,c,d,e Numeric scalars used by the Campbell travel-time model.
#'
#' @details
#' The function performs the following steps:
#' \enumerate{
#'   \item Optionally applies direction rules (`direction`) to edges.
#'   \item Extracts first/last node of each edge and builds a unique node table.
#'   \item Assigns `FROM`, `TO` node IDs and `eID` edge IDs.
#'   \item Segmentises each edge and computes segment-level costs via selected
#'         model (`Tobler` or `Campbell`), then aggregates to edge-level metrics.
#'   \item Optionally overrides/adjusts edge time and energy using `force.pace`
#'         and/or `add.time`.
#' }
#'
#' The returned edge table includes (at minimum):
#' \describe{
#'   \item{`FROM`, `TO`}{Node IDs for directed traversal.}
#'   \item{`eID`}{Edge ID.}
#'   \item{`time`}{Total travel time per edge (seconds).}
#'   \item{`energy`}{Total energy expenditure per edge (kcal/kg).}
#'   \item{`len3d`}{3D edge length (CRS units).}
#'   \item{`slope.time`, `slope.energy`, `slope.len3d`}{Same metrics restricted
#'   to segments whose absolute slope is at least `p_slope`.}
#' }
#'
#' `force.pace` and `add.time` are optional post-processing modifiers:
#' \itemize{
#'   \item `force.pace`: for rows with non-missing pace, replaces modeled `time`
#'   with `len3d * pace`.
#'   \item `add.time`: adds extra time to `time`; `energy` is increased for the
#'   added duration using standing-energy adjustment.
#' }
#'
#' @return A `network_3d` object:
#' `structure(list(nodes = nodes, edges = edges), class = "network_3d")`,
#' where:
#' \describe{
#'   \item{`nodes`}{XYZ `POINT` `sf` with unique `nID`.}
#'   \item{`edges`}{XYZ `LINESTRING` `sf` with topology fields (`FROM`, `TO`,
#'   `eID`), cost fields, and original attributes.}
#' }
#'
#' @examples
#' \donttest{
#' library(sf)
#'
#' l <- st_sf(
#'   direction = c(1, 0),
#'   wait_s = c(0, 15),
#'   pace = c(NA, 1.2),
#'   geometry = st_sfc(
#'     st_linestring(matrix(c(0,0,0, 1,1,1, 2,1,2), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'     st_linestring(matrix(c(2,1,2, 3,2,2, 4,2,3), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'     crs = 3857
#'   )
#' )
#'
#' # Campbell model
#' net1 <- sf_to_net_full_3d(
#'   l,
#'   direction = "direction",
#'   CF = "Campbell",
#'   p_slope = 8
#' )
#'
#' # Tobler + optional pace and added time fields
#' net2 <- sf_to_net_full_3d(
#'   l,
#'   direction = "direction",
#'   CF = "Tobler",
#'   force.pace = "pace",
#'   add.time = "wait_s"
#' )
#'
#' class(net2)         # "network_3d"
#' names(net2$edges)   # includes FROM, TO, eID, time, energy, len3d, ...
#' head(net2$nodes)
#' }
#' @export

sf_to_net_full_3d <- function(
    l, direction = NULL, CF = "Campbell",
    force.pace = NULL, add.time = NULL, p_slope = 8,
    a = -1.4579, b = 22.0787, c = 76.3271, d = 0.0525, e = -3.2002e-4) {

  # --- Input validation ---
  validate_lines_3d(l, "l")

  if (!is.null(force.pace) &&
      (!is.character(force.pace) ||
       length(force.pace) != 1L ||
       !force.pace %in% names(l))) {
    .abort("force.pace must be NULL or a valid field name in l.") }

  if (!is.null(add.time) &&
      (!is.character(add.time) ||
       length(add.time) != 1L ||
       !add.time %in% names(l))) {
    .abort("add.time must be NULL or a valid field name in l.") }

  # --- Main function implementation ---
  # Convert l to network_3d object
  net       <- sf_to_net_3d(l, direction = direction)

  # Compute travel costs
  net$edges <- calculate_cost_line_3d(net$edges,
                                      CF = CF, p_slope = p_slope,
                                      a = a, b = b, c = c, d = d, e = e)
  # Modify costs by force.pace
  if (!is.null(force.pace)) {
    pace <- net$edges[[force.pace]]
    idx <- which(!is.na(pace))
    if (length(idx) > 0L) {
      net$edges$time[idx]   <- length_3d(net$edges[idx, , drop = FALSE]) * pace[idx]
      net$edges$energy[idx] <- net$edges$time[idx] * (1.44 * 2.39e-4) }}

  # Modify costs by added time
  if (!is.null(add.time)) {
    at <- net$edges[[add.time]]
    at[is.na(at)] <- 0
    net$edges$time <- net$edges$time + at
    net$edges$energy <- net$edges$energy + at * (1.44 * 2.39e-4) }

  # ## Update metadata
  info <- attr(net, "network_3d_info")
  if (is.null(info) || !is.list(info)) info <- list()

  info$is_directed <- !is.null(direction)
  info$cost_function <- CF

  info$n_edges_force_pace <- if (is.null(force.pace)) { 0L
  } else {as.integer(sum(!is.na(net$edges[[force.pace]])))}

  info$n_edges_add_time   <- if (is.null(add.time)) { 0L
  } else {as.integer(sum(!is.na(net$edges[[add.time]])))}

  attr(net, "network_3d_info") <- info

  return(net)
  }


##_____________________________________________________________________________
#' Subset a 3D Network by Node IDs
#'
#' Subsets nodes and edges of a `network_3d` by selected node IDs.
#'
#' @param net A `network_3d` object.
#' @param v Character vector of node IDs (`nID`).
#' @param exact Logical; if `TRUE`, only edges where both `FROM` and `TO`
#' nodes are in `v` are kept. If `FALSE` (default), edges are kept if either
#' `FROM` or `TO` is in `v`.
#' @param output Output format:
#' `"network_3d"`(default, as `network_3d` object),
#' `"df"` (as `data.frame`), or
#' `"graph"` (as `igraph` object).
#'
#' @details
#' If `exact = FALSE`, edges are kept when either nodes belongs to `v`.
#' If `exact = TRUE`, both nodes must be in `v`.
#'
#' @return Depends on `output`:
#' \itemize{
#'   \item `"network_3d"`: `network_3d` object with `nodes` and `edges` as `sf`.
#'   \item `"df"`: list with dropped geometry of `nodes` and `edges`.
#'   \item `"graph"`: directed `igraph` object.
#' }
#'
#' @examples
#' \donttest{
#' library(sf)
#' l <- st_sf(geometry = st_sfc(
#'   st_linestring(matrix(c(0,0,0, 1,1,1), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'   st_linestring(matrix(c(1,1,1, 2,2,2), ncol = 3, byrow = TRUE), dim = "XYZ"),
#'   crs = 3857
#' ))
#' net <- sf_to_net_3d(l)
#' subset_net_3d(net, v = net$nodes$nID[1:2], exact = FALSE, output = "network_3d")
#' }
#' @export

subset_net_3d <- function(net, v, exact = FALSE, output = "network_3d") {
  # --- Input validation ---
  validate_network_3d(net)
  if (!is.character(v)) .abort("v must be a character vector.")
  validate_single_logical(exact, "exact")
  output <- match.arg(output, c("network_3d", "df", "graph"))

  # --- Main function implementation ---
  # Filter edges and nodes
  if (isTRUE(exact)) {
    net$edges <- net$edges[net$edges$FROM %in% v & net$edges$TO %in% v, , drop = FALSE]
    net$nodes <- net$nodes[net$nodes$nID %in% v, , drop = FALSE]
  } else {
    net$edges <- net$edges[net$edges$FROM %in% v | net$edges$TO %in% v, ,
                           drop = FALSE]
    net$nodes <- net$nodes[net$nodes$nID %in% c(net$edges$FROM, net$edges$TO), ,
                           drop = FALSE] }

  # Trigger warning if no edge is returned
  if (nrow(net$edges) == 0L) {
    warning("No edges retained. Check v or use exact = FALSE.", call. = FALSE)
  }

  # Export igraph
  if (output == "graph") {
    return(igraph::graph_from_data_frame(
      d = sf::st_drop_geometry(net$edges),
      directed = TRUE,
      vertices = sf::st_drop_geometry(net$nodes)))}

  # Export data frame
  if (output == "df") {
    return(list(
      nodes = sf::st_drop_geometry(net$nodes),
      edges = sf::st_drop_geometry(net$edges)
    ))}

  # Export network_3d
  return(net)
}

##_____________________________________________________________________________
#' Find Nearest Network Node for Each 3D Point
#'
#' Finds the nearest network node for each input 3D point.
#'
#' @param x Either:
#' \itemize{
#'   \item an XYZ `sf` `POINT` object containing column `nID`, or
#'   \item a `network_3d` object (with `nodes` and `edges`).
#' }
#' @param pt An XYZ `sf` `POINT` object.
#' @param restriction `NULL` or a field name in `x$edges` (only when `x` is
#'   `network_3d`) with 0/1 values, where `1` indicates restricted edges.
#'
#' @details
#' If `x` is a node `sf`, nearest nodes are searched across all nodes.
#' If `x` is `network_3d` and `restriction` is provided, candidate nodes are
#' limited to nodes incident to non-restricted edges (`restriction == 0`).
#'
#' @return `pt` with an added `nID` column.
#'
#' @examples
#' \donttest{
#' library(sf)
#'
#' nodes <- st_sf(
#'   nID = c("n1", "n2"),
#'   geometry = st_sfc(
#'     st_point(c(0, 0, 0), dim = "XYZ"),
#'     st_point(c(2, 2, 2), dim = "XYZ"),
#'     crs = 3857
#'   )
#' )
#' pts <- st_sf(
#'   geometry = st_sfc(
#'     st_point(c(0.1, 0.2, 0.1), dim = "XYZ"),
#'     st_point(c(1.9, 2.0, 2.1), dim = "XYZ"),
#'     crs = 3857
#'   )
#' )
#'
#' # Unrestricted (nodes input)
#' nearest_node_3d(nodes, pts)
#' }
#' @export
nearest_node_3d <- function(x, pt, restriction = NULL) {
  # --- Input validation ---
  validate_points_3d(pt, "pt")

  # --- Main function implementation ---
  # ## Case 1: x is node sf
  if (inherits(x, "sf")) {
    validate_points_3d(x, "x")
    validate_same_crs(x, pt, "x", "pt")

    if (!"nID" %in% names(x)) {
      .abort("x must contain column 'nID'.")}
    if (!is.null(restriction)) {
      .abort("restriction can only be used when x is a 'network_3d' object.")}

    idx <- nearest_3d(pt, x)
    pt$nID <- x$nID[idx]
    return(pt)}

  # ## Case 2: x is network_3d
  validate_network_3d(x, "x")
  validate_same_crs(x$nodes, pt, "x$nodes", "pt")

  # When restriction is supplied
  if (!is.null(restriction)) {
    if (!is.character(restriction) || length(restriction) != 1L) {
      .abort("restriction must be a single character field name.")}

    if (!restriction %in% names(x$edges)) {
      .abort("restriction field not found in x$edges.")}

    rv <- x$edges[[restriction]]
    if (!all(stats::na.omit(unique(rv)) %in% c(0, 1))) {
      .abort("restriction values must be 0 or 1.")}

    # Filter nodes and edges
    x$edges <- x$edges[rv == 0, , drop = FALSE]
    x$nodes <- x$nodes[x$nodes$nID %in% c(x$edges$FROM, x$edges$TO), ,
                       drop = FALSE]

    if (nrow(x$nodes) == 0L) {
      .abort("No candidate nodes available after applying restriction.")}
    }

  # Find nodes
  idx    <- nearest_3d(pt, x$nodes)
  pt$nID <- x$nodes$nID[idx]

  return(pt)

}

