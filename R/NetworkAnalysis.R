#' @importFrom Rcpp evalCpp
NULL

#' @useDynLib GISnetwork3D, .registration = TRUE
NULL

##_____________________________________________________________________________
#' Calculate Least-Cost Origin-Destination Matrix on a 3D Network
#'
#' Computes least-cost origin-destination (OD) costs between origin and
#' destination node sets on a directed 3D network.
#'
#' @param net A `network_3d` object or an `igraph` graph.
#' @param o Origins: either an `sf` XYZ `POINT` object with column `nID`,
#'   or a character vector of node IDs.
#' @param d Destinations: either an `sf` XYZ `POINT` object with column `nID`,
#'   or a character vector of node IDs.
#' @param mode One of `"out"`, `"in"`, `"both"`.
#' @param weight Character name of edge attribute used as routing cost.
#'
#' @details
#' The function computes least-cost OD values between all origins
#' and destinations.
#' If `mode = "both"`, outward and inward costs are summed.
#'
#' @return Numeric matrix with:
#' \itemize{
#'   \item rows = `length(o)` origins
#'   \item columns = `length(d)` destinations (including duplicates)
#' }
#'
#' @examples
#' \dontrun{
#' # Load libraries
#' library(sf)
#' library(raster)
#' library(GISnetwork3D)
#'
#' # Load data from package
 #' res <- st_read(
 #'   system.file("extdata", "building.gpkg", package = "GISnetwork3D"),
 #'   quiet = TRUE)[1:10,]
 #'
 #' POIs <- st_read(
 #'   system.file("extdata", "pois.gpkg", package = "GISnetwork3D"),
 #'   quiet = TRUE)[1:20,]
 #'
 #' ped <- st_read(
 #'   system.file("extdata", "ped.gpkg", package = "GISnetwork3D"),
 #'   quiet = TRUE)
 #'
 #' DTM <- raster(
 #'   system.file("extdata", "dem.tif", package = "GISnetwork3D"),
 #'   quiet = TRUE)
#'
#' # Add Z from DTM to POIs
#' POIs <- add_z(x = POIs, y = DTM)
#'
#' # Create network
#' net <- sf_to_net_full_3d(
#'   l = ped,
#'   direction = "Direction",
#'   force.pace = "force.pace",
#'   add.time = "wait.time",
#'   p_slope = 8)
#'
#' # Find nodes for origin and destination
#' res <- nearest_node_3d(net$nodes, res)
#' POIs <- nearest_node_3d(net$nodes, POIs)
#'
#' # Compute Origin-to-Destination costs matrix
#' odm3d(net, o = res, d = POIs, mode = "out", weight = "time")
#'
#'
#' }
#' @export
odm3d <- function(net, o, d, mode = c("out", "in", "both"), weight) {

  # --- Input validation ---
  mode <- match.arg(mode)
  validate_single_string(weight, "weight")

  # Resolve origin/destination node IDs
  if (inherits(o, "sf") && inherits(d, "sf")) {
    if (!("nID" %in% names(o)) || !("nID" %in% names(d))) {
      .abort("When o and d are sf, both must contain column 'nID'.")
    }
    o_nid <- as.character(o$nID)
    d_nid <- as.character(d$nID)
  } else if (is.character(o) && is.character(d)) {
    o_nid <- o
    d_nid <- d
  } else {
    .abort("o and d must both be sf (with nID) or both character vectors.")
  }

  # --- Main function implementation ---

  # ## Prepare network graph
  # ->> net = `network_3d`
  if (inherits(net, "network_3d")) {
    # Check input validity
    validate_network_3d(net, "net")
    if (!weight %in% names(net$edges)) {
      .abort("weight is not found in net$edges.")}
    # Convert from sf to igraph
    net <- igraph::graph_from_data_frame(
      d = sf::st_drop_geometry(net$edges)[, c("FROM", "TO", "eID", weight),
                                          drop = FALSE],
      directed = TRUE,
      vertices = sf::st_drop_geometry(net$nodes) )
    # Extract weight
    weight <- igraph::edge_attr(net, weight)

    # ->> net = `igraph`
    } else if (inherits(net, "igraph")) {
      if (!weight %in% igraph::edge_attr_names(net)) {
      .abort("weight is not found in edge attributes.") }
    weight <- igraph::edge_attr(net, weight)

    } else {
    .abort("net must be either a 'network_3d' object or an 'igraph' object.") }

  # Prepare unique nID for destinations
  unique_d <- unique(d_nid)

  # Compute ODM
  result <- if (mode %in% c("in", "out")) {
    igraph::distances(net, v = o_nid, to = unique_d, mode = mode,
                      weights = weight)
    } else {
      igraph::distances(net, v = o_nid, to = unique_d, mode = "out",
                        weights = weight) +
        igraph::distances(net, v = o_nid, to = unique_d, mode = "in",
                          weights = weight) }

  # Restore duplicated destination columns in order
  result <- result[, d_nid, drop = FALSE]
  colnames(result) <- seq_along(d_nid)
  rownames(result) <- seq_len(length(o_nid))
  return(result) }


##_____________________________________________________________________________
#' Compute Spatial Accessibility on a 3D Network
#'
#' Computes nearest-destination costs and destination availability for each
#' origin point.
#'
#' @param net A `network_3d` object.
#' @param o An `sf` XYZ `POINT` object for origins. If `nID` is missing, nearest
#'   network nodes are assigned automatically.
#' @param d An `sf` XYZ `POINT` object for destinations. If `nID` is missing,
#'   nearest network nodes are assigned automatically.
#' @param mode One of `"out"`, `"in"`, `"both"`.
#' @param weight Edge cost field name in `net$edges`.
#' @param threshold Non-negative numeric threshold for destination availability.
#' @param avai_w Optional numeric destination weights (`length == nrow(d)`).
#'   If `NULL`, all destinations are weighted as 1.
#' @param buf Non-negative numeric buffer distance for tiled processing.
#' @param nrows Non-negative integer number of tile rows.
#' @param ncols Non-negative integer number of tile columns.
#' @param ncores Positive integer number of workers for tiled parallel execution.
#' @param coef Numeric tile-expansion coefficient. Must be either `0` or `> 1`.
#' @param knn Positive integer fallback nearest-neighbour count when `coef = 0`.
#'
#' @details
#' If `nrows = 0` and `ncols = 0`, computation runs without tiling using the
#' single-core backend.
#'
#' Otherwise, origins and destinations are tiled and processed in parallel.
#' For each tile, destinations `d` within the `buf` distance are retained.
#' If no destination is found for a tile, the buffer is expanded by multiplying
#' the `buf` by the `coef`. All destinations are returned if none is found after
#' 200 iterations. If `coef = 0`, tiles without a destination will find the
#' K-nearest neighbour instead of by expanding the buffer.
#'
#' @return A `data.frame` with columns:
#' \describe{
#'   \item{o_id}{Origin row index in `o`.}
#'   \item{o_node}{Origin node ID (`nID`).}
#'   \item{d_id}{Nearest destination row index in `d`.}
#'   \item{d_node}{Nearest destination node ID (`nID`).}
#'   \item{costs}{Least cost to nearest destination.}
#'   \item{avai}{Weighted destination count within `threshold`.}
#' }
#'
#' @examples
#' \dontrun{
 #' # Load libraries
 #' library(sf)
 #' library(raster)
 #' library(GISnetwork3D)
 #'
 #' # Load data from package
 #' res <- st_read(
 #'   system.file("extdata", "building.gpkg",
 #'               package = "GISnetwork3D"),
 #'   quiet = TRUE)[1:10,]
 #'
 #' POIs <- st_read(
 #'   system.file(
 #'     "extdata", "pois.gpkg",
 #'     package = "GISnetwork3D"),
 #'   quiet = TRUE)[1:20,]
 #'
 #' ped <- st_read(
 #'   system.file(
 #'     "extdata", "ped.gpkg",
 #'     package = "GISnetwork3D"),
 #'   quiet = TRUE)
 #'
 #' DTM <- raster(
 #'   system.file(
 #'     "extdata", "dem.tif",
 #'     package = "GISnetwork3D"),
 #'   quiet = TRUE)
 #'
 #' # Add Z from DTM to POIs
 #' POIs <- add_z(x = POIs, y = DTM)
 #'
 #' # Create network
 #' net <- sf_to_net_full_3d(
 #'   l = ped,
 #'   direction = "Direction",
 #'   force.pace = "force.pace",
 #'   add.time = "wait.time",
 #'   p_slope = 8)
 #'
 #' # Find nodes for origin and destination
 #' res <- nearest_node_3d(net$nodes, res)
 #' POIs <- nearest_node_3d(net$nodes, POIs)
 #'
 #' # Compute Accessibility (From origin to destination)
 #' access3d(
 #'   net = net, o = res, d = POIs,
 #'   mode = "out", weight = "time",
 #'   threshold = 600, avai_w = NULL,
 #'   buf = 2000,
 #'   nrows = 1, ncols = 2,
 #'   ncores = 2
 #' )
#' }
#' @export

access3d <- function(
    net, o, d, mode = c("out", "in", "both"), weight, threshold = 600,
    avai_w = NULL, buf = 2000, nrows = 0L, ncols = 0L, ncores = 1L,
    coef = 1.2, knn = 1L) {

  # --- Input validation ---
  mode <- match.arg(mode)
  validate_weight_in_network_3d(net, weight, arg_net = "net",
                                arg_weight = "weight")
  validate_points_3d(o, "o")
  validate_points_3d(d, "d")
  validate_same_crs(o, d, "o", "d")
  validate_single_string(weight, "weight")
  validate_nonneg_numeric1(threshold, "threshold")
  validate_nonneg_numeric1(buf, "buf")
  validate_nonneg_integer1(nrows, "nrows")
  validate_nonneg_integer1(ncols, "ncols")
  validate_pos_integer1(ncores, "ncores")
  validate_pos_integer1(knn, "knn")

  if (is.null(avai_w)) {
    avai_w <- rep(1, nrow(d))
    } else {
      if (!is.numeric(avai_w) || length(avai_w) != nrow(d)) {
        .abort("avai_w must be NULL or a numeric vector with length nrow(d).")}
    }

  # coef rule follows tiling engine: must be 0 or > 1
  if (!is.numeric(coef) || length(coef) != 1L || is.na(coef) ||
      !(coef == 0 || coef > 1)) {
    .abort("coef must be either 0 or greater than 1.") }

  if (!"nID" %in% names(o)) o <- nearest_node_3d(net, o)
  if (!"nID" %in% names(d)) d <- nearest_node_3d(net, d)

  # --- Main function implementation ---
  # ## Computing without tiling: directly call single-core backend.
  if (nrows == 0L && ncols == 0L) {
    result <- access3d_single_core(
      net = net, o = o$nID, d = d$nID, mode = mode, weight = weight,
      threshold = threshold, avai_w = avai_w)

    # Trigger warning if there are unreachable origins
    n_bad <- length(unique(result$o_id[is.infinite(result$costs)]))
    if (n_bad > 0) {
      warning(
        sprintf("%s: %d origin(s) found no reachable destination.",
                "access3d", n_bad),
        call. = FALSE)
    }
    return(result)
    }

  # ## Computing with tiling
  # Tiling origins and destinations
  input <- tile_od(
    o = o, d = d, buf = buf,
    nrows = nrows, ncols = ncols,
    coef = coef, knn = knn,
    return_pt = FALSE, return_tiles = FALSE)

  # Attach destination weights within each destination tile.
  input$d <- purrr::map(input$d, function(dd) {
    if (is.null(dd) || nrow(dd) == 0L) return(dd)
    dd$avai_w <- avai_w[dd$id]
    dd })

  # Parallel plan (restore on exit)
  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::multisession, workers = ncores)

  # Compute accessibility
  result <- furrr::future_map2(
    input$o, input$d,
    function(oo, dd) {
      if (is.null(oo) || nrow(oo) == 0L || is.null(dd) || nrow(dd) == 0L) {
        return(NULL)}

      res <- access3d_single_core(
        net = net, o = oo$nID, d = dd$nID, mode = mode, weight = weight,
        threshold = threshold, avai_w = dd$avai_w)

      # Convert tile-local ids back to global row ids.
      res$o_id <- oo$id[res$o_id]
      res$d_id <- dd$id[res$d_id]
      return(res)
    },
    .options = furrr::furrr_options(
      seed = TRUE, packages = c("GISnetwork3D", "sf", "igraph")) )
  result <- purrr::reduce(result, rbind)
  if (length(result) == 0L) return(data.frame())
  result <- result[order(result$o_id), , drop = FALSE]
  rownames(result) <- NULL

  # Trigger warning if there are unreachable origins
  n_bad <- length(unique(result$o_id[is.infinite(result$costs)]))
  if (n_bad > 0) {
    warning(
      sprintf("%s: %d origin(s) found no reachable destination.",
              "access3d", n_bad),
      call. = FALSE)
  }

  return(result) }

##_____________________________________________________________________________
#' Compute Accessibility and Path Summaries on a 3D Network
#'
#' Computes nearest-destination accessibility for each origin and summarises
#' edge-level attributes along each shortest path.
#'
#' @param net A `network_3d` object.
#' @param o An `sf` XYZ `POINT` object for origins. If `nID` is missing, nearest
#'   network nodes are assigned automatically.
#' @param d An `sf` XYZ `POINT` object for destinations. If `nID` is missing,
#'   nearest network nodes are assigned automatically.
#' @param mode One of `"out"`, `"in"`, `"both"`.
#' @param weight A single edge-cost field name in `net$edges`.
#' @param threshold Non-negative numeric threshold for destination availability.
#' @param avai_w Optional numeric destination weights (`length == nrow(d)`).
#'   If `NULL`, all destinations are weighted as 1.
#' @param buf Non-negative numeric tile buffer distance.
#' @param nrows Non-negative integer number of tile rows.
#' @param ncols Non-negative integer number of tile columns.
#' @param ncores Positive integer number of workers for tiled parallel execution.
#' @param geom Logical; if `TRUE`, include route geometry in output.
#' @param sum_v Character vector of edge fields for simple sums.
#' @param w_sum_v Character vector of edge fields for weighted sums.
#' @param w_sum_w Single edge field used as weight for `w_sum_v`.
#' @param p_sum_v Character vector of edge fields for normalised sums.
#' @param pw_sum_v Character vector of edge fields for weighted-normalised sums.
#' @param p_norm Single edge field used as denominator/normalizer.
#' @param both_split Logical; when `mode = "both"`, split outward/return summary
#'   legs if `TRUE`.
#' @param coef Numeric tile-expansion coefficient. Must be either `0` or `> 1`.
#' @param knn Positive integer fallback nearest-neighbour count
#' used when `coef = 0`.
#'
#' @details
#' Workflow:
#' \enumerate{
#'   \item Compute accessibility outputs (nearest destination + availability).
#'   \item Summarise edge attributes along shortest path(s).
#' }
#'
#' Supported summary controls:
#' \itemize{
#'   \item `sum_v`: simple sum.
#'   \item `w_sum_v` + `w_sum_w`: weighted sum.
#'   \item `p_sum_v` + `p_norm`: normalised sum.
#'   \item `pw_sum_v` + `p_norm`: weighted-normalised sum.
#' }
#'
#' If `nrows = 0` and `ncols = 0`, computation runs without tiling.
#' Otherwise, origins and destinations are tiled and processed in parallel.
#' For each tile, destinations `d` within the `buf` distance are retained.
#' If no destination is found for a tile, the buffer is expanded by multiplying
#' the `buf` by the `coef`. All destinations are returned if none is found after
#' 200 iterations. If `coef = 0`, tiles without a destination will find the
#' K-nearest neighbour instead of by expanding the buffer.
#'
#' @return A `data.frame` or `sf` object with accessibility and summary columns.
#' Typical accessibility fields include:
#' \describe{
#'   \item{o_id}{Origin row index in input `o`.}
#'   \item{o_node}{Origin node ID (`nID`).}
#'   \item{d_id}{Nearest destination row index in input `d`.}
#'   \item{d_node}{Nearest destination node ID (`nID`).}
#'   \item{costs}{Least-cost value to nearest destination.}
#'   \item{avai}{Weighted destination count within `threshold`.}
#' }
#'
#' @examples
#' \dontrun{
 #' # Load libraries
 #' library(sf)
 #' library(raster)
 #' library(GISnetwork3D)
 #'
 #' # Load data from package
 #' res <- st_read(
 #'   system.file(
 #'     "extdata", "building.gpkg",
 #'     package = "GISnetwork3D"),
 #'   quiet = TRUE)[1:10,]
 #'
 #' POIs <- st_read(
 #'   system.file(
 #'     "extdata", "pois.gpkg",
 #'     package = "GISnetwork3D"),
 #'   quiet = TRUE)[1:20,]
 #'
 #' ped <- st_read(
 #'   system.file(
 #'     "extdata", "ped.gpkg",
 #'     package = "GISnetwork3D"),
 #'   quiet = TRUE)
 #'
 #' DTM <- raster(
 #'   system.file("extdata", "dem.tif",
 #'               package = "GISnetwork3D"),
 #'   quiet = TRUE)
 #'
 #' # Add Z from DTM to POIs
 #' POIs <- add_z(x = POIs, y = DTM)
 #'
 #' # Create network
 #' net <- sf_to_net_full_3d(
 #'   l = ped,
 #'   direction = "Direction",
 #'   force.pace = "force.pace",
 #'   add.time = "wait.time",
 #'   p_slope = 8)
 #'
 #' # Find nodes for origin and destination
 #' res <- nearest_node_3d(net$nodes, res)
 #' POIs <- nearest_node_3d(net$nodes, POIs)
 #'
 #' # Compute Accessibility with path summary (From origin to destination)
 #' # Here, we compute total time and energy (sum_v),
 #' # and share of crossing/stair segments (pw_sum_v + p_norm).
 #' access3d_summary(
 #'   net = net, o = res, d = POIs,
 #'   mode = "out", weight = "energy",
 #'   threshold = 0.5615354, avai_w = NULL,
 #'   buf = 2000, nrows = 1, ncols = 2, ncores = 4,
 #'   geom = TRUE,
 #'   sum_v = c("time", "energy"),
 #'   pw_sum_v = c("Crossing", "Staircase"),
 #'   p_norm = "len3d"
 #' )
#' }
#' @export
access3d_summary <- function(
    net, o, d, mode = c("out", "in", "both"),
    weight, threshold = 600,
    avai_w = NULL, buf = 2000, nrows = 0L, ncols = 0L, ncores = 1L,
    geom = TRUE,
    sum_v = NULL,
    w_sum_v = NULL, w_sum_w = NULL,
    p_sum_v = NULL, pw_sum_v = NULL, p_norm = NULL,
    both_split = FALSE,
    coef = 1.2, knn = 1L) {

  # --- Input validation ---
  mode <- match.arg(mode)
  validate_weight_in_network_3d(net, weight, arg_net = "net",
                                arg_weight = "weight")
  validate_points_3d(o, "o")
  validate_points_3d(d, "d")
  validate_same_crs(o, d, "o", "d")
  validate_single_string(weight, "weight")
  validate_nonneg_numeric1(threshold, "threshold")
  validate_nonneg_numeric1(buf, "buf")
  validate_nonneg_integer1(nrows, "nrows")
  validate_nonneg_integer1(ncols, "ncols")
  validate_pos_integer1(ncores, "ncores")
  validate_pos_integer1(knn, "knn")
  validate_single_logical(geom, "geom")
  validate_single_logical(both_split, "both_split")

  if (is.null(avai_w)) {
    avai_w <- rep(1, nrow(d))
  } else {
    if (!is.numeric(avai_w) || length(avai_w) != nrow(d)) {
      .abort("avai_w must be NULL or a numeric vector with length nrow(d).")}
  }

  # coef rule follows tiling engine: must be 0 or > 1
  if (!is.numeric(coef) || length(coef) != 1L || is.na(coef) ||
      !(coef == 0 || coef > 1)) {
    .abort("coef must be either 0 or greater than 1.") }

  # summary arg checks
  edge_cols <- names(net$edges)

  if (!is.null(sum_v) &&
      (!is.character(sum_v) || any(!sum_v %in% edge_cols))) {
    .abort("sum_v must be NULL or valid edge column names.")
  }
  if (!is.null(w_sum_v) &&
      (!is.character(w_sum_v) || any(!w_sum_v %in% edge_cols))) {
    .abort("w_sum_v must be NULL or valid edge column names.")
  }
  if (!is.null(p_sum_v) &&
      (!is.character(p_sum_v) || any(!p_sum_v %in% edge_cols))) {
    .abort("p_sum_v must be NULL or valid edge column names.")
  }
  if (!is.null(pw_sum_v) &&
      (!is.character(pw_sum_v) || any(!pw_sum_v %in% edge_cols))) {
    .abort("pw_sum_v must be NULL or valid edge column names.")
  }
  if (!is.null(w_sum_w) &&
      (!is.character(w_sum_w) || length(w_sum_w) != 1L ||
       !w_sum_w %in% edge_cols)) {
    .abort("w_sum_w must be NULL or a valid single edge column.")
  }
  if (!is.null(p_norm) &&
      (!is.character(p_norm) || length(p_norm) != 1L ||
       !p_norm %in% edge_cols)) {
    .abort("p_norm must be NULL or a valid single edge column.")
  }

  if (!is.null(w_sum_v) != !is.null(w_sum_w)) {
    .abort("w_sum_v and w_sum_w must be both provided or both NULL.")
  }
  if (!is.null(p_sum_v) && is.null(p_norm)) {
    .abort("p_norm is required when p_sum_v is provided.")
  }
  if (!is.null(pw_sum_v) && is.null(p_norm)) {
    .abort("p_norm is required when pw_sum_v is provided.")
  }
  if (!is.null(p_norm) && is.null(p_sum_v) && is.null(pw_sum_v)) {
    .abort("At least one of p_sum_v or pw_sum_v is required when p_norm is
           provided.")
  }

  # --- Assign nearest nodes if missing ---
  # If "nID" is missing, assign nearest network nodes
  if (!"nID" %in% names(o)) o <- nearest_node_3d(net, o)
  if (!"nID" %in% names(d)) d <- nearest_node_3d(net, d)

  # --- Main function implementation ---
  # ## Compute without tiling
  if (nrows == 0L && ncols == 0L) {
    result <- access3d_summary_single_core(
      net = net, o = o, d = d, mode = mode, weight = weight,
      threshold = threshold,
      avai_w = avai_w, geom = geom,
      sum_v = sum_v, w_sum_v = w_sum_v, w_sum_w = w_sum_w,
      p_sum_v = p_sum_v, pw_sum_v = pw_sum_v, p_norm = p_norm,
      both_split = both_split)

    # Trigger warning if there are unreachable origins
    n_bad <- length(unique(result$o_id[is.infinite(result$costs)]))
    if (n_bad > 0) {
      warning(
        sprintf("%s: %d origin(s) found no reachable destination.",
                "access3d_summary", n_bad),
        call. = FALSE)}
    return(result)}

  # ## Computing with tiling
  # Tiling origins and destinations
  input <- tile_od(
    o = o, d = d, buf = buf,
    nrows = nrows, ncols = ncols,
    coef = coef, knn = knn,
    return_pt = FALSE, return_tiles = FALSE
  )

  # Attach destination availability weights per tile
  input$d <- purrr::map(input$d, function(dd) {
    if (is.null(dd) || nrow(dd) == 0L) return(dd)
    dd$avai_w <- avai_w[dd$id]
    dd})

  # Set up multi-threading environment
  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::multisession, workers = ncores)

  # Compute accessibility
  result <- furrr::future_map2(
    input$o, input$d,
    function(oo, dd) {
      if (is.null(oo) || nrow(oo) == 0L || is.null(dd) || nrow(dd) == 0L) {
        return(NULL)}

      res <- access3d_summary_single_core(
        net = net, o = oo$nID, d = dd$nID,
        mode = mode, weight = weight, threshold = threshold,
        avai_w = dd$avai_w, geom = geom,
        sum_v = sum_v, w_sum_v = w_sum_v, w_sum_w = w_sum_w,
        p_sum_v = p_sum_v, pw_sum_v = pw_sum_v, p_norm = p_norm,
        both_split = both_split)

      # Convert tile-local ids back to global row ids.
      res$o_id <- oo$id[res$o_id]
      res$d_id <- dd$id[res$d_id]
      return(res)},
    .options = furrr::furrr_options(
      seed = TRUE,
      packages = c("GISnetwork3D", "sf", "igraph")) )

  result <- purrr::reduce(result, rbind)
  if (length(result) == 0L) return(if (isTRUE(geom)) o[0, ] else data.frame())
  result <- result[order(result$o_id), , drop = FALSE]
  rownames(result) <- NULL

  # Trigger warning if there are unreachable origins
  n_bad <- length(unique(result$o_id[is.infinite(result$costs)]))
  if (n_bad > 0) {
    warning(
      sprintf("%s: %d origin(s) found no reachable destination.",
              "access3d_summary", n_bad),
      call. = FALSE)
  }

  return(result) }


##_____________________________________________________________________________
#' Get Edge IDs for Paired OD Shortest Paths
#'
#' Returns traversed edge IDs for each paired origin-destination route.
#'
#' @param net A `network_3d` or `igraph` object.
#' @param o_node Character vector of origin node IDs.
#' @param d_node Character vector of destination node IDs.
#' @param mode `"out"` or `"in"`.
#' @param weight Edge weight field name.
#' @param output `"list"` or `"df"`.
#' @param o_id Optional numeric/integer vector indexing each origin route.
#'
#' @details
#' For each pair of origin and destination nodes in a 3D network, the function
#' computes the shortest path using the `weight` attribute and returns the
#' sequence of edge indices `eID`. Node IDs must correspond to nodes in the
#' `network_3d`. The output is either a `list` (each element named by `o_id`,
#' containing edge indices) or a `data.frame` (with `o_id` and `eID` columns).
#'
#' @return Depends on `output`:
#' \describe{
#'   \item{`"list"`}{List of edge-ID vectors by route ID.}
#'   \item{`"df"`}{Long `data.frame` with columns `o_id` and `e_id`.}
#' }
#'
#' @examples
#' \dontrun{
#' # Load libraries
#' library(GISnetwork3D)
#'
#' # Load network data from package
#' ped <- st_read(system.file("extdata", "ped.gpkg", package = "GISnetwork3D"), quiet = TRUE)
#'
#' # Create network
#' net <- sf_to_net_full_3d(
#'   l = ped,
#'   direction = "Direction",
#'   force.pace = "force.pace",
#'   add.time = "wait.time",
#'   p_slope = 8)
#'
#' # Create three nodes pairs
#' o_node <- c("n2691", "n2690", "n810")
#' d_node <- c("n2941", "n2941", "n697")
#'
#' # Get paths (from origin to destination)
#' path3d_pair_od_get_eid(net = net,
#'                        o_node = o_node,
#'                        d_node = d_node,
#'                        mode = "out",
#'                        weight = "time",
#'                        output = "df")
#' }
#' @export

path3d_pair_od_get_eid <- function(
    net, o_node, d_node, mode = c("out", "in"), weight,
    output = c("list", "df"), o_id = NULL) {

  # --- Input validation ---
  mode <- match.arg(mode)
  output <- match.arg(output)

  if (inherits(net, "network_3d")){
    validate_weight_in_network_3d(net, weight, arg_net = "net",
                                  arg_weight = "weight")
    } else if (inherits(net, "igraph")) {
      if (!weight %in% igraph::edge_attr_names(net)) {
        .abort("weight is not found in edge attributes.") }
    } else {
      .abort("net must be either a `network_3d` object or an 'igraph' object.") }

  if (!is.character(o_node) || !is.character(d_node) ||
      length(o_node) != length(d_node)) {
    .abort("o_node and d_node must be character vectors with equal length.") }

  if (!is.null(o_id)){
    if (!is.numeric(o_id) || length(o_id) != length(o_node)) {
        .abort("`o_id` must has the same length as `o_node and
               be a vector of either `numeric` or `integer`.")} }

  # --- Main function implementation ---
  result <- path3d_pair_od_get_eid_opt(
    net = net, o_node = o_node, d_node = d_node,
    mode = mode, weight = weight, output = output, o_id = o_id, e_seq = FALSE)
  if(output == "df"){
    names(result) <- c("o_id", "eID")}
  return(result)}


##_____________________________________________________________________________
#' Extract Traversed Edges for Paired OD Shortest Paths
#'
#' Computes shortest paths for paired OD nodes and exports traversed edge sets.
#'
#' @inheritParams path3d_pair_od_get_eid
#' @param net A `network_3d` object.
#' @param mode One of `"out"`, `"in"`, `"both"`.
#' @param ncores Positive integer number of workers.
#' @param tasks Positive integer number of chunks.
#' @param output One of `"eID"`, `"df"`, `"raw"`, `"dissolve"`.
#'
#' @details
#' For each pair of origin (`oNode`) and destination (`dNode`) nodes in a 3D
#' network, the function computes the shortest path using the `weight` attribute
#' and extracts the traversed edges. Parallel computation splits the workload
#' into `tasks` chunks across `ncores` workers.
#'
#' @return Depends on `output`:
#' \itemize{
#'   \item `"eID"`: `data.frame` (`o_id`, `eID`)
#'   \item `"df"`: traversed edges as data frame attributes
#'   \item `"raw"`: traversed edges as `sf`
#'   \item `"dissolve"`: dissolved `sf` by `o_id`
#' }
#'
#' @examples
#' \dontrun{
#' # Load libraries
#' library(GISnetwork3D)
#'
#' # Load network data from package
#' ped <- st_read(system.file("extdata", "ped.gpkg", package = "GISnetwork3D"), quiet = TRUE)
#'
#' # Create network
#' net <- sf_to_net_full_3d(
#'   l = ped,
#'   direction = "Direction",
#'   force.pace = "force.pace",
#'   add.time = "wait.time",
#'   p_slope = 8)
#'
#' # Create three nodes pairs
#' o_node <- c("n2691", "n2690", "n810")
#' d_node <- c("n2941", "n2941", "n697")
#'
#' # Get paths as original edges (from origin to destination)
#' path3d_pair_od_get_edges(net = net,
#'                          o_node = o_node,
#'                          d_node = d_node,
#'                          mode = "out",
#'                          weight = "time",
#'                          output = "df")
#' }
#' @export

path3d_pair_od_get_edges <- function(
    net, o_node, d_node, mode = c("out", "in", "both"), weight, o_id = NULL,
    ncores = 2L, tasks = 2L, output = c("raw", "eID", "df", "dissolve")) {

  # --- Input validation ---
  mode   <- match.arg(mode)
  output <- match.arg(output)
  validate_weight_in_network_3d(net, weight, arg_net = "net",
                                arg_weight = "weight")
  if (!is.character(o_node) || !is.character(d_node) ||
      length(o_node) != length(d_node)) {
    .abort("o_node and d_node must be character vectors with equal length.")}

  if (is.null(o_id)) o_id <- seq_along(o_node)
  if (length(o_id) != length(o_node)) {
    .abort("o_id must have same length as o_node.")}
  validate_pos_integer1(ncores, "ncores")
  validate_pos_integer1(tasks, "tasks")

  # --- Prepare for multithreading---
  # Split input vectors into chunks for parallel processing
  o_chunks <- split_data(o_node, tasks)
  d_chunks <- split_data(d_node, tasks)
  id_chunks <- split_data(o_id, tasks)

  # Parallel plan (restore on exit)
  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::multisession, workers = ncores)

  # --- Main function implementation ---
  result <- furrr::future_pmap(
    list(o_chunks, d_chunks, id_chunks),
    function(oo, dd, ii) {
      if (mode %in% c("out", "in")) {
        res <- path3d_pair_od_get_eid_opt(
          net = net, o_node = oo, d_node = dd, mode = mode, weight = weight,
          output = "df", o_id = ii, e_seq = TRUE)
        names(res) <- c("o_id", "eID")
        res$seq <- 1:nrow(res)
        return(res)}

      if (mode == "both") {
        res_out <-path3d_pair_od_get_eid_opt(
          net = net, o_node = oo, d_node = dd, mode = "out", weight = weight,
          output = "df", o_id = ii, e_seq = TRUE)
        names(res_out) <- c("o_id", "eID")
        res_out$leg <- 1
        res_out$seq <- 1:nrow(res_out)

        res_in <-path3d_pair_od_get_eid_opt(
          net = net, o_node = oo, d_node = dd, mode = "in", weight = weight,
          output = "df", o_id = ii, e_seq = TRUE)
        names(res_in) <- c("o_id", "eID")
        res_in$leg <- 2
        res_in$seq <- 1:nrow(res_in)

        return(rbind(res_out, res_in))}
      },
    .options = furrr::furrr_options(
      seed = TRUE,
      packages = c("GISnetwork3D", "sf", "igraph")) )

  # --- Output ---
  result <- purrr::reduce(result, rbind)
  result <- dplyr::left_join(data.frame(o_id = o_id), result, by = "o_id")
  if(mode == "both"){
    result <- result[order(result$o_id, result$leg, result$seq),]
  } else {
    result <- result[order(result$o_id, result$seq),]
  }
  result <- switch(mode,
                   "in"   =  result[c("o_id", "eID")],
                   "out"  =  result[c("o_id", "eID")],
                   "both" = result[c("o_id", "eID", "leg")])

  # Export "eID"
  if(output == "eID") {
    result$eID <- net$edges$eID[result$eID]
    return(result)}

  # Export "df"
  if(output == "df") {
    result <- cbind(result[names(result)!="eID"],
                    sf::st_drop_geometry(net$edges)[result$eID,])
    return(result) }

  # Export "raw" OR "dissolve"
  result <- cbind(as.matrix(result[names(result)!="eID"]),
                  net$edges[result$eID,])
  if (output == "raw") {return(result)}

  if(output == "dissolve") {
    result <- sfheaders::sf_to_df(result, fill = TRUE)
    result <- sfheaders::sf_linestring(result, x = "x", y = "y", z = "z",
                                       linestring_id = "o_id", keep = TRUE)
    sf::st_crs(result) <- sf::st_crs(net$edges)
    return(result["o_id"]) }
  }


##_____________________________________________________________________________
#' Summarise Edge Attributes Along Paired OD Shortest Paths
#'
#' Computes shortest paths for paired origin-destination node IDs and summarises
#' edge-level attributes along each route.
#'
#' @param net A `network_3d` object.
#' @param o_node Character vector of origin node IDs (`nID`).
#' @param d_node Character vector of destination node IDs (`nID`), with the
#'   same length as `o_node`.
#' @param mode Directionality: `"out"`, `"in"`, or `"both"`.
#' @param weight Character scalar naming the edge-cost field in `net$edges`.
#' @param o_id Optional numeric/integer route IDs; defaults to
#'   `seq_along(o_node)`.
#' @param geom Logical; if `TRUE`, include route geometry in output.
#' @param ncores Positive integer number of parallel workers.
#' @param tasks Positive integer number of task chunks.
#' @param sum_v Character vector of edge column names for simple sums.
#' @param w_sum_v Character vector of edge column names for weighted sums.
#' @param w_sum_w Character scalar naming the weight column used with `w_sum_v`.
#' @param p_sum_v Character vector of edge column names for normalised sums.
#' @param pw_sum_v Character vector of edge column names for weighted-normalised sums.
#' @param p_norm Character scalar naming the normaliser column.
#' @param both_split Logical; if `TRUE` and `mode = "both"`, return outward and
#'   return legs separately.
#'
#' @details
#' Supported summary controls:
#' \itemize{
#'   \item `sum_v`: simple sums;
#'   \item `w_sum_v` + `w_sum_w`: weighted sums;
#'   \item `p_sum_v` + `p_norm`: normalised sums;
#'   \item `pw_sum_v` + `p_norm`: weighted-normalised sums.
#' }
#'
#' Computation is split into `tasks` chunks and run in parallel across `ncores`.
#'
#' @return A data.frame (if geom = FALSE) or sf object (if geom = TRUE)
#' with one row per o_id (or two rows per o_id when mode = "both" and
#' both_split = TRUE).
#'
#' @examples
#' \dontrun{
#' # Load libraries
#' library(GISnetwork3D)
#'
#' # Load network data from package
#' ped <- st_read(system.file("extdata", "ped.gpkg", package = "GISnetwork3D"), quiet = TRUE)
#'
#' # Create network
#' net <- sf_to_net_full_3d(
#'   l = ped,
#'   direction = "Direction",
#'   force.pace = "force.pace",
#'   add.time = "wait.time",
#'   p_slope = 8)
#'
#' # Create three nodes pairs
#' o_node <- c("n2691", "n2690", "n810")
#' d_node <- c("n2941", "n2941", "n697")
#'
#' # Summarise the path attribure along the shortest path pairs (from origin to destination)
#' # Here, we get the dissolved path for each pair through `geom = TRUE`
#' # Here we compute the total travel time, travel energy, share of crossing and staircase
#' path3d_pair_od_summary(net = net,
#'                        o_node = o_node,
#'                        d_node = d_node,
#'                        mode = "out",
#'                        weight = "time",
#'                        geom = TRUE,
#'                        sum_v = c("time", "energy"),
#'                        pw_sum_v = c("Crossing", "Staircase"),
#'                        p_norm = "len3d")
#' }
#' @export

path3d_pair_od_summary <- function(
    net, o_node, d_node, mode = c("out", "in", "both"), weight, o_id = NULL,
    geom = TRUE, ncores = 2L, tasks = 2L,
    sum_v = NULL, w_sum_v = NULL, w_sum_w = NULL,
    p_sum_v = NULL, pw_sum_v = NULL, p_norm = NULL,
    both_split = FALSE) {

  # --- Input validation ---
  mode   <- match.arg(mode)
  validate_weight_in_network_3d(net, weight, arg_net = "net",
                                arg_weight = "weight")

  if (!is.character(o_node) || !is.character(d_node) ||
      length(o_node) != length(d_node)) {
    .abort("o_node and d_node must be character vectors with equal length.")}
  if (is.null(o_id)) o_id <- seq_along(o_node)
  if (!is.null(o_id)){
    if (!is.numeric(o_id) || length(o_id) != length(o_node)) {
      .abort("`o_id` must has the same length as `o_node` and
               be a vector of either `numeric` or `integer`.")} }
  validate_single_logical(geom, "geom")
  validate_single_logical(both_split, "both_split")
  validate_pos_integer1(ncores, "ncores")
  validate_pos_integer1(tasks, "tasks")

  edge_cols <- names(net$edges)

  if (!is.null(sum_v) &&
      (!is.character(sum_v) || any(!sum_v %in% edge_cols))) {
    .abort("sum_v must be NULL or valid edge columns.")}

  if (!is.null(w_sum_v) &&
      (!is.character(w_sum_v) || any(!w_sum_v %in% edge_cols))) {
    .abort("w_sum_v must be NULL or valid edge columns.")}

  if (!is.null(p_sum_v) &&
      (!is.character(p_sum_v) || any(!p_sum_v %in% edge_cols))) {
    .abort("p_sum_v must be NULL or valid edge columns.")}

  if (!is.null(pw_sum_v) &&
      (!is.character(pw_sum_v) || any(!pw_sum_v %in% edge_cols))) {
    .abort("pw_sum_v must be NULL or valid edge columns.")}

  if (!is.null(w_sum_w) &&
      (!is.character(w_sum_w) ||
       length(w_sum_w) != 1L || !w_sum_w %in% edge_cols)){
    .abort("w_sum_w must be NULL or one valid edge column.")}

  if (!is.null(p_norm) &&
      (!is.character(p_norm) ||
       length(p_norm) != 1L || !p_norm %in% edge_cols)) {
    .abort("p_norm must be NULL or one valid edge column.")}

  if (!is.null(w_sum_v) != !is.null(w_sum_w)) {
    .abort("w_sum_v and w_sum_w must be both provided or both NULL.")}

  if (!is.null(p_sum_v) && is.null(p_norm)) {
    .abort("p_norm is required when p_sum_v is provided.")}

  if (!is.null(pw_sum_v) && is.null(p_norm)) {
    .abort("p_norm is required when pw_sum_v is provided.")}

  if (!is.null(p_norm) && is.null(p_sum_v) && is.null(pw_sum_v)) {
    .abort("At least one of p_sum_v or pw_sum_v is required when
           p_norm is provided.")}

  # --- Main function implementation ---
  # Prepare inputs
  o_chunks  <- split_data(o_node, tasks)
  d_chunks  <- split_data(d_node, tasks)
  id_chunks <- split_data(o_id, tasks)

  # Set up multi-threading environment
  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::multisession, workers = ncores)

  # Compute Summary
  result <- furrr::future_pmap(
    list(o_chunks, d_chunks, id_chunks),
    function(oo, dd, ii) {
      path3d_pair_od_summary_single_core(
        net = net,
        o_node = oo, d_node = dd, mode = mode, weight = weight, o_id = ii,
        geom = geom, sum_v = sum_v, w_sum_v = w_sum_v, w_sum_w = w_sum_w,
        p_sum_v = p_sum_v, pw_sum_v = pw_sum_v, p_norm = p_norm,
        both_split = both_split)},
    .options = furrr::furrr_options(
      seed = TRUE,
      packages = c("GISnetwork3D", "sf", "igraph")))

  # --- Output ---
  result <- purrr::reduce(result, rbind)
  if(isFALSE(geom)){
    result <- dplyr::left_join(data.frame(o_id = o_id), result, by = "o_id")
  } else {
    result <- result[match(o_id, result$o_id),]
  }

  rownames(result) <- NULL
  return(result)}

##_____________________________________________________________________________
#' Compute Multi-Purpose Accessibility on a 3D Network
#'
#' Solves the Generalised Traveling Salesperson Problem (GTSP) in a 3D network
#' using a Nearest Neighbour heuristic to select one location per task group,
#' minimising total travel cost.
#'
#' @param start_pt `sf` XYZ `POINT` origins with column `id`.
#' @param task_pt List of `sf` XYZ `POINT` objects, each with column `id`.
#' @param net `network_3d`.
#' @param weight Edge cost field.
#' @param edges_output `NULL`, `"dissolve"`, `"raw"`, or `"raw.df"`.
#' @param buf Non-negative buffer distance for tiling.
#' @param nrows,ncols Non-negative tile dimensions (`0,0` disables tiling).
#' @param ncores Positive integer workers.
#' @param coef Tile expansion coefficient (`0` or `> 1`).
#' @param knn Positive integer fallback nearest-neighbour count when `coef = 0`.
#'
#' @details
#' The function computes accessibility from each origin to a sequence of task
#' groups, selecting one candidate destination per group using a nearest-neighbour
#' heuristic over network costs.
#'
#' Two execution modes are supported:
#' \enumerate{
#'   \item \strong{Non-tiled mode} (`nrows = 0`, `ncols = 0`): computation is
#'   performed directly on the full network.
#'   \item \strong{Tiled mode}: origins and task candidates are partitioned by
#'   spatial tiles, then each tile is evaluated in parallel.
#' }
#' `coef` controls tile expansion and `knn` controls fallback nearest-neighbour
#' filling for tiles with insufficient task coverage.
#'
#' @return Depends on `edges_output`:
#' \describe{
#'   \item{`NULL`}{A `data.frame` with route costs and selected task IDs/nIDs.}
#'   \item{`"dissolve"`}{An `sf` object (dissolved route geometry by `start_id`).}
#'   \item{`"raw"`}{A list: `list(access = <data.frame>, eID = <sf>)`.}
#'   \item{`"raw.df"`}{A list: `list(access = <data.frame>, eID = <data.frame>)`.}
#' }
#'
#' @examples
#' \dontrun{
#' # Load libraries
#' library(sf)
#' library(raster)
#' library(GISnetwork3D)
#'
#' # Load data from package
#' res <- st_read(
#'   system.file("extdata", "building.gpkg", package = "GISnetwork3D"),
#'   quiet = TRUE)[1:10,]
#'
#' POIs <- st_read(
#'   system.file("extdata", "pois.gpkg", package = "GISnetwork3D"),
#'   quiet = TRUE)[c(1:10, 60:70, 99:109, 110:120, 200:210 ),]
#'
#' ped <- st_read(system.file("extdata", "ped.gpkg", package = "GISnetwork3D"), quiet = TRUE)
#' DTM <- raster(system.file("extdata", "dem.tif", package = "GISnetwork3D"), quiet = TRUE)
#'
#' # Add Z from DTM to POIs
#' POIs <- add_z(x = POIs, y = DTM)
#'
#' #' Split POIs by functional tasks
#' task_pt <- POIs
#' task_pt <- split(POIs, POIs$Class)
#' names(task_pt)
#'
#' # Create network
#' net <- sf_to_net_full_3d(
#'   l = ped,
#'   direction = "Direction",
#'   force.pace = "force.pace",
#'   add.time = "wait.time",
#'   p_slope = 8)
#'
#' # Compute Multi-purpose accessibility
#' access3d_multipurpose(
#'   start_pt = res,
#'   task_pt = task_pt,
#'   net = net,
#'   weight = "time",
#'   nrows = 3, ncols = 4, ncores = 9
#' )
#' }
#' @export

access3d_multipurpose <- function(
    start_pt, task_pt, net, weight, edges_output = NULL,
    buf = 2000, nrows = 0L, ncols = 0L, ncores = 1L, coef = 1.2, knn = 1L) {

  # --- Input validation ---
  validate_weight_in_network_3d(net, weight, arg_net = "net",
                                arg_weight = "weight")
  validate_points_3d(start_pt, "start_pt")
  if (!"id" %in% names(start_pt)) .abort("start_pt must contain column 'id'.")

  validate_nonneg_numeric1(buf, "buf")
  validate_nonneg_integer1(nrows, "nrows")
  validate_nonneg_integer1(ncols, "ncols")
  validate_pos_integer1(ncores, "ncores")
  validate_pos_integer1(knn, "knn")

  if (!(is.null(edges_output) ||
        edges_output %in% c("dissolve", "raw", "raw.df"))) {
    .abort("edges_output must be NULL, 'dissolve', 'raw', or 'raw.df'.") }

  if (!is.numeric(coef) || length(coef) != 1L ||
      is.na(coef) || !(coef == 0 || coef > 1)) {
    .abort("coef must be either 0 or greater than 1.") }

  if(!inherits(task_pt, "list") || length(task_pt) == 0L){
    .abort("task_pt must be a non-empty list of sf POINT objects.")}

  if (any(!vapply(task_pt, inherits, logical(1), what = "sf"))) {
    .abort("Each element in task_pt must be sf.")}

  if (any(!vapply(task_pt, function(x) "id" %in% names(x), logical(1)))) {
    .abort("Each task_pt element must contain column 'id'.")}

  if (!"nID" %in% names(start_pt)) {start_pt <- nearest_node_3d(net, start_pt)}

  # --- Prepare data ---
  # Combine the destination sets
  for (i in seq_along(task_pt)) {
    validate_points_3d(task_pt[[i]], sprintf("task_pt[[%d]]", i))
    if (!"nID" %in% names(task_pt[[i]])) {
      task_pt[[i]] <- nearest_node_3d(net, task_pt[[i]])}
    task_pt[[i]]$cluster <- i
    task_pt[[i]] <- task_pt[[i]][, c("id", "nID", "cluster"), drop = FALSE]
  }
  task_pt <- purrr::reduce(task_pt, rbind)

  # --- Main function implementation ---
  # ## Computation without tiling
  if (nrows == 0L && ncols == 0L) {
    out <- access3d_multipurpose_single_core(
      start_pt = start_pt,
      task_pt = task_pt,
      net = net,
      weight = weight,
      export_ID = TRUE,
      export_nID = TRUE,
      edges_output = edges_output)

    # Trigger warning if there are unreachable origins
    n_bad <- if(is.null(edges_output) || edges_output == "dissolve") {
      length(unique(out$start_id[is.infinite(out$costs)]))
    } else {
      length(unique(out$access$start_id[is.infinite(out$access$costs)])) }

    if (n_bad > 0) {
      warning(
        sprintf("%s: %d origin(s) found no reachable destination.",
                "access3d_multipurpose", n_bad),
        call. = FALSE)}
    return(out) }


  # ## Computation with tiling
  # Split data
  input <- tile_multitasks_od(
    o = start_pt, d = task_pt, buf = buf,
    nrows = nrows, ncols = ncols, coef = coef, knn = knn,
    return_tiles = FALSE, return_pt = TRUE)

  # Set up multi-threading environment
  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::multisession, workers = ncores)

  # Compute Access
  result <- furrr::future_map2(
    input$o, input$d,
    function(oo, dd) {
      if (is.null(oo) || nrow(oo) == 0L ||
          is.null(dd) || nrow(dd) == 0L) return(NULL)

      local_edges_output <- edges_output
      if (!is.null(local_edges_output) &&
          identical(local_edges_output, "raw")) {
        local_edges_output <- "raw.df"}

      access3d_multipurpose_single_core(
        start_pt = oo, task_pt = dd, net = net, weight = weight,
        export_ID = TRUE, export_nID = TRUE, edges_output = local_edges_output)},
    .options = furrr::furrr_options(
      seed = TRUE,
      packages = c("GISnetwork3D", "sf", "igraph")) )

  # ## Prepare Outputs
  if (length(result) == 0L) return(data.frame())

  # ## edges_output = NULL or edges_output = "dissolve"
  if (is.null(edges_output) || edges_output == "dissolve") {
    out <- purrr::reduce(result, rbind)
    out <- out[match(start_pt$id, out$start_id), , drop = FALSE]
    rownames(out) <- NULL

    # Trigger warning if there are unreachable origins
    n_bad <- length(unique(out$start_id[is.infinite(out$costs)]))
    if (n_bad > 0) {
      warning(
        sprintf("%s: %d origin(s) found no reachable destination.",
                "access3d_multipurpose", n_bad),
        call. = FALSE)}
    return(out)}

  # ## edges_output = raw.df or edges_output = "raw"
  out <- list(
    access = purrr::reduce(purrr::map(result, ~.x$access), rbind),
    eID    = purrr::reduce(purrr::map(result, ~.x$eID), rbind))
  out$access <- out$access[match(start_pt$id, out$access$start_id), ,
                           drop = FALSE]
  out$eID <- dplyr::left_join(data.frame(start_id = start_pt$id),
                              out$eID, by = "start_id")

  # Trigger warning if there are unreachable origins
  n_bad <- length(unique(out$access$start_id[is.infinite(out$access$costs)]))
  if (n_bad > 0) {
    warning(
      sprintf("%s: %d origin(s) found no reachable destination.",
              "access3d_multipurpose", n_bad),
      call. = FALSE)}

  if (edges_output == "raw.df") { return(out) }
  if (edges_output == "raw") {
    out$eID <- sf::st_sf(
      out$eID,
      geometry = sf::st_geometry(net$edges)[match(out$eID$eID, net$edges$eID)])
    return(out) }
}


##_____________________________________________________________________________
#' Summarise Multi-Purpose Accessibility Paths on a 3D Network
#'
#' Computes multi-purpose accessibility from each start point to one selected
#' destination per task cluster, and summarises edge-level attributes along the
#' resulting route.
#'
#' @param start_pt An `sf` object with XYZ `POINT` geometry for start locations.
#'   Must contain column `id`. If `nID` is missing, nearest network nodes are
#'   assigned automatically.
#' @param task_pt A non-empty `list` of `sf` XYZ `POINT` objects. Each list
#'   element represents one task cluster and must contain column `id`. If `nID`
#'   is missing, nearest network nodes are assigned automatically.
#' @param net A `network_3d` object.
#' @param geom Logical; if `TRUE`, include dissolved route geometry in output.
#' @param weight Character scalar naming edge-cost field in `net$edges`
#'   (e.g., `"time"`).
#' @param buf Non-negative numeric tile buffer distance.
#' @param nrows Non-negative integer number of tile rows. Set `0` with
#'   `ncols = 0` to disable tiling.
#' @param ncols Non-negative integer number of tile columns. Set `0` with
#'   `nrows = 0` to disable tiling.
#' @param ncores Positive integer number of parallel workers.
#' @param coef Numeric tile-expansion coefficient; must be `0` or `> 1`.
#' @param knn Positive integer fallback nearest-neighbour count used by tiled
#'   OD preparation when `coef = 0`.
#' @param sum_v Character vector of edge fields for simple sums.
#' @param w_sum_v Character vector of edge fields for weighted sums.
#' @param w_sum_w Single edge field used as weight for `w_sum_v`.
#' @param p_sum_v Character vector of edge fields for normalised sums.
#' @param pw_sum_v Character vector of edge fields for weighted-normalised sums.
#' @param p_norm Single edge field used as denominator for normalisation.
#'
#' @details
#' The function computes accessibility from each origin to a sequence of task
#' groups, selecting one candidate destination per group using a nearest-neighbour
#' heuristic over network costs. Besides, attributes over the travelled paths are
#' summarised.
#' If `nrows = 0` and `ncols = 0`, computation runs without tiling.
#' Otherwise, starts/tasks are tiled and processed in parallel.
#'
#' Summary controls:
#' \itemize{
#'   \item `sum_v`: simple sums;
#'   \item `w_sum_v` + `w_sum_w`: weighted sums;
#'   \item `p_sum_v` + `p_norm`: normalized sums;
#'   \item `pw_sum_v` + `p_norm`: weighted-normalized sums.
#' }
#' @return A `data.frame` (if `geom = FALSE`) or an `sf` object (if `geom = TRUE`)
#' with one row per `start_id`, including route cost outputs and requested
#' summary columns.
#'
#' @examples
#' \dontrun{
#' # Load libraries
#' library(sf)
#' library(raster)
#' library(GISnetwork3D)
#'
#' # Load data from package
#' res <- st_read(
#'   system.file("extdata", "building.gpkg", package = "GISnetwork3D"),
#'   quiet = TRUE)[1:10,]
#'
#' POIs <- st_read(
#'   system.file("extdata", "pois.gpkg", package = "GISnetwork3D"),
#'   quiet = TRUE)[c(1:10, 60:70, 99:109, 110:120, 200:210 ),]
#'
#' ped <- st_read(system.file("extdata", "ped.gpkg", package = "GISnetwork3D"), quiet = TRUE)
#' DTM <- raster(system.file("extdata", "dem.tif", package = "GISnetwork3D"), quiet = TRUE)
#'
#' # Add Z from DTM to POIs
#' POIs <- add_z(x = POIs, y = DTM)
#'
#' #' Split POIs by functional tasks
#' task_pt <- POIs
#' task_pt <- split(POIs, POIs$Class)
#' names(task_pt)
#'
#' # Create network
#' net <- sf_to_net_full_3d(
#'   l = ped,
#'   direction = "Direction",
#'   force.pace = "force.pace",
#'   add.time = "wait.time",
#'   p_slope = 8)
#'
#' # Compute Multi-purpose accessibility with path summary
#' access3d_multipurpose_summary(
#'   start_pt = res,
#'   task_pt = task_pt,
#'   net = net,
#'   geom = TRUE,
#'   weight = "time",
#'   nrows = 3, ncols = 4, ncores = 9,
#'   sum_v = c("time", "energy"),
#'   pw_sum_v = c("Crossing", "Staircase"),
#'   p_norm = "len3d"
#' )
#' }
#' @export
access3d_multipurpose_summary <- function(
    start_pt, task_pt, net, geom = FALSE, weight,
    buf = 2000, nrows = 0L, ncols = 0L, ncores = 1L, coef = 1.2, knn = 1L,
    sum_v = NULL, w_sum_v = NULL, w_sum_w = NULL,
    p_sum_v = NULL, pw_sum_v = NULL, p_norm = NULL){

  # --- Input validation ---
  validate_single_logical(geom, "geom")
  validate_weight_in_network_3d(net, weight, arg_net = "net", arg_weight = "weight")

  validate_nonneg_numeric1(buf, "buf")
  validate_nonneg_integer1(nrows, "nrows")
  validate_nonneg_integer1(ncols, "ncols")
  validate_pos_integer1(ncores, "ncores")
  validate_pos_integer1(knn, "knn")

  if (!is.numeric(coef) || length(coef) != 1L ||
      is.na(coef) || !(coef == 0 || coef > 1)) {
    .abort("coef must be either 0 or greater than 1.")}

  validate_points_3d(start_pt, "start_pt")
  if (!"id" %in% names(start_pt)) .abort("start_pt must contain column 'id'.")
  if (!"nID" %in% names(start_pt)) start_pt <- nearest_node_3d(net, start_pt)

  if (!is.list(task_pt) || length(task_pt) == 0L) {
    .abort("task_pt must be a non-empty list of sf POINT objects.")
  }
  if (any(!vapply(task_pt, inherits, logical(1), what = "sf"))) {
    .abort("Each element in task_pt must be an sf object.")
  }
  if (any(!vapply(task_pt, function(x) "id" %in% names(x), logical(1)))) {
    .abort("Each task_pt element must contain column 'id'.")
  }

  edge_cols <- names(net$edges)

  if (!is.null(sum_v) && (!is.character(sum_v) || any(!sum_v %in% edge_cols))) {
    .abort("sum_v must be NULL or valid edge columns.")
  }
  if (!is.null(w_sum_v) && (!is.character(w_sum_v) || any(!w_sum_v %in% edge_cols))) {
    .abort("w_sum_v must be NULL or valid edge columns.")
  }
  if (!is.null(p_sum_v) && (!is.character(p_sum_v) || any(!p_sum_v %in% edge_cols))) {
    .abort("p_sum_v must be NULL or valid edge columns.")
  }
  if (!is.null(pw_sum_v) && (!is.character(pw_sum_v) || any(!pw_sum_v %in% edge_cols))) {
    .abort("pw_sum_v must be NULL or valid edge columns.")
  }
  if (!is.null(w_sum_w) && (!is.character(w_sum_w) || length(w_sum_w) != 1L || !w_sum_w %in% edge_cols)) {
    .abort("w_sum_w must be NULL or one valid edge column.")
  }
  if (!is.null(p_norm) && (!is.character(p_norm) || length(p_norm) != 1L || !p_norm %in% edge_cols)) {
    .abort("p_norm must be NULL or one valid edge column.")
  }

  if (!is.null(w_sum_v) != !is.null(w_sum_w)) {
    .abort("w_sum_v and w_sum_w must be both provided or both NULL.")
  }
  if (!is.null(p_sum_v) && is.null(p_norm)) {
    .abort("p_norm is required when p_sum_v is provided.")
  }
  if (!is.null(pw_sum_v) && is.null(p_norm)) {
    .abort("p_norm is required when pw_sum_v is provided.")
  }
  if (!is.null(p_norm) && is.null(p_sum_v) && is.null(pw_sum_v)) {
    .abort("At least one of p_sum_v or pw_sum_v is required when p_norm is provided.")
  }

  # Prepare task table
  for (i in seq_along(task_pt)) {
    validate_points_3d(task_pt[[i]], sprintf("task_pt[[%d]]", i))
    if (!"nID" %in% names(task_pt[[i]])) task_pt[[i]] <- nearest_node_3d(net, task_pt[[i]])
    task_pt[[i]]$cluster <- i
    task_pt[[i]] <- task_pt[[i]][, c("id", "nID", "cluster"), drop = FALSE]
  }
  task_pt <- purrr::reduce(task_pt, rbind)

  # --- Main function implementation ---
  # ## Compute access without tiling
  if (nrows == 0L && ncols == 0L) {
    return(access3d_multipurpose_summary_single_core(
      start_pt = start_pt,
      task_pt = task_pt,
      net = net,
      geom = geom,
      weight = weight,
      sum_v = sum_v,
      w_sum_v = w_sum_v, w_sum_w = w_sum_w,
      p_sum_v = p_sum_v, pw_sum_v = pw_sum_v, p_norm = p_norm))}

  # ## Compute access with tiling
  # Split data
  input <- tile_multitasks_od(
    o = start_pt, d = task_pt, buf = buf,
    nrows = nrows, ncols = ncols,
    coef = coef, knn = knn,
    return_tiles = FALSE, return_pt = TRUE
  )

  # Set up multi-threading environment
  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::multisession, workers = ncores)

  # Compute Access
  result <- furrr::future_map2(
    input$o, input$d,
    function(x, y) {
      if (is.null(x) || nrow(x) == 0L || is.null(y) || nrow(y) == 0L) return(NULL)

      access3d_multipurpose_summary_single_core(
        start_pt = x, task_pt = y, net = net, geom = geom, weight = weight,
        sum_v = sum_v, w_sum_v = w_sum_v, w_sum_w = w_sum_w,
        p_sum_v = p_sum_v, pw_sum_v = pw_sum_v, p_norm = p_norm)
    },
    .options = furrr::furrr_options(
      seed = TRUE,
      packages = c("igraph", "GISnetwork3D", "sf")) )

  # ## Export
  if (length(result) == 0L) return(if (isTRUE(geom)) start_pt[0, ] else data.frame())
  result <- purrr::reduce(result, rbind)
  result <- result[match(start_pt$id, result$start_id), , drop = FALSE]
  rownames(result) <- NULL

  # Trigger warning if there are unreachable origins
  n_bad <- length(unique(result$start_id[is.infinite(result$costs)]))
  if (n_bad > 0) {
    warning(
      sprintf("%s: %d origin(s) found no reachable destination.",
              "access3d_multipurpose_summary", n_bad),
      call. = FALSE)}

  return(result) }


##_____________________________________________________________________________
#' Extract edge IDs for shortest multi-stop paths in a 3D network
#'
#' Computes shortest paths between consecutive nodes within each path group and
#' returns traversed edge IDs.
#'
#' @param net A `network_3d` object or an `igraph` object.
#' @param nodes Either:
#' \itemize{
#'   \item a character vector of node IDs (treated as one path group), or
#'   \item a data.frame / sf object containing columns `id` and `nID`.
#' }
#' @param mode Direction of movement: `"out"` or `"in"`.
#' @param weight Character scalar naming edge-weight field.
#' @param output Either `"list"` or `"df"`.
#'
#' @details
#' If `nodes` is a character vector, all nodes are treated as one path group
#' (`id = 1`). For grouped inputs (`id`, `nID`), shortest paths are computed
#' between consecutive node pairs within each `id`.
#'
#' @return Depends on `output`:
#' \describe{
#'   \item{`"list"`}{Named list of edge-ID vectors by path group.}
#'   \item{`"df"`}{Data frame with columns `path_id` and `eID`.}
#' }
#'
#' @examples
#' \dontrun{
#' # Load data from package
#' library(GISnetwork3D)
#'
#' # Load network data from package
#' ped <- st_read(system.file("extdata", "ped.gpkg", package = "GISnetwork3D"), quiet = TRUE)
#'
#' # Create network
#' net <- sf_to_net_full_3d(
#'   l = ped,
#'   direction = "Direction",
#'   force.pace = "force.pace",
#'   add.time = "wait.time",
#'   p_slope = 8)
#'
#' # Create a sequence of nodes
#' nodes <- c("n2691", "n2614", "n3029", "n155", "n3368", "n125", "n2691")
#'
#' # Get the sequence of edges indices
#' path3d_multistops_get_eID(net = net,
#'                           nodes = nodes,
#'                           mode = "out",
#'                           weight = "time",
#'                           output = "df")
#' }
#' @export
path3d_multistops_get_eID <- function(
    net, nodes, mode = c("out", "in"), weight, output = c("list", "df")) {

  # --- Input validation ---
  # Validate Inputs
  mode <- match.arg(mode)
  output <- match.arg(output)

  if (!is.character(weight) || length(weight) != 1L || is.na(weight)) {
    stop("weight must be a single character string.")}

  if (inherits(net, "network_3d")) {
    validate_weight_in_network_3d(net, weight, arg_net = "net", arg_weight = "weight")
    net <- igraph::graph_from_data_frame(
      d = sf::st_drop_geometry(net$edges),
      directed = TRUE,
      vertices = sf::st_drop_geometry(net$nodes)
    )
  } else if (inherits(net, "igraph")) {
    if (!weight %in% igraph::edge_attr_names(net)) {
      .abort(sprintf("Weight attribute '%s' not found in igraph edges.", weight))
    }
  } else {
    .abort("net must be a 'network_3d' or 'igraph' object.")
  }

  # Prepare nodes in data frame format
  if (inherits(nodes, "sf")) nodes <- sf::st_drop_geometry(nodes)

  if (is.character(nodes)) {
    nodes <- data.frame(id = 1L, nID = nodes, stringsAsFactors = FALSE)
  } else if (is.data.frame(nodes)) {
    if (!all(c("id", "nID") %in% names(nodes))) {
      .abort("nodes must contain columns 'id' and 'nID'.") }
    nodes <- nodes[, c("id", "nID"), drop = FALSE]
    } else {
      .abort("nodes must be a character vector, data.frame, or sf object.") }

  # Consecutive OD pairs within each id
  nodes <- nodes |>
    dplyr::group_by(.data$id) |>
    dplyr::mutate(o_node = .data$nID,
                  d_node = dplyr::lead(.data$nID)) |>
    dplyr::filter(!is.na(.data$d_node)) |>
    dplyr::select(.data$id, .data$o_node, .data$d_node) |>
    dplyr::ungroup()

  if (nrow(nodes) == 0L) {
    return(
      if (output == "list") {list()
      } else {
          data.frame(id = integer(0), path_id = character(0), eID = character(0))}) }

  nodes$path_id <- paste0(nodes$o_node, "->", nodes$d_node)

  # Get a unique node ID to extract eID
  unique_nodes <- unique(nodes[c("o_node", "d_node", "path_id")])
  unique_nodes$unique_id <- seq_len(nrow(unique_nodes))

  # --- Main function implementation ---
  # Get eID
  eid_list <- path3d_pair_od_get_eid(
    net = net,
    o_node = unique_nodes$o_node,
    d_node = unique_nodes$d_node,
    mode = mode,
    weight = weight,
    output = "df",
    o_id = unique_nodes$unique_id
  )
  eid_list$path_id <- unique_nodes$path_id[eid_list$o_id]

  # Prepare results
  result <- dplyr::left_join(
    nodes[c("id", "path_id")],
    eid_list[c("eID", "path_id")],
    by = "path_id",
    relationship = "many-to-many")

  # Trigger warning if paths are not returned
  n_disc <- length(unique(result$id[is.na(result$eID)]))
  if (n_disc > 0L) {
    warning(
      sprintf("%d path(s) is/are disconnected, please check the input.", n_disc),
      call. = FALSE)}

  # --- Export ---
  if (output == "list") return(split(result$eID, result$id))
  result[, c("id", "path_id", "eID"), drop = FALSE] }


##_____________________________________________________________________________
#' Extract edges for shortest multi-stop paths in a 3D network
#'
#' Computes shortest multi-stop paths and exports traversed edges.
#'
#' @param net A `network_3d` object.
#' @param nodes Either a character vector of node IDs, or a data.frame / sf
#'   object containing columns `id` and `nID`.
#' @param mode Direction of movement: `"out"` or `"in"`.
#' @param weight Character scalar naming edge-weight field in `net$edges`.
#' @param ncores Positive integer number of parallel workers.
#' @param tasks Positive integer number of chunks for parallel processing.
#' @param output One of `"eID"`, `"df"`, `"raw"`, or `"dissolve"`.
#'
#' @details
#' Node groups are split into `tasks` chunks and processed in parallel.
#' For each group, shortest paths are computed between consecutive stops and
#' edge IDs are extracted, then joined back to network edge attributes/geometry.
#'
#' @return Depends on `output`:
#' \describe{
#'   \item{`"eID"`}{Data frame with columns `id`, `path_id`, `eID`.}
#'   \item{`"df"`}{Data frame of traversed edge attributes, `id`, `path_id`.}
#'   \item{`"raw"`}{sf object of traversed edges, `id`, `path_id`.}
#'   \item{`"dissolve"`}{sf object of dissolved lines by `id`.}
#' }
#'
#' @examples
#' \dontrun{
#' # Load data from package
#' library(GISnetwork3D)
#'
#' # Load network data from package
#' ped <- st_read(system.file("extdata", "ped.gpkg", package = "GISnetwork3D"), quiet = TRUE)
#'
#' # Create network
#' net <- sf_to_net_full_3d(
#'   l = ped,
#'   direction = "Direction",
#'   force.pace = "force.pace",
#'   add.time = "wait.time",
#'   p_slope = 8)
#'
#' # Create a sequence of nodes
#' nodes <- c("n2691", "n2614", "n3029", "n155", "n3368", "n125", "n2691")
#'
#' # Get the sequence of edges
#' path3d_multistops_get_edges(net = net,
#'                             nodes = nodes,
#'                             mode = "out",
#'                             weight = "time",
#'                             output = "df")
#' }
#' @export
path3d_multistops_get_edges <- function(
    net, nodes, mode = c("out", "in"), weight, ncores = 4L, tasks = 4L,
    output = c("raw", "eID", "df", "dissolve")) {

  # --- Input validation ---
  mode <- match.arg(mode)
  output <- match.arg(output)
  validate_weight_in_network_3d(net, weight, arg_net = "net", arg_weight = "weight")
  validate_pos_integer1(ncores, "ncores")
  validate_pos_integer1(tasks, "tasks")

  # Prepare nodes in data frame format
  if (inherits(nodes, "sf")) nodes <- sf::st_drop_geometry(nodes)

  if (is.character(nodes)) {
    nodes <- data.frame(id = 1L, nID = nodes, stringsAsFactors = FALSE)
  } else if (is.data.frame(nodes)) {
    if (!all(c("id", "nID") %in% names(nodes))) {
      stop("nodes must contain columns 'id' and 'nID'.", call. = FALSE)
    }
    nodes <- nodes[, c("id", "nID"), drop = FALSE]
  } else {
    .abort("nodes must be a character vector, data.frame, or sf object.")
  }

  # Get the node list
  nodes <- nodes |>
    dplyr::group_by(.data$id) |>
    dplyr::mutate(
      o_node = .data$nID,
      d_node = dplyr::lead(.data$nID)) |>
    dplyr::filter(!is.na(.data$d_node)) |>
    dplyr::select(.data$id, .data$o_node, .data$d_node) |>
    dplyr::ungroup()

  if (nrow(nodes) == 0L) {
    return(if (output == "raw" || output == "dissolve") {
      net$edges[0, ]
    } else {
        data.frame()}) }

  nodes$path_id <- paste0(nodes$o_node, "->", nodes$d_node)

  # Get a unique node ID to extract eID
  unique_nodes <- unique(nodes[c("o_node", "d_node", "path_id")])
  unique_nodes$unique_id <- seq_len(nrow(unique_nodes))

  # --- Main function implementation ---
  # Extract pahts
  # Get eID
  eid_list <- path3d_pair_od_get_edges(
    net = net,
    o_node = unique_nodes$o_node, d_node = unique_nodes$d_node,
    mode = mode, weight = weight, o_id = unique_nodes$unique_id,
    ncores = ncores, tasks = tasks, output = "eID")
  eid_list$path_id <- unique_nodes$path_id[eid_list$o_id]

  # Prepare results
  result <- dplyr::left_join(
    nodes[c("id", "path_id")],
    eid_list[c("eID", "path_id")],
    by = "path_id",
    relationship = "many-to-many")

  # Trigger warning if paths are not returned
  n_disc <- length(unique(result$id[is.na(result$eID)]))
  if (n_disc > 0L) {
    warning(sprintf("%d path(s) is/are disconnected, please check the input.", n_disc),
            call. = FALSE) }

  # --- Export ---
  if (output == "eID") return(result[, c("id", "path_id", "eID"), drop = FALSE])

  if ("id" %in% names(net$edges)) {
    net$edges <- dplyr::select(net$edges, -.data$id)
    warning("`id` exists in net$edges and is overridden in output.", call. = FALSE)
  }

  if (output == "df") {
    out <- cbind(
      result[c("id", "path_id")],
      sf::st_drop_geometry(net$edges[match(result$eID, net$edges$eID), , drop = FALSE]))
    return(out)
  }

  if (output == "raw") {
    out <- cbind(
      as.matrix(result[c("id", "path_id")]),
      net$edges[match(result$eID, net$edges$eID), , drop = FALSE])
    return(out)}

  # dissolve by id
  edges <- cbind(
    as.matrix(result[c("id", "path_id")]),
    net$edges[match(result$eID, net$edges$eID), "eID", drop = FALSE])
  edges <- sfheaders::sf_to_df(edges, fill = TRUE)
  edges <- sfheaders::sf_linestring(
    edges[, c("id", "path_id", "eID", "x", "y", "z")],
    x = "x", y = "y", z = "z",
    linestring_id = "id", keep = TRUE)
  sf::st_crs(edges) <- sf::st_crs(net$edges)

  if(is.numeric(unique(result$id))) edges$id <- as.numeric(edges$id)
  if(is.integer(unique(result$id))) edges$id <- as.integer(edges$id)

  sf::st_sf(
    data.frame(id = unique(result$id)),
    geometry = sf::st_geometry(edges)[match(unique(result$id), edges$id)])
  }


##_____________________________________________________________________________
#' Compute 3D Network Catchments for Multiple Origins
#'
#' Identifies reachable nodes/edges/geometries within a network cost threshold
#' for each origin point in a 3D network.
#'
#' @param o An `sf` object with XYZ `POINT` geometry representing origins.
#' @param net A `network_3d` object.
#' @param mode Directionality: `"out"`, `"in"`, or `"both"`.
#' @param weight Character scalar naming edge cost field in `net$edges`.
#' @param threshold Non-negative numeric cost threshold.
#' @param search_dist Non-negative numeric Euclidean search distance for tiled
#' @param output One of `"convex_hull"`, `"df"`, or `"point"`.
#' @param ncores Positive integer number of parallel workers.
#' @param nrows Positive integer number of tile rows.
#' @param ncols Positive integer number of tile columns.
#'
#' @details
#' For each origin, this function computes reachable network elements whose
#' least-cost is no greater than `threshold`.
#'
#' The function:
#' \enumerate{
#'   \item Assigns nearest network node IDs (`nID`) to origins if missing.
#'   \item Tiles origins against network nodes using `search_dist`.
#'   \item Builds per-tile subset networks.
#'   \item Runs catchment computation in parallel and merges outputs.
#' }
#'
#' @return Depending on `output`:
#' \describe{
#'   \item{`"df"`}{A `data.frame` of reachable node IDs by origin.}
#'   \item{`"point"`}{An `sf` POINT object of reachable nodes by origin.}
#'   \item{`"ConvexHull"`}{An `sf` polygon object of convex hull catchments by origin.}
#' }
#'
#' @examples
#' \dontrun{
#' # Load data from package
#' library(GISnetwork3D)
#'
#' # Load data from package
#' # Import residential buildings
#' res <- st_read(
#'   system.file("extdata", "building.gpkg", package = "GISnetwork3D"),
#'   quiet = TRUE)[c(1,50),]
#'
#' # Import pedestrian network
#' ped <- st_read(
#'   system.file("extdata", "ped.gpkg", package = "GISnetwork3D"),
#'   quiet = TRUE)
#'
#' # Create network
#' net <- sf_to_net_full_3d(
#'   l = ped,
#'   direction = "Direction",
#'   force.pace = "force.pace",
#'   add.time = "wait.time",
#'   p_slope = 8)
#'
#' # Get the catchment area (5 minute) from each residential buildings
#' catch <- catchment3d(o = res,
#'                      net = net,
#'                      mode = "out",
#'                      weight = "time",
#'                      threshold = 300,
#'                      search_dist = 1000,
#'                      output = "convex_hull")
#'
#' plot(catch) + points(res, add = TRUE)
#'
#' # Plot the catchment and the residential buildings
#' plot(catch, reset = FALSE, col = c("blue", "green"))
#' plot(st_geometry(res),
#'      pch = 21, cex = 2, col = "black", bg = c("blue", "green"), add = TRUE)
#' }
#' @export
catchment3d <- function(
    o, net, mode = c("out", "in", "both"), weight, threshold, search_dist,
    output = c("convex_hull", "df", "point"),
    ncores = 4L, nrows = 2L, ncols = 2L) {

  # --- Input validation ---
  mode <- match.arg(mode)
  output <- match.arg(output)
  validate_points_3d(o, "o")
  validate_weight_in_network_3d(net, weight, arg_net = "net", arg_weight = "weight")
  validate_nonneg_numeric1(threshold, "threshold")
  validate_nonneg_numeric1(search_dist, "search_dist")
  validate_pos_integer1(ncores, "ncores")
  validate_pos_integer1(nrows, "nrows")
  validate_pos_integer1(ncols, "ncols")

  # Assign nearest nodes if missing
  if (!"nID" %in% names(o)) o <- nearest_node_3d(net, o)
  o$id <- seq_len(nrow(o))

  # --- Main function implementation ---
  input_data <- tile_od(
    o = o,
    d = net$nodes,
    buf = search_dist,
    nrows = nrows,
    ncols = ncols,
    return_pt = FALSE,
    return_tiles = FALSE)

  subset_net <- lapply(input_data$d, function(dd) {
    if (is.null(dd) || nrow(dd) == 0L) return(NULL)
    subset_net_3d(net = net, v = dd$nID, exact = FALSE, output = "network_3d")})

  # Parallel plan (restore on exit)
  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::multisession, workers = ncores)

  result_list <- furrr::future_pmap(
    list(input_data$o, input_data$d, subset_net),
    function(oo, dd, nn) {
      if (is.null(oo) || nrow(oo) == 0L ||
          is.null(dd) || nrow(dd) == 0L || is.null(nn)) {
        return(NULL) }

      out <- catchment3d_single_core(
        o = oo,
        d = dd,
        net = nn,
        mode = mode,
        weight = weight,
        threshold = threshold,
        output = output)
      return(out)
    },
    .options = furrr::furrr_options(
      seed = TRUE, packages = c("igraph", "sf", "sfheaders", "GISnetwork3D")) )

  result_list <- purrr::compact(result_list)
  if (length(result_list) == 0L) {
    if (output == "df") return(data.frame(id = integer(0), nID = character(0)))
    if (output == "point") return(net$nodes[0, c("nID"), drop = FALSE])
    if (output == "convex_hull") {
      return(sf::st_sf(
        id = integer(0),
        geometry = sf::st_sfc(crs = sf::st_crs(net$nodes))
      )) }
    }

  result <- purrr::reduce(result_list, rbind)
  result <- result[order(result$id), , drop = FALSE]
  rownames(result) <- NULL
  result}



