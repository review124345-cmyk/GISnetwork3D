##_____________________________________________________________________________
#' Compute paired OD accessibility (single-core backend)
#'
#' Computes minimum generalised cost from each origin to destination set, and
#' availability within a threshold.
#'
#' @param net A network object accepted by [ODM3d()].
#' @param o Character vector of origin node IDs (`nID`).
#' @param d Character vector of destination node IDs (`nID`).
#' @param mode Character: `"out"`, `"in"`, or `"both"`.
#' @param weight Character name of edge-weight field used by shortest paths.
#' @param threshold Numeric scalar cutoff for availability accumulation.
#' @param avai_w Optional numeric vector of destination weights; default is 1.
#' @keywords internal
#'
#' @noRd
access3d_single_core = function(net, o, d, mode = "out", weight, threshold = 600,
                                avai_w = NULL){
  # --- Main function implementation ---
  # Calculate the ODM (Origin-Destination Matrix)
  odm <- switch(
    mode,
    "out"  = odm3d(net = net, o = o, d = d, mode = "out", weight = weight),
    "in"   = t(odm3d(net = net, o = d, d = o, mode = "out", weight = weight)),
    "both" = odm3d(net = net, o = o, d = d, mode = "out", weight = weight) +
      t(odm3d(net = net, o = d, d = o, mode = "out", weight = weight))
  )

  odm[is.na(odm)] <- Inf

  # Assign weights for availability computation if `avaiW` is NULL
  if (is.null(avai_w)) { avai_w <- rep(1, length(d)) }

  # --- Summarise the ODM ---
  result       <- data.frame(o_id = seq_along(o), o_node = o,
                             d_id = NA, d_node = NA, costs = NA)
  result$costs <- apply(odm, 1, FUN = min, na.rm = TRUE)
  result$d_id   <- apply(odm, 1, which.min)
  result$d_node <- d[result$d_id]
  result$avai  <- apply(odm, MARGIN = 1,
                        function(x) sum(as.integer(x<=threshold) * avai_w))

  # --- Export ---
  return(result)
  }

##_____________________________________________________________________________
#' Compute Spatial Accessibility and Edge Attribute Summaries on a 3D Network with Single core
#'
#' Internal combined wrapper:
#' 1) compute nearest destination + availability,
#' 2) summarize edge attributes along the corresponding shortest paths.
#'
#' @param net `network_3d`.
#' @param o Origins (`nID` character vector or `sf` with `nID`).
#' @param d Destinations (`nID` character vector or `sf` with `nID`).
#' @param mode `"out"`, `"in"`, `"both"`.
#' @param weight Edge weight field.
#' @param threshold Availability threshold.
#' @param avai_w Optional destination weights.
#' @param geom Return geometry if `TRUE`.
#' @param sum_v,w_sum_v,w_sum_w,p_sum_v,pw_sum_v,p_norm Summary controls.
#' @param both_split Logical; split out/return summaries when `mode = "both"`.
#'
#' @return `data.frame` or `sf` (if `geom = TRUE`).
#' @keywords internal
#' @noRd
access3d_summary_single_core <- function(
    net, o, d, mode = "out", weight, threshold, avai_w = NULL,
    geom = TRUE,
    sum_v = NULL,
    w_sum_v = NULL, w_sum_w = NULL,
    p_sum_v = NULL, pw_sum_v = NULL, p_norm = NULL,
    both_split = FALSE) {

  # Extract nID for o and d
  if(inherits(o, "sf")){o = o$nID}
  if(inherits(d, "sf")){d = d$nID}

  # --- Compute access ---
  od_pair <- access3d_single_core(
    net = net, o = o, d = d, mode = mode, weight = weight,
    threshold = threshold, avai_w = avai_w)

  # --- Summarise Path Attributes ---
  path_summary <- path3d_pair_od_summary_single_core(
    net = net,
    o_node = od_pair$o_node,
    d_node = od_pair$d_node,
    mode = mode,
    weight = weight,
    o_id = od_pair$o_id,
    geom = geom,
    sum_v = sum_v,
    w_sum_v = w_sum_v, w_sum_w = w_sum_w,
    p_sum_v = p_sum_v, pw_sum_v = pw_sum_v, p_norm = p_norm,
    both_split = both_split
  )
  result <- dplyr::left_join(path_summary, od_pair, by = "o_id")
  result <- result[, unique(c(names(od_pair), names(path_summary))),
                   drop = FALSE]
  return(result)}

##_____________________________________________________________________________
## Shortest-path edge extraction helpers
#' Get shortest-path edges from one origin to many destinations
#'
#' @param graph igraph object.
#' @param o_node Single origin node ID.
#' @param d_node Character vector of destination node IDs.
#' @param mode `"out"` or `"in"`.
#' @param weight Numeric weight vector passed to igraph.
#' @param e_seq If `TRUE`, return igraph edge indices; else return edge `eID`.
#'
#' @return List with `o_node`, `d_node`, `e_id` expanded to one row per traversed edge.
#' @keywords internal
get_paths_o2m <- function(graph, o_node, d_node, mode = "out", weight, e_seq = FALSE){

  # Get the shortest paths between each from O to Many D
  paths <- suppressWarnings(
    igraph::shortest_paths(
      graph,
      from    = o_node,
      to      = d_node,
      mode    = mode,
      weights = weight,
      output  = "epath")$epath)

  # Number of edges per destination path
  lens <- lengths(paths)

  # Keep only reachable destinations
  keep <- lens > 0L
  if (!any(keep)) {
    return(list(o_node = NULL, d_node = NULL, e_id = NULL))}

  paths  <- paths[keep]
  lens   <- lens[keep]
  d_kept <- d_node[keep]

  # For mode = "in", reverse edge order within each path
  # so sequence direction is consistent with traversal output needs

  if (mode == "in"){
    seq_order <- order(rep(seq_along(d_kept), lens),
                       unlist(Map(seq, lens, 1, -1)))
    path_ids  <- unlist(paths, use.names = FALSE)[seq_order]
  } else {
    path_ids  <- unlist(paths, use.names = FALSE)
  }

  # Return edge sequence indices or graph eID
  e_id <- if (isTRUE(e_seq)) {
    path_ids
  } else {
    igraph::edge_attr(graph, "eID", index = path_ids) }

  # Export
  return(list(o_node = rep.int(o_node, length(path_ids)),
              d_node = rep.int(d_kept, lens), e_id = e_id))
  }

##_____________________________________________________________________________
#' Optimised paired OD shortest-path edge extraction
#'
#' Computes shortest paths for paired OD vectors, optimized by grouping on
#' duplicated destinations.
#'
#' @param net `igraph` or `network_3d`.
#' @param o_node,d_node Character vectors of equal length.
#' @param mode `"out"` or `"in"`.
#' @param weight Edge weight field name.
#' @param output `"list"` or `"df"`.
#' @param o_id Optional IDs; default `seq_along(o_node)`.
#' @param e_seq If `TRUE`, return igraph edge indices instead of `eID`.
#'
#' @return List (per OD pair) or long data frame with columns `o_id`, `e_id`.
#' @keywords internal
#' @noRd
path3d_pair_od_get_eid_opt <- function(
    net, o_node, d_node, mode = "out", weight,
    output = "list", o_id = NULL, e_seq = FALSE) {

  # Define `o_id` if not provided
  if (is.null(o_id)) {o_id <- seq_along(o_node)}

  # Create network graph
  if (inherits(net, "network_3d")) {
    net <- igraph::graph_from_data_frame(
      d = sf::st_drop_geometry(net$edges),
      directed = TRUE,
      vertices = sf::st_drop_geometry(net$nodes))}
  # Get weight
  weight <- igraph::edge_attr(net, weight)

  # --- Optimise OD pairs ---
  # Get unique OD pairs and group them by d_node
  unique_pairs <- dplyr::distinct(data.frame(o_node = o_node, d_node = d_node))
  unique_pairs <- split(unique_pairs, unique_pairs$d_node)

  # --- Find Shortest Paths ---
  paths <- purrr::map(unique_pairs, function(df) {
    get_paths_o2m(
      graph = net,
      o_node = unique(df$d_node),
      d_node = df$o_node,
      mode = if (mode == "out") "in" else "out",
      weight = weight,
      e_seq = e_seq)})

  paths <- data.frame(
    o_node = unlist(purrr::map(paths, "d_node"), use.names = FALSE),
    d_node = unlist(purrr::map(paths, "o_node"), use.names = FALSE),
    e_id   = unlist(purrr::map(paths, "e_id"), use.names = FALSE))

  # Prepare Result
  if(nrow(paths)>0){
    result <- data.frame(o_id = o_id, o_node = o_node, d_node = d_node)
    result <- dplyr::left_join(result, paths, by = c("o_node", "d_node"),
                               relationship = "many-to-many")
  } else {
    result = data.frame(o_id   = o_id,
                        o_node = o_node,
                        d_node = d_node,
                        e_id   = NA) }
  # Export
  switch(output,
         "df"   = return(result[c("o_id", "e_id")]),
         "list" = return(split(result$e_id, result$o_id))) }


##_____________________________________________________________________________
#' Summarise edge attributes along paired OD shortest paths (single-core)
#'
#' @param net `network_3d`.
#' @param o_node,d_node Paired node ID vectors.
#' @param mode `"out"`, `"in"`, `"both"`.
#' @param weight Edge weight field.
#' @param o_id Optional route IDs.
#' @param geom If `TRUE`, return dissolved route geometry by `o_id`.
#' @param sum_v,w_sum_v,w_sum_w,p_sum_v,pw_sum_v,p_norm Summary controls.
#' @param both_split If `TRUE` and `mode = "both"`, split out/return summaries.
#'
#' @return `data.frame` or `sf`.
#' @keywords internal
#' @noRd
path3d_pair_od_summary_single_core <- function(
    net, o_node, d_node, mode = "out", weight, o_id = NULL, geom = TRUE,
    sum_v = NULL,
    w_sum_v = NULL, w_sum_w = NULL,
    p_sum_v = NULL, pw_sum_v = NULL, p_norm = NULL,
    both_split = FALSE) {

  # Define `o_id` if not provided
  if (is.null(o_id)) {o_id <- seq_along(o_node)}

  # Create network graph
  if(isTRUE(geom)){
    edges <- net$edges["eID"]}

  graph <- igraph::graph_from_data_frame(
    d = sf::st_drop_geometry(net$edges)[c("FROM","TO","eID",weight)],
    directed = TRUE,
    vertices = sf::st_drop_geometry(net$nodes))
  net   <- sf::st_drop_geometry(net$edges)

  # --- Get the edge sequences of the shortest paths ---
  if (mode == "both") {
    paths_out <- path3d_pair_od_get_eid_opt(
      net = graph, o_node = o_node, d_node = d_node, mode = "out",
      weight = weight, output = "df", o_id = o_id, e_seq = TRUE)

    paths_in <- path3d_pair_od_get_eid_opt(
      net = graph, o_node = o_node, d_node = d_node, mode = "in",
      weight = weight, output = "df", o_id = o_id, e_seq = TRUE)

    paths_out$leg_seq <- 1L
    paths_in$leg_seq <- 2L
    paths_out$step_seq <- seq_len(nrow(paths_out))
    paths_in$step_seq <- seq_len(nrow(paths_in)) + nrow(paths_out)

    paths <- rbind(paths_out, paths_in)
    ord <- order(paths$o_id, paths$leg_seq, paths$step_seq)

    if (both_split) {
      paths <- paths[ord, c("o_id", "e_id", "leg_seq"), drop = FALSE]
      result = data.frame(o_id = rep(o_id, each = 2),
                          leg_seq = rep(c(1,2), length(o_id)))
    } else {
      paths <- paths[ord, c("o_id", "e_id"), drop = FALSE]
      paths$leg_seq <- 1
      result = data.frame(o_id = o_id, leg_seq = 1) }

  } else {
    paths <- path3d_pair_od_get_eid_opt(
      net = graph, o_node = o_node, d_node = d_node, mode = mode,
      weight = weight, output = "df", o_id = o_id, e_seq = TRUE)
    paths$leg_seq <- 1
    result = data.frame(o_id = o_id, leg_seq = 1) }

  # --->>> Path Summary <<<---
  # --- Simple Sum ---
  if(!is.null(sum_v)){
    tmp    <- cbind(
      paths[c("o_id", "leg_seq")],
      net[paths$e_id, sum_v, drop = FALSE])
    tmp    <- stats::aggregate(. ~ o_id + leg_seq, data = tmp, FUN = sum)
    result <- dplyr::left_join(result, tmp, by = c("o_id", "leg_seq"))}

  # --- Weighted Sum ---
  if(!is.null(w_sum_v)){
    tmp    <- cbind(
      paths[c("o_id", "leg_seq")],
      net[paths$e_id, w_sum_v, drop = FALSE] * net[paths$e_id, w_sum_w])
    tmp    <- stats::aggregate(. ~ o_id + leg_seq, data = tmp, FUN = sum)
    names(tmp)[-(1:2)] <- paste0("w_", names(tmp)[-(1:2)])
    result <- dplyr::left_join(result, tmp, by = c("o_id", "leg_seq"))}

  # --- Normalised sums ---
  if (!is.null(p_sum_v) && !is.null(p_norm)) {
    tmp          <- cbind(paths[c("o_id", "leg_seq")],
                          net[paths$e_id, c(p_sum_v, p_norm)])
    tmp          <- stats::aggregate(. ~ o_id + leg_seq, data = tmp, FUN = sum)
    tmp[p_sum_v] <- tmp[p_sum_v] / tmp[[p_norm]]
    tmp          <- tmp[,-which(names(tmp)==p_norm)]
    names(tmp)[-(1:2)] <- paste0("p_", names(tmp)[-(1:2)])
    result <- dplyr::left_join(result, tmp, by = c("o_id", "leg_seq"))}

  # --- Weighted Normalised sums ---
  if (!is.null(pw_sum_v) && !is.null(p_norm)) {
    tmp           <- cbind(paths[c("o_id", "leg_seq")],
                           net[paths$e_id, c(pw_sum_v, p_norm)])
    tmp[pw_sum_v] <- tmp[pw_sum_v] * tmp[[p_norm]]
    tmp           <- stats::aggregate(. ~ o_id + leg_seq, data = tmp, FUN = sum)
    tmp[pw_sum_v] <- tmp[pw_sum_v] / tmp[[p_norm]]
    tmp           <- tmp[,-which(names(tmp)==p_norm)]
    names(tmp)[-(1:2)] <- paste0("pw_", names(tmp)[-(1:2)])
    result <- dplyr::left_join(result, tmp, by = c("o_id", "leg_seq"))}

  # --->>> Export <<<---
  # Export with geometry
  if(isTRUE(geom)){
    tmp         <- cbind(edges[paths$e_id,], paths)
    tmp$geom_id <- paste(tmp$o_id, tmp$leg_seq)
    tmp <- sfheaders::sf_to_df(tmp, fill = TRUE)
    tmp <- sfheaders::sf_linestring(
      tmp, x = "x", y = "y", z = "z", linestring_id = "geom_id", keep = TRUE)
    sf::st_crs(tmp) <- sf::st_crs(edges)
    result = sf::st_set_geometry(result, sf::st_geometry(
      edges[(nrow(edges)+1):(nrow(edges)+nrow(result)),]))
    sf::st_geometry(result)[
      match(tmp$geom_id, paste(result$o_id, result$leg_seq))] <-
      sf::st_geometry(tmp)
    return(result) }

  # Export without geometry
  return(result) }



##_____________________________________________________________________________
#' Multi-task accessibility (single-core)
#'
#' Internal GTSP-like nearest-neighbour heuristic:
#' select one task point per cluster and accumulate network travel costs.
#'
#' @param start_pt sf/data.frame with columns `ID`, `nID`.
#' @param task_pt sf/data.frame with columns `ID`, `nID`, `cluster`.
#' @param net `network_3d`.
#' @param weight Edge weight field used in [odm3d()].
#' @param export_ID Logical; include chosen task `ID` columns.
#' @param export_nID Logical; include chosen task `nID` columns.
#' @param edges_output NULL / `"raw.df"` / `"raw"` / `"dissolve"`.
#'
#' @return Data frame, sf, or list depending on `edges_output`.
#' @keywords internal
#' @noRd
access3d_multipurpose_single_core = function(
    start_pt, task_pt, net, weight,
    export_ID = FALSE, export_nID = FALSE,
    edges_output = NULL) {

  # Prepare point data
  if (inherits(start_pt, "sf")) start_pt <- sf::st_drop_geometry(start_pt)
  if (inherits(task_pt, "sf"))  task_pt  <- sf::st_drop_geometry(task_pt)
  start_pt <- start_pt[, c("id", "nID"), drop = FALSE]
  task_pt  <- task_pt[, c("id", "nID", "cluster"), drop = FALSE]

  # Unique ids
  start_pt$unique_name_id <- paste0("S", seq_len(nrow(start_pt)))
  task_pt$unique_name_id  <- paste0("T", seq_len(nrow(task_pt)))

  # --- Compute the full origin-destination matrix (all points to all points) ---
  all_nID <- c(start_pt$nID, task_pt$nID)
  od_matrix <- odm3d(
    net = net,
    o = all_nID,
    d = all_nID,
    mode = "out",
    weight = weight
  )
  rownames(od_matrix) <- c(start_pt$unique_name_id, task_pt$unique_name_id)
  colnames(od_matrix) <- c(start_pt$unique_name_id, task_pt$unique_name_id)
  diag(od_matrix) <- Inf

  # --- Pre-compute least-cost links between tasks, stratified by cluster ---
  # ## Task-to-task submatrix
  od_task <- od_matrix[task_pt$unique_name_id, task_pt$unique_name_id, drop = FALSE]
  n_task  <- nrow(task_pt)

  od_task <- data.frame(
    costs     = c(t(od_task)),
    odo       = rep(task_pt$unique_name_id, each = n_task),
    odd       = rep(task_pt$unique_name_id, n_task),
    o_cluster = rep(task_pt$cluster, each = n_task),
    d_cluster = rep(task_pt$cluster, n_task))

  # ## Tidy od_task
  # Remove o-d pairs with identical cluster
  od_task <- od_task[od_task$o_cluster != od_task$d_cluster, , drop = FALSE]
  # Get the o-d-costs pairs having th minimum costs
  od_task <- od_task |>
    dplyr::group_by(.data$odo, .data$d_cluster) |>
    dplyr::slice_min(.data$costs, with_ties = FALSE, na_rm = TRUE) |>
    dplyr::ungroup() |>
    dplyr::arrange(.data$odo, .data$d_cluster)

  # --- Containers for results ---
  n_cluster <- length(unique(task_pt$cluster))
  output  <- data.frame(start_id = start_pt$id, costs = NA_real_)
  cluster <- matrix(NA, nrow = nrow(start_pt), ncol = n_cluster)
  name_id <- matrix(NA_character_, nrow = nrow(start_pt), ncol = n_cluster)

  # --- First leg: start -> first task ---
  # Get costs matrix between all start point to all destination points
  od_first     <- od_matrix[start_pt$unique_name_id, task_pt$unique_name_id,
                            drop = FALSE]
  output$costs <- apply(od_first, 1, FUN = min, na.rm = TRUE)
  min_idx      <- apply(od_first, 1, which.min)

  cluster[, 1L] <- task_pt$cluster[min_idx]
  name_id[, 1L] <- task_pt$unique_name_id[min_idx]
  rm(od_first)

  # --- Intermediate legs across clusters ---
  if (n_cluster >= 2){
    for (i in 2:n_cluster) {
      # Start from previously chosen stop (NameID[, i-1]) for each start
      master <- data.frame(start_name_id = start_pt$unique_name_id,
                           odo = name_id[, i - 1L])
      # Join with pre-computed task-to-task least-cost table
      master <- dplyr::left_join(master, od_task, by = "odo",
                                 relationship = "many-to-many")
      # Remove clusters already visited for each start point
      visited <- data.frame(
        start_name_id = rep(start_pt$unique_name_id, times = i - 1L),
        d_cluster = c(cluster[, seq_len(i - 1L), drop = FALSE]),
        rmv = 1L)
      master <- dplyr::left_join(
        master, visited,
        by = c("start_name_id", "d_cluster"),
        relationship = "many-to-many")
      master <- master[is.na(master$rmv), , drop = FALSE]
      rm(visited)

      # Identify the least-costs end stops
      master <- master |>
        dplyr::group_by(.data$start_name_id) |>
        dplyr::slice_min(.data$costs, with_ties = FALSE, na_rm = TRUE) |>
        dplyr::ungroup()

      # Reorder the result
      master <- dplyr::left_join(
        data.frame(start_name_id = start_pt$unique_name_id),
        master,
        by = "start_name_id")

      # Add results to the final product
      output$costs <- output$costs + master$costs
      cluster[, i] <- master$d_cluster
      name_id[, i] <- master$odd }
  }

  # --- Last leg: final task -> start ---
  output$costs <- output$costs +
    diag(od_matrix[name_id[,n_cluster], start_pt$unique_name_id, drop=FALSE])

  # --- Optional: export stop IDs ---
  if (isTRUE(export_ID)) {
    out_id <- matrix(task_pt$id[match(name_id, task_pt$unique_name_id)],
                     nrow = nrow(name_id))
    colnames(out_id) <- paste0("id_stop_", seq_len(n_cluster))
    output <- cbind(output, out_id)
    rm(out_id)
  }

  # --- Optional: export node IDs (nID) ---
  if (isTRUE(export_nID) || !is.null(edges_output)) {
    out_nid <- matrix(task_pt$nID[match(name_id, task_pt$unique_name_id)],
                      nrow = nrow(name_id))
    out_nid <- cbind(
      nID_start = start_pt$nID,
      out_nid,
      nID_end = start_pt$nID)

    colnames(out_nid) <- c(
      "nID_start",
      paste0("nID_stop_", seq_len(n_cluster)),
      "nID_end")

    if (isTRUE(export_nID)) {
      output <- cbind(output, out_nid) } }

  # --- Optional: export edges ---
  if (!is.null(edges_output)) {
    # Build unique (fromNode, toNode) pairs from nID matrix
    unique_paths <- data.frame(
      from_node = c(out_nid[, seq_len(ncol(out_nid) - 1L), drop = FALSE]),
      to_node = c(out_nid[, seq(2L, ncol(out_nid)), drop = FALSE]))
    unique_paths$path_id <- paste(unique_paths$from_node, unique_paths$to_node, sep = "->")
    unique_paths <- unique(unique_paths)

    # Get eID for each unique path segment
    paths <- path3d_pair_od_get_eid_opt(
      net = net,
      o_node = unique_paths$from_node,
      d_node = unique_paths$to_node,
      mode = "out",
      weight = weight,
      output = "df",
      o_id = unique_paths$path_id)
    names(paths) <- c("path_id", "eID")

    # Prepare edges
    edges <- matrix(nrow = nrow(start_pt), ncol = ncol(out_nid) - 1L)
    for (i in seq_len(ncol(edges))) {
      edges[, i] <- paste(out_nid[, i], out_nid[, i + 1L], sep = "->")}
    edges <- data.frame(
      start_id = rep(start_pt$id, each = ncol(edges)),
      path_id = c(t(edges)) )
    edges <- dplyr::left_join(edges, paths, by = "path_id",
                              relationship = "many-to-many")

    # --- Export raw edges as data.frame ---
    if(edges_output == "raw.df"){
      edges <- cbind(
        start_id = edges$start_id,
        path_id  = edges$path_id,
        net$edges[match(edges$eID, net$edges$eID), , drop = FALSE])
      return(list(access = output, eID = sf::st_drop_geometry(edges))) }

    # --- Export raw edges as sf ---
    if(edges_output == "raw"){
      edges <- cbind(
        start_id = edges$start_id,
        path_id  = edges$path_id,
        net$edges[match(edges$eID, net$edges$eID), , drop = FALSE])
      return(list(access = output, eID = edges))}

    # --- Export Result with Dissolved Geometry ---
    if(edges_output == "dissolve"){
      edges <- cbind(start_id = edges$start_id,
                     net$edges[match(edges$eID, net$edges$eID),
                               "eID", drop = FALSE])
      edges <- sfheaders::sf_to_df(edges, fill = TRUE)
      edges <- sfheaders::sf_linestring(
        edges, x = "x", y = "y", z = "z", linestring_id = "start_id", keep = TRUE)
      sf::st_crs(edges) <- sf::st_crs(net$edges)

      output <- sf::st_sf(
        output,
        geometry = sf::st_geometry(edges)[match(output$start_id, edges$start_id)])
      return(output)}
  }
  return(output)
}

##_____________________________________________________________________________
#' Multi-purpose accessibility summary (single-core)
#'
#' Summarizes edge attributes for multipurpose routes.
#'
#' @inheritParams access3d_multipurpose_single_core
#' @param geom Logical; return dissolved geometry by `start_id`.
#' @param sum_v,w_sum_v,w_sum_w,p_sum_v,pw_sum_v,p_norm Summary controls.
#'
#' @return `data.frame` or `sf`.
#' @keywords internal
#' @noRd
access3d_multipurpose_summary_single_core <- function(
    start_pt, task_pt, net, geom = FALSE, weight,
    sum_v = NULL,
    w_sum_v = NULL, w_sum_w = NULL,
    p_sum_v = NULL, pw_sum_v = NULL, p_norm = NULL) {

  # --- Compute access and get the edges travelled ---
  result = access3d_multipurpose_single_core(
    start_pt = start_pt,
    task_pt = task_pt,
    net = net,
    weight = weight,
    export_ID = TRUE,
    export_nID = TRUE,
    edges_output = "raw.df")

  # --->>> Path Summary <<<---
  edge_df <- sf::st_drop_geometry(net$edges)

  # --- Simple Sum ---
  if (!is.null(sum_v)) {
    tmp <- cbind(
      start_id = result$eID$start_id,
      edge_df[match(result$eID$eID, edge_df$eID), sum_v, drop = FALSE]
    )
    tmp <- stats::aggregate(. ~ start_id, data = tmp, FUN = sum)
    result$access <- dplyr::left_join(result$access, tmp, by = "start_id") }

  # --- Weighted Sum ---
  if (!is.null(w_sum_v)) {
    tmp <- edge_df[match(result$eID$eID, edge_df$eID), w_sum_v, drop = FALSE]
    names(tmp) <- paste0("w_", names(tmp))
    tmp <- tmp * edge_df[match(result$eID$eID, edge_df$eID), w_sum_w]
    tmp <- stats::aggregate(. ~ start_id,
                            data = cbind(start_id = result$eID$start_id, tmp),
                            FUN = sum)
    result$access <- dplyr::left_join(result$access, tmp, by = "start_id") }

  # --- Normalised sums ---
  if (!is.null(p_sum_v) && !is.null(p_norm)) {
    tmp <- edge_df[match(result$eID$eID, edge_df$eID), c(p_sum_v, p_norm),
                   drop = FALSE]
    tmp <- stats::aggregate(. ~ start_id,
                            data = cbind(start_id = result$eID$start_id, tmp),
                            FUN = sum)
    tmp[p_sum_v] <- tmp[p_sum_v] / tmp[[p_norm]]
    names(tmp)[names(tmp) %in% p_sum_v] <- paste0("p_", names(tmp)[names(tmp) %in% p_sum_v])
    result$access <- dplyr::left_join(result$access,
                                      tmp[names(tmp) != p_norm],
                                      by = "start_id")
  }

  # --- Weighted Normalised sums ---
  if (!is.null(pw_sum_v) && !is.null(p_norm)) {
    tmp <- edge_df[match(result$eID$eID, edge_df$eID),
                   c(pw_sum_v, p_norm), drop = FALSE]
    tmp[pw_sum_v] <- tmp[pw_sum_v] * tmp[[p_norm]]
    tmp <- stats::aggregate(. ~ start_id,
                            data = cbind(start_id = result$eID$start_id, tmp),
                            FUN = sum)
    tmp[pw_sum_v] <- tmp[pw_sum_v] / tmp[[p_norm]]

    names(tmp)[names(tmp) %in% pw_sum_v] <-
      paste0("pw_", names(tmp)[names(tmp) %in% pw_sum_v])

    result$access <- dplyr::left_join(result$access, tmp[names(tmp) != p_norm], by = "start_id")
  }

  # Optional dissolved geometry
  if (isTRUE(geom)) {
    tmp <- cbind(
      start_id = result$eID$start_id,
      net$edges[match(result$eID$eID, net$edges$eID), "eID", drop = FALSE])
    tmp <- sfheaders::sf_to_df(tmp, fill = TRUE)
    tmp <- sfheaders::sf_linestring(
      tmp, x = "x", y = "y", z = "z", linestring_id = "start_id", keep = TRUE)
    sf::st_crs(tmp) <- sf::st_crs(net$edges)

    result$access <- sf::st_sf(
      result$access,
      geometry = sf::st_geometry(tmp)[match(result$access$start_id,
                                            tmp$start_id)])}

  # Export Data
  return(result$access)
}


##_____________________________________________________________________________
#' Catchment calculation backend (single-core)
#'
#' Internal worker for catchment calculation on subsetted OD/node sets.
#'
#' @param o Data frame with columns `ID`, `nID` for origins.
#' @param d Data frame with column `nID` for candidate destinations.
#' @param net Network list.
#' @param mode `"out"`, `"in"`, `"both"`.
#' @param weight Edge cost field.
#' @param threshold Cost threshold.
#' @param output `"df"`, `"point"`, `"convex_hull"`.
#'
#' @return Object type depending on `output`.
#' @keywords internal
#' @noRd
catchment3d_single_core = function(
    o, d, net, mode, weight, threshold, output = "df") {

  # Get the origin and destinations
  o_ID  <- o$id
  o_nID <- o$nID
  d_nID <- unique(d$nID)

  # --- Compute the catchment analysis ---
  # Compute ODM of costs
  odm <- odm3d(net = net, o = o_nID, d = d_nID, mode = mode, weight = weight)

  # Find the reachable nodes
  nodes_reached <- data.frame(
    id = rep(o_ID, each = length(d_nID)),
    costs = c(t(odm)),
    nID = rep(d_nID, times = length(o_nID)))

  nodes_reached <- nodes_reached[nodes_reached$costs <= threshold, , drop = FALSE]

  # Export if no d is found
  if (nrow(nodes_reached) == 0L) {
    if (output == "df") return(data.frame(id = integer(0),
                                          nID = character(0)))
    if (output == "point") return(net$nodes[0, c("nID"), drop = FALSE])
    if (output == "convex_hull") return(sf::st_sf(
      id = integer(0),
      geometry = sf::st_sfc(crs = sf::st_crs(net$nodes)))) }

  # Extract reachable nodes as sf point
  nodes_reached <- cbind(
    net$nodes[match(nodes_reached$nID, net$nodes$nID), , drop = FALSE],
    nodes_reached[c("id", "costs")])
  sf::st_geometry(nodes_reached) <- "geometry"

  # Export data
  if(output == "df"){
    # Export data.frame
    return(sf::st_drop_geometry(nodes_reached[, c("id", "nID"), drop = FALSE]))
  } else if(output == "point"){
    # Export sf POINT
    return(nodes_reached[, c("id", "nID"), drop = FALSE])
  } else if(output == "convex_hull"){
    # Export sf POLYGON
    catch_polygon <- nodes_reached |>
      dplyr::group_by(.data$id) |>
      dplyr::summarise(geometry = sf::st_convex_hull(sf::st_union(.data$geometry)), .groups = "drop")
    return(catch_polygon)}
}
