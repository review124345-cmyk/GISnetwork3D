##_____________________________________________________________________________
#' @keywords internal
#' @noRd
tile_create <- function(x, nrows = 4L, ncols = 4L, return_pt = FALSE) {

  # Create tile
  tiles      <- sf::st_as_sf(sf::st_make_grid(x, n = c(ncols, nrows)))
  tiles$grid <- seq_len(nrow(tiles))

  # Find the tile for each input x
  hits <- unlist(purrr::map(sf::st_intersects(x, tiles),
                            ~ if(length(.x) == 0L){NULL} else{.x[1]}))

  # Remove tiles without point
  tiles <- tiles[sort(unique(hits)),]

  # Reassign gridID
  tiles$gridID <- seq_len(nrow(tiles))

  # Assign id and gridID to each point from x
  pt <- data.frame(id = seq_len(nrow(x)), gridID = match(hits, tiles$grid))

  # Prepare point result
  if (isTRUE(return_pt)) {
    pt <- sf::st_set_geometry(pt, sf::st_geometry(x))
    pt <- split(pt, pt$gridID)
    pt <- pt[match(as.character(tiles$gridID), names(pt))]
  } else if ("nID" %in% names(x)) {
    pt$nID <- x$nID
    pt <- split(pt[c("id", "nID")], pt$gridID)
    pt <- pt[match(as.character(tiles$gridID), names(pt))]
  } else {
    pt <- split(pt$id, pt$gridID)
    pt <- pt[match(as.character(tiles$gridID), names(pt))]}


  # Export result
  return(list(tiles = tiles["gridID"], pt = pt))}

##_____________________________________________________________________________
#' @keywords internal
#' @noRd
tile_point <- function(tiles, pt, buf = 0, coef = 1.2,
                       return_pt = FALSE, return_tiles = FALSE) {

  # coef must be 0 or > 1
  if (!is.numeric(coef) || length(coef) != 1L || is.na(coef) ||
      !(coef == 0 || coef > 1)) {
    .abort("coef must be either 0 or greater than 1.")
  }

  # buf must be non-negative; buf == 0 only allowed when coef == 0
  if (!is.numeric(buf) || length(buf) != 1L || is.na(buf) || buf < 0) {
    .abort("buf must be a single non-negative numeric value.")
  }
  if (buf == 0 && coef != 0) {
    .abort("buf can be 0 only when coef is 0.")
  }

  # Expand tiles with initial buffer
  tiles <- sf::st_buffer(
    x = tiles, dist = buf, endCapStyle = "SQUARE",
    joinStyle = "MITRE", nQuadSegs = 5, mitreLimit = 2)

  # Find points within tiles
  hits        <- sf::st_intersects(tiles, pt)
  need_expand <- which(lengths(hits) == 0L)

  # Expand until each tile has at least one point OR max_iter reached
  if (coef != 0) {
    iter <- 0L
    max_iter <- 200L

    while (length(need_expand) > 0L && iter < max_iter) {
      iter <- iter + 1L
      buf <- buf * coef

      sf::st_geometry(tiles)[need_expand] <- sf::st_buffer(
        sf::st_geometry(tiles)[need_expand],
        dist = buf, endCapStyle = "SQUARE", joinStyle = "MITRE",
        nQuadSegs = 5, mitreLimit = 2
      )

      hits_expanded <- sf::st_intersects(sf::st_geometry(tiles)[need_expand], pt)
      ok <- which(lengths(hits_expanded) > 0L)
      if (length(ok) > 0L) {
        need_expand <- need_expand[-ok]} }
  }

  # Final intersections
  hits <- sf::st_intersects(tiles, pt)

  # Fallback for expansion mode:
  # any tile still empty gets all destinations
  if (coef != 0) {
    empty_tiles <- which(lengths(hits) == 0L)
    n_empty <- length(empty_tiles)

    if (n_empty > 0L) {
      warning(
        sprintf("%d tile(s) intercepted no points after expansion;
                all destination points were returned for those tile(s).", n_empty),
        call. = FALSE )
      all_ids           <- seq_len(nrow(pt))
      hits[empty_tiles] <- rep(list(all_ids), n_empty) } }

  # Add nID if it exist in the original pt
  if ("nID" %in% names(pt) && isFALSE(return_pt)) {
    hits <- purrr::map(hits, ~ data.frame(id = .x, nID = pt$nID[.x])) }

  # Add Geometry
  if(isTRUE(return_pt)){
    hits <- purrr::map(hits, ~ pt[.x,]) }

  # Export data
  if(isFALSE(return_tiles)){
    return(hits)}
  if(isTRUE(return_tiles)){
    return(list(tiles = tiles, pt = hits))}
  }

##_____________________________________________________________________________
#' @keywords internal
#' @noRd
tile_od <- function(o, d, buf, nrows = 4L, ncols = 4L,
                    coef = 1.2, knn = 1L,
                    return_pt = FALSE, return_tiles = FALSE) {

  # Build origin tiles
  o_tile <- tile_create(o, nrows = nrows, ncols = ncols, return_pt = TRUE)

  # Destination by tile (buffer expansion mode handled inside tile_point)
  d_tile <- tile_point(
    tiles = o_tile$tiles, pt = d, buf = buf, coef = coef,
    return_pt = FALSE, return_tiles = TRUE)

  # Normalize destination result to ID vectors
  to_ids <- function(z) {
    if (is.null(z) || length(z) == 0L) return(integer(0))
    if (is.data.frame(z) && "id" %in% names(z)) return(as.integer(z$id))
    as.integer(z)
  }
  d_ids <- lapply(d_tile$pt, to_ids)

  # If coef == 0, fill empty destination tiles by tile-wise origin->destination kNN
  if (coef == 0) {
    k <- as.integer(knn)
    if (!is.finite(k) || k < 1L) k <- 1L
    k <- min(k, nrow(d)) # knn must be equal or greater than the number of d

    empty_idx <- which(lengths(d_ids) == 0L)
    if (length(empty_idx) > 0L) {
      for (i in empty_idx) {
        oi <- o_tile$pt[[i]] # Origins
        if (is.null(oi) || nrow(oi) == 0L) next
        nn <- knn_3d(oi, y = d, k = k)
        d_ids[[i]] <- sort(unique(nn$id2))}}
  }

  # ## Create output
  if (isTRUE(return_pt)) {
    o_out <- lapply(o_tile$pt, function(x) o[x$id, , drop = FALSE])
    d_out <- lapply(d_ids, function(idx) d[idx, , drop = FALSE])
    }

  if (isFALSE(return_pt)) {

    if ("nID" %in% names(o)) {
      o_out <- lapply(o_tile$pt, function(x) data.frame(id = x$id, nID = o$nID[x$id]))
    } else {
      o_out <- lapply(o_tile$pt, function(x) x$id)}

    if ("nID" %in% names(d)) {
      d_out <- lapply(d_ids, function(idx) data.frame(id = idx, nID = d$nID[idx]))
    } else {
      d_out <- d_ids }
  }

  if (isTRUE(return_tiles)) {
    return(list(o = o_out,
                d = d_out,
                o_tiles = o_tile$tiles,
                d_tiles = d_tile$tiles)) }

  list(o = o_out, d = d_out) }


##_____________________________________________________________________________
#' @keywords internal
#' @noRd
tile_multitasks_point <- function(tiles, pt, buf = 0, coef = 1.2,
                                  return_pt = FALSE, return_tiles = FALSE) {
  # coef must be 0 or > 1
  if (!is.numeric(coef) || length(coef) != 1L || is.na(coef) ||
      !(coef == 0 || coef > 1)) {
    .abort("coef must be either 0 or greater than 1.")
  }
  # buf must be non-negative; buf == 0 only allowed when coef == 0
  if (!is.numeric(buf) || length(buf) != 1L || is.na(buf) || buf < 0) {
    .abort("buf must be a single non-negative numeric value.")
  }
  if (buf == 0 && coef != 0) {
    .abort("buf can be 0 only when coef is 0.")
  }
  if (!"cluster" %in% names(pt)) {
    .abort("pt must contain a 'cluster' column.")
  }

  # Number of clusters required per tile
  n_cluster <- length(unique(pt$cluster))
  if (n_cluster == 0L) {
    .abort("pt$cluster contains no valid values.")
  }

  # Expand tiles with initial buffer
  tiles <- sf::st_buffer(
    x = tiles, dist = buf, endCapStyle = "SQUARE",
    joinStyle = "MITRE", nQuadSegs = 5, mitreLimit = 2)

  # Initial intersects and cluster coverage
  hits <- sf::st_intersects(tiles, pt)
  cluster_count <- vapply(hits, function(idx) length(unique(pt$cluster[idx])), integer(1))
  need_expand <- which(cluster_count < n_cluster)

  # Expand until each tile has all clusters OR max_iter reached
  if (coef != 0) {
    iter <- 0L
    max_iter <- 200L

    while (length(need_expand) > 0L && iter < max_iter) {
      iter <- iter + 1L
      buf <- buf * coef

      sf::st_geometry(tiles)[need_expand] <- sf::st_buffer(
        sf::st_geometry(tiles)[need_expand],
        dist = buf, endCapStyle = "SQUARE", joinStyle = "MITRE",
        nQuadSegs = 5, mitreLimit = 2)

      hits_expanded <- sf::st_intersects(sf::st_geometry(tiles)[need_expand], pt)
      ok <- which(vapply(hits_expanded,
                         function(idx) length(unique(pt$cluster[idx])) == n_cluster, logical(1)))
      if (length(ok) > 0L) {
        need_expand <- need_expand[-ok] }
    }
  }

  # Final intersections
  hits <- sf::st_intersects(tiles, pt)

  # Fallback for expansion mode:
  # any tile still missing clusters gets all destination points
  if (coef != 0) {
    miss_cluster <- which(vapply(hits, function(idx) length(unique(pt$cluster[idx])) < n_cluster, logical(1)))
    n_miss <- length(miss_cluster)

    if (n_miss > 0L) {
      warning(
        sprintf(
          "%d tile(s) did not intercept all clusters after expansion; all destination points were returned for those tile(s).",
          n_miss
        ),
        call. = FALSE
      )
      all_ids <- seq_len(nrow(pt))
      hits[miss_cluster] <- rep(list(all_ids), n_miss)
    }
  }

  # Add nID if present
  if ("nID" %in% names(pt) && isFALSE(return_pt)) {
    hits <- purrr::map(hits, ~ data.frame(id = .x, nID = pt$nID[.x]))
  }

  # Add geometry
  if (isTRUE(return_pt)) {
    hits <- purrr::map(hits, ~ pt[.x, , drop = FALSE])
  }

  # Export
  if (isFALSE(return_tiles)) return(hits)
  list(tiles = tiles, pt = hits)
}

##_____________________________________________________________________________
#' @keywords internal
#' @noRd
tile_multitasks_od <- function(o, d, buf, nrows = 4L, ncols = 4L,
                               coef = 1.2, knn = 1L,
                               return_tiles = FALSE, return_pt = FALSE) {
  # Build origin tiles
  o_tile <- tile_create(o, nrows = nrows, ncols = ncols, return_pt = TRUE)

  # Destination by tile (cluster-aware expansion handled inside tile_multitasks_point)
  d_tile <- tile_multitasks_point(
    tiles = o_tile$tiles, pt = d, buf = buf, coef = coef,
    return_pt = FALSE, return_tiles = TRUE
  )

  # Normalize destination result to ID vectors
  to_ids <- function(z) {
    if (is.null(z) || length(z) == 0L) return(integer(0))
    if (is.data.frame(z) && "id" %in% names(z)) return(as.integer(z$id))
    as.integer(z)
  }
  d_ids <- lapply(d_tile$pt, to_ids)

  # If coef == 0, fill tiles missing clusters using cluster-wise kNN
  if (coef == 0) {
    clusters <- unique(d$cluster)
    k <- as.integer(knn)
    if (!is.finite(k) || k < 1L) k <- 1L

    has_all_clusters <- function(idx) {
      length(unique(d$cluster[idx])) == length(clusters)
    }

    need_fill <- which(!vapply(d_ids, has_all_clusters, logical(1)))

    if (length(need_fill) > 0L) {
      for (i in need_fill) {
        oi <- o_tile$pt[[i]]
        if (is.null(oi) || nrow(oi) == 0L) next

        keep_ids <- integer(0)

        # cluster-wise knn
        for (cl in clusters) {
          cand <- which(d$cluster == cl)
          if (length(cand) == 0L) next
          k_use <- min(k, length(cand))
          nn <- knn_3d(oi, y = d[cand, , drop = FALSE], k = k_use)
          keep_ids <- c(keep_ids, cand[unique(nn$id2)])
        }

        d_ids[[i]] <- sort(unique(keep_ids))
      }
    }
  }

  # Create output
  if (isTRUE(return_pt)) {
    o_out <- lapply(o_tile$pt, function(x) o[x$id, , drop = FALSE])
    d_out <- lapply(d_ids, function(idx) d[idx, , drop = FALSE])
  } else {
    if ("nID" %in% names(o)) {
      o_out <- lapply(o_tile$pt, function(x) data.frame(id = x$id, nID = o$nID[x$id]))
    } else {
      o_out <- lapply(o_tile$pt, function(x) x$id)
    }

    if ("nID" %in% names(d)) {
      d_out <- lapply(d_ids, function(idx) data.frame(id = idx, nID = d$nID[idx]))
    } else {
      d_out <- d_ids
    }
  }

  if (isTRUE(return_tiles)) {
    return(list(
      o = o_out,
      d = d_out,
      o_tiles = o_tile$tiles,
      d_tiles = d_tile$tiles
    ))
  }

  list(o = o_out, d = d_out)
}


##_____________________________________________________________________________
#' @keywords internal
#' @noRd
split_data <- function(x, n) {
  len <- if (inherits(x, c("sf", "data.frame"))) nrow(x) else length(x)
  if (len == 0L) return(vector("list", 0L))
  n_per_split <- ceiling(len / n)
  split(x, (seq_len(len) - 1L) %/% n_per_split)
}
