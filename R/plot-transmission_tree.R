###############################################################################
# support functions

#' Get the level of a host's node in a transmission tree
#'
#' @param host A Host object
#' 
#' @return Integer
#'
#' @noRd 
node_level <- function(host) {

    # base case
    if (host$is_index) return(1L)

    # recursive
    return(node_level(host$infector) + 1L)
}

#' Get the shape of a host's node in a transmission tree
#' 
#' @description A index case will have a square node and all other hosts will have a circular node
#'
#' @param host A Host object
#' 
#' @return character
#'
#' @noRd 
node_shape <- function(host) {
    if (host$is_index) "square"
    else "circle"
}

#' Get the title of a host's node in a transmission tree
#'
#' @param host A Host object
#' 
#' @return character
#'
#' @noRd 
node_title <- function(host) {

    infector_id <- {
        if (host$is_index) "Index case"
        else host$infector$id
    }

    paste0(
        "<p>",
            "<b>ID:</b>         ", host$id, "<br>",
            "<b>Group:</b> ", host$group$id, "<br>",
            "<b>Exposure Time:</b> ", host$exposure_time, "<br>",
            "<b>Infectious Time:</b> ", host$infectious_time, "<br>",
            "<b>Recovery Time:</b> ", host$recovery_time, "<br>",
            "<b>Infector:</b> ", infector_id, "<br>",
            "<b>Infectees:</b> ", paste0(vapply(host$infectees, function(i) i$id, numeric(1L)), collapse = ", "), "<br>",
        "</p>"
    )
}

#' Get an interval for a host
#'
#' @param host A Host object (infected hosts only!)
#' @param interval The interval wanted: "serial", "generation", or "transmission" (default)
#' 
#' @return An integer
#'
#' @noRd 
interval <- function(host, interval) {
    if (host$is_index) NA
    else {
        if (interval == "serial") {
            # edge length is proportional to serial interval 
            host$infectious_time - host$infector$infectious_time
        } else if (interval == "generation") {
            # edge length is proportional to generation time 
            host$exposure_time - host$infector$exposure_time
        } else {
            # edge length is proportional to transmission time
            host$exposure_time - host$infector$infectious_time
        }
    }
}

#' Build a dataframe of nodes for a group
#'
#' @param group A Group object
#' 
#' @return A dataframe with the following columns
#'  * `group` The group that the host is in
#'  * `id` A node id with the form <host$group$id>-<host$id>
#'  * `level` The level of the node in the tree
#'  * `label` The label of the node. Host id is used here
#'  * `shape` The shape of the node
#'  * `title` The title displayed when a visNetwork node is hovered over
#'
#' @noRd 
group_nodes <- function(group) {
    
    infected_hosts <- group$hosts[vapply(
        group$hosts, 
        function(host) !host$is_susceptible(group$time),
        logical(1L)
    )]
    
    id <- vapply(infected_hosts, function(host) host$id, integer(1L))
    nodes <- data.frame(
        group = rep(group$id, length(infected_hosts)),
        id = paste0(group$id, "-", as.character(id)),
        level = vapply(infected_hosts, node_level, integer(1L)),
        label = as.character(id),
        shape = vapply(infected_hosts, node_shape, character(1L)),
        title = vapply(infected_hosts, node_title, character(1L))
    )
    return(nodes)
}

#' Build a dataframe of edges for a group
#'
#' @param group A Group object
#' 
#' @return A dataframe with the following columns
#'  * `from`  id of the node that the edge comes from
#'  * `to`  id of the node that the edge goes to
#'  * `serial_interval` The serial interval for this infector / infectee pair (NA if the infectee is an index case)
#'  * `generation_time` The generation time for this infector / infectee pair (NA if the infectee is an index case)
#'  * `transmission_interval` The transmission interval for this infector / infectee pair (NA if the infectee is an index case)
#' 
#' @noRd 
group_edges <- function(group) {

    infected_hosts <- group$hosts[vapply(
        group$hosts, 
        function(host) !host$is_susceptible(group$time),
        logical(1L)
    )]

    to_id <- vapply(infected_hosts, function(host) host$id, integer(1L))
    edges <- data.frame(
        from = vapply(
            infected_hosts, 
            function(host) {
                if (!host$is_index) {
                    paste0(host$infector$group$id, "-", host$infector$id)
                } else {
                    ""
                }
            },
            character(1L)
        ),
        to = paste0(group$id, "-", as.character(to_id)),
        serial_interval = vapply(infected_hosts, interval, numeric(1L), interval = "serial"),
        generation_time = vapply(infected_hosts, interval, numeric(1L), interval = "generation"),
        transmission_interval = vapply(infected_hosts, interval, numeric(1L), interval = "transmission")
    )

    return(edges)
}

#' Build a dataframe of nodes for an population
#'
#' @param group A Population object
#' 
#' @return A dataframe with the same columns as `group_nodes()`
#' 
#' @noRd 
population_nodes <- function(population) {

    nodes <- do.call(rbind, lapply(population$groups, group_nodes))

    return(nodes)
}

#' Build a dataframe of edges for an population
#'
#' @param group A Population object
#' 
#' @return A dataframe with the same columns as `group_edges()`
#' 
#' @noRd 
population_edges <- function(population) {

    edges <- do.call(rbind, lapply(population$groups, group_edges))

    return(edges)
}

###############################################################################
# exported functions
###############################################################################

#' Get a dataframe of all nodes in an outbreak transmission tree
#' 
#' @param x A Population or Group object that has had it's outbreak simulated
#'
#' @return A dataframe
#' @export
#'
#' @examples 
#' set.seed(1)
#' ref_strain <- ReferenceStrain$new("ref_strain")
#' group <- Group$new(
#'      1, 
#'      ref_strain, 
#'      inf_rate = 0.75, 
#'      find_infector_method = "serial", 
#'      si_shape = 6, si_rate = 1
#' )
#' group$run_simulation(Lab$new())
#' nodes <- transmission_tree_nodes(group)
#' 
transmission_tree_nodes <- function(x) {

    # validations for x
    stopifnot(R6::is.R6(x))
    if ("Group" %in% class(x)) {
        nodes <- group_nodes(x)
    } else if ("Population" %in% class(x)) {
        nodes <- population_nodes(x)
    } else {
        stop("`x` must be an Population or Group object")
    }

    return(nodes)
}

#' Get a dataframe of all edges in an outbreak transmission tree
#' 
#' @param x A Population or Group object that has had it's outbreak simulated
#'
#' @return A dataframe
#' @export
#'
#' @examples 
#' set.seed(1)
#' ref_strain <- ReferenceStrain$new("ref_strain")
#' group <- Group$new(
#'      1, 
#'      ref_strain, 
#'      inf_rate = 0.75, 
#'      find_infector_method = "serial", 
#'      si_shape = 6, si_rate = 1
#' )
#' group$run_simulation(Lab$new())
#' edges <- transmission_tree_edges(group)
#' 
transmission_tree_edges <- function(x) {

    # validations for x
    stopifnot(R6::is.R6(x))
    if ("Group" %in% class(x)) {
        edges <- group_edges(x)
    } else if ("Population" %in% class(x)) {
        edges <- population_edges(x)
    } else {
        stop("`x` must be an Population or Group object")
    }

    return(edges)
}

#' Plot a transmission tree for a disease outbreak
#' 
#' @param x A Population or Group object that has had it's outbreak simulated
#' @param rooted Logical. Should the tree be rooted at the index cases 
#' @param edge_length Which interval the edge lengths should be proportional to
#'  * "serial": Use serial interval
#'  * "generation": Use the generation time
#'  * "transmission": Use the transmission interval (default)
#' 
#' @importFrom magrittr %>%
#'
#' @return A visNetwork plot
#' @export
#' 
#' @examples
#' # An SEIR model outbreak in a single homogenous group using the 
#' # serial interval method to find infectors
#' set.seed(1)
#' ref_strain <- ReferenceStrain$new("ref_strain")
#' group <- Group$new(
#'      1, 
#'      ref_strain, 
#'      inf_rate = 0.75, 
#'      find_infector_method = "serial", 
#'      si_shape = 6, si_rate = 1
#' )
#' group$run_simulation(Lab$new())
#' figure <- plot_transmission_tree(group, rooted = FALSE, edge_length = "serial")
#' print(figure)
#' 
#' # An SEIR model outbreak in a population with two groups using the tranmission method 
#' # for finding infectors.
#' set.seed(1)
#' population <- Population$new(
#'     c(
#'         Group$new(1, ref_strain, init_inf = 5, init_sus = 95),
#'         Group$new(2, ref_strain, init_inf = 0, init_sus = 100)
#'     ),
#'     matrix(c(0.75, 0.5, 0.25, 0.1), ncol = 2),
#'     Lab$new()
#' )
#' population$run_simulation(0)
#' 
#' figure <- plot_transmission_tree(population)
#' print(figure)
#' 
plot_transmission_tree <- function(x, rooted = TRUE, edge_length = "transmission") {

    stopifnot(edge_length %in% c("serial", "generation", "transmission"))

    nodes <- transmission_tree_nodes(x)
    edges <- transmission_tree_edges(x)

    if (edge_length == "serial") {
        # edge length is proportional to serial edge_length 
        edges$length <- edges$serial_interval
    } else if (edge_length == "generation") {
        # edge length is proportional to generation time 
        edges$length <- edges$generation_time
    } else {
        # edge length is proportional to transmission time
        edges$length <- edges$transmission_interval
    }
    
    graph <- visNetwork::visNetwork(nodes, edges, width = "100%") %>%
        visNetwork::visEdges(arrows = "to") %>%
        visNetwork::visInteraction(navigationButtons = TRUE) %>%
        visNetwork::visPhysics(stabilization = FALSE) %>%
        visNetwork::addFontAwesome() %>%
        visNetwork::visLegend(
            width = 0.1,
            addNodes = list(
                list(label = "Index\nCases", color = "grey", shape = "square")
            ),
            useGroups = "Outbreak" %in% class(x)
        )

    if (rooted) {
        graph <- graph %>% visNetwork::visHierarchicalLayout()
    }
    
    return(graph)
}
# Neat, publication-ready transmission tree (PDF/SVG)
# Requires: igraph, ggraph, svglite
###############################################################################
# A) Patch: group_edges() - never emit blank "from", drop index edges safely
###############################################################################
group_edges <- function(group) {
  
  infected_hosts <- group$hosts[vapply(
    group$hosts,
    function(host) !host$is_susceptible(group$time),
    logical(1L)
  )]
  
  to_id <- vapply(infected_hosts, function(host) host$id, integer(1L))
  
  edges <- data.frame(
    from = vapply(
      infected_hosts,
      function(host) {
        if (!host$is_index) {
          paste0(host$infector$group$id, "-", host$infector$id)
        } else {
          NA_character_            # index cases have no parent edge
        }
      },
      character(1L)
    ),
    to = paste0(group$id, "-", as.character(to_id)),
    serial_interval       = vapply(infected_hosts, interval, numeric(1L), interval = "serial"),
    generation_time       = vapply(infected_hosts, interval, numeric(1L), interval = "generation"),
    transmission_interval = vapply(infected_hosts, interval, numeric(1L), interval = "transmission"),
    stringsAsFactors = FALSE
  )
  
  # Drop edges with NA endpoints
  edges <- edges[!(is.na(edges$from) | is.na(edges$to)), , drop = FALSE]
  rownames(edges) <- NULL
  edges
}


# Neat publication tree with group colours + generation axis
# Requires: igraph, ggraph, svglite
plot_transmission_tree_static <- function(
    x,
    edge_length = c("transmission","serial","generation"),
    file = "transmission_tree_neat.pdf",
    width = 10, height = 6,
    label_nodes = FALSE,
    color_by_group = TRUE,
    show_generation_axis = TRUE
) {
  edge_length <- match.arg(edge_length)
  
  # 1) Data
  nodes_raw <- transmission_tree_nodes(x)
  edges_raw <- transmission_tree_edges(x)
  
  nodes <- as.data.frame(nodes_raw, stringsAsFactors = FALSE)
  edges <- as.data.frame(edges_raw, stringsAsFactors = FALSE)
  
  # 2) Edge weights
  edges$w <- switch(edge_length,
                    serial       = edges$serial_interval,
                    generation   = edges$generation_time,
                    transmission = edges$transmission_interval
  )
  
  # 3) Normalize ids
  key_col <- if ("name" %in% names(nodes)) "name" else if ("id" %in% names(nodes)) "id" else stop("nodes must have 'id' or 'name'")
  nodes[[key_col]] <- trimws(as.character(nodes[[key_col]]))
  edges$from <- trimws(as.character(edges$from))
  edges$to   <- trimws(as.character(edges$to))
  
  # 4) Drop invalid edges
  bad_endpt <- is.na(edges$from) | is.na(edges$to) | edges$from == "" | edges$to == ""
  bad_w     <- is.na(edges$w) | is.infinite(edges$w) | edges$w < 0
  if (any(bad_endpt | bad_w)) {
    warning(sprintf("Dropped %d invalid edge(s).", sum(bad_endpt | bad_w)))
    edges <- edges[!(bad_endpt | bad_w), , drop = FALSE]
  }
  
  # 5) Vertex list from cleaned edges only, then left-join node attributes
  vertex_names <- sort(unique(c(edges$from, edges$to)))
  vertices <- data.frame(name = vertex_names, stringsAsFactors = FALSE)
  
  if (any(duplicated(nodes[[key_col]]))) {
    nodes <- nodes[match(unique(nodes[[key_col]]), nodes[[key_col]]), , drop = FALSE]
  }
  vertices <- merge(vertices, nodes, by.x = "name", by.y = key_col, all.x = TRUE, sort = FALSE)
  
  # Final checks
  if (any(is.na(vertices$name) | vertices$name == "")) stop("Vertex list has NA or empty names.")
  if (any(duplicated(vertices$name))) {
    dups <- unique(vertices$name[duplicated(vertices$name)])
    stop(sprintf("Duplicate vertex names remain: %s", paste(utils::head(dups, 10), collapse = ", ")))
  }
  rownames(vertices) <- NULL
  
  # 6) igraph
  g <- igraph::graph_from_data_frame(
    d = edges[, c("from","to","w")],
    directed = TRUE,
    vertices = vertices
  )
  
  # 7) Roots and tidy layout
  roots <- igraph::V(g)$name[igraph::degree(g, mode = "in") == 0]
  if (length(roots) == 0) roots <- igraph::V(g)$name
  
  suppressPackageStartupMessages({ library(ggraph); library(grid) })
  lay <- ggraph::create_layout(g, layout = "tree", root = roots, circular = FALSE)
  
  # helpers for axis placement
  xmin <- min(lay$x, na.rm = TRUE); xmax <- max(lay$x, na.rm = TRUE)
  ymin <- min(lay$y, na.rm = TRUE); ymax <- max(lay$y, na.rm = TRUE)
  xpad <- 0.06 * (xmax - xmin + 1e-9)
  x_axis <- xmin - xpad
  
  # 8) Plot
  # aesthetics: shape by index/case; optional colour by group (if present)
  shape_map <- ifelse(lay$name %in% roots, "index", "case")
  have_group <- "group" %in% names(lay)
  
  base <- ggraph(lay) +
    geom_edge_elbow(width = 0.4, lineend = "round", colour = "grey25",
                    arrow = arrow(length = unit(2, "mm"), type = "closed")) +
    theme_void(base_size = 10) +
    theme(
      legend.position = "top",
      plot.margin = margin(12, 16, 12, 36, "pt")  # extra left margin for axis
    ) +
    coord_cartesian(clip = "off")
  
  node_layer <-
    if (color_by_group && have_group) {
      geom_node_point(aes(shape = shape_map, colour = factor(group)),
                      size = 2.1, stroke = 0.25)
    } else {
      geom_node_point(aes(shape = shape_map),
                      size = 2.1, stroke = 0.25, colour = "black")
    }
  
  label_layer <- if (label_nodes)
    geom_node_text(aes(label = name), size = 2.3, nudge_y = -0.18)
  else NULL
  
  p <- base +
    node_layer + label_layer +
    scale_shape_manual(values = c(index = 15, case = 16), name = NULL,
                       labels = c("Index cases","Other cases"))
  
  if (color_by_group && have_group) {
    p <- p + scale_colour_brewer(palette = "Set2", name = "Group")
  }
  
  # Generation axis on the left (downward arrow)
  if (show_generation_axis) {
    p <- p +
      annotate(
        "segment",
        x = x_axis, xend = x_axis,
        y = ymax,  yend = ymin,                       # flip these
        size = 0.4,
        arrow = arrow(length = unit(2.5, "mm"), ends = "last", type = "closed")) +
      annotate("text",
               x = x_axis - 0.02*(xmax - xmin + 1e-9),
               y = (ymin + ymax)/2,
               label = "Generations",
               angle = 90, vjust = 0.5, hjust = 0.5, size = 3.0)
  }
  
  # 9) Save vector
  # if (grepl("\\.svg$", file, ignore.case = TRUE)) {
  #   svglite::svglite(file, width = width, height = height); print(p); grDevices::dev.off()
  # } else if (grepl("\\.pdf$", file, ignore.case = TRUE)) {
  #   grDevices::pdf(file, width = width, height = height, useDingbats = FALSE); print(p); grDevices::dev.off()
  # } else stop("Use .pdf or .svg")
  return(p)
  # invisible(p)
}
