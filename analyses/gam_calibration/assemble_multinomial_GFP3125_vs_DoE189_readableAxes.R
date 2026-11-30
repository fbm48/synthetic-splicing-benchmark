#!/usr/bin/env Rscript

# Assemble the paired full-row multinomial GAM panels from reviewed runs.
# Labels-only revision: no construct counts in library panel titles.
# Usage: DOE189_RUN GFP3125_GAM_ROOT NEW_FIGURE_OUTPUT [DOE189_INPUT_DIR].

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(readr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L || length(args) > 4L) {
  stop("Usage: DOE189_RUN GFP3125_GAM_ROOT NEW_FIGURE_OUTPUT [DOE189_INPUT_DIR]")
}
doe_root <- normalizePath(args[1], mustWork = TRUE)
root <- normalizePath(args[2], mustWork = TRUE)
out <- args[3]
doe_input_dir <- if (length(args) == 4L) normalizePath(args[4], mustWork = TRUE) else NULL
if(file.exists(out))stop("Output already exists; choose a new figure directory: ",out)
doe_manifest <- read_tsv(file.path(doe_root,"DoE189_input_manifest.tsv"),show_col_types=FALSE)
if(nrow(doe_manifest)!=2L||!setequal(doe_manifest$Site,c("Donor","Acceptor"))||any(doe_manifest$Constructs!=189L))
 stop("Expected corrected DoE189 input manifest")
for(site in c("Donor","Acceptor")) {
 m<-doe_manifest[doe_manifest$Site==site,]
 input <- m$Input
 if (!is.null(doe_input_dir)) {
   input <- file.path(doe_input_dir, toupper(site), basename(input))
 }
 if (!file.exists(input)) {
   stop("Missing DoE input: ", input, ". Supply DOE189_INPUT_DIR if the input tables were relocated.")
 }
 d<-read.delim(input,check.names=FALSE,colClasses="character")
 if(nrow(d)!=(if(site=="Donor")8413L else 12671L)||length(unique(d$Sample))!=189L||any(d$Sample=="GFP02.47")||
    unname(tools::md5sum(input))!=m$MD5)stop("Changed/incorrect corrected DoE input: ",site)
}

sites <- c("Donor", "Acceptor")
libraries <- c("GFP3125", "DoE")
library_labels <- c(GFP3125 = "GFP_optimized", DoE = "GFP_DOE")
predictors <- c(
  Splicetransformer = "SpliceTransformer",
  `Alphagenome-RAW` = "AlphaGenome (Raw)",
  `Alphagenome-USAGE` = "AlphaGenome (Usage)",
  SpliceAI = "SpliceAI",
  `Pangolin-RAW` = "Pangolin (Raw)",
  `Pangolin-USAGE` = "Pangolin (Usage)",
  OpenspliceAI = "OpenSpliceAI",
  GeneSplicer = "GeneSplicer",
  NNSplice = "NNSplice",
  PSSM = "PSSM",
  Splicefinder = "SpliceFinder",
  Spliceator = "Spliceator",
  MaxEntScan = "MaxEntScan"
)

categories <- c(
  cat_none = "No detected usage", cat_verylow = "(0, 0.02]",
  cat_low = "(0.02, 0.10]", cat_mid = "(0.10, 0.30]", cat_high = ">0.30"
)
colours <- setNames(
  c("#C6F6CE", "#FFD20A", "#FFA514", "#DF0B0B", "#5B2A91"),
  unname(categories)
)

read_checked <- function(path) {
  if (!file.exists(path)) stop("Missing source: ", path)
  data <- read_tsv(path, show_col_types = FALSE, progress = FALSE, name_repair = "check_unique")
  stop_for_problems(data)
  data
}

source_for <- function(library_id, site, method) {
  predictor <- paste(site,method,sep="_")
  run_root <- if(library_id=="DoE")doe_root else root
  ordinary <- file.path(run_root,paste("full",library_id,site,sep="_"))
  meta <- read_checked(file.path(ordinary,"run_metadata.tsv"))
  expected_constructs <- if(library_id=="DoE")189L else 3125L
  if(nrow(meta)!=1L||meta$Dataset!=library_id||meta$Site!=site||meta$Constructs!=expected_constructs)
   stop("Unexpected original fit population: ",ordinary)
  if(library_id=="DoE") {
   m<-doe_manifest[doe_manifest$Site==site,]
   if(meta$MD5!=m$MD5||meta$Rows_input!=m$Rows_input)stop("Ordinary DoE fit uses a different input: ",ordinary)
  }
  if(site=="Acceptor"&&method=="Alphagenome-USAGE") {
   rescue<-file.path(run_root,paste0("rescue_",library_id,"_Acceptor_AGU"))
   decision<-readLines(file.path(rescue,"DECISION.txt"),n=1L,warn=FALSE)
   if(library_id=="GFP3125") {
    if(!identical(decision,"FALLBACK SELECT: newton_from_bfgs"))stop("Original reviewed GFP rescue changed; inspect it before plotting")
    selection<-"FALLBACK SELECT";variant<-"newton_from_bfgs"
   } else {
    if(length(decision)!=1L||!grepl("^SELECT: ",decision))stop("New DoE rescue needs a reviewed standard selection")
    selection<-"SELECT";variant<-sub("^SELECT: ","",decision)
    if(!variant%in%c("newton_from_newton","bfgs_from_newton","newton_from_bfgs","bfgs_from_bfgs"))stop("Unknown rescue variant")
   }
   dir<-file.path(rescue,variant)
   audit<-read_checked(file.path(dir,"audit.tsv"))
   rescue_meta<-read_checked(file.path(dir,"metadata.tsv"))
   if(nrow(audit)!=1L||audit$Dataset!=library_id||audit$Variant!=variant||audit$Status!="CANDIDATE_OK"||
      nrow(rescue_meta)!=1L||rescue_meta$MD5!=meta$MD5)stop("Selected rescue audit/input mismatch")
   if(library_id=="DoE") {
    if(rescue_meta$N_full_rows!=12671L||!is.finite(audit$Maximum_absolute_gradient)||audit$Maximum_absolute_gradient>=.01)
     stop("New DoE selection does not meet the original population/gradient rule")
    pairwise<-read_checked(file.path(rescue,"pairwise_comparison.tsv"))
    if(!any(pairwise$Agreement & (pairwise$Variant_1==variant|pairwise$Variant_2==variant)))
     stop("Selected DoE rescue has no recorded agreeing comparison")
   }
   return(list(path=file.path(dir,"probabilities.tsv"),status=selection,variant=variant))
  }
  audit<-read_checked(file.path(ordinary,paste0(site,"_fullrow_standardized_audit.tsv")))
  row<-audit[which(audit$Predictor==predictor),]
  if(nrow(row)!=1L||row$Dataset!=library_id||row$Site!=site||row$Status!="CANDIDATE_OK")
   stop("Expected one CANDIDATE_OK ordinary fit: ",library_id," / ",predictor)
  list(path=file.path(ordinary,paste0(predictor,"_probabilities.tsv")),status="CANDIDATE_OK",variant=NA_character_)
}

read_grid <- function(path, site, method) {
  data <- read_checked(path)
  score_col <- if ("Score_real" %in% names(data)) "Score_real" else "score_real"
  cols <- c(score_col, names(categories))
  if (!all(cols %in% names(data)) ||
      !all(vapply(data[cols], is.numeric, logical(1)))) {
    stop("Missing or nonnumeric grid columns in ", path)
  }
  if (nrow(data) != 200L || !all(c("Site", "Predictor") %in% names(data)) ||
      anyNA(data$Site) || anyNA(data$Predictor) || any(data$Site != site) ||
      any(data$Predictor != paste(site, method, sep = "_"))) {
    stop("Unexpected grid size, site or predictor in ", path)
  }
  score <- data[[score_col]]
  prob <- as.matrix(data[names(categories)])
  if (any(!is.finite(score)) || any(diff(score) <= 0) ||
      any(!is.finite(prob)) || any(prob < -1e-8 | prob > 1 + 1e-8) ||
      any(abs(rowSums(prob) - 1) > 1e-8)) {
    stop("Invalid score grid or category probabilities in ", path)
  }
  # Remove floating-point excursions before drawing cumulative boundaries.
  prob[prob < 0] <- 0
  prob[prob > 1] <- 1
  prob <- prob / rowSums(prob)
  bands <- vector("list", length(categories))
  lower <- rep(0, length(score))
  for (i in rev(seq_along(categories))) {
    upper <- lower + prob[, i]
    bands[[i]] <- data.frame(
      score = score, ymin = lower, ymax = upper,
      category = unname(categories[i])
    )
    lower <- upper
  }
  list(range = range(score), bands = do.call(rbind, bands))
}

hatching <- function(observed, shared) {
  span <- diff(shared)
  gaps <- list(
    c(shared[1], min(observed[1], shared[2])),
    c(max(observed[2], shared[1]), shared[2])
  )
  pieces <- lapply(gaps, function(gap) {
    if (diff(gap) <= 0) return(NULL)
    # Work on a common 0–1 horizontal scale for consistent hatch spacing.
    bounds <- (gap - shared[1]) / span
    slope <- 4
    starts <- seq(-slope, 1, by = 0.17)
    left <- pmax(bounds[1], -starts / slope)
    right <- pmin(bounds[2], (1 - starts) / slope)
    keep <- left < right
    data.frame(
      x = shared[1] + left[keep] * span, xend = shared[1] + right[keep] * span,
      y = slope * left[keep] + starts[keep], yend = slope * right[keep] + starts[keep]
    )
  })
  do.call(rbind, pieces)
}

display_axis <- function(observed) {
  limits <- observed
  span <- diff(observed)
  # Include exact 0/1 only when already very close to an observed boundary.
  if (observed[1] >= 0 && observed[1] <= 0.02 * span) limits[1] <- 0
  if (observed[1] >= 0 && observed[2] <= 1 && 1-observed[2] <= 0.02 * span) limits[2] <- 1
  ticks <- pretty(limits, n = 5)
  ticks <- ticks[ticks >= limits[1] & ticks <= limits[2]]
  # Retain at least three readable marks even in unusually narrow ranges.
  if (length(ticks) < 3L) ticks <- seq(limits[1],limits[2],length.out=3L)
  list(limits=limits, breaks=ticks)
}

make_panel <- function(grid, shared, title, hatch = TRUE) {
  strokes <- if (hatch) hatching(grid$range, shared) else NULL
  p <- ggplot()
  if (!is.null(strokes) && nrow(strokes)) {
    p <- p + geom_segment(
      data = strokes, aes(x = x, xend = xend, y = y, yend = yend),
      colour = "grey78", linewidth = 0.3
    )
  }
  p +
    geom_ribbon(
      data = grid$bands, aes(x = score, ymin = ymin, ymax = ymax, fill = category),
      colour = NA
    ) +
    scale_fill_manual(values = colours, limits = names(colours), drop = FALSE) +
    scale_x_continuous(breaks = attr(shared, "axis_breaks"), expand = expansion(mult = 0)) +
    scale_y_continuous(breaks = seq(0, 1, 0.25), labels = scales::label_number(accuracy = 0.01),
                       expand = expansion(mult = 0)) +
    coord_cartesian(xlim = shared, ylim = c(0, 1)) +
    labs(title = title, x = NULL, y = NULL, fill = "Observed usage") +
    theme_classic(base_size = 10) +
    theme(
      plot.title = element_text(face = "bold", size = 10, hjust = 0.5),
      plot.margin = margin(t = 5.5, r = 16, b = 5.5, l = 16, unit = "pt")
    )
}

manifest <- list()
figures <- setNames(vector("list", length(sites)), sites)
for (site in sites) {
  pairs <- lapply(names(predictors), function(method) {
    grids <- lapply(libraries, function(library_id) {
      source <- source_for(library_id, site, method)
      grid <- read_grid(source$path, site, method)
      manifest[[length(manifest) + 1L]] <<- data.frame(
        Dataset = library_id, Site = site, Predictor = method,
        Label = unname(predictors[method]), Selection = source$status,
        Variant = source$variant, Source = source$path,
        MD5 = unname(tools::md5sum(source$path)),
        Score_min = grid$range[1], Score_max = grid$range[2]
      )
      grid
    })
    axis <- display_axis(grids[[match("GFP3125", libraries)]]$range)
    shared <- axis$limits
    attr(shared,"axis_breaks") <- axis$breaks
    panels <- Map(function(grid, library_id) {
      make_panel(grid, shared, library_labels[[library_id]], hatch = library_id == "DoE")
    }, grids, libraries)
    wrap_plots(panels, nrow = 1)
  })
  # Wrap each pair as one tile. Collect the identical legends once for the page.
  # The pair title is drawn inside each tile so nesting preserves it.
  pairs <- Map(function(pair, title) {
    title_panel <- ggplot() +
      annotate("text", x = 0.5, y = 0.5, label = title, fontface = "bold", size = 4) +
      xlim(0, 1) + ylim(0, 1) + theme_void()
    wrap_plots(list(title_panel, pair), ncol = 1, heights = c(0.16, 1))
  }, pairs, unname(predictors))

  caption <- paste(
    "Each curve is fitted within its library. Shared axes follow the GFP_optimized range, with near-zero/one limits rounded for display.",
    "Hatching marks scores outside the observed GFP_DOE range. No fitted predictions are extrapolated."
  )
  if (site == "Acceptor") {
    caption <- paste0(caption, "\nGFP_optimized AlphaGenome (Usage) uses the fallback candidate ",
                      "(maximum gradient 0.0103).")
  }
  figures[[site]] <- (wrap_plots(pairs, ncol = 2, guides = "collect") +
    plot_annotation(
      title = paste0(site, " - GFP_optimized versus GFP_DOE"),
      subtitle = "Predicted splice-site usage category probabilities by predictor score",
      caption = caption
    )) & theme(legend.position = "bottom")
}

if (length(manifest) != 52L) stop("Expected 52 probability sources")
if (!dir.create(out, recursive = TRUE)) stop("Cannot create output directory: ", out)
manifest <- do.call(rbind, manifest)
reference <- manifest[manifest$Dataset == "GFP3125", ]
reference_row <- match(paste(manifest$Site, manifest$Predictor),
                       paste(reference$Site, reference$Predictor))
manifest$Display_score_min <- vapply(reference_row,function(i) display_axis(c(reference$Score_min[i], reference$Score_max[i]))$limits[1],numeric(1))
manifest$Display_score_max <- vapply(reference_row,function(i) display_axis(c(reference$Score_min[i], reference$Score_max[i]))$limits[2],numeric(1))
write_tsv(manifest, file.path(out, "GFP3125_vs_DoE189_source_manifest.tsv"))
for (site in sites) {
  stem <- file.path(out, paste0(site, "_GFP3125_vs_DoE_multinomial"))
  ggsave(paste0(stem, ".pdf"), figures[[site]], width = 13, height = 18, bg = "white")
  ggsave(paste0(stem, ".png"), figures[[site]], width = 13, height = 18, dpi = 600, bg = "white")
  ggsave(paste0(stem, ".tiff"), figures[[site]], width = 13, height = 18, dpi = 600,
         compression = "lzw", bg = "white")
}
message("Outputs: ", normalizePath(out))
