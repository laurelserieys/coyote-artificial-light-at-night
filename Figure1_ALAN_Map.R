# =============================================================================
# Figure1_ALAN_Map.R
#
#   Render Figure 1: the composite study-area map over VIIRS night-light
#   radiance, with mean-ALAN bubbles.
#
# Pipeline stage: 9. Map figure  (see README.md for run order)
#
# Data are archived separately; see README.md for the Dryad DOI and
# Expected_Data_Layout.md for the directory structure these paths assume.
#
# Author: Laurel Serieys
# Code debugging and refactoring assistance: Anthropic's Claude
# =============================================================================

# --- Project configuration and shared functions -------------------------------
source("Coyote_Config.R")
# ============================================================
# ALAN manuscript figure — single composite, built entirely in R
# Panels: A) study site map, color-coded by study area, with the
#            "Study areas" color legend on the left and the "Mean ALAN"
#            size legend on the right, hugging the map on both sides
#         B) smoothed ALAN raster small-multiples, zoomed to each
#            site's brightest (highest-ALAN) sub-region, all the same
#            physical size, base names only (e.g. "Atlanta")
# No boxplot panel — dropped per request; final polish happens in
# Illustrator, so this exports both a PNG (for quick preview) and a
# vector PDF (best for Illustrator — text, borders, and the basemap stay
# fully editable/scalable there; only the raster tiles are pixel data,
# which is expected since that's real satellite imagery).
# Output sized to fit a standard 8.5 x 11 in portrait page.
#
# ---- CHANGES IN THIS VERSION (vs. the previous script) -----------------
# 1. URBAN vs RURAL is now shown on the map: rural study areas are drawn
#    with diagonal HATCHING inside their bubble, urban areas are plain
#    filled bubbles, and a third legend ("Landscape") explains it. Edit
#    the `rural_sites` vector below to change which sites are hatched.
# 2. The "Mean ALAN" size legend now tops out at an open-ended class: the
#    largest key is labelled "> 50" instead of "50", and any site whose
#    mean exceeds 50 nW/cm2/sr is drawn at that same largest bubble size
#    (so the biggest bubble on the map always matches the "> 50" key).
#    Change `alan_cap` below if you want that cut-off somewhere else.
# No new packages are required — the hatching is drawn with {grid}, which
# ships with R, so it stays fully vector (editable line segments) in the PDF.
# ============================================================

# ---- Robust package loading -----------------------------------------
# Installs anything missing, then attaches every package. Run this block
# by itself first if you get a "could not find function" / "there is no
# package called ..." error — it means a package below either isn't
# installed, or was installed but this session never actually attached
# it (e.g., you ran a later chunk without re-running the script from
# the top). This block fixes both cases in one go.
required_pkgs <- c("sf", "terra", "ggplot2", "ggspatial",
                   "rnaturalearth", "rnaturalearthdata", "patchwork", "grid")
missing_pkgs <- required_pkgs[!sapply(required_pkgs, requireNamespace, quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  install.packages(missing_pkgs)
}
invisible(lapply(required_pkgs, library, character.only = TRUE))

# NOTE on fonts: "Helvetica" is a base PostScript font name that renders
# natively on macOS (which is what this assumes, given the file paths
# below). If you ever run this on Windows/Linux and get a font-not-found
# warning, install {showtext} + {sysfonts}, register a Helvetica-alike
# (e.g., "Arial" or "Nimbus Sans"), and call showtext::showtext_auto()
# before plotting.
base_font <- "Helvetica"

# ============================================================
# >>> EDIT HERE: point this at your actual raster files <<<
# One .tif (or whatever format) per site, already clipped to roughly
# the study area. They do NOT need to be square or the same size —
# square_crop() below standardizes them.
# ============================================================
raster_paths <- c(
  "Denver"               = file.path(coyote_gis, "Denver_Coyotes", "Denver_VIIRS_Annual_2013_2015.tif"),
  "Los Angeles"          = file.path(coyote_gis, "Los_Angeles_Coyotes", "LosAngeles_VIIRS_Annual_AvgRad.tif"),
  "Atlanta"              = file.path(coyote_gis, "Atlanta_Coyotes", "Atlanta_VIIRS_Annual_AvgRad.tif"),
  "Chicago"              = file.path(coyote_gis, "Chicago_Coyotes", "Chicago_VIIRS_Annual_AvgRad.tif"),
  "Edmonton"             = file.path(coyote_gis, "Edmonton_Coyotes", "Edmonton_VIIRS_Annual_2013.tif"),
  "Prince Edward County" = file.path(coyote_gis, "Prince_Edward_Coyotes", "PEC_VIIRS_Annual_AvgRad_2013.tif"),
  "Ohio"                     = file.path(coyote_gis, "Ohio_Coyotes", "Ohio_VIIRS_Annual_AvgRad.tif"),
  "Georgia-South Carolina"   = file.path(coyote_gis, "GA_SC_coyotes", "GA_SC_VIIRS_2015_2016_2017.tif")
)

# ---- Color-code by STUDY AREA (not urban/rural) -------------------------
# One distinct hue per site. Used consistently for the map points and the
# panel-B tile borders, so a reader can track a given site by color.
# NOTE: these keys must match raster_paths' names EXACTLY (state/province
# code included) — sites$site is built from names(raster_paths), and
# scale_fill_manual() matches on the literal key string. A key here without
# the state code (e.g. "Denver" instead of "Denver, CO") simply won't match
# anything, and that site silently drops out of both the map color and the
# legend — which is what happened to Prince Edward County before this fix.
site_colors <- c(
  "Denver"               = "#E41A1C",
  "Los Angeles"          = "#377EB8",
  "Atlanta"              = "#4DAF4A",
  "Chicago"              = "#984EA3",
  "Edmonton"             = "#FF7F00",
  "Prince Edward County" = "#D99962",
  "Ohio"                     = "#F781BF",
  "Georgia-South Carolina"   = "#FFD700"
)

# ============================================================
# >>> EDIT HERE: which study areas are RURAL? <<<
# Anything listed here gets a hatched bubble on the map; everything else
# is drawn as a plain filled bubble. Names must match raster_paths exactly.
# ============================================================
rural_sites <- c("Prince Edward County", "Ohio", "Georgia-South Carolina")

# ---- Hatching appearance (rural bubbles) --------------------------------
# Spacing and line width are in MILLIMETRES on the printed page, so the
# hatch density looks the same in a small bubble and a large one, and does
# not change if you re-export the figure at a different size or dpi.
hatch_angle_deg  <- 45     # 45 = lower-left to upper-right
hatch_spacing_mm <- 0.7    # smaller = denser hatching
hatch_linewidth  <- 0.3    # ggplot linewidth units
hatch_colour     <- "black"  # try "white" instead if a dark fill swallows it

# ---- Size-legend cut-off ------------------------------------------------
# Sites brighter than this are drawn at the largest bubble size, and the
# top legend key reads "> 50" rather than "50", so the biggest bubble on
# the map and the biggest key in the legend always mean the same thing.
alan_cap    <- 50
alan_breaks <- c(10, 20, 30, 40, 50)

# ============================================================
# >>> OPTIONAL: manual override for a site's zoom center <<<
# If the automatic "brightest area" detection below still lands
# somewhere unrepresentative for a given site, add its name + a lon/lat
# here to force the zoom box to that location instead, e.g.:
# manual_hotspot_override <- list(
#   "Los Angeles, CA" = c(lon = -118.2437, lat = 34.0522)  # downtown LA
# )
manual_hotspot_override <- list()

# ============================================================
# >>> OPTIONAL: per-site zoom box size <<<
# Every site defaults to `side_length_m` below. Override individual sites
# here — e.g. zoom OUT for Ohio so it shows more than a single bright dot,
# or zoom IN for a site whose source raster clip is narrower than the
# default box (which otherwise shows as blank padding around the data).
# ============================================================
site_side_length_override <- list(
  "Ohio" = 70000   # 70 km instead of the default — more context, not just one hotspot
)

# ---- Helper: shorten "Denver, CO" -> "Denver" for display --------------
# Strips a trailing ", XX" state/province code so labels show just the
# base place name (e.g. "Denver, CO" -> "Denver"; "Prince Edward County, ON"
# -> "Prince Edward County"). Names with no such suffix (Ohio,
# Georgia-South Carolina) pass through unchanged. Used for both the
# panel-A legend labels and the panel-B tile titles.
short_name <- function(x) sub(",\\s*[A-Z]{2}$", "", x)

# ---- Helper: collapse a multi-layer raster to one layer ----------------
# Several of your source files (e.g. names with a year range like
# "2012_2023" or "2013_2024") are multi-band stacks — one layer per year
# — rather than a single composite. Averaging across years is also the
# sensible "mean ALAN over the study period" value anyway, so this
# collapses anything with >1 layer via a per-pixel mean (NA-safe).
# No-op if the raster is already single-layer.
collapse_to_single_layer <- function(r) {
  if (nlyr(r) > 1) app(r, fun = mean, na.rm = TRUE) else r
}

# ---- Helper: Gaussian smoothing kernel for focal() ---------------------
gaussian_kernel <- function(sigma = 1.5, radius = ceiling(3 * sigma)) {
  x <- -radius:radius
  k <- outer(x, x, function(i, j) exp(-(i^2 + j^2) / (2 * sigma^2)))
  k / sum(k)
}

# ---- Helper: locate the highest-ALAN AREA (not just pixel) -------------
# Searches on a heavily-smoothed version of the raster (search_sigma, much
# stronger than the sigma used for the displayed tiles) so the result is
# the center of the broad brightest region rather than a single spiky
# outlier pixel. Also masks out any candidate center whose box (of the
# given half_m half-width) would run into NA territory — either the
# raster's own outer edge, OR an internal hole from an irregular/diagonal
# clip boundary (e.g. a state/province line) — which is what was leaving
# white padding in Edmonton, LA, and PEC even after the edge-clamping
# below: clamping only respects the raster's rectangular bounding box, not
# the actual (possibly non-rectangular) shape of its valid data.
hotspot_center <- function(r, half_m, search_sigma = 4) {
  res_m <- terra::res(r)[1]
  win_cells <- max(1, round((2 * half_m) / res_m))
  if (win_cells %% 2 == 0) win_cells <- win_cells + 1  # keep the window symmetric

  valid_mask <- ifel(is.na(r), 0, 1)
  # fillvalue = 0 treats any window that extends past the raster's own
  # boundary as unsafe too, so edge-of-raster and internal-NA-hole cases
  # are both handled by the same check.
  safe_mask <- focal(valid_mask, w = win_cells, fun = "min", na.rm = FALSE, fillvalue = 0)

  r_search <- focal(r, w = gaussian_kernel(sigma = search_sigma), fun = "sum", na.rm = TRUE)
  r_search_safe <- mask(r_search, safe_mask, maskvalues = 0)

  v <- values(r_search_safe, mat = FALSE)
  if (all(is.na(v))) {
    # No location is fully "safe" (the raster is smaller than the box
    # everywhere) — fall back to the plain brightest pixel; square_crop()'s
    # edge-clamping will still pull the box as far inside the data as it can.
    v <- values(r_search, mat = FALSE)
    if (all(is.na(v))) {
      stop("Raster has no valid (non-NA) values — cannot locate an ALAN hotspot.")
    }
    idx <- which.max(v)
    return(xyFromCell(r_search, idx))
  }
  idx <- which.max(v)
  xyFromCell(r_search_safe, idx)   # 1-row matrix: columns x, y
}

# ---- Helper: local, minimal-distortion CRS centered on a raster --------
# A single fixed CRS (e.g. CONUS Albers) badly distorts a "square" meters
# box for sites far from its zone — this was almost certainly why Prince
# Edward County (and to a lesser extent Edmonton) came out narrower than
# the other tiles. A small Lambert Azimuthal Equal-Area projection centered
# on each raster's own centroid keeps a 30 km box genuinely square
# everywhere, US or Canada, without needing per-region EPSG codes.
local_crs <- function(r) {
  bb <- st_bbox(project(r, "EPSG:4326"))
  lon0 <- mean(c(bb["xmin"], bb["xmax"]))
  lat0 <- mean(c(bb["ymin"], bb["ymax"]))
  sprintf("+proj=laea +lat_0=%f +lon_0=%f +datum=WGS84 +units=m +no_defs", lat0, lon0)
}

# ---- Helper: keep a square crop box fully inside the raster's own data -
# If the raw raster is at least as wide/tall as the box, shifts the center
# so the box doesn't run off the edge into NA territory (this is most of
# what was causing the blank/white padding inside the LA, Edmonton, and
# PEC tiles). If the raster itself is narrower than the box in some
# dimension, no shift can avoid it — that padding reflects a source clip
# smaller than the requested zoom, not a placement bug; use
# site_side_length_override above to shrink the box for that site instead.
clamp_center <- function(cx, cy, r, half) {
  e <- ext(r)
  xmin <- e$xmin; xmax <- e$xmax; ymin <- e$ymin; ymax <- e$ymax
  if ((xmax - xmin) >= 2 * half) {
    cx <- min(max(cx, xmin + half), xmax - half)
  } else {
    cx <- (xmin + xmax) / 2
  }
  if ((ymax - ymin) >= 2 * half) {
    cy <- min(max(cy, ymin + half), ymax - half)
  } else {
    cy <- (ymin + ymax) / 2
  }
  c(cx, cy)
}

# ---- Helper: force a raster to a square extent ------------------------
square_crop <- function(r, side_m, proj_crs, center_on = c("hotspot", "centroid"),
                        center_xy = NULL) {
  center_on <- match.arg(center_on)
  r_proj <- project(r, proj_crs)
  half <- side_m / 2

  if (!is.null(center_xy)) {
    cx <- center_xy[1]; cy <- center_xy[2]
  } else if (center_on == "hotspot") {
    xy <- hotspot_center(r_proj, half_m = half)
    cx <- xy[1, "x"]; cy <- xy[1, "y"]
  } else {
    bb <- st_bbox(r_proj)
    cx <- mean(c(bb["xmin"], bb["xmax"]))
    cy <- mean(c(bb["ymin"], bb["ymax"]))
  }

  clamped <- clamp_center(cx, cy, r_proj, half)
  cx <- clamped[1]; cy <- clamped[2]

  sq_ext <- ext(cx - half, cx + half, cy - half, cy + half)
  # crop() trims; extend() pads with NA if the raster is smaller than the
  # box — combine both so every site comes out the same side length
  extend(crop(r_proj, sq_ext, snap = "out"), sq_ext)
}

# ============================================================
# ---- Hatched bubbles: a small custom ggplot2 geom ------------------------
# WHY a custom geom: ggplot2 has no way to put a pattern inside a point.
# The usual workaround ({ggpattern}) only patterns polygons, which would
# mean giving up the `size` aesthetic — and with it the automatic, exactly
# matching "Mean ALAN" size legend. So instead this extends geom_point():
# the bubbles themselves are still ordinary ggplot2 points (same fill,
# same black stroke, same size scale, same legends as before), and the
# hatching is drawn on top as real line segments clipped to the circle.
#
# HOW IT IS SWITCHED ON: through the `linetype` aesthetic, which geom_point
# otherwise ignores. linetype "blank" = no hatching, anything else = hatched.
# Mapping landscape -> linetype therefore gives a genuine, automatic
# "Landscape" legend whose Rural key is itself a hatched circle.
# Nothing here needs editing for normal use.
# ============================================================

# Diameter, in mm on the page, of the circle that geom_point() actually
# draws for a given `size`/`stroke` (R draws pch 21 at 3/4 of its fontsize).
# This is what keeps the hatching exactly inside the circle at any size.
bubble_diameter_mm <- function(size, stroke) {
  0.75 * (size * .pt + stroke * .stroke / 2) / .pt
}

# A set of parallel chords filling a circle of diameter d_mm centred at (x, y).
# Chord endpoints are computed analytically (no clipping path needed), so
# this renders identically on every device, including vector PDF.
hatch_circle_grob <- function(x, y, d_mm, angle = hatch_angle_deg,
                              spacing_mm = hatch_spacing_mm,
                              colour = hatch_colour, linewidth = hatch_linewidth,
                              r_frac = 0.46) {
  if (!is.finite(d_mm) || d_mm <= 0) return(grid::nullGrob())
  gap <- spacing_mm / d_mm            # spacing expressed in circle-radii units
  R   <- r_frac                       # slightly inside the stroked border
  t   <- seq(-R, R, by = gap)
  t   <- t[abs(t) < R - 1e-6]
  if (!length(t)) return(grid::nullGrob())
  a   <- angle * pi / 180
  dir <- c(cos(a), sin(a)); nor <- c(-sin(a), cos(a))
  L   <- sqrt(R^2 - t^2)
  grid::segmentsGrob(
    x0 = grid::unit(0.5 + t * nor[1] - L * dir[1], "npc"),
    y0 = grid::unit(0.5 + t * nor[2] - L * dir[2], "npc"),
    x1 = grid::unit(0.5 + t * nor[1] + L * dir[1], "npc"),
    y1 = grid::unit(0.5 + t * nor[2] + L * dir[2], "npc"),
    gp = grid::gpar(col = colour, lwd = linewidth * .pt, lineend = "butt"),
    vp = grid::viewport(x = x, y = y,
                        width  = grid::unit(d_mm, "mm"),
                        height = grid::unit(d_mm, "mm"))
  )
}

is_hatched <- function(lt) {
  if (is.null(lt) || !length(lt)) return(FALSE)
  !is.na(lt) & !(as.character(lt) %in% c("blank", "0"))
}

GeomBubble <- ggproto("GeomBubble", GeomPoint,
  default_aes = local({ da <- GeomPoint$default_aes; da$linetype <- "blank"; da }),
  draw_panel = function(self, data, panel_params, coord, na.rm = FALSE, ...) {
    pts <- ggproto_parent(GeomPoint, self)$draw_panel(data, panel_params, coord,
                                                      na.rm = na.rm)
    p <- coord$transform(data, panel_params)
    idx <- which(is_hatched(p$linetype))
    if (!length(idx)) return(pts)
    hatches <- lapply(idx, function(i) {
      hatch_circle_grob(grid::unit(p$x[i], "npc"), grid::unit(p$y[i], "npc"),
                        bubble_diameter_mm(p$size[i], p$stroke[i]))
    })
    grid::grobTree(pts, do.call(grid::grobTree, hatches))
  },
  draw_key = function(data, params, size) {
    key <- draw_key_point(data, params, size)
    if (!isTRUE(is_hatched(data$linetype)[1])) return(key)
    sz <- if (is.null(data$size) || is.na(data$size[1])) 1.5 else data$size[1]
    st <- if (is.null(data$stroke) || is.na(data$stroke[1])) 0.5 else data$stroke[1]
    grid::grobTree(key, hatch_circle_grob(grid::unit(0.5, "npc"), grid::unit(0.5, "npc"),
                                          bubble_diameter_mm(sz, st)))
  }
)

geom_bubble <- function(mapping = NULL, data = NULL, stat = "identity",
                        position = "identity", ..., na.rm = FALSE,
                        show.legend = NA, inherit.aes = TRUE) {
  layer(geom = GeomBubble, mapping = mapping, data = data, stat = stat,
        position = position, show.legend = show.legend, inherit.aes = inherit.aes,
        params = list(na.rm = na.rm, ...))
}

# ---- 1. Load, smooth, and square-crop every site raster -----------------
side_length_m <- 30000  # default 30 km x 30 km footprint; see override list above

site_rasters <- lapply(raster_paths, rast)
site_rasters <- lapply(site_rasters, collapse_to_single_layer)
site_rasters_smooth <- lapply(site_rasters, focal, w = gaussian_kernel(sigma = 1.5), fun = "sum", na.rm = TRUE)

site_rasters_sq <- Map(function(r, nm) {
  crs_i <- local_crs(r)
  side_m_i <- if (nm %in% names(site_side_length_override)) site_side_length_override[[nm]] else side_length_m
  if (nm %in% names(manual_hotspot_override)) {
    ov <- manual_hotspot_override[[nm]]
    pt_proj <- st_transform(st_sfc(st_point(c(ov["lon"], ov["lat"])), crs = 4326), crs_i)
    xy <- st_coordinates(pt_proj)
    square_crop(r, side_m = side_m_i, proj_crs = crs_i, center_xy = c(xy[1, "X"], xy[1, "Y"]))
  } else {
    square_crop(r, side_m = side_m_i, proj_crs = crs_i, center_on = "hotspot")
  }
}, site_rasters_smooth, names(site_rasters_smooth))

# Shared color scale across all 8 tiles, capped at the 99th percentile of
# ALL pixels pooled across sites (rather than the raw max) so one outlier
# pixel elsewhere doesn't crush every other site toward black.
all_vals <- unlist(lapply(site_rasters_sq, values, na.rm = TRUE))
shared_vmax <- as.numeric(quantile(all_vals, 0.99, na.rm = TRUE))

# ---- 2. Basemap + site table for panel A ---------------------------------
na_states <- ne_states(country = c("United States of America", "Canada"), returnclass = "sf")

sites <- data.frame(
  site = names(raster_paths),
  lon  = c(-104.99, -118.24, -84.39, -87.63, -113.49, -77.15, -82.90, -81.50),
  lat  = c(  39.74,   34.05,  33.75,  41.88,   53.55,   44.00,  40.20,  33.10),
  mean_alan = sapply(site_rasters_sq, \(r) global(r, "mean", na.rm = TRUE)[1, 1])
)

# Urban / rural flag -> drives the hatching and the "Landscape" legend.
sites$landscape <- factor(ifelse(sites$site %in% rural_sites, "Rural", "Urban"),
                          levels = c("Urban", "Rural"))

# Value actually used for bubble SIZE: everything above alan_cap is drawn at
# the cap, matching the open-ended "> 50" key in the legend. mean_alan itself
# is left untouched, so nothing else in the script sees the capped value.
sites$alan_size <- pmin(sites$mean_alan, alan_cap)

# Console check: which sites (if any) fall in the open-ended top class, and
# what every site's mean actually is.
print(sites[order(-sites$mean_alan), c("site", "landscape", "mean_alan")], row.names = FALSE)
over_cap <- sites$site[sites$mean_alan > alan_cap]
message("Sites drawn at the '> ", alan_cap, "' bubble size: ",
        if (length(over_cap)) paste(over_cap, collapse = ", ") else "none")

# Legend labels: 10, 20, 30, 40, "> 50"
alan_labels <- as.character(alan_breaks)
alan_labels[length(alan_labels)] <- paste0("> ", alan_breaks[length(alan_breaks)])

# ---- 3. Panel A: locator map ----------------------------------------------
# Three guides now — "Study areas" (fill) at the bottom, "Mean ALAN" (size)
# and "Landscape" (urban/rural hatching) stacked on the right — all placed
# with ggplot2's native per-guide `position` argument (ggplot2 >= 3.5.0)
# rather than the old extract-the-legend-grob-and-place-it-with-patchwork
# trick, which silently dropped the bottom legend. If you get an error like
# "unused argument (position = ...)" here, your ggplot2 is older than 3.5.0
# — run install.packages("ggplot2") to update.
# Bubbles use shape 21 (fill + stroke) so every study-area circle gets a
# black border, both on the map and in the "Study areas" legend keys; rural
# sites additionally get diagonal hatching (see geom_bubble above).
panelA <- ggplot() +
  geom_sf(data = na_states, fill = "grey95", color = "grey60", linewidth = 0.2) +
  geom_bubble(data = sites,
              aes(x = lon, y = lat, fill = site, size = alan_size, linetype = landscape),
              shape = 21, color = "black", stroke = 0.8, alpha = 0.9) +
  scale_fill_manual(values = site_colors, name = "Study areas", labels = short_name,
                    guide = guide_legend(position = "bottom", nrow = 2, byrow = TRUE,
                                         order = 1,
                                         override.aes = list(size = 3.4, shape = 21,
                                                             color = "black", stroke = 0.8))) +
  scale_size_continuous(range = c(4, 12), name = "Mean ALAN\n(nW/cm²/sr)",
                        limits = c(0, alan_cap), breaks = alan_breaks, labels = alan_labels,
                        guide = guide_legend(position = "right", order = 2,
                                             override.aes = list(shape = 21, color = "black",
                                                                 fill = "grey50", stroke = 0.8))) +
  # Urban = no hatching, Rural = hatching. (The linetype aesthetic is just
  # the switch; geom_point itself never draws lines, so nothing else changes.)
  scale_linetype_manual(values = c(Urban = "blank", Rural = "solid"), name = "Landscape",
                        guide = guide_legend(position = "right", order = 3,
                                             override.aes = list(size = 5, shape = 21,
                                                                 fill = "grey75",
                                                                 color = "black", stroke = 0.8))) +
  coord_sf(xlim = c(-128, -64), ylim = c(24, 58), expand = FALSE) +
  annotation_scale(location = "bl", width_hint = 0.25,
                   pad_x = unit(0.15, "in"), pad_y = unit(0.15, "in")) +
  annotation_north_arrow(location = "br", which_north = "true",
                         pad_x = unit(0.2, "in"), pad_y = unit(0.2, "in"),
                         height = unit(0.55, "cm"), width = unit(0.55, "cm"),
                         style = north_arrow_minimal(text_size = 0)) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_family = base_font) +
  theme(legend.text = element_text(size = 8),
        legend.title = element_text(size = 9, face = "bold"),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, 0, 0),
        legend.spacing = unit(0, "pt"),
        # small gap so the "Landscape" legend doesn't collide with the
        # bottom of the "Mean ALAN" size legend stacked above it
        legend.spacing.y = unit(8, "pt"),
        panel.background = element_rect(fill = "#DCEEFA", color = NA),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
        panel.grid = element_blank(),
        plot.margin = margin(2, 2, 2, 2))

# ---- Helper: pull just the legend out of a ggplot as a standalone grob ---
# Still used below for panel B's ALAN colorbar (that extraction works fine
# — it's only the panel-A one that got replaced above). Avoids adding a
# cowplot dependency — grabs the "guide-box" grob directly from the plot.
extract_legend <- function(p) {
  g <- ggplotGrob(p)
  idx <- grep("guide-box", g$layout$name)
  if (length(idx) == 0) return(NULL)
  g$grobs[[idx[1]]]
}

# ---- 4. Panel B: raster small-multiples, zoomed to each site's hotspot ----
# Converts each SpatRaster to a plain x/y/value data frame (terra::as.data.frame)
# and plots with ggplot2::geom_raster() — avoids the tidyterra dependency
# entirely. 4 columns x 2 rows, alphabetical by site name.
raster_to_df <- function(r) {
  # na.rm = FALSE keeps every cell in the box (including NA padding) so
  # the plotted extent is always the FULL square for every site — this is
  # what makes all 8 tiles come out the same physical size, regardless of
  # how much real data a given site's clip actually has.
  df <- as.data.frame(r, xy = TRUE, na.rm = FALSE)
  names(df)[3] <- "value"   # rename whatever the layer's original name was
  df
}

wrap_label <- function(x, width = 14) paste(strwrap(x, width = width), collapse = "\n")

site_order_alpha <- sort(names(site_rasters_sq))

site_plots <- lapply(site_order_alpha, function(nm) {
  df <- raster_to_df(site_rasters_sq[[nm]])
  ggplot(df, aes(x = x, y = y, fill = value)) +
    geom_raster() +
    coord_equal() +
    # sqrt transform stretches out the low/dim end of the scale (so dim
    # areas stay visually distinguishable) and compresses the high end,
    # instead of a linear scale where anything below the brightest pixels
    # reads as near-black.
    scale_fill_viridis_c(option = "inferno", trans = "sqrt",
                         limits = c(0, shared_vmax),
                         name = "ALAN\n(nW/cm²/sr)", na.value = "white",
                         oob = scales::squish,
                         guide = guide_colorbar(barheight = unit(6, "cm"), barwidth = unit(0.5, "cm"))) +
    labs(title = wrap_label(short_name(nm))) +
    theme_void(base_family = base_font) +
    theme(legend.position = "right",
          legend.margin = margin(0, 0, 0, 0),
          legend.box.margin = margin(0, 0, 0, 0),
          legend.key.size = unit(0.45, "cm"),
          legend.text = element_text(size = 9, family = base_font),
          legend.title = element_text(size = 10, family = base_font),
          plot.title = element_text(size = 9.5, hjust = 0.5, lineheight = 0.9,
                                    color = "black", face = "bold"),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 1.1),
          plot.margin = margin(3, 3, 3, 3))
})

# Grid of tiles with no per-tile legends (removed below, extracted once
# instead) so all the freed-up width goes to the tiles themselves.
site_plots_grid <- lapply(site_plots, function(p) p + theme(legend.position = "none"))
site_grid <- wrap_plots(site_plots_grid, ncol = 4)

alan_legend <- extract_legend(site_plots[[1]])

# Matches panelA_map_row's widths exactly (grid | legend, no left spacer
# needed now that panel A no longer reserves a left legend column either),
# so the raster grid still lines up directly under the map.
panelB_row <- wrap_elements(full = site_grid) + wrap_elements(full = alan_legend) +
  plot_layout(widths = c(0.87, 0.13))

# ---- 5. Combine into one figure ---------------------------------------------
# panelA is a plain ggplot now (all three of its legends are handled
# internally via guide(position = ...)), so it just gets tagged directly like
# any normal plot. wrap_elements() still collapses panel B's multi-part row
# into a single element for tagging purposes.
final_fig <- panelA / wrap_elements(full = panelB_row) +
  plot_layout(heights = c(1.3, 1)) +
  plot_annotation(tag_levels = "A")

final_fig
# dpi bumped to 600 for a sharper PNG. The PDF is vector for everything
# except the raster tiles themselves (real satellite data, so pixel-
# limited by the source no matter what) — that's the one to bring into
# Illustrator for further polishing. The rural hatching is vector line
# segments there, so you can restyle or recolour it in Illustrator.
ggsave(file.path(data_root, "ALAN_plots_figures", "Figure1_ALAN_map_120226_hatched.pdf"),
       final_fig, width = 8.5, height = 11, units = "in", dpi = 600)
ggsave(file.path(data_root, "ALAN_plots_figures", "Figure1_ALAN_120226_hatched.png"),
       final_fig, width = 8.5, height = 11, units = "in", dpi = 600)
