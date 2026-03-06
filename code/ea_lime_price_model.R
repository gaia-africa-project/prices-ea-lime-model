# =============================================================================
# East Africa Agricultural Lime Price Model
# =============================================================================
#
# Description:
#   Generates pixel-level predictions of delivered agricultural lime price
#   across Ethiopia, Kenya, Rwanda, and Tanzania, based on:
#     (1) crusher gate prices
#     (2) a travel-time cost surface (Weiss et al. 2018)
#     (3) a price build-up coefficient (beta, USD/MT/minute of travel)
#
#   Outputs:
#     (a) Minimum delivered price raster (cheapest source at each pixel)
#     (b) Marketshed raster (which crusher is cheapest at each pixel)
#
# Price model (per pixel, per crusher i):
#   delivered_price_i = gate_price_i + (beta * travel_time_i)
#   output = min over i { delivered_price_i }
#
# Adapted from:
#   TZ_LSMS_maize_price_mapping_200120.R (Jordan Chamberlin, CIMMYT)
#
# Friction surface:
#   Weiss et al. (2018). A global map of travel time to cities to assess
#   inequalities in accessibility in 2015. Nature, 553, 333-336.
#   https://doi.org/10.1038/nature25181
#   Downloaded automatically via malariaAtlas::getRaster() (EA region only).
#   Cached to: data/friction/friction_weiss2018_ea.tif
#
# Gate price assumptions:
#   See memory/gate_price_assumptions.md for full documentation.
#   Phase 1: constant 55 USD/MT (upper bound of documented ex-factory range)
#   Phase 2: per-facility values pending field verification
#
# Beta coefficient:
#   0.37 USD/MT/minute — inherited from Tanzania maize transport cost model
#   (placeholder; see memory/gate_price_assumptions.md for estimation notes)
#
# Authors:  Jordan Chamberlin (CIMMYT)
# Created:  2026-03
# =============================================================================


#### 0. PACKAGES ---------------------------------------------------------------

library(raster)        # raster data handling
library(sp)            # spatial points/polygons (sp-class, compatible with gdistance)
library(gdistance)     # transition layers and accumulated cost surfaces
library(geodata)       # GADM country boundary download
library(malariaAtlas)  # friction surface download (Weiss et al. 2018)
library(dplyr)         # data wrangling


#### 1. DIRECTORIES AND PROJECTIONS --------------------------------------------

proj_dir       <- "C:/Users/JCHAMBERLIN/OneDrive - CIMMYT/PROJECTS/East_Africa_lime_price_modeling"
data_dir       <- file.path(proj_dir, "data")
friction_dir   <- file.path(data_dir, "friction")
admin_dir      <- file.path(data_dir, "admin")
transition_dir <- file.path(data_dir, "transition")
out_dir        <- file.path(proj_dir, "outputs")

# Create directories if they don't exist
for (d in c(data_dir, friction_dir, admin_dir, transition_dir, out_dir)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

# Coordinate reference systems
dd.prj   <- CRS("+proj=longlat +datum=WGS84 +no_defs")

# Africa LAEA projection (standard for continental Africa analyses)
laea.prj <- CRS("+proj=laea +lat_0=5 +lon_0=20 +x_0=0 +y_0=0
                  +datum=WGS84 +units=m +no_defs +ellps=WGS84 +towgs84=0,0,0")

# East Africa bounding box (WGS84, with ~1-degree buffer around study countries)
ea_ext <- extent(28, 48, -13, 16)   # xmin, xmax, ymin, ymax


#### 2. FRICTION SURFACE -------------------------------------------------------
#
# Weiss et al. (2018) global motorized travel friction surface.
# Units: minutes per meter (cost to traverse 1 m of each cell)
# Resolution: ~1 km (~30 arc-seconds)
# Conductance used in transition(): 1/friction = meters/minute (speed)
# accCost() output: cumulative travel time in minutes
#
# Downloaded automatically via the malariaAtlas R package, cropped to
# the East Africa bounding box — avoids downloading the ~1 GB global file.
# Result cached locally in data/friction/ and reloaded on subsequent runs.
#
# If malariaAtlas download fails (API changes, connectivity), see fallback
# instructions at the bottom of this section.

friction_file <- file.path(friction_dir, "friction_weiss2018_ea.tif")

if (!file.exists(friction_file)) {

  cat("Friction surface not found locally. Downloading from Malaria Atlas Project...\n")
  cat("  Surface: Weiss et al. 2018 motorized friction surface\n")
  cat("  Region: East Africa bounding box only (~10-50 MB)\n\n")

  # Build a simple bounding box polygon to constrain the download extent
  ea_bbox_sp <- as(ea_ext, "SpatialPolygons")
  proj4string(ea_bbox_sp) <- dd.prj

  # Download — malariaAtlas queries the MAP GeoServer and clips to shp extent
  # To list all available surfaces: malariaAtlas::listRaster()
  friction_dl <- malariaAtlas::getRaster(
    dataset_id = "Accessibility__202001_Global_Motorized_Friction_Surface",
    shp        = ea_bbox_sp
  )

  # Crop tightly to EA extent and save locally
  friction_ea <- crop(friction_dl, ea_ext)
  writeRaster(friction_ea, friction_file, overwrite = TRUE)
  cat("  Saved to:", friction_file, "\n")

} else {

  cat("Loading friction surface from local cache...\n")
  friction_ea <- raster(friction_file)

}

cat("  Dimensions:", nrow(friction_ea), "rows x", ncol(friction_ea), "cols\n")
cat("  Resolution:", paste(round(res(friction_ea), 5), collapse = " x "), "degrees\n")
cat("  Value range:", round(cellStats(friction_ea, min), 5),
    "to", round(cellStats(friction_ea, max), 4), "min/m\n")

plot(friction_ea,
     main = "Friction surface: East Africa (Weiss et al. 2018)\nUnits: minutes per meter",
     col  = rev(terrain.colors(50)))

# ---------------------------------------------------------------------------
# NOTE:
#   We eventually need to rewrite this to create the friction surface from
#   scratch (e.g. from OpenStreetMap road network + land cover).
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# FALLBACK: If malariaAtlas download fails, download the global file manually:
#   URL:  https://malariaatlas.org/research-project/accessibility-to-cities/
#   File: 2015_motorized_friction_surface.geotiff  (~1 GB)
#   Then run:
#     friction_ea <- raster("path/to/2015_motorized_friction_surface.geotiff") %>%
#                    crop(ea_ext)
#     writeRaster(friction_ea, friction_file, format="GTiff", overwrite=TRUE)
# ---------------------------------------------------------------------------


#### 3. ADMIN BOUNDARIES -------------------------------------------------------
#
# Uses geodata::gadm() to download GADM level-0 country boundaries.
# Files are cached to admin_dir after first download.

cat("Loading admin boundaries...\n")

# Download (or load from cache) — geodata returns terra SpatVector objects
eth_sv <- gadm("ETH", level = 0, path = admin_dir)
ken_sv <- gadm("KEN", level = 0, path = admin_dir)
rwa_sv <- gadm("RWA", level = 0, path = admin_dir)
tza_sv <- gadm("TZA", level = 0, path = admin_dir)

# Merge and convert to sp for compatibility with raster/gdistance
ea_boundary <- as(rbind(eth_sv, ken_sv, rwa_sv, tza_sv), "Spatial")
proj4string(ea_boundary) <- dd.prj

plot(ea_boundary, axes = TRUE, main = "East Africa study area")


#### 4. CRUSHER LOCATIONS ------------------------------------------------------

crushers_file <- file.path(data_dir, "east_africa_lime_production_facilities.csv")
crushers      <- read.csv(crushers_file, stringsAsFactors = FALSE)

cat("\nCrusher facilities loaded:", nrow(crushers), "locations\n")
print(crushers[, c("facility_name", "country", "latitude", "longitude")])

# ---------------------------------------------------------------------------
# GATE PRICES
# See memory/gate_price_assumptions.md for full documentation.
#
# PHASE 1 (active): Constant 55 USD/MT across all facilities.
#   Rationale: upper bound of documented ex-factory range (Kenya/Ethiopia).
#   Conservative — understates affordability in lower-cost markets.
# ---------------------------------------------------------------------------

crushers$gate_price_usdmt <- 55   # Phase 1: constant

# ---------------------------------------------------------------------------
# PHASE 2 (commented out): Per-facility prices.
#   To activate: comment out the Phase 1 line above and uncomment below.
#   NOTE: Rwanda prices are assumed (no field data); flag for validation.
# ---------------------------------------------------------------------------

# phase2_prices <- data.frame(
#   facility_name = c(
#     "Homa Lime Company (Koru)",           # Kenya; Gatsby Africa source
#     "Homa Lime Kowuor (Homa Bay area)",   # Kenya; associated operation
#     "Kenya Calcium Products (Tiwi)",      # Kenya; industrial producer
#     "Derba MIDROC Cement (Derba)",        # Ethiopia; public factory midpoint
#     "Butajira Lime Crusher (reported)",   # Ethiopia; assumed same range
#     "Dodoma Cement (Mvumi Mission area)", # Tanzania; estimated midpoint
#     "ALICOMEC (Gishyita)",                # Rwanda; ASSUMED — no field data
#     "Muganza Cement Plant (CIMERWA)",     # Rwanda; ASSUMED — no field data
#     "Musanze Cement Plant (CIMERWA)"      # Rwanda; ASSUMED — no field data
#   ),
#   gate_price_usdmt = c(50, 50, 50, 40, 40, 42, 55, 55, 55)
# )
# crushers <- merge(crushers, phase2_prices, by = "facility_name", all.x = TRUE)
# cat("WARNING: Rwanda gate prices are assumed values (55 USD/MT).",
#     "Validate before publication.\n")

# Create spatial points object (WGS84)
crusher_pts <- SpatialPointsDataFrame(
  coords      = crushers[, c("longitude", "latitude")],
  data        = crushers,
  proj4string = dd.prj
)

# Map crusher locations
plot(ea_boundary, axes = TRUE, main = "Crusher locations")
plot(crusher_pts, add = TRUE, pch = 19, col = "red", cex = 1.5)
text(coordinates(crusher_pts)[, 1], coordinates(crusher_pts)[, 2],
     labels = crushers$facility_name, cex = 0.55, pos = 4)


#### 5. TRANSITION LAYER -------------------------------------------------------
#
# Converts friction raster (minutes/meter) to a conductance transition layer.
# Using 8-direction movement (queen's case).
# geoCorrection(type="c") adjusts for the fact that diagonal cell connections
# are longer than cardinal ones, and that WGS84 cells vary in size with latitude.
#
# Building T and T2 is slow (~5-15 min for EA at 1km resolution).
# Both objects are cached to disk with saveRDS() and reloaded on subsequent
# runs, skipping the build step entirely.
#
# Cache invalidation: if you change the friction surface (e.g. switch to a
# new version or resolution), delete the cached .rds files to force a rebuild.

T_file  <- file.path(transition_dir, "T_weiss2018_ea.rds")
T2_file <- file.path(transition_dir, "T2_weiss2018_ea.rds")

if (!file.exists(T2_file)) {

  cat("\nBuilding transition layer (this may take several minutes)...\n")

  T  <- transition(friction_ea, function(x) 1/mean(x), directions = 8)
  T2 <- geoCorrection(T, type = "c", multpl = FALSE)

  saveRDS(T,  T_file)
  saveRDS(T2, T2_file)
  cat("  Transition layers cached to:\n")
  cat("   ", T_file,  "\n")
  cat("   ", T2_file, "\n")

} else {

  cat("\nLoading transition layers from cache...\n")
  cat("  (Delete .rds files in data/transition/ to force rebuild)\n")
  T  <- readRDS(T_file)
  T2 <- readRDS(T2_file)
  cat("  Done.\n")

}


#### 6. PRICE BUILD-UP: LOOP OVER CRUSHERS ------------------------------------
#
# Beta: transport cost coefficient (USD / MT / minute of travel)
#
# Current value: 0.37 USD/MT/min (inherited from TZ maize transport model)
# This implies: 60 min journey adds ~22 USD/MT to the gate price.
#
# To improve this estimate, consider:
#   (a) Truck hire surveys: collect USD/tonne/km; divide by average speed (km/min)
#   (b) Regression on observed farm-level lime prices vs. travel time to crusher
#   (c) Sensitivity runs at beta = 0.15, 0.37, 0.60 to bracket uncertainty
#   (d) Country-specific betas (road quality, fuel price, truck capacity differ)
#
# accCost() returns cumulative travel time in minutes from the source point.
# Unreachable pixels (e.g. ocean, data gaps) receive Inf; these propagate
# correctly through min() and are masked out at the end.

beta <- 0.37   # USD/MT/minute — PLACEHOLDER; see notes above

cat("\nRunning price build-up loop over", nrow(crusher_pts), "crushers...\n")
cat("  Beta coefficient:", beta, "USD/MT/minute\n\n")

price_stack <- stack()

for (i in seq_len(nrow(crusher_pts))) {

  cat("  [", i, "/", nrow(crusher_pts), "]",
      crusher_pts$facility_name[i],
      "| gate price:", crusher_pts$gate_price_usdmt[i], "USD/MT\n")

  # Cumulative travel time (minutes) from crusher i to every pixel
  acc_i <- accCost(T2, crusher_pts[i, ])

  # Delivered price surface for crusher i
  gate_i      <- crusher_pts$gate_price_usdmt[i]
  delivered_i <- gate_i + (beta * acc_i)

  # Assign a clean layer name (used in marketshed lookup table below)
  names(delivered_i) <- paste0(
    "c", sprintf("%02d", i), "_",
    gsub("[^A-Za-z0-9]", "_", crusher_pts$country[i])
  )

  price_stack <- addLayer(price_stack, delivered_i)
}

cat("\nAll crushers processed.\n")


#### 7. COMPOSITE OUTPUTS ------------------------------------------------------

# (a) Minimum delivered price (cheapest source at each pixel)
cat("Computing minimum price surface...\n")
min_price <- min(price_stack, na.rm = TRUE)
names(min_price) <- "min_delivered_price_usdmt"

# (b) Marketshed: index of the least-cost crusher at each pixel
#     which.min() returns layer index (1-based) of the minimum value per cell
cat("Computing marketshed...\n")
marketshed_idx <- which.min(price_stack)
names(marketshed_idx) <- "least_cost_crusher_idx"

# Crusher lookup table (to interpret marketshed raster values)
crusher_lookup <- data.frame(
  idx          = seq_len(nrow(crusher_pts)),
  facility     = crusher_pts$facility_name,
  country      = crusher_pts$country,
  gate_price   = crusher_pts$gate_price_usdmt
)
write.csv(crusher_lookup,
          file.path(out_dir, "crusher_index_lookup.csv"),
          row.names = FALSE)
cat("  Crusher index lookup saved.\n")

# Mask to land area of the 4 study countries
cat("Masking to East Africa land area...\n")
min_price_masked  <- mask(min_price,      ea_boundary)
marketshed_masked <- mask(marketshed_idx, ea_boundary)


#### 8. WRITE OUTPUTS ----------------------------------------------------------

# Phase label for file naming (update when switching to Phase 2)
phase_label <- "phase1_const55"

writeRaster(
  min_price_masked,
  filename  = file.path(out_dir, paste0("ea_lime_min_price_", phase_label, ".tif")),
  format    = "GTiff",
  overwrite = TRUE
)

writeRaster(
  marketshed_masked,
  filename  = file.path(out_dir, paste0("ea_lime_marketshed_", phase_label, ".tif")),
  format    = "GTiff",
  datatype  = "INT1U",   # integer (1–9 crushers); keeps file small
  overwrite = TRUE
)

cat("\nOutputs written to:", out_dir, "\n")
cat("  ea_lime_min_price_",    phase_label, ".tif\n", sep = "")
cat("  ea_lime_marketshed_",   phase_label, ".tif\n", sep = "")
cat("  crusher_index_lookup.csv\n")


#### 9. VISUALIZE --------------------------------------------------------------

# -- Minimum delivered price --
plot(min_price_masked,
     main = paste0("EA Lime: Minimum Delivered Price (USD/MT)\n",
                   "Gate price = 55 USD/MT (all facilities), ",
                   "beta = ", beta, " USD/MT/min"),
     col  = rev(heat.colors(25)),
     axes = TRUE)
plot(ea_boundary, add = TRUE, border = "grey40", lwd = 0.6)
plot(crusher_pts, add = TRUE, pch = 19, col = "dodgerblue", cex = 1.3)
text(coordinates(crusher_pts)[, 1], coordinates(crusher_pts)[, 2],
     labels = crusher_pts$facility_name, cex = 0.45, pos = 4, col = "dodgerblue4")

# -- Marketshed --
n_crushers <- nrow(crusher_pts)
plot(marketshed_masked,
     main   = paste0("EA Lime: Least-Cost Crusher Marketshed\n",
                     "(index corresponds to crusher_index_lookup.csv)"),
     col    = rainbow(n_crushers),
     breaks = seq(0.5, n_crushers + 0.5, by = 1),
     axes   = TRUE)
plot(ea_boundary, add = TRUE, border = "grey40", lwd = 0.6)
plot(crusher_pts, add = TRUE, pch = 19, col = "black", cex = 1.3)
legend("bottomright",
       legend = paste0(crusher_lookup$idx, ": ", crusher_lookup$facility),
       fill   = rainbow(n_crushers),
       cex    = 0.55,
       title  = "Crusher")


#### 10. SESSION INFO ----------------------------------------------------------

cat("\n--- Session info ---\n")
cat("R version:", R.version$version.string, "\n")
cat("Key packages:\n")
cat("  raster:        ", as.character(packageVersion("raster")),        "\n")
cat("  gdistance:     ", as.character(packageVersion("gdistance")),     "\n")
cat("  geodata:       ", as.character(packageVersion("geodata")),       "\n")
cat("  malariaAtlas:  ", as.character(packageVersion("malariaAtlas")),  "\n")
cat("  sp:            ", as.character(packageVersion("sp")),            "\n")
cat("\nModel parameters:\n")
cat("  Phase:            Phase 1 (constant gate price)\n")
cat("  Gate price:       55 USD/MT (all facilities)\n")
cat("  Beta coefficient:", beta, "USD/MT/minute\n")
cat("  Friction source:  Weiss et al. 2018 (motorized)\n")
cat("  N crushers:      ", nrow(crusher_pts), "\n")
cat("---\n")

# =============================================================================
# END OF SCRIPT
# =============================================================================
