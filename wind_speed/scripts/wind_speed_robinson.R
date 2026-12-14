# SDSU Climate Informatics Lab
# San Diego State University
# by Waverley Moody
# Supervised by Distinguished Professor Samuel Shen
# R Code Version 1.1.0
#
# A reproduction of the University of Washington General Circulation
# Animations Library by Professor John Michael Wallace.
#
# Script: wind_speed_robinson.R
# Description: Generates the 10m surface wind speed climatology animation from ERA5 reanalysis data (1979-2025, 5-week running mean), with mean wind vectors overlaid, rendered in the Robinson projection.
#
# Note: For the Plate Carrée, Foucaut, Nicolosi, and polar stereographic projections, see the other scripts in the wind_speed scripts folder.
#
# Version 1.1.0 (suggestions from Professor Wallace, December 2026):
#   - Color shading is semitransparent (alpha) so the wind arrows stand out.
#   - The 48 weekly means are interpolated in time to 365 daily frames.
#   - Arrow directions are computed from the projection itself, and arrow length
#     depends only on wind speed.

library(terra)
library(ncdf4)
library(rnaturalearth)
library(sf)
library(av)

# ── Paths ────────────────────────────────────────────────────────────────
data_file  <- "/Volumes/CLIMATEDATA/era5/wind_speed/wind_climatology_1979_2025_rm5.nc"
output_dir <- "/Users/waverleymoody/Downloads/wind_animation_v1.2_R"
video_path <- file.path(output_dir, "wind_climatology_robinson.mp4")
frames_dir <- file.path(output_dir, "robinson", "frames")
dir.create(frames_dir, showWarnings = FALSE, recursive = TRUE)

# ── Plot settings ────────────────────────────────────────────────────────
alpha         <- 0.7   # opacity of the color shading (1 = opaque)
fps           <- 24    # 365 daily frames -> about 15 seconds
arrows_across <- 48    # arrows across the map, evenly spaced on the page
map_pixels    <- 1800  # horizontal resolution of the projected shading
arrow_scale   <- 300   # wind speed (m/s) whose arrow would span the map width
vmin <- 0
vmax <- 16

# ── Colormap with uneven stop positions ──────────────────────────────────
wind_color_stops <- c(
  '#ffffff', # white         (0 m/s)
  '#d0e8f0', # light blue    (3 m/s)
  '#469a46', # light green   (5.5 m/s)
  '#ffff00', # yellow        (7 m/s)
  '#ff6600', # orange        (8 m/s)
  '#ff3300', # darker orange (9.5 m/s)
  '#ff0000', # light red     (11 m/s)
  '#cc0000', # red           (13 m/s)
  '#990000', # dark red      (14.5 m/s)
  '#660000'  # darkest red   (16 m/s)
)
wind_positions <- c(0.00, 0.20, 0.35, 0.44, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00)
n_colors <- 35
stops <- t(col2rgb(wind_color_stops)) / 255
mix   <- apply(stops, 2, function(ch)
  approx(wind_positions, ch, xout = seq(0, 1, length.out = n_colors))$y)
wind_palette <- rgb(mix[, 1], mix[, 2], mix[, 3], alpha = alpha)

# ── Time interpolation: weekly -> daily ──────────────────────────────────
# A periodic cubic spline through the weekly means, so December flows into
# January, using the real start dates (1st, 8th, 15th, 22nd). The spline is
# linear in the data, so it reduces to a (48 x 365) weight table. On the 48
# original dates the weekly mean is reproduced exactly.
nc <- nc_open(data_file)
frame_labels <- as.character(ncvar_get(nc, "frame_label"))
n_weeks   <- length(frame_labels)
jan1      <- as.Date("2001-01-01")   # any non-leap year
parts     <- strsplit(trimws(frame_labels), " +")
node_days <- sapply(parts, function(p)
  as.numeric(as.Date(sprintf("2001-%02d-%02d", match(p[1], month.abb),
                             as.integer(p[2]))) - jan1))
weights <- t(sapply(seq_len(n_weeks), function(k) {
  y <- as.numeric(seq_len(n_weeks) == k)
  spline(c(node_days, 365), c(y, y[1]), xout = 0:364, method = "periodic")$y
}))

day_label <- function(day) {
  d <- jan1 + day - 1
  sprintf("%s %d; 1979\u20132025 5-Week Running Mean, interpolated daily",
          month.abb[as.integer(format(d, "%m"))], as.integer(format(d, "%d")))
}

# ── Bilinear sampling of the 0.25 degree grid, wrapping in longitude ─────
bilinear <- function(lon, lat) {
  ci <- (lon %% 360) / 0.25
  ri <- pmin(pmax((90 - lat) / 0.25, 0), 720)
  c0 <- floor(ci); r0 <- pmin(floor(ri), 719)
  fc <- ci - c0;   fr <- ri - r0
  c1 <- (c0 + 1) %% 1440; c0 <- c0 %% 1440
  at <- function(cc, rr) cc + 1 + rr * 1440   # ncdf4 stores longitude first
  list(i00 = at(c0, r0), i10 = at(c1, r0), i01 = at(c0, r0 + 1), i11 = at(c1, r0 + 1),
       fc = fc, fr = fr)
}
sample_field <- function(field, b) {
  (1 - b$fr) * ((1 - b$fc) * field[b$i00] + b$fc * field[b$i10]) +
    b$fr * ((1 - b$fc) * field[b$i01] + b$fc * field[b$i11])
}
read_week <- function(name, k) {
  as.vector(ncvar_get(nc, name, start = c(1, 1, k), count = c(1440, 721, 1)))
}
sample_weeks <- function(name, b) {
  sapply(seq_len(n_weeks), function(k) sample_field(read_week(name, k), b))
}

# ── Arrow directions ─────────────────────────────────────────────────────
# Page directions of local east and north, by finite differences. Steps are
# taken toward the map center so they never cross the map edge.
unit_vectors <- function(forward, lon, lat, center = 0, eps = 0.01) {
  dlon <- ifelse((lon - center + 180) %% 360 - 180 > 0, -eps, eps)
  dlat <- ifelse(lat > 0, -eps, eps)
  p0 <- forward(lon, lat)
  list(e = (forward(lon + dlon, lat) - p0) / (dlon * cos(lat * pi / 180)),
       n = (forward(lon, lat + dlat) - p0) / dlat)
}
rotate_wind <- function(u, v, basis) {
  xy <- basis$e * u + basis$n * v
  xy * sqrt(u^2 + v^2) / pmax(sqrt(rowSums(xy^2)), 1e-12)
}

# ── Basemap lines ────────────────────────────────────────────────────────
# Lines are handled as plain coordinates, split wherever Natural Earth polygons
# were cut along the dateline or the South Pole, so no false lines are drawn.
line_coords <- function(layer) {
  geom <- st_geometry(layer)
  if (any(grepl("POLYGON", st_geometry_type(geom))))
    geom <- st_cast(geom, "MULTILINESTRING")
  xy <- st_coordinates(geom)
  id <- apply(xy[, -(1:2), drop = FALSE], 1, paste, collapse = "-")
  list(lon = xy[, 1], lat = xy[, 2], id = id)
}
# Returns segments (x0, y0, x1, y1); `keep` says which longitudes/latitudes to draw
project_lines <- function(l, forward, keep = function(lon, lat) TRUE) {
  n <- length(l$lon); a <- 1:(n - 1); b <- 2:n
  on_cut <- (abs(l$lon[a]) > 179.99 & abs(l$lon[b]) > 179.99) |
    (l$lat[a] < -89.9 | l$lat[b] < -89.9)
  ok <- l$id[a] == l$id[b] & abs(l$lon[a] - l$lon[b]) < 180 & !on_cut &
    keep(l$lon[a], l$lat[a]) & keep(l$lon[b], l$lat[b])
  xy <- forward(l$lon, l$lat)
  s <- cbind(xy[a[ok], , drop = FALSE], xy[b[ok], , drop = FALSE])
  s[rowSums(!is.finite(s)) == 0, ]
}
draw_lines <- function(s, lwd) segments(s[, 1], s[, 2], s[, 3], s[, 4], lwd = lwd)

cat("Loading basemap layers...\n")
coast   <- line_coords(ne_coastline(scale = 50, returnclass = "sf"))
borders <- line_coords(ne_countries(scale = 50, returnclass = "sf"))
states  <- line_coords(ne_states(country = "United States of America", returnclass = "sf"))

# ── Projected grids ──────────────────────────────────────────────────────
target_crs <- "+proj=robin +R=6371000 +units=m +no_defs"
lonlat     <- "+proj=longlat +R=6371000 +no_defs"
forward <- function(lon, lat) project(cbind(lon, lat), from = lonlat, to = target_crs)
inverse <- function(x, y) project(cbind(x, y), from = target_crs, to = lonlat)
edge_lat <- seq(-90, 90, length.out = 361)
boundary <- rbind(forward(rep(-179.9999, 361), edge_lat),
                  forward(rep(179.9999, 361), rev(edge_lat)))
xr <- range(boundary[, 1]); yr <- range(boundary[, 2])

# Even grid of cell centers over the map, top row first
page_grid <- function(nx) {
  ny <- round(nx * diff(yr) / diff(xr))
  g  <- expand.grid(x = xr[1] + (seq_len(nx) - 0.5) / nx * diff(xr),
                    y = yr[2] - (seq_len(ny) - 0.5) / ny * diff(yr))
  ll  <- inverse(g$x, g$y)
  off <- !is.finite(ll[, 1]) | !is.finite(ll[, 2])
  ll[off, ] <- 0   # off the map: placeholder, hidden below
  back <- forward(ll[, 1], ll[, 2])
  inside <- !off & sqrt((back[, 1] - g$x)^2 + (back[, 2] - g$y)^2) < 1000
  inside[is.na(inside)] <- FALSE
  list(x = g$x, y = g$y, lon = ll[, 1], lat = ll[, 2], inside = inside, nx = nx, ny = ny)
}

cat("Sampling the 48 weekly means...\n")
pg      <- page_grid(map_pixels)
speed48 <- sample_weeks("wind_speed", bilinear(pg$lon, pg$lat))
ar      <- page_grid(arrows_across)
keep    <- ar$inside & abs(ar$lat) < 87
ar      <- list(x = ar$x[keep], y = ar$y[keep], lon = ar$lon[keep], lat = ar$lat[keep])
ab      <- bilinear(ar$lon, ar$lat)
u48     <- sample_weeks("u10", ab)
v48     <- sample_weeks("v10", ab)
basis   <- unit_vectors(forward, ar$lon, ar$lat)
nc_close(nc)

coast_p   <- project_lines(coast, forward)
borders_p <- project_lines(borders, forward)
states_p  <- project_lines(states, forward)

# Graticule, as projected lines
meridians <- lapply(c(-90, 0, 90), function(l) forward(rep(l, 181), seq(-90, 90, length.out = 181)))
parallels <- lapply(c(-45, 0, 45), function(l) forward(seq(-179.99, 179.99, length.out = 361), rep(l, 361)))

# ── Drawing helpers ──────────────────────────────────────────────────────
speed_raster <- function(speed, nx, ny) {
  bin <- pmin(pmax(floor((speed - vmin) / (vmax - vmin) * n_colors) + 1, 1), n_colors)
  as.raster(matrix(wind_palette[bin], nrow = ny, ncol = nx, byrow = TRUE))
}
# White cover over everything outside the map outline, then the outline itself
draw_outline <- function(boundary) {
  u <- par("usr")
  m <- 0.02 * (u[2] - u[1])
  polypath(c(u[1] - m, u[2] + m, u[2] + m, u[1] - m, NA, boundary[, 1]),
           c(u[3] - m, u[3] - m, u[4] + m, u[4] + m, NA, boundary[, 2]),
           col = "white", border = NA, rule = "evenodd", xpd = NA)
  polygon(boundary[, 1], boundary[, 2], border = "black", lwd = 1.2, xpd = NA)
}
draw_arrows <- function(x, y, w, width) {
  ok <- sqrt(rowSums(w^2)) > 0.05
  d  <- w * width / arrow_scale
  suppressWarnings(arrows(x[ok], y[ok], x[ok] + d[ok, 1], y[ok] + d[ok, 2],
                          length = 0.035, angle = 20, lwd = 1.0, col = "black"))
}
# Place a panel by its position on the page (left, right, bottom, top)
panel <- function(fig, xlim, ylim, new = TRUE) {
  par(fig = fig, mar = c(0, 0, 0, 0), new = new)
  plot(NA, xlim = xlim, ylim = ylim, axes = FALSE, xlab = "", ylab = "",
       xaxs = "i", yaxs = "i")
}
draw_titles_and_colorbar <- function(day, bar) {
  panel(c(0, 1, 0, 1), c(0, 1), c(0, 1))
  text(0.05, 0.96, "ERA-5 | Climate Reanalyzer", adj = c(0, 0.5), font = 2, cex = 0.85)
  text(0.95, 0.96, day_label(day), adj = c(1, 0.5), font = 2, cex = 0.85)
  rasterImage(as.raster(matrix(wind_palette, nrow = 1)), bar[1], bar[3], bar[2], bar[4],
              interpolate = FALSE)
  rect(bar[1], bar[3], bar[2], bar[4], border = "black", lwd = 1.2)
  ticks <- seq(vmin, vmax, 2)
  tx <- bar[1] + (ticks - vmin) / (vmax - vmin) * (bar[2] - bar[1])
  segments(tx, bar[3], tx, bar[3] - 0.008)
  text(tx, bar[3] - 0.022, ticks, cex = 0.75)
  text(mean(bar[1:2]), bar[3] - 0.052, "Wind Speed at 10 m (m/s)", cex = 0.95)
}

# ── Render ───────────────────────────────────────────────────────────────
frame_paths <- file.path(frames_dir, sprintf("frame_%03d.png", 0:364))

for (day in 1:365) {
  speed <- as.vector(speed48 %*% weights[, day])
  wind  <- rotate_wind(as.vector(u48 %*% weights[, day]),
                       as.vector(v48 %*% weights[, day]), basis)

  png(frame_paths[day], width = 1920, height = 1200, res = 160)
  panel(c(0.06, 0.96, 0.19, 0.92), xr, yr, new = FALSE)
  rasterImage(speed_raster(speed, pg$nx, pg$ny), xr[1], yr[1], xr[2], yr[2], interpolate = FALSE)
  for (m in c(meridians, parallels)) lines(m[, 1], m[, 2], col = "gray", lwd = 0.4)
  draw_lines(coast_p, 1.0)
  draw_lines(borders_p, 0.8)
  draw_lines(states_p, 0.5)
  draw_arrows(ar$x, ar$y, wind, diff(xr))
  draw_outline(boundary)
  for (lat in c(-90, -45, 0, 45, 90)) {
    p <- forward(-179.9999, lat)
    text(p[1], p[2], if (lat == 0) "0\u00b0" else paste0(abs(lat), "\u00b0", if (lat > 0) "N" else "S"),
         pos = 2, offset = if (abs(lat) == 90) 1.0 else 0.4, cex = 0.75, xpd = NA)
  }
  for (lon in c(-180, -90, 0, 90, 180)) {
    p <- forward(lon * 0.999999, -90)
    text(p[1], p[2], paste0(abs(lon), "\u00b0", if (lon == -90) "W" else if (lon == 90) "E"),
         pos = 1, offset = 0.4, cex = 0.75, xpd = NA)
  }

  draw_titles_and_colorbar(day, c(0.26, 0.76, 0.10, 0.14))
  dev.off()
  if (day %% 30 == 0 || day == 365) cat(sprintf("Rendered frame %d/365\n", day))
}

av_encode_video(frame_paths, output = video_path, framerate = fps, codec = "libx264")
cat(sprintf("Done! Animation saved to: %s\n", video_path))
