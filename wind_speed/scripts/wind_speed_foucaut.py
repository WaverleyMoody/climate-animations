"""
SDSU Climate Informatics Lab
San Diego State University
by Waverley Moody
Supervised by Distinguished Professor Samuel Shen
Python Code Version 1.1.0

A reproduction of the University of Washington General Circulation
Animations Library by Professor John Michael Wallace.

Script: wind_speed_foucaut.py
Description: Generates the 10m surface wind speed climatology animation from ERA5 reanalysis data (1979-2025, 5-week running mean), with mean wind vectors overlaid, rendered in the Foucaut projection.
Note: For the Plate Carrée, Robinson, Nicolosi, and polar stereographic projections, see the other scripts in the wind_speed scripts folder.

Version 1.1.0 (suggestions from Professor Wallace, December 2026):
  - Color shading is semitransparent (ALPHA) so the wind arrows stand out.
  - The 48 weekly means are interpolated in time to 365 daily frames.
  - Arrow directions are computed from the projection itself. Version 1.0.0 used
    Cartopy's quiver(transform=PlateCarree()), which treats (u, v) as degrees of
    longitude and latitude and turns the arrows the wrong way at high latitudes.
  - Arrows are evenly spaced on the page, so they do not crowd near the poles.
"""

import datetime as dt
from pathlib import Path

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import imageio.v2 as imageio
import matplotlib
matplotlib.use('Agg')
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import shapely.geometry as sgeom
import xarray as xr
from scipy.interpolate import CubicSpline
from scipy.ndimage import map_coordinates

matplotlib.rcParams['font.family'] = 'Arial'

# ── Paths ────────────────────────────────────────────────────────────────────
DATA_FILE = Path('/Volumes/CLIMATEDATA/era5/wind_speed/wind_climatology_1979_2025_rm5.nc')
OUTPUT_DIR = Path('/Users/waverleymoody/Downloads/wind_animation_v1.2')
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
VIDEO_OUT = OUTPUT_DIR / 'wind_climatology_foucaut.mp4'

# ── Plot settings ─────────────────────────────────────────────────────────────
ALPHA = 0.7          # opacity of the color shading (1 = opaque, as in v1.0.0)
FPS = 24             # 365 daily frames -> about 15 seconds
ARROWS_ACROSS = 48   # arrows across the map, evenly spaced on the page
MAP_PIXELS = 1800    # horizontal resolution of the projected shading
VMIN, VMAX = 0, 16

colors = [
    (0.00,  '#ffffff'),  # white        (0 m/s)
    (0.20,  '#d0e8f0'),  # light blue   (3 m/s)
    (0.35,  '#469a46'),  # light green  (5.5 m/s)
    (0.44,  '#ffff00'),  # yellow       (7 m/s)
    (0.50,  '#ff6600'),  # orange       (8 m/s)
    (0.60,  '#ff3300'),  # darker orange(9.5 m/s)
    (0.70,  '#ff0000'),  # light red    (11 m/s)
    (0.80,  '#cc0000'),  # red          (13 m/s)
    (0.90,  '#990000'),  # dark red     (14.5 m/s)
    (1.00,  '#660000'),  # darkest red  (16 m/s)
]
CMAP = mcolors.LinearSegmentedColormap.from_list('custom_wind', colors, N=35)


# ── Custom Foucaut projection ─────────────────────────────────────────────────
class Foucaut(ccrs.Projection):
    """PROJ's plain `fouc` operation (NOT `fouc_s`/Foucaut Sinusoidal)."""

    def __init__(self):
        super().__init__(proj4_params=[('proj', 'fouc')])

        lats = np.linspace(-90, 90, 200)
        lons_left = np.full_like(lats, -180)
        lons_right = np.full_like(lats, 180)
        all_lons = np.concatenate([lons_left, lons_right[::-1]])
        all_lats = np.concatenate([lats, lats[::-1]])

        xyz = self.transform_points(ccrs.Geodetic(), all_lons, all_lats)
        x, y = xyz[:, 0], xyz[:, 1]
        valid = np.isfinite(x) & np.isfinite(y)
        x, y = x[valid], y[valid]

        self._boundary = sgeom.LinearRing(zip(x, y))
        self._x_limits = (x.min(), x.max())
        self._y_limits = (y.min(), y.max())

    @property
    def boundary(self):
        return self._boundary

    @property
    def x_limits(self):
        return self._x_limits

    @property
    def y_limits(self):
        return self._y_limits

    @property
    def threshold(self):
        return 1e4


PROJ_CRS = Foucaut()

# ── Load pre-computed climatology (48 weekly means) ───────────────────────────
ds = xr.open_dataset(DATA_FILE)
speed48 = ds['wind_speed'].values   # latitude 90 to -90, longitude 0 to 359.75
u48_full = ds['u10'].values
v48_full = ds['v10'].values


def sample(field, index):
    """Bilinear interpolation of a global field, wrapping in longitude."""
    wrapped = np.hstack([field, field[:, :1]])
    return map_coordinates(wrapped, index, order=1, mode='nearest')


def grid_index(lon, lat):
    """Fractional (row, column) position of each point on the 0.25 degree grid."""
    return np.array([(90 - lat) / 0.25, (lon % 360) / 0.25])


def unit_vectors(project, lon, lat, center=0.0, eps=0.01):
    """Page directions of local east and north, by finite differences.

    Steps are taken toward the map center so they never cross the map edge.
    """
    dlon = np.where((lon - center + 180) % 360 - 180 > 0, -eps, eps)
    dlat = np.where(lat > 0, -eps, eps)
    x0, y0 = project(lon, lat)
    xe, ye = project(lon + dlon, lat)
    xn, yn = project(lon, lat + dlat)
    k = dlon * np.cos(np.radians(lat))
    return (xe - x0) / k, (ye - y0) / k, (xn - x0) / dlat, (yn - y0) / dlat


def rotate(u, v, basis):
    """Turn east/north winds into page x/y, keeping length equal to wind speed."""
    ex, ey, nx, ny = basis
    x, y = ex * u + nx * v, ey * u + ny * v
    k = np.hypot(u, v) / np.maximum(np.hypot(x, y), 1e-12)
    return x * k, y * k


# ── Projected grids ───────────────────────────────────────────────────────────
PC = ccrs.PlateCarree()
X0, X1 = PROJ_CRS.x_limits
Y0, Y1 = PROJ_CRS.y_limits


def project(lon, lat):
    p = PROJ_CRS.transform_points(PC, lon, lat)
    return p[..., 0], p[..., 1]


def page_grid(nx):
    """Even grid of cell centers over the map, with longitude and latitude."""
    ny = round(nx * (Y1 - Y0) / (X1 - X0))
    x, y = np.meshgrid(X0 + (np.arange(nx) + 0.5) / nx * (X1 - X0),
                       Y0 + (np.arange(ny) + 0.5) / ny * (Y1 - Y0))
    p = PC.transform_points(PROJ_CRS, x, y)
    lon, lat = p[..., 0], p[..., 1]
    # Points off the map have no inverse; give them a placeholder position
    off = ~(np.isfinite(lon) & np.isfinite(lat))
    lon, lat = np.where(off, 0, lon), np.where(off, 0, lat)
    xb, yb = project(lon, lat)
    inside = ~off & (np.hypot(xb - x, yb - y) < 1000)
    return x, y, lon, lat, inside


_, _, m_lon, m_lat, _ = page_grid(MAP_PIXELS)
map_index = grid_index(m_lon, m_lat)

arrow_x, arrow_y, a_lon, a_lat, inside = page_grid(ARROWS_ACROSS)
inside &= np.abs(a_lat) < 87
arrow_x, arrow_y, a_lon, a_lat = (g[inside] for g in (arrow_x, arrow_y, a_lon, a_lat))
a_index = grid_index(a_lon, a_lat)
a_basis = unit_vectors(project, a_lon, a_lat)
u48 = np.array([sample(f, a_index) for f in u48_full])
v48 = np.array([sample(f, a_index) for f in v48_full])
del u48_full, v48_full

# ── Time interpolation: weekly -> daily ───────────────────────────────────────
# A periodic cubic spline through the weekly means, so December flows into
# January. It uses the real start dates (1st, 8th, 15th, 22nd), because the gap
# from the 22nd to the next 1st is longer than 7 days. The spline is linear in
# the data, so it reduces to a (365 x 48) weight table, which keeps memory low.
# On the 48 original dates the weekly mean is reproduced exactly.
JAN1 = dt.date(2001, 1, 1)  # any non-leap year
node_days = [(dt.datetime.strptime(f'{s} 2001', '%b %d %Y').date() - JAN1).days
             for s in ds['frame_label'].values.astype(str)]
identity = np.eye(len(node_days))
weights = CubicSpline(node_days + [365], np.vstack([identity, identity[:1]]),
                      bc_type='periodic')(np.arange(365)).astype('float32')


def field_on_day(weekly, day):
    """Interpolated field for the week starting on this day of the year."""
    return np.tensordot(weights[day], weekly, axes=1)


def day_label(day):
    d = JAN1 + dt.timedelta(days=day)
    return f'{d:%b} {d.day}; 1979–2025 5-Week Running Mean, interpolated daily'


def speed_image(day):
    return np.clip(sample(field_on_day(speed48, day), map_index), 0, None)


def arrows(day):
    return rotate(field_on_day(u48, day), field_on_day(v48, day), a_basis)


# ── Build the figure once; only the data change from frame to frame ───────────
fig = plt.figure(figsize=(12, 9), dpi=160, facecolor='white')
ax = fig.add_axes([0.06, 0.15, 0.90, 0.765], projection=PROJ_CRS)

im = ax.imshow(speed_image(0), origin='lower', extent=(X0, X1, Y0, Y1),
               vmin=VMIN, vmax=VMAX, cmap=CMAP, alpha=ALPHA,
               interpolation='nearest', zorder=1)
ax.set_global()

ax.add_feature(cfeature.COASTLINE, linewidth=1.0, edgecolor='black', zorder=2)
ax.add_feature(cfeature.BORDERS, linewidth=0.8, edgecolor='black', zorder=2)
ax.add_feature(cfeature.STATES, linewidth=0.5, edgecolor='black', zorder=2)

quiv = ax.quiver(arrow_x, arrow_y, *arrows(0), color='black', scale=300, width=0.001,
                 headwidth=3, headlength=3, zorder=3)

gl = ax.gridlines(draw_labels=False, linewidth=0.3, color='gray', alpha=0.5)
gl.xlocator = matplotlib.ticker.FixedLocator([-180, -90, 0, 90, 180])
gl.ylocator = matplotlib.ticker.FixedLocator([-90, -45, 0, 45, 90])

# Each pole is a single point in this projection, so it gets one label
for lat, text, dy, va in [(90, '90°N', 6, 'bottom'), (-90, '90°S', -6, 'top')]:
    ax.annotate(text, xy=PROJ_CRS.transform_point(0, lat, PC), xytext=(0, dy),
                textcoords='offset points', ha='center', va=va, fontsize=9,
                annotation_clip=False)
for lat, text in [(-45, '45°S'), (0, '0°'), (45, '45°N')]:
    ax.annotate(text, xy=PROJ_CRS.transform_point(-180, lat, PC), xytext=(-8, 0),
                textcoords='offset points', ha='right', va='center', fontsize=9,
                annotation_clip=False)

# The color bar uses the same transparency, so it matches the map
cbar = fig.colorbar(im, cax=fig.add_axes([0.26, 0.08, 0.50, 0.033]),
                    orientation='horizontal', ticks=np.arange(0, 17, 2))
cbar.set_label('Wind Speed at 10 m (m/s)', fontsize=11)
cbar.ax.tick_params(labelsize=9)

fig.text(0.06, 0.955, 'ERA-5 | Climate Reanalyzer', fontsize=10,
         fontweight='bold', ha='left', va='center')
date_text = fig.text(0.96, 0.955, day_label(0), fontsize=10,
                     fontweight='bold', ha='right', va='center')

# ── Render ────────────────────────────────────────────────────────────────────
with imageio.get_writer(VIDEO_OUT, fps=FPS, codec='libx264', quality=None,
                        ffmpeg_params=['-crf', '18', '-movflags', '+faststart']) as writer:
    for day in range(365):
        im.set_data(speed_image(day))
        quiv.set_UVC(*arrows(day))
        date_text.set_text(day_label(day))
        fig.canvas.draw()
        writer.append_data(np.asarray(fig.canvas.buffer_rgba())[..., :3])
        if (day + 1) % 30 == 0 or day == 364:
            print(f'Rendered frame {day + 1}/365', flush=True)

print(f'Done! Animation saved to: {VIDEO_OUT}')
