"""
SDSU Climate Informatics Lab
San Diego State University
by Waverley Moody
Supervised by Distinguished Professor Samuel Shen
Python Code Version 1.1.0

A reproduction of the University of Washington General Circulation
Animations Library by Professor John Michael Wallace.

Script: wind_speed_nicolosi.py
Description: Generates the 10m surface wind speed climatology animation from ERA5 reanalysis data (1979-2025, 5-week running mean), with mean wind vectors overlaid, rendered as a double-hemisphere Nicolosi Globular projection.
Note: For the Plate Carrée, Robinson, Foucaut, and polar stereographic projections, see the other scripts in the wind_speed scripts folder.

Version 1.1.0 (suggestions from Professor Wallace, December 2026):
  - Color shading is semitransparent (ALPHA) so the wind arrows stand out.
  - The 48 weekly means are interpolated in time to 365 daily frames.
  - Arrow length depends only on wind speed, not on the stretching of the map,
    and arrows are evenly spaced on the page.
"""

import datetime as dt
from pathlib import Path

import cartopy.io.shapereader as shpreader
import imageio.v2 as imageio
import matplotlib
matplotlib.use('Agg')
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from matplotlib.collections import LineCollection
from pyproj import Transformer
from scipy.interpolate import CubicSpline
from scipy.ndimage import map_coordinates
from shapely.geometry import box

matplotlib.rcParams['font.family'] = 'Arial'

# ── Paths ────────────────────────────────────────────────────────────────────
DATA_FILE = Path('/Volumes/CLIMATEDATA/era5/wind_speed/wind_climatology_1979_2025_rm5.nc')
OUTPUT_DIR = Path('/Users/waverleymoody/Downloads/wind_animation_v1.2')
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
VIDEO_OUT = OUTPUT_DIR / 'wind_climatology_nicolosi.mp4'

# ── Plot settings ─────────────────────────────────────────────────────────────
ALPHA = 0.7          # opacity of the color shading (1 = opaque, as in v1.0.0)
FPS = 24             # 365 daily frames -> about 15 seconds
ARROWS_ACROSS = 28   # arrows across each hemisphere, evenly spaced on the page
MAP_PIXELS = 900    # resolution of the shading in each hemisphere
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


# ── Nicolosi hemispheres ──────────────────────────────────────────────────────
# PROJ's `nicol` has no inverse, so Cartopy cannot draw it. The inverse is worked
# out here from the geometry, on a page scaled so each hemisphere has radius 1:
# every meridian is a circle through both poles, which gives longitude directly,
# and every parallel is a circle, which gives latitude by bisection.
RADIUS = 6371000 * np.pi / 2


def nicolosi_inverse(x, y):
    """(longitude offset from the center, latitude) in degrees, inside the disk."""
    s = x**2 + y**2 - 1
    safe_x = np.where(np.abs(x) < 1e-9, 1e-9, x)
    offset = np.clip((s + np.sqrt(s**2 + 4 * safe_x**2)) / (2 * safe_x), -1, 1) * 90
    ya = np.abs(y)
    lo, hi = np.zeros_like(x), np.full_like(x, 1 - 1e-7)
    for _ in range(40):
        p = (lo + hi) / 2
        f = (x**2 + y**2 - p**2) * (p - np.sin(p * np.pi / 2)) - (p**2 - 1) * (ya - p)
        lo, hi = np.where(f > 0, p, lo), np.where(f > 0, hi, p)
    return offset, np.sign(y) * (lo + hi) / 2 * 90


def project_lines(name, category, forward, center):
    """Natural Earth lines clipped to one hemisphere and projected."""
    path = shpreader.natural_earth(resolution='110m', category=category, name=name)
    window = box(center - 90, -90, center + 90, 90)
    lines = []
    for geom in shpreader.Reader(path).geometries():
        clipped = geom.intersection(window)
        for part in getattr(clipped, 'geoms', [clipped]):
            if part.geom_type == 'LineString' and not part.is_empty:
                lon, lat = np.array(part.coords).T[:2]
                lines.append(np.column_stack(forward(lon, lat)))
    return lines


class Hemisphere:
    """Everything about one disk that does not change from frame to frame."""

    def __init__(self, center):
        fwd = Transformer.from_crs('EPSG:4326', f'+proj=nicol +lon_0={center} +R=6371000',
                                   always_xy=True)

        def forward(lon, lat):
            x, y = fwd.transform(lon, lat)
            return np.asarray(x) / RADIUS, np.asarray(y) / RADIUS

        c = (np.arange(MAP_PIXELS) + 0.5) / MAP_PIXELS * 2 - 1
        x, y = np.meshgrid(c, c)
        # Pull the corners onto the rim; they are clipped off when drawn
        r = np.maximum(np.hypot(x, y) / 0.9999, 1)
        offset, lat = nicolosi_inverse(x / r, y / r)
        self.map_index = grid_index(center + offset, lat)

        c = (np.arange(ARROWS_ACROSS) + 0.5) / ARROWS_ACROSS * 2 - 1
        x, y = (g.ravel() for g in np.meshgrid(c, c))
        keep = np.hypot(x, y) < 0.975
        self.x, self.y = x[keep], y[keep]
        offset, lat = nicolosi_inverse(self.x, self.y)
        a_index = grid_index(center + offset, lat)
        self.basis = unit_vectors(forward, center + offset, lat, center)
        self.u48 = np.array([sample(f, a_index) for f in u48_full])
        self.v48 = np.array([sample(f, a_index) for f in v48_full])

        self.coast = project_lines('coastline', 'physical', forward, center)
        self.borders = project_lines('admin_0_boundary_lines_land', 'cultural', forward, center)

    def image(self, speed):
        return np.clip(sample(speed, self.map_index), 0, None)

    def arrows(self, day):
        return rotate(field_on_day(self.u48, day), field_on_day(self.v48, day), self.basis)


hemispheres = [Hemisphere(-90), Hemisphere(90)]
del u48_full, v48_full

# ── Build the figure once; only the data change from frame to frame ───────────
fig = plt.figure(figsize=(12, 7.5), dpi=160, facecolor='white')
images, quivers = [], []
first = field_on_day(speed48, 0)

for hemi, left in zip(hemispheres, (0.025, 0.515)):
    ax = fig.add_axes([left, 0.175, 0.46, 0.736])
    ax.set_xlim(-1.005, 1.005)
    ax.set_ylim(-1.005, 1.005)
    ax.set_aspect('equal')
    ax.axis('off')
    rim = plt.Circle((0, 0), 1, facecolor='none', edgecolor='black', linewidth=1, zorder=4)
    ax.add_patch(rim)

    im = ax.imshow(hemi.image(first), origin='lower', extent=(-1, 1, -1, 1),
                   vmin=VMIN, vmax=VMAX, cmap=CMAP, alpha=ALPHA,
                   interpolation='nearest', zorder=1)
    im.set_clip_path(rim)
    ax.set_xlim(-1.005, 1.005)
    ax.set_ylim(-1.005, 1.005)
    ax.add_collection(LineCollection(hemi.coast, colors='black', linewidths=1.0, zorder=2))
    ax.add_collection(LineCollection(hemi.borders, colors='black', linewidths=0.8, zorder=2))
    quiv = ax.quiver(hemi.x, hemi.y, *hemi.arrows(0), color='black', scale=170,
                     width=0.002, headwidth=3, headlength=3, zorder=3)
    quiv.set_clip_path(rim)
    images.append(im)
    quivers.append(quiv)

# The color bar uses the same transparency, so it matches the map
cbar = fig.colorbar(images[0], cax=fig.add_axes([0.26, 0.10, 0.50, 0.04]),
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
        speed = field_on_day(speed48, day)
        for hemi, im, quiv in zip(hemispheres, images, quivers):
            im.set_data(hemi.image(speed))
            quiv.set_UVC(*hemi.arrows(day))
        date_text.set_text(day_label(day))
        fig.canvas.draw()
        writer.append_data(np.asarray(fig.canvas.buffer_rgba())[..., :3])
        if (day + 1) % 30 == 0 or day == 364:
            print(f'Rendered frame {day + 1}/365', flush=True)

print(f'Done! Animation saved to: {VIDEO_OUT}')
