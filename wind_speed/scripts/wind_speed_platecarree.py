"""
SDSU Climate Informatics Lab
San Diego State University
by Waverley Moody
Supervised by Distinguished Professor Samuel Shen
Python Code Version 1.1.0

A reproduction of the University of Washington General Circulation
Animations Library by Professor John Michael Wallace.

Script: wind_speed_platecarree.py
Description: Generates the 10m surface wind speed climatology animation from ERA5 reanalysis data (1979-2025, 5-week running mean), with mean wind vectors overlaid, rendered in the Plate Carrée projection.
Note: For the Robinson, Foucaut, Nicolosi, and polar stereographic projections, see the other scripts in the wind_speed scripts folder.

Version 1.1.0 (suggestions from Professor Wallace, December 2026):
  - Color shading is semitransparent (ALPHA) so the wind arrows stand out.
  - The 48 weekly means are interpolated in time to 365 daily frames.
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
import xarray as xr
from scipy.interpolate import CubicSpline

matplotlib.rcParams['font.family'] = 'Arial'

# ── Paths ────────────────────────────────────────────────────────────────────
DATA_FILE = Path('/Volumes/CLIMATEDATA/era5/wind_speed/wind_climatology_1979_2025_rm5.nc')
OUTPUT_DIR = Path('/Users/waverleymoody/Downloads/wind_animation_v1.2')
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
VIDEO_OUT = OUTPUT_DIR / 'wind_climatology.mp4'

# ── Plot settings ─────────────────────────────────────────────────────────────
ALPHA = 0.7          # opacity of the color shading (1 = opaque, as in v1.0.0)
FPS = 24             # 365 daily frames -> about 15 seconds
ARROW_STEP = 30      # one arrow every 30 grid points (7.5 degrees)
VMIN, VMAX = 0, 16
PROJ_CRS = ccrs.PlateCarree()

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
ds = ds.assign_coords(longitude=((ds.longitude + 180) % 360) - 180).sortby('longitude')
lats = ds['latitude'].values
lons = ds['longitude'].values
speed48 = ds['wind_speed'].values
u48 = ds['u10'].values[:, ::ARROW_STEP, ::ARROW_STEP]
v48 = ds['v10'].values[:, ::ARROW_STEP, ::ARROW_STEP]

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
    s = np.clip(field_on_day(speed48, day), 0, None)
    return np.hstack([s, s[:, :1]])  # repeat the first column to close the seam


# ── Build the figure once; only the data change from frame to frame ───────────
fig = plt.figure(figsize=(12, 7.5), dpi=160, facecolor='white')
ax = fig.add_axes([0.06, 0.20, 0.90, 0.72], projection=PROJ_CRS)

im = ax.imshow(speed_image(0), origin='upper',
               extent=(-180.125, 180.125, -90.125, 90.125),
               vmin=VMIN, vmax=VMAX, cmap=CMAP, alpha=ALPHA,
               interpolation='nearest', zorder=1)
ax.set_global()

ax.add_feature(cfeature.COASTLINE, linewidth=1.0, edgecolor='black', zorder=2)
ax.add_feature(cfeature.BORDERS, linewidth=0.8, edgecolor='black', zorder=2)
ax.add_feature(cfeature.STATES, linewidth=0.5, edgecolor='black', zorder=2)

quiv = ax.quiver(*np.meshgrid(lons[::ARROW_STEP], lats[::ARROW_STEP]),
                 field_on_day(u48, 0), field_on_day(v48, 0),
                 color='black', scale=300, width=0.001,
                 headwidth=3, headlength=3, zorder=3)

gl = ax.gridlines(draw_labels=False, linewidth=0.3, color='gray', alpha=0.5)
gl.xlocator = matplotlib.ticker.FixedLocator([-180, -90, 0, 90, 180])
gl.ylocator = matplotlib.ticker.FixedLocator([-90, -45, 0, 45, 90])

for lon, text in [(-180, '180°'), (-90, '90°W'), (0, '0°'), (90, '90°E'), (180, '180°')]:
    ax.annotate(text, xy=(lon, -90), xytext=(0, -6), textcoords='offset points',
                ha='center', va='top', fontsize=9, annotation_clip=False)
for lat, text in [(-90, '90°S'), (-45, '45°S'), (0, '0°'), (45, '45°N'), (90, '90°N')]:
    ax.annotate(text, xy=(-180, lat), xytext=(-8, 0), textcoords='offset points',
                ha='right', va='center', fontsize=9, annotation_clip=False)

# The color bar uses the same transparency, so it matches the map
cbar = fig.colorbar(im, cax=fig.add_axes([0.26, 0.10, 0.50, 0.04]),
                    orientation='horizontal', ticks=np.arange(0, 17, 2))
cbar.set_label('Wind Speed at 10 m (m/s)', fontsize=11)
cbar.ax.tick_params(labelsize=9)

ax.text(0.0, 1.02, 'ERA-5 | Climate Reanalyzer', transform=ax.transAxes,
        fontsize=10, fontweight='bold', ha='left', va='bottom')
date_text = ax.text(1.0, 1.02, day_label(0), transform=ax.transAxes,
                    fontsize=10, fontweight='bold', ha='right', va='bottom')

# ── Render ────────────────────────────────────────────────────────────────────
with imageio.get_writer(VIDEO_OUT, fps=FPS, codec='libx264', quality=None,
                        ffmpeg_params=['-crf', '18', '-movflags', '+faststart']) as writer:
    for day in range(365):
        im.set_data(speed_image(day))
        quiv.set_UVC(field_on_day(u48, day), field_on_day(v48, day))
        date_text.set_text(day_label(day))
        fig.canvas.draw()
        writer.append_data(np.asarray(fig.canvas.buffer_rgba())[..., :3])
        if (day + 1) % 30 == 0 or day == 364:
            print(f'Rendered frame {day + 1}/365', flush=True)

print(f'Done! Animation saved to: {VIDEO_OUT}')