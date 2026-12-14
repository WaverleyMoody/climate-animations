"""
SDSU Climate Informatics Lab
San Diego State University
by Waverley Moody
Supervised by Distinguished Professor Samuel Shen
Python Code Version 1.0.0

A reproduction of the University of Washington General Circulation
Animations Library by Professor John Michael Wallace.

Script: wind_speed_north_stereo.py
Description: Generates the 10m surface wind speed climatology animation from ERA5 reanalysis data (1979-2025, 5-week running mean), with mean wind vectors overlaid, rendered in the North Polar Stereographic projection.
Note: For the Southern Hemisphere, see wind_speed_south_stereo.py. For the Plate Carrée, Robinson, Foucaut, and Nicolosi projections, see the other scripts in the wind_speed scripts folder.

Made from suggestions by Professor Wallace (December 2026): a polar stereographic
view, semitransparent color shading so the wind arrows stand out, and the 48
weekly means interpolated in time to 365 daily frames.
"""

import datetime as dt
from pathlib import Path

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import imageio.v2 as imageio
import matplotlib
matplotlib.use('Agg')
import matplotlib.colors as mcolors
import matplotlib.path as mpath
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from scipy.interpolate import CubicSpline
from scipy.ndimage import map_coordinates

matplotlib.rcParams['font.family'] = 'Arial'

# ── Paths ────────────────────────────────────────────────────────────────────
DATA_FILE = Path('/Volumes/CLIMATEDATA/era5/wind_speed/wind_climatology_1979_2025_rm5.nc')
OUTPUT_DIR = Path('/Users/waverleymoody/Downloads/wind_animation_v1.2')
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
VIDEO_OUT = OUTPUT_DIR / 'wind_climatology_north_stereo.mp4'

# ── Plot settings ─────────────────────────────────────────────────────────────
ALPHA = 0.7          # opacity of the color shading (1 = opaque)
FPS = 24             # 365 daily frames -> about 15 seconds
ARROWS_ACROSS = 34   # arrows across the map, evenly spaced on the page
MAP_PIXELS = 1100    # resolution of the projected shading
EDGE_LAT = 20        # latitude of the outer circle
VMIN, VMAX = 0, 16
PROJ_CRS = ccrs.NorthPolarStereo(central_longitude=-90)  # 90°W at the bottom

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

# ── Projected grids ───────────────────────────────────────────────────────────
# The shading and the arrows are sampled on grids that are even on the page, so
# the arrows do not crowd together at the pole.
PC = ccrs.PlateCarree()
RADIUS = np.hypot(*PROJ_CRS.transform_point(0, EDGE_LAT, PC))


def page_grid(n):
    """n x n cell centers covering the map, with their fractional grid indices."""
    c = (np.arange(n) + 0.5) / n * 2 * RADIUS - RADIUS
    x, y = np.meshgrid(c, c)
    lonlat = PC.transform_points(PROJ_CRS, x, y)
    lon, lat = lonlat[..., 0], lonlat[..., 1]
    return x, y, lon, lat, np.array([(90 - lat) / 0.25, (lon % 360) / 0.25])


def sample(field, index):
    """Bilinear interpolation of a global field, wrapping in longitude."""
    wrapped = np.hstack([field, field[:, :1]])
    return map_coordinates(wrapped, index, order=1, mode='nearest')


map_index = page_grid(MAP_PIXELS)[-1]
arrow_x, arrow_y, a_lon, a_lat, a_index = page_grid(ARROWS_ACROSS)
inside = np.hypot(arrow_x, arrow_y) < 0.985 * RADIUS
arrow_x, arrow_y, a_lon, a_lat = (g[inside] for g in (arrow_x, arrow_y, a_lon, a_lat))
a_index = a_index[:, inside]
a_angle = np.radians(a_lon + 90)  # angle of local east on the page (central longitude -90)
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
    """Wind vectors rotated from east/north to the page's x/y directions.

    The rotation is written out because Cartopy's transform_vectors treats
    (u, v) as degrees of longitude and latitude, which turns the arrows the
    wrong way at high latitudes.
    """
    u, v = field_on_day(u48, day), field_on_day(v48, day)
    return u * np.cos(a_angle) - v * np.sin(a_angle), u * np.sin(a_angle) + v * np.cos(a_angle)


# ── Build the figure once; only the data change from frame to frame ───────────
fig = plt.figure(figsize=(9, 10), dpi=160, facecolor='white')
ax = fig.add_axes([0.08, 0.155, 0.84, 0.756], projection=PROJ_CRS)

im = ax.imshow(speed_image(0), origin='lower',
               extent=(-RADIUS, RADIUS, -RADIUS, RADIUS),
               vmin=VMIN, vmax=VMAX, cmap=CMAP, alpha=ALPHA,
               interpolation='nearest', zorder=1)
ax.set_xlim(-RADIUS, RADIUS)
ax.set_ylim(-RADIUS, RADIUS)
theta = np.linspace(0, 2 * np.pi, 361)
ax.set_boundary(mpath.Path(np.column_stack([np.sin(theta), np.cos(theta)]) * 0.5 + 0.5),
                transform=ax.transAxes)

ax.add_feature(cfeature.COASTLINE.with_scale('110m'), linewidth=1.0, edgecolor='black', zorder=2)
ax.add_feature(cfeature.BORDERS.with_scale('110m'), linewidth=0.8, edgecolor='black', zorder=2)
ax.add_feature(cfeature.STATES.with_scale('110m'), linewidth=0.5, edgecolor='black', zorder=2)

quiv = ax.quiver(arrow_x, arrow_y, *arrows(0), color='black', scale=250, width=0.0014,
                 headwidth=3, headlength=3, zorder=3)

gl = ax.gridlines(draw_labels=False, linewidth=0.4, color='gray', alpha=0.6)
gl.xlocator = matplotlib.ticker.FixedLocator(np.arange(-180, 180, 45))
gl.ylocator = matplotlib.ticker.FixedLocator([-80, -60, -40, 40, 60, 80])

for lon in range(-135, 181, 45):
    x, y = PROJ_CRS.transform_point(lon, EDGE_LAT, PC)
    text = f'{abs(lon)}°' + ('' if lon in (0, 180) else 'E' if lon > 0 else 'W')
    ax.annotate(text, xy=(x * 1.07, y * 1.045), ha='center', va='center',
                fontsize=9, annotation_clip=False)

# The color bar uses the same transparency, so it matches the map
cbar = fig.colorbar(im, cax=fig.add_axes([0.22, 0.075, 0.56, 0.028]),
                    orientation='horizontal', ticks=np.arange(0, 17, 2))
cbar.set_label('Wind Speed at 10 m (m/s)', fontsize=11)
cbar.ax.tick_params(labelsize=9)

fig.text(0.05, 0.965, 'ERA-5 | Climate Reanalyzer', fontsize=10,
         fontweight='bold', ha='left', va='center')
date_text = fig.text(0.95, 0.965, day_label(0), fontsize=10,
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