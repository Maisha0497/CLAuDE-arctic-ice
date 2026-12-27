"""Arctic sea ice in a CLAuDE Earth run, drawn on a globe.

    python plot_arctic_globe.py output_earth

Run it from CLAuDE's model folder (it uses maps/earth_land.png for the land).
Uses the last 365 days of saved states. Writes arctic_globe.png (up to four
dates through the year) and arctic_globe.gif (every saved date) there.
"""
import glob
import os
import sys
from datetime import date, timedelta

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from PIL import Image
from scipy.spatial import cKDTree

VIEW_LATITUDE, VIEW_LONGITUDE = 62.0, -40.0     # the point facing you (degrees)
SPIN_UP_DAYS = 365      # left out: examples/earth.toml has no seasons until then
ICE_EDGE = 0.15         # draw ice where it covers at least this much of the sea
SIZE = 700              # picture elements across the globe
BACKGROUND, SEA, LAND = "#0b1320", "#123a5c", "#8a8578"
ICE_COLOURS = LinearSegmentedColormap.from_list("ice", ["#3f86b8", "#9ccbe4", "#ffffff"])

folder = sys.argv[1] if len(sys.argv) > 1 else "output_earth"
here = os.path.dirname(os.path.abspath(__file__))
land_map = next((p for p in ("maps/earth_land.png", os.path.join(here, "maps", "earth_land.png"))
                 if os.path.exists(p)), None)
if land_map is None:
    sys.exit("Can't find maps/earth_land.png: run this from CLAuDE's model folder")

states = []
for path in glob.glob(os.path.join(folder, "state_day*.npz")):
    day = float(os.path.basename(path)[len("state_day"):-len(".npz")])
    if day > SPIN_UP_DAYS:
        states.append((day, path))
if not states:
    sys.exit(f"No states after day {SPIN_UP_DAYS} in {folder} yet")
states.sort()
last = states[-1][0]
states = [s for s in states if s[0] > last - 365]
if last < 1095:
    print(f"NOTE: the run is only at day {last:g} of 1095, so this is a preview, not a settled year.")

# which latitude and longitude each picture element shows (orthographic view)
axis = np.linspace(-1, 1, SIZE)
px, py = np.meshgrid(axis, axis)
on_globe = px**2 + py**2 <= 1
x, y = px[on_globe], py[on_globe]
z = np.sqrt(np.maximum(1 - x**2 - y**2, 0))
lat0, lon0 = np.radians([VIEW_LATITUDE, VIEW_LONGITUDE])
lat = np.arcsin(np.clip(z*np.sin(lat0) + y*np.cos(lat0), -1, 1))
lon = lon0 + np.arctan2(x, z*np.cos(lat0) - y*np.sin(lat0))
lon = (lon + np.pi) % (2*np.pi) - np.pi


def vectors(lat, lon):
    return np.stack([np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)], axis=1)


picture = np.asarray(Image.open(land_map).convert("L"))
rows, columns = picture.shape
is_land = picture[np.clip(((0.5 - lat/np.pi)*rows).astype(int), 0, rows - 1),
                  ((lon/(2*np.pi) + 0.5)*columns).astype(int) % columns] > 127
shade = 0.62 + 0.38*z       # darker towards the edge, so it looks round


def load(path):
    '''(ice thickness, fraction of the sea covered) for each picture element'''
    with np.load(path) as d:
        if np.isnan(d["pixel/ground_temp"]).any():
            sys.exit(f"{path} contains nan: the run has failed")
        tree = cKDTree(vectors(np.pi/2 - d["grid/pixel_colatitude"], d["grid/pixel_longitude"]))
        sea = 1 - d["pixel/land_fraction"]
        ice, thickness = d["pixel/sea_ice"], d["pixel/ice_thickness"]
    if sea.max() == 0:
        sys.exit(f"{path} has no sea (all-land planet?)")
    # blend the nearest pixels, counting each by how much of it is sea
    distance, nearest = tree.query(vectors(lat, lon), k=6)
    width = np.sqrt(4*np.pi/len(sea))/2
    weight = np.exp(-(distance/width)**2)*sea[nearest]
    total = np.maximum(weight.sum(axis=1), 1e-9)
    share = ice/np.maximum(sea, 1e-9)
    return (weight*thickness[nearest]).sum(axis=1)/total, (weight*share[nearest]).sum(axis=1)/total


fields = [load(path) for _, path in states]
covered = [t[(c >= ICE_EDGE) & ~is_land] for t, c in fields]
thickest = max([t.max() for t in covered if t.size], default=1.0)
top = max(1.0, np.ceil(thickest*2)/2)
norm = plt.Normalize(0, top)


def globe(field):
    thickness, cover = field
    colour = np.where(is_land[:, None], to_rgb(LAND), to_rgb(SEA))
    icy = (cover >= ICE_EDGE) & ~is_land
    colour[icy] = ICE_COLOURS(norm(thickness[icy]))[:, :3]
    image = np.empty((SIZE, SIZE, 3))
    image[:] = to_rgb(BACKGROUND)
    image[on_globe] = colour*shade[:, None]
    return image


def label(day):
    # runs start at the northern spring equinox, taken here as 20 March
    d = date(2001, 3, 20) + timedelta(days=day % 365.25)
    return f"~{d.day} {d:%B}  (day {day:g})"


def draw(ax, k):
    ax.clear()
    ax.imshow(globe(fields[k]), origin="lower", interpolation="bilinear")
    ax.set_title(label(states[k][0]), color="white", fontsize=12)
    ax.axis("off")


def colour_bar(fig, axes):
    bar = fig.colorbar(plt.cm.ScalarMappable(norm, ICE_COLOURS), ax=axes, orientation="horizontal",
                       fraction=0.045, pad=0.03, aspect=35, shrink=0.8)
    bar.set_label("Sea ice thickness (m)", color="white")
    bar.ax.tick_params(colors="white")
    bar.outline.set_edgecolor("white")


# up to four dates, spread through the year
chosen = sorted({round(k) for k in np.linspace(0, len(states), 4, endpoint=False)}) if len(states) >= 4 \
    else list(range(len(states)))
fig, axes = plt.subplots(1, len(chosen), figsize=(4.2*len(chosen), 5.4), facecolor=BACKGROUND,
                         layout="constrained", squeeze=False)
for ax, k in zip(axes[0], chosen):
    draw(ax, k)
colour_bar(fig, axes[0].tolist())
fig.suptitle("Simulated Arctic sea ice in CLAuDE", color="white", fontsize=15)
fig.savefig(os.path.join(folder, "arctic_globe.png"), dpi=160, facecolor=BACKGROUND)
plt.close(fig)
print("Saved arctic_globe.png")

if len(states) > 1:
    fig, ax = plt.subplots(figsize=(6, 7), facecolor=BACKGROUND, layout="constrained")
    draw(ax, 0)
    colour_bar(fig, ax)
    fig.suptitle("Simulated Arctic sea ice in CLAuDE", color="white", fontsize=14)
    animation = FuncAnimation(fig, lambda k: draw(ax, k), frames=len(states))
    animation.save(os.path.join(folder, "arctic_globe.gif"), writer=PillowWriter(fps=2), dpi=110,
                   savefig_kwargs={"facecolor": BACKGROUND})
    print("Saved arctic_globe.gif")
