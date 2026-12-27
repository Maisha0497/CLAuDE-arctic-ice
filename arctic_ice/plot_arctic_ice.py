"""Seasonal cycle of Arctic sea ice in a CLAuDE run.

    python plot_arctic_ice.py output_earth

Uses the last 365 days of saved states in the folder. Writes arctic_ice.png
and arctic_ice.csv there. Each point is a snapshot, not a monthly mean.
"""
import csv
import glob
import os
import sys
from datetime import date, timedelta

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

SOUTH_LIMIT = 70.0      # degrees north: the region averaged
SPIN_UP_DAYS = 365      # left out: examples/earth.toml has no seasons until then
folder = sys.argv[1] if len(sys.argv) > 1 else "output_earth"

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

rows = []
for day, path in states:
    with np.load(path) as d:
        latitude = 90 - np.degrees(d["grid/pixel_colatitude"])
        land = d["pixel/land_fraction"]
        sea = 1 - land
        ice = d["pixel/sea_ice"]                # fraction of the whole pixel
        thickness = d["pixel/ice_thickness"]    # mean over the pixel's sea (m)
        temperature = d["pixel/ground_temp"]    # surface temperature (K)
    if np.isnan(temperature).any():
        sys.exit(f"{path} contains nan: the run has failed")
    # pixels that are mostly sea, weighted by how much of each is sea
    # (the model's pixels are spread evenly, so their areas are about equal)
    use = (latitude >= SOUTH_LIMIT) & (sea > 0.5)
    if not use.any():
        sys.exit(f"{path} has no sea north of {SOUTH_LIMIT:g}N (all-land planet?)")
    w = sea[use]
    rows.append((day, int(use.sum()), len(latitude),
                 float(ice[use].sum() / w.sum()),
                 float(np.average(thickness[use], weights=w)),
                 float(np.average(temperature[use], weights=w)) - 273.15))

# runs start at the northern spring equinox, taken here as 20 March
dates = [date(2001, 3, 20) + timedelta(days=(r[0] % 365.25)) for r in rows]
labels = [f"{d.day} {d:%b}\nday {r[0]:g}" for d, r in zip(dates, rows)]

with open(os.path.join(folder, "arctic_ice.csv"), "w", newline="") as f:
    out = csv.writer(f)
    out.writerow(["day", "approx_date", "pixels_averaged", "pixels_total", "ice_cover_fraction",
                  "ice_thickness_m", "surface_temperature_C"])
    for d, r in zip(dates, rows):
        out.writerow([r[0], f"{d.day} {d:%b}", *r[1:3], *(round(v, 3) for v in r[3:])])

x = [r[0] for r in rows]
fig, axes = plt.subplots(3, 1, figsize=(10, 8), sharex=True, constrained_layout=True)
for ax, column, name, colour in ((axes[0], 4, "Ice thickness (m)", "#1f5fa8"),
                                 (axes[1], 3, "Ice cover (fraction of sea)", "#2a8c82"),
                                 (axes[2], 5, "Surface temperature (°C)", "#b5482a")):
    ax.plot(x, [r[column] for r in rows], "o-", color=colour)
    ax.set_ylabel(name)
    ax.grid(alpha=0.3)
axes[0].set_ylim(0, 1.08*max(max(r[4] for r in rows), 0.1))
axes[1].set_ylim(-0.03, 1.03)
axes[2].axhline(271 - 273.15, color="grey", ls="--", lw=1)
axes[2].text(0.99, 271 - 273.15, "model freezing point of sea water ", color="grey", fontsize=8,
             ha="right", va="bottom", transform=axes[2].get_yaxis_transform())
# (leave out the label of a state saved soon after the one before it, as the final one is)
apart = 0.05*(x[-1] - x[0])
shown = [k for k in range(len(x)) if k == 0 or x[k] - x[k - 1] >= apart]
axes[2].set_xticks([x[k] for k in shown], [labels[k] for k in shown], fontsize=8)
axes[0].set_title(f"CLAuDE: seas north of {SOUTH_LIMIT:g}°N, {rows[-1][1]} pixels, snapshots")
fig.savefig(os.path.join(folder, "arctic_ice.png"), dpi=150)

for r, d in zip(rows, dates):
    print(f"day {r[0]:6g} (~{d.day:2d} {d:%b}): ice {r[4]:5.2f} m, cover {r[3]:4.2f}, surface {r[5]:6.1f} C")
print("Saved arctic_ice.png and arctic_ice.csv in", folder)
