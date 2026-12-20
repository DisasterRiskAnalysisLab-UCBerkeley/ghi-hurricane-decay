"""Apply the decay model to one storm snapshot on a lat/lon grid.

This is a minimal, self-contained illustration of Eqs. 10-11:
    I_h = I * exp(f(d / ROCI, C))

The storm position, category, ROCI and the normal-conditions GHI field below
are ILLUSTRATIVE placeholders, not data from the paper. In a real application,
take the storm state from a track (HURDAT2 / IBTrACS or a synthetic storm set)
and the normal-conditions GHI (median, or a random draw) from NREL's NSRDB for
the same sites, month and time of day.

Run:  python examples/storm_snapshot.py   (writes examples/storm_snapshot.png)
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import ghidecay

# --- illustrative storm state ------------------------------------------------
storm_lat, storm_lon = 26.0, -81.5         # center
max_wind_kt = 120.0                          # 1-min sustained -> Cat 4
r0_km = 1500.0                               # if ROCI is unknown, estimate from R0
category = int(ghidecay.category_from_wind(max_wind_kt))
roci_km = float(ghidecay.roci_from_r0(r0_km))

# --- sites and an illustrative normal-conditions GHI (W/m^2) -----------------
lats = np.linspace(22.0, 33.0, 221)
lons = np.linspace(-90.0, -75.0, 301)
LON, LAT = np.meshgrid(lons, lats)
ghi_normal = np.full(LAT.shape, 700.0)       # replace with NSRDB medians/draws

# --- model -------------------------------------------------------------------
dist_km = ghidecay.haversine_km(LAT, LON, storm_lat, storm_lon)
ghi_hurricane = ghidecay.apply_decay(ghi_normal, dist_km, category, roci_km)


def main() -> Path:
    fig, ax = plt.subplots(figsize=(7.5, 5.5))
    m = ax.pcolormesh(LON, LAT, ghi_hurricane, cmap="Blues_r", vmin=0, vmax=700, shading="auto")
    ax.contour(LON, LAT, dist_km / roci_km, levels=[0.5, 1.0],
               colors="#191919", linewidths=1, linestyles=["--", "-"])
    ax.plot(storm_lon, storm_lat, marker="o", ms=8, mfc="white", mec="#191919")
    ax.set_aspect(1 / np.cos(np.radians(storm_lat)))
    ax.set_xlabel("Longitude")
    ax.set_ylabel("Latitude")
    ax.set_title(f"Illustrative snapshot: Cat {category}, ROCI = {roci_km:.0f} km "
                 "(dashed 0.5 ROCI, solid 1 ROCI)", loc="left", fontsize=10)
    fig.colorbar(m, ax=ax, label="GHI during hurricane (W/m$^2$)")
    fig.tight_layout()
    out = Path(__file__).with_name("storm_snapshot.png")
    fig.savefig(out, dpi=150, facecolor="white")
    return out


if __name__ == "__main__":
    print(f"Category {category}, ROCI {roci_km:.0f} km")
    print(f"wrote {main()}")
