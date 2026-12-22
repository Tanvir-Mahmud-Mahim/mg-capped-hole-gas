"""Marker positions of Fig. 3(b) of Zhang et al., Appl. Phys. Lett. 128, 202106 (2026), read on the
embedded 300 dpi image, one entry per plotted marker (no point between markers).

The figure shows markers at 20, 40, 60, ... K for B and D, at 15, 20, 30, 40, 60, ... K for C, and at 20 to
30 K and then every 10 K for E; the paper states that the measurements ran from 20 to 380 K. An earlier
version of the data file (before v1.38.0) held readings every 5 K from 10 K up; those between the markers
followed the connecting lines and marker edges and were not data. They are gone.

For each marker the first and last image row of its outline on its centre column is listed; the data point
is the middle for circles and diamonds and the centroid for triangles (the connecting lines aim at it).
Axes: T = (x - 110)/0.875 K; log10 R = 5 - (y - 830.5)/210.5 (frame ticks at 10^5 and 10^6 Ohm).
One row is 1.1 % in R; with the marker convention the reading error is about 3 %.
usage: python3 scripts/read_zhang_fig3b.py -> data/zhang2026_fig3b_RT_digitized.json"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROWS = {
    "B": ("mid", {20: (766, 784), 40: (845, 863), 60: (877, 895), 80: (891, 909), 100: (897, 914), 120: (898, 914), 140: (895, 912)}),
    "C": ("up", {15: (545, 563), 20: (627, 645), 30: (705, 723), 40: (762, 780), 60: (809, 827), 80: (831, 850),
                 100: (843, 861), 120: (849, 867), 140: (851, 869)}),
    "D": ("down", {20: (935, 954), 40: (946, 965), 60: (953, 972), 80: (952, 971), 100: (950, 969), 120: (947, 966),
                   140: (941, 960)}),
    "E": ("mid", {20: (991, 1012), 25: (991, 1012), 30: (991, 1013), 40: (992, 1013), 50: (992, 1013), 60: (992, 1013),
                  70: (990, 1011), 80: (990, 1011), 90: (990, 1011), 100: (987, 1007)}),
}
FRAC = {"mid": 0.5, "up": 2 / 3, "down": 1 / 3}

if __name__ == "__main__":
    out = {}
    for n, (kind, d) in ROWS.items():
        out[n] = [[T, round(10 ** (5 - (a + FRAC[kind] * (b - a) - 830.5) / 210.5), -1)] for T, (a, b) in d.items()]
        print(n, out[n])
    json.dump(out, open(os.path.join(HERE, "..", "data", "zhang2026_fig3b_RT_digitized.json"), "w"), indent=1)
