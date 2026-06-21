# ============================================================
# Flo6 | Hydrogen Bond Analysis
# FINAL PUBLICATION-QUALITY VERSION
# ============================================================

import numpy as np
import pandas as pd
from io import StringIO

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# ============================================================
# STYLE
# ============================================================

FONT_SIZE_LABEL = 31
TICK_SIZE       = 29
LEGEND_FONT     = 20

MAIN_LINE_WIDTH = 1.5
RAW_LINE_WIDTH  = 0.5
RAW_TRACE_ALPHA = 0.10

TICK_WIDTH  = 2.0
TICK_LENGTH = 6

FIG_WIDTH   = 14
FIG_HEIGHT  = 8

WINDOW_SIZE = 50
TOTAL_NS    = 500

# ============================================================
# FONT
# ============================================================

plt.rcParams['font.family']      = 'DejaVu Sans'
plt.rcParams['font.weight']      = 'bold'
plt.rcParams['axes.labelweight'] = 'bold'
plt.rcParams['axes.linewidth']   = 1.8
plt.rcParams['pdf.fonttype']     = 42
plt.rcParams['svg.fonttype']     = 'none'

# ============================================================
# SYSTEMS
# ============================================================

SYSTEMS = {
    "Maltose": {"file": "flo6_dp2_PL-Contacts_HBond.dat", "color": "#d62728"},
    "Maltotriose": {"file": "flo6_dp3_PL-Contacts_HBond.dat", "color": "#377EB8"},
    "Maltopentose": {"file": "flo6_dp5_PL-Contacts_HBond.dat", "color": "#4DAF4A"},
}
ORDER = ["Maltose", "Maltotriose", "Maltopentose"]

# ============================================================
# HELPERS
# ============================================================

def smooth(y, w=WINDOW_SIZE):
    return pd.Series(y).rolling(window=w, center=True, min_periods=1).mean().values

def make_x(n):
    return np.linspace(0, TOTAL_NS, n)

def parse_hbond_file(filepath):
    """Desmond contact-list format: one row per bond per frame.
    Count number of bonds per frame, fill zero-bond frames."""
    with open(filepath) as fh:
        lines = fh.readlines()
    data_lines = [l for l in lines if l.strip() and not l.strip().startswith('#')]
    if not data_lines:
        return np.array([])
    df = pd.read_csv(StringIO(''.join(data_lines)), sep=r'\s+', header=None)
    counts    = df.groupby(df.iloc[:, 0]).size()
    max_frame = int(df.iloc[:, 0].max())
    return counts.reindex(range(max_frame + 1), fill_value=0).values

# ============================================================
# LOAD DATA
# ============================================================

print("\n================================")
print("Loading HBond Data")
print("================================\n")

hbonds = {}
for name in ORDER:
    try:
        vals = parse_hbond_file(SYSTEMS[name]["file"])
        hbonds[name] = vals
        print(f"{name} : {len(vals)} frames  |  mean = {vals.mean():.2f}  max = {vals.max()}")
    except Exception as e:
        print(f"FAILED : {name} — {e}")

print("\nAll systems processed.\n")

# ============================================================
# PLOT
# ============================================================

fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))

for name in ORDER:
    if name not in hbonds or len(hbonds[name]) == 0:
        continue
    y = hbonds[name]
    x = make_x(len(y))
    c = SYSTEMS[name]["color"]
    ax.plot(x, y,         color=c, alpha=RAW_TRACE_ALPHA, linewidth=RAW_LINE_WIDTH)
    ax.plot(x, smooth(y), color=c, linewidth=MAIN_LINE_WIDTH, label=name)

# ============================================================
# AXIS
# ============================================================

ax.set_xlim(0, 500)
ax.set_ylim(bottom=0)

ax.set_xlabel("Time (ns)",      fontsize=FONT_SIZE_LABEL, fontweight='bold')
ax.set_ylabel("H-bonds",        fontsize=FONT_SIZE_LABEL, fontweight='bold')

# ============================================================
# TICKS
# ============================================================

ax.tick_params(axis='both', labelsize=TICK_SIZE, width=TICK_WIDTH, length=TICK_LENGTH)
for t in ax.get_xticklabels() + ax.get_yticklabels():
    t.set_fontweight('bold')

# ============================================================
# STYLE
# ============================================================

ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.grid(True, linestyle='--', alpha=0.25)

# ============================================================
# LEGEND
# ============================================================

ax.legend(frameon=False, fontsize=LEGEND_FONT, loc='upper right')

# ============================================================
# SAVE
# ============================================================

plt.tight_layout()
plt.savefig("HBonds_Final.png", dpi=600, bbox_inches='tight')
plt.savefig("HBonds_Final.svg", dpi=600, bbox_inches='tight')
plt.close()

print("\n================================")
print("Saved: HBonds_Final.png / .svg")
print("================================\n")