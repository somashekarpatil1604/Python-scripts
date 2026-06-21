# ============================================================
# iso2  |  Protein Radius of Gyration (RoG)
# FINAL PUBLICATION STYLE
# FROM PDB + DCD
# ============================================================

# ============================================================
# IMPORTS
# ============================================================

import warnings
warnings.filterwarnings("ignore")

from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import MDAnalysis as mda

# ============================================================
# CONFIG
# ============================================================

SYSTEMS = {

    "Maltose": {

        "pdb": "vmd_iso2_dp2",

        "dcd": "vmd_iso2_dp2_dcd",

        "color": "#377EB8"
    },

    "Maltotriose": {

        "pdb": "vmd_iso2_dp3",

        "dcd": "vmd_iso2_dp3_dcd",

        "color": "#d62728"
    },

    "Maltopentose": {

        "pdb": "vmd_iso2_dp5",

        "dcd": "vmd_iso2_dp5_dcd",

        "color": "#4DAF4A"
    }
}

SYS_ORDER = [

    "Maltose",

    "Maltotriose",

    "Maltopentose"
]

TOTAL_NS    = 500

STEP        = 10

WINDOW_SIZE = 50

# ============================================================
# FINAL PUBLICATION STYLE
# ============================================================

FONT_SIZE_LABEL = 31
TICK_SIZE       = 29
LEGEND_FONT     = 20

MAIN_LINE_WIDTH = 3.0
RAW_LINE_WIDTH  = 0.20

RAW_TRACE_ALPHA = 0.40

TICK_WIDTH      = 2.0
TICK_LENGTH     = 6

FIG_WIDTH       = 14
FIG_HEIGHT      = 8

# ============================================================
# FONT STYLE
# ============================================================

plt.rcParams['font.family'] = 'DejaVu Sans'

plt.rcParams['font.weight'] = 'bold'

plt.rcParams['axes.labelweight'] = 'bold'

plt.rcParams['axes.linewidth'] = 1.8

plt.rcParams['pdf.fonttype'] = 42

plt.rcParams['svg.fonttype'] = 'none'

plt.rcParams['lines.solid_capstyle'] = 'round'

plt.rcParams['lines.solid_joinstyle'] = 'round'

# ============================================================
# HELPERS
# ============================================================

def smooth(y, w=WINDOW_SIZE):

    return pd.Series(y).rolling(

        window=w,

        center=True,

        min_periods=1

    ).mean().values

# ------------------------------------------------------------

def make_x(n):

    return np.linspace(

        0,

        TOTAL_NS,

        n
    )

# ============================================================
# COMPUTE RoG
# ============================================================

print("\n================================================")

print("iso2 | Protein Radius of Gyration")

print("================================================\n")

results = {}

for name in SYS_ORDER:

    cfg = SYSTEMS[name]

    pdb_p = Path(cfg["pdb"])

    dcd_p = Path(cfg["dcd"])

    if not pdb_p.exists():

        print(f"[MISSING PDB] {name}")

        continue

    if not dcd_p.exists():

        print(f"[MISSING DCD] {name}")

        continue

    print(f"Processing : {name}")

    try:

        # ----------------------------------------------------
        # LOAD TRAJECTORY
        # ----------------------------------------------------

        u = mda.Universe(

            str(pdb_p),

            str(dcd_p),

            topology_format="PDB",

            format="DCD"
        )

        print(f"Frames loaded : {len(u.trajectory)}")

        print(f"Atoms loaded  : {len(u.atoms)}")

        prot = u.select_atoms("protein")

        # ----------------------------------------------------
        # COMPUTE RoG
        # ----------------------------------------------------

        rog_values = []

        for i, ts in enumerate(u.trajectory):

            if i % STEP != 0:
                continue

            rg = prot.radius_of_gyration()

            if np.isnan(rg):
                continue

            rog_values.append(rg)

        print(f"Collected frames : {len(rog_values)}")

        rog_values = np.array(rog_values)

        results[name] = {

            "rog": rog_values
        }

        print(

            f"Mean RoG : "

            f"{rog_values.mean():.2f} Å"
        )

    except Exception as e:

        print(f"[ERROR] {name} : {e}")

print("\nAll systems processed.\n")

# ============================================================
# PLOT
# ============================================================

print("Generating RoG plot...\n")

fig, ax = plt.subplots(

    figsize=(FIG_WIDTH, FIG_HEIGHT)
)

summary_rows = []

frame_df = pd.DataFrame()

for name in SYS_ORDER:

    if name not in results:
        continue

    y = results[name]["rog"]

    if np.all(np.isnan(y)):
        continue

    x = make_x(len(y))

    c = SYSTEMS[name]["color"]

    # --------------------------------------------------------
    # SAVE FRAME DATA
    # --------------------------------------------------------

    frame_df[name] = y

    # --------------------------------------------------------
    # SUMMARY
    # --------------------------------------------------------

    summary_rows.append({

        "System": name,

        "Mean_RoG": np.mean(y),

        "SD_RoG": np.std(y),

        "Min_RoG": np.min(y),

        "Max_RoG": np.max(y)
    })

    # --------------------------------------------------------
    # RAW TRACE
    # --------------------------------------------------------

    ax.plot(

        x,

        y,

        color=c,

        alpha=RAW_TRACE_ALPHA,

        linewidth=RAW_LINE_WIDTH
    )

    # --------------------------------------------------------
    # SMOOTH TRACE
    # --------------------------------------------------------

    ax.plot(

        x,

        smooth(y),

        color=c,

        linewidth=MAIN_LINE_WIDTH,

        label=name
    )

# ============================================================
# INSERT TIME COLUMN
# ============================================================

frame_df.insert(

    0,

    "Time_ns",

    make_x(len(frame_df))
)

# ============================================================
# EXPORT CSV FILES
# ============================================================

summary_df = pd.DataFrame(summary_rows)

summary_df.to_csv(

    "Prot_RoG_Summary.csv",

    index=False
)

frame_df.to_csv(

    "Prot_RoG_FrameData.csv",

    index=False
)

# ============================================================
# AXIS
# ============================================================

ax.set_xlim(0, TOTAL_NS)

# ============================================================
# AUTO Y RANGE
# ============================================================

all_values = []

for name in results:

    all_values.extend(results[name]["rog"])

ymin = min(all_values)

ymax = max(all_values)

padding = (ymax - ymin) * 0.20

ax.set_ylim(

    ymin - padding,

    ymax + padding
)

# ============================================================
# LABELS
# ============================================================

ax.set_xlabel(

    "Time (ns)",

    fontsize=FONT_SIZE_LABEL,

    fontweight='bold'
)

ax.set_ylabel(

    "RoG (Å)",

    fontsize=FONT_SIZE_LABEL,

    fontweight='bold'
)

# ============================================================
# TICKS
# ============================================================

ax.tick_params(

    axis='both',

    labelsize=TICK_SIZE,

    width=TICK_WIDTH,

    length=TICK_LENGTH
)

for t in ax.get_xticklabels() + ax.get_yticklabels():

    t.set_fontweight('bold')

# ============================================================
# STYLE
# ============================================================

ax.spines["top"].set_visible(False)

ax.spines["right"].set_visible(False)

ax.grid(

    True,

    linestyle="--",

    alpha=0.20
)

legend = ax.legend(

    frameon=False,

    loc='upper right',

    fontsize=25,

    prop={

        'weight': 'bold',

        'size': 25
    }
)

for text in legend.get_texts():

    text.set_fontweight('bold')

    text.set_fontsize(25)
plt.tight_layout()

# ============================================================
# SAVE FIGURE
# ============================================================

plt.savefig(

    "Prot_RoG_Final.png",

    dpi=600,

    bbox_inches='tight'
)

plt.savefig(

    "Prot_RoG_Final.svg",

    dpi=600,

    bbox_inches='tight'
)

# ============================================================
# SEPARATE LEGEND
# ============================================================

fig_leg, ax_leg = plt.subplots(

    figsize=(10, 1.6)
)

legend_elements = []

for name in SYS_ORDER:

    legend_elements.append(

        Line2D(

            [0],

            [0],

            color=SYSTEMS[name]["color"],

            lw=4,

            label=name
        )
    )

legend = ax.legend(

    frameon=False,

    loc='upper right',

    fontsize=25,

    prop={

        'weight': 'bold',

        'size': 25
    }
)

for text in legend.get_texts():

    text.set_fontweight('bold')

    text.set_fontsize(25)

ax_leg.axis('off')

plt.tight_layout()

plt.savefig(

    "Prot_RoG_Legend.png",

    dpi=600,

    bbox_inches='tight',

    transparent=True
)

plt.savefig(

    "Prot_RoG_Legend.svg",

    dpi=600,

    bbox_inches='tight',

    transparent=True
)

print("\n================================================")

print("Protein RoG plot generated successfully.")

print("CSV files exported successfully.")

print("================================================\n")