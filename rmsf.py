# ============================================================
# FLO6 | Protein RMSF
# FINAL PUBLICATION STYLE
# ============================================================

import warnings
warnings.filterwarnings("ignore")

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# ============================================================
# CONFIG
# ============================================================

SYSTEMS = {

    "Maltose": {

        "rmsf_dat": "iso2_dp2_P_RMSF.dat",

        "color": "#377EB8"
    },

    "Maltotriose": {

        "rmsf_dat": "iso2_dp3_P_RMSF.dat",

        "color": "#d62728"
    },

    "Maltopentose": {

        "rmsf_dat": "iso2_dp5_P_RMSF.dat",

        "color": "#4DAF4A"
    }
}

SYS_ORDER = [
    "Maltose",
    "Maltotriose",
    "Maltopentose"
]

# ============================================================
# FINAL PUBLICATION STYLE
# ============================================================

FONT_SIZE_LABEL = 31
TICK_SIZE       = 29
LEGEND_FONT     = 24

MAIN_LINE_WIDTH = 2.2

TICK_WIDTH      = 2.0
TICK_LENGTH     = 6

FIG_WIDTH       = 14
FIG_HEIGHT      = 8

plt.rcParams['font.family']      = 'DejaVu Sans'
plt.rcParams['font.weight']      = 'bold'
plt.rcParams['axes.labelweight'] = 'bold'
plt.rcParams['axes.linewidth']   = 1.8

plt.rcParams['pdf.fonttype']     = 42
plt.rcParams['svg.fonttype']     = 'none'

# ============================================================
# HELPERS
# ============================================================

def style_ax(ax):

    ax.margins(x=0, y=0)

    ax.tick_params(
        axis='both',
        labelsize=TICK_SIZE,
        width=TICK_WIDTH,
        length=TICK_LENGTH
    )

    for t in ax.get_xticklabels() + ax.get_yticklabels():

        t.set_fontweight('bold')

    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    ax.grid(
        True,
        linestyle='--',
        alpha=0.25
    )

# ============================================================
# LOAD RMSF DAT
# ============================================================

def load_rmsf_dat(path):

    p = Path(path)

    if not p.exists():

        print(f"[MISSING] {p.name}")

        return None

    residues = []
    rmsf = []

    with open(p) as fh:

        for line in fh:

            s = line.strip()

            if not s or s.startswith('#'):
                continue

            vals = []

            for x in s.split():

                try:
                    vals.append(float(x))
                except:
                    continue

            # Desmond RMSF:
            # first numeric column = residue
            # second numeric column = RMSF

            if len(vals) >= 2:

                residues.append(vals[0])
                rmsf.append(vals[1])

    df = pd.DataFrame({

        'resnum': residues,

        'CA': rmsf
    })

    return df

# ============================================================
# LOAD DATA
# ============================================================

print("\nLoading RMSF data...\n")

rmsf_data = {}

for name in SYS_ORDER:

    df = load_rmsf_dat(
        SYSTEMS[name]['rmsf_dat']
    )

    if df is not None:

        rmsf_data[name] = df

        print(f"{name} : Loaded")

print("\nAll systems loaded.\n")

# ============================================================
# PLOT
# ============================================================

print("Generating RMSF plot...\n")

fig, ax = plt.subplots(
    figsize=(FIG_WIDTH, FIG_HEIGHT)
)

# ============================================================
# PLOT SYSTEMS
# ============================================================

for name in SYS_ORDER:

    if name not in rmsf_data:
        continue

    df = rmsf_data[name]

    x = df['resnum'].values

    y = df['CA'].values

    c = SYSTEMS[name]['color']

    ax.plot(
        x,
        y,
        color=c,
        lw=MAIN_LINE_WIDTH,
        alpha=0.95,
        label=name
    )

# ============================================================
# AXIS
# ============================================================

ax.set_xlim(
    min(df['resnum']),
    max(df['resnum'])
)

ax.set_ylim(0, 7)

ax.set_yticks([1, 2, 3, 4, 5, 6, 7])

ax.set_xlabel(
    "Residue Number",
    fontsize=FONT_SIZE_LABEL,
    fontweight='bold'
)

ax.set_ylabel(
    "RMSF (Å)",
    fontsize=FONT_SIZE_LABEL,
    fontweight='bold'
)

style_ax(ax)

plt.tight_layout()

# ============================================================
# SAVE FIGURE
# ============================================================

plt.savefig(
    "Prot_RMSF_Final.png",
    dpi=600,
    bbox_inches='tight'
)

plt.savefig(
    "Prot_RMSF_Final.svg",
    dpi=600,
    bbox_inches='tight'
)

plt.show()

# ============================================================
# SEPARATE HORIZONTAL LEGEND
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

ax_leg.legend(
    handles=legend_elements,
    loc='center',
    ncol=3,
    frameon=False,
    fontsize=LEGEND_FONT
)

ax_leg.axis('off')

plt.tight_layout()

plt.savefig(
    "Prot_RMSF_Legend.png",
    dpi=600,
    bbox_inches='tight',
    transparent=True
)

plt.savefig(
    "Prot_RMSF_Legend.svg",
    dpi=600,
    bbox_inches='tight',
    transparent=True
)

plt.show()

print("\nProtein RMSF plot generated successfully.")