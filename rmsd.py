# ============================================================
# FLO6 | Protein RMSD + Ligand RMSD
# Publication Style
# PLOT 0–500 ns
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

        "rmsd_dat":  "iso1_dp2_PL_RMSD.dat",

        "color": "#377EB8"
    },

    "Maltotriose": {

        "rmsd_dat":  "iso1_dp3_PL_RMSD.dat",

        "color": "#d62728"
    },

    "Maltopentose": {

        "rmsd_dat":  "iso1_dp5_PL_RMSD.dat",

        "color": "#4DAF4A"
    }
}

SYS_ORDER = [

    "Maltose",

    "Maltotriose",

    "Maltopentose"
]

# ============================================================
# TRAJECTORY RANGE
# ============================================================

TOTAL_NS = 500

WINDOW_SIZE = 20

# ============================================================
# STYLE PARAMETERS
# ============================================================

FONT_SIZE_LABEL = 28
TICK_SIZE = 24

MAIN_LINE_WIDTH = 2.2
RAW_LINE_WIDTH  = 0.7

RAW_TRACE_ALPHA = 0.25

TICK_WIDTH  = 2.0
TICK_LENGTH = 6

FIG_WIDTH  = 14
FIG_HEIGHT = 8

LEGEND_FONT = 20

plt.rcParams['font.weight'] = 'bold'
plt.rcParams['axes.labelweight'] = 'bold'
plt.rcParams['axes.linewidth'] = 1.8

# ============================================================
# HELPERS
# ============================================================

def make_x(n):

    return np.linspace(
        0,
        TOTAL_NS,
        n
    )

# ------------------------------------------------------------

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
# LOAD RMSD DAT
# ============================================================

def load_rmsd_dat(path):

    p = Path(path)

    if not p.exists():
        return None

    rows = []

    with open(p) as fh:

        for line in fh:

            s = line.strip()

            if not s or s.startswith('#'):
                continue

            try:

                rows.append(
                    [float(v) for v in s.split()]
                )

            except:
                continue

    if not rows:
        return None

    ncols = max(
        set(len(r) for r in rows),
        key=[len(r) for r in rows].count
    )

    rows = [
        r for r in rows
        if len(r) == ncols
    ]

    cols = [
        'frame',
        'Prot_CA',
        'Prot_Backbone',
        'Prot_Sidechain',
        'Prot_All_Heavy',
        'Lig_wrt_Protein',
        'Lig_wrt_Ligand'
    ]

    return pd.DataFrame(
        rows,
        columns=cols[:ncols]
    )

# ============================================================
# LOAD DATA
# ============================================================

prot_rmsd = {}
lig_rmsd  = {}

for name in SYS_ORDER:

    cfg = SYSTEMS[name]

    df = load_rmsd_dat(
        cfg['rmsd_dat']
    )

    if df is not None:

        # ====================================================
        # PROTEIN RMSD
        # ====================================================

        prot_rmsd[name] = df['Prot_CA'].values

        # ====================================================
        # LIGAND RMSD
        # ====================================================

        lig_rmsd[name] = df['Lig_wrt_Ligand'].values

# ============================================================
# GENERIC RMSD PLOT FUNCTION
# ============================================================

def plot_rmsd(data_dict,
              ylabel,
              outfile,
              y_lim,
              y_ticks):

    fig, ax = plt.subplots(
        figsize=(FIG_WIDTH, FIG_HEIGHT)
    )

    for name in SYS_ORDER:

        if name not in data_dict:
            continue

        y = data_dict[name]

        x = make_x(
            len(y)
        )

        c = SYSTEMS[name]['color']

        # ----------------------------------------------------
        # RAW TRACE
        # ----------------------------------------------------

        ax.plot(
            x,
            y,
            color=c,
            alpha=RAW_TRACE_ALPHA,
            lw=RAW_LINE_WIDTH
        )

        # ----------------------------------------------------
        # MOVING AVERAGE
        # ----------------------------------------------------

        smooth_y = pd.Series(y).rolling(
            window=WINDOW_SIZE,
            center=True
        ).mean()

        ax.plot(
            x,
            smooth_y,
            color=c,
            lw=MAIN_LINE_WIDTH,
            label=name
        )

    # --------------------------------------------------------
    # AXIS
    # --------------------------------------------------------

    ax.set_xlim(
        0,
        TOTAL_NS
    )

    ax.set_ylim(y_lim)

    ax.set_yticks(y_ticks)

    ax.set_xlabel(
        "Time (ns)",
        fontsize=FONT_SIZE_LABEL,
        fontweight='bold'
    )

    ax.set_ylabel(
        ylabel,
        fontsize=FONT_SIZE_LABEL,
        fontweight='bold'
    )

    style_ax(ax)

    ax.legend(
        loc='upper right',
        frameon=False,
        fontsize=18,
        prop={'weight': 'bold'}
    )

    plt.tight_layout()

    # --------------------------------------------------------
    # SAVE
    # --------------------------------------------------------

    plt.savefig(
        f"{outfile}.png",
        dpi=600,
        bbox_inches='tight'
    )

    plt.savefig(
        f"{outfile}.svg",
        dpi=600,
        bbox_inches='tight'
    )

    plt.show()

# ============================================================
# PROTEIN RMSD
# ============================================================

plot_rmsd(
    prot_rmsd,
    "Protein RMSD (Å)",
    "Prot_RMSD_0_500ns",
    [0, 5],
    [1, 2, 3, 4, 5]
)

# ============================================================
# LIGAND RMSD
# ============================================================

plot_rmsd(
    lig_rmsd,
    "Ligand RMSD (Å)",
    "Lig_RMSD_0_500ns",
    [0, 6],
    [1, 2, 3, 4, 5, 6]
)

# ============================================================
# HORIZONTAL LEGEND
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
            color=SYSTEMS[name]['color'],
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
    "Legend_Final.png",
    dpi=600,
    bbox_inches='tight',
    transparent=True
)

plt.savefig(
    "Legend_Final.svg",
    dpi=600,
    bbox_inches='tight',
    transparent=True
)

plt.show()

print(
    "\nProtein RMSD and Ligand RMSD plots (0–500 ns) generated successfully."
)