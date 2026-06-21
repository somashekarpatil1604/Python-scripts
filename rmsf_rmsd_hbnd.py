# ============================================================
# DAT SCRIPT — ISO2 : Maltose / Maltotriose / Maltopentose
# RMSD + RMSF + HBONDS   |   FINAL PUBLICATION STYLE
# ============================================================

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from io import StringIO

# ============================================================
# STYLE CONSTANTS
# ============================================================

FONT_SIZE_LABEL = 31
TICK_SIZE       = 29
LEGEND_FONT     = 20

MAIN_LINE_WIDTH = 1.5
RAW_LINE_WIDTH  = 0.5
RAW_TRACE_ALPHA = 0.15

TICK_WIDTH      = 2.0
TICK_LENGTH     = 6

FIG_WIDTH       = 14
FIG_HEIGHT      = 8

WINDOW_SIZE     = 50
TOTAL_NS        = 500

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

    "Maltose": "#377EB8",

    "Maltotriose": "#d62728",

    "Maltopentose": "#4DAF4A",
}

SYS_ORDER = [

    "Maltose",

    "Maltotriose",

    "Maltopentose"
]

# ============================================================
# FILE PATHS
# ============================================================

DAT_FILES = {

    "Maltose": "iso1_dp2_PL_RMSD.dat",

    "Maltotriose": "iso1_dp3_PL_RMSD.dat",

    "Maltopentose": "iso1_dp5_PL_RMSD.dat",
}

RMSF_FILES = {

    "Maltose": "iso1_dp2_P_RMSF.dat",

    "Maltotriose": "iso1_dp3_P_RMSF.dat",

    "Maltopentose": "iso1_dp5_P_RMSF.dat",
}

HBOND_FILES = {

    "Maltose": "iso1_dp2_PL-Contacts_HBond.dat",

    "Maltotriose": "iso1_dp3_PL-Contacts_HBond.dat",

    "Maltopentose": "iso1_dp5_PL-Contacts_HBond.dat",
}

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

# ------------------------------------------------------------

def read_dat(filepath):

    """
    Read Desmond/Maestro .dat
    """

    with open(filepath) as fh:

        lines = fh.readlines()

    header_idx = next(
        i for i, l in enumerate(lines)
        if l.strip().startswith('#')
    )

    header = lines[header_idx].lstrip('# ').split()

    data_lines = [

        l for l in lines[header_idx+1:]

        if l.strip()
        and not l.strip().startswith('#')
    ]

    return pd.read_csv(

        StringIO(''.join(data_lines)),

        sep=r'\s+',

        header=None,

        names=header
    )

# ------------------------------------------------------------

def add_legend(ax):

    handles = [

        Line2D(
            [0],
            [0],
            color=SYSTEMS[n],
            lw=3,
            label=n
        )

        for n in SYS_ORDER
    ]

    ax.legend(

        handles=handles,

        fontsize=LEGEND_FONT,

        frameon=False,

        loc='upper right',
    )

# ------------------------------------------------------------

def style_ax(ax):

    ax.tick_params(

        axis='both',

        labelsize=TICK_SIZE,

        width=TICK_WIDTH,

        length=TICK_LENGTH
    )

    for t in ax.get_xticklabels() + ax.get_yticklabels():

        t.set_fontweight('bold')

    ax.spines["top"].set_visible(False)

    ax.spines["right"].set_visible(False)

    ax.grid(
        True,
        linestyle='--',
        alpha=0.25
    )

# ============================================================
# LOAD DATA
# ============================================================

prot_rmsd = {}
lig_rmsd  = {}
rmsf_data = {}
hbonds    = {}

# ============================================================
# RMSD
# ============================================================

for name in SYS_ORDER:

    try:

        df = read_dat(
            DAT_FILES[name]
        )

        prot_rmsd[name] = df['Prot_CA'].values

        lig_rmsd[name]  = df['Lig_wrt_Ligand'].values

        print(f"[RMSD OK] {name}")

    except Exception as e:

        print(f"[RMSD FAIL] {name} — {e}")

# ============================================================
# RMSF
# ============================================================

for name in SYS_ORDER:

    try:

        df = read_dat(
            RMSF_FILES[name]
        )

        rmsf_data[name] = {

            "residues": df.iloc[:, 0].values,

            "values": df.iloc[:, 4].values,
        }

        print(f"[RMSF OK] {name}")

    except Exception as e:

        print(f"[RMSF FAIL] {name} — {e}")

# ============================================================
# HBONDS
# ============================================================

for name in SYS_ORDER:

    try:

        with open(HBOND_FILES[name]) as fh:

            lines = fh.readlines()

        data_lines = [

            l for l in lines

            if l.strip()
            and not l.strip().startswith('#')
        ]

        df = pd.read_csv(

            StringIO(''.join(data_lines)),

            sep=r'\s+',

            header=None
        )

        counts = df.groupby(
            df.iloc[:, 0]
        ).size()

        max_frame = int(
            df.iloc[:, 0].max()
        )

        hbonds[name] = counts.reindex(

            range(max_frame + 1),

            fill_value=0

        ).values

        print(f"[HBOND OK] {name}")

    except Exception as e:

        print(f"[HBOND FAIL] {name} — {e}")

# ============================================================
# 1. PROTEIN RMSD
# ============================================================

fig, ax = plt.subplots(
    figsize=(FIG_WIDTH, FIG_HEIGHT)
)

for name in SYS_ORDER:

    if name not in prot_rmsd:
        continue

    y = prot_rmsd[name]

    x = make_x(len(y))

    c = SYSTEMS[name]

    ax.plot(
        x,
        y,
        color=c,
        alpha=RAW_TRACE_ALPHA,
        linewidth=RAW_LINE_WIDTH
    )

    ax.plot(
        x,
        smooth(y),
        color=c,
        linewidth=MAIN_LINE_WIDTH,
        label=name
    )

ax.set_xlim(0, 500)

ax.set_ylim(0, 7)

ax.set_yticks([0, 2, 4, 6])

ax.set_xlabel(
    "Time (ns)",
    fontsize=FONT_SIZE_LABEL,
    fontweight='bold'
)

ax.set_ylabel(
    "RMSD (Å)",
    fontsize=FONT_SIZE_LABEL,
    fontweight='bold'
)

add_legend(ax)

style_ax(ax)

plt.tight_layout()

plt.savefig(
    "Prot_RMSD.png",
    dpi=600,
    bbox_inches='tight'
)

plt.savefig(
    "Prot_RMSD.svg",
    dpi=600,
    bbox_inches='tight'
)

plt.close()

print("Saved: Prot_RMSD")

# ============================================================
# 2. LIGAND RMSD
# ============================================================

fig, ax = plt.subplots(
    figsize=(FIG_WIDTH, FIG_HEIGHT)
)

for name in SYS_ORDER:

    if name not in lig_rmsd:
        continue

    y = lig_rmsd[name]

    x = make_x(len(y))

    c = SYSTEMS[name]

    ax.plot(
        x,
        y,
        color=c,
        alpha=RAW_TRACE_ALPHA,
        linewidth=RAW_LINE_WIDTH
    )

    ax.plot(
        x,
        smooth(y),
        color=c,
        linewidth=MAIN_LINE_WIDTH,
        label=name
    )

ax.set_xlim(0, 500)

ax.set_ylim(0, 7)

ax.set_yticks([0, 2, 4, 6])

ax.set_xlabel(
    "Time (ns)",
    fontsize=FONT_SIZE_LABEL,
    fontweight='bold'
)

ax.set_ylabel(
    "RMSD (Å)",
    fontsize=FONT_SIZE_LABEL,
    fontweight='bold'
)

add_legend(ax)

style_ax(ax)

plt.tight_layout()

plt.savefig(
    "Lig_RMSD.png",
    dpi=600,
    bbox_inches='tight'
)

plt.savefig(
    "Lig_RMSD.svg",
    dpi=600,
    bbox_inches='tight'
)

plt.close()

print("Saved: Lig_RMSD")

# ============================================================
# 3. RMSF
# ============================================================

fig, ax = plt.subplots(
    figsize=(FIG_WIDTH, FIG_HEIGHT)
)

for name in SYS_ORDER:

    if name not in rmsf_data:
        continue

    x = rmsf_data[name]["residues"]

    y = rmsf_data[name]["values"]

    c = SYSTEMS[name]

    ax.plot(
        x,
        y,
        color=c,
        linewidth=MAIN_LINE_WIDTH,
        label=name
    )

ax.axvspan(
    0,
    86,
    alpha=0.08,
    color='steelblue'
)

ax.text(
    43,
    7.2,
    "NBD",
    ha='center',
    fontsize=24,
    fontweight='bold'
)

ax.set_xlim(0, 90)

ax.set_ylim(0, 8)

ax.set_xticks([0, 20, 40, 60, 80])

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

add_legend(ax)

style_ax(ax)

plt.tight_layout()

plt.savefig(
    "Prot_RMSF.png",
    dpi=600,
    bbox_inches='tight'
)

plt.savefig(
    "Prot_RMSF.svg",
    dpi=600,
    bbox_inches='tight'
)

plt.close()

print("Saved: Prot_RMSF")

# ============================================================
# 4. HBONDS
# ============================================================

fig, ax = plt.subplots(
    figsize=(FIG_WIDTH, FIG_HEIGHT)
)

for name in SYS_ORDER:

    if name not in hbonds:
        continue

    y = hbonds[name]

    x = make_x(len(y))

    c = SYSTEMS[name]

    ax.plot(
        x,
        y,
        color=c,
        alpha=RAW_TRACE_ALPHA,
        linewidth=RAW_LINE_WIDTH
    )

    ax.plot(
        x,
        smooth(y),
        color=c,
        linewidth=MAIN_LINE_WIDTH,
        label=name
    )

ax.set_xlim(0, 500)

ax.set_ylim(bottom=0)

ax.set_xlabel(
    "Time (ns)",
    fontsize=FONT_SIZE_LABEL,
    fontweight='bold'
)

ax.set_ylabel(
    "H-bonds",
    fontsize=FONT_SIZE_LABEL,
    fontweight='bold'
)

add_legend(ax)

style_ax(ax)

plt.tight_layout()

plt.savefig(
    "HBonds.png",
    dpi=600,
    bbox_inches='tight'
)

plt.savefig(
    "HBonds.svg",
    dpi=600,
    bbox_inches='tight'
)

plt.close()

print("Saved: HBonds")

# ============================================================
# STANDALONE LEGEND
# ============================================================

fig_leg, ax_leg = plt.subplots(
    figsize=(8, 1.4)
)

handles = [

    Line2D(
        [0],
        [0],
        color=SYSTEMS[n],
        lw=4,
        label=n
    )

    for n in SYS_ORDER
]

ax_leg.legend(

    handles=handles,

    loc='center',

    ncol=3,

    frameon=False,

    fontsize=LEGEND_FONT+2
)

ax_leg.axis('off')

plt.tight_layout()

plt.savefig(
    "Legend.png",
    dpi=600,
    bbox_inches='tight',
    transparent=True
)

plt.savefig(
    "Legend.svg",
    dpi=600,
    bbox_inches='tight',
    transparent=True
)

plt.close()

print("Saved: Legend")

print("\nDAT SCRIPT COMPLETED\n")