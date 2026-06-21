# ============================================================
# FLO6 / ISO1 / ISO2  |  Protein SASA
# FINAL PUBLICATION STYLE
# DIRECTLY FROM PDB + DCD
# ============================================================

# ============================================================
# IMPORTS
# ============================================================

import warnings
warnings.filterwarnings("ignore")

import os
import tempfile

from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import MDAnalysis as mda
from MDAnalysis.analysis import align
from MDAnalysis.coordinates.XTC import XTCWriter

import mdtraj

# ============================================================
# CONFIG
# ============================================================

SYSTEMS = {

    "Maltose": {

        "pdb": "vmd_iso1_dp2",

        "dcd": "vmd_iso1_dp2_dcd",

        "color": "#377EB8"
    },

    "Maltotriose": {

        "pdb": "vmd_iso1_dp3",

        "dcd": "vmd_iso1_dp3_dcd",

        "color": "#d62728"
    },

    "Maltopentose": {

        "pdb": "vmd_iso1_dp5",

        "dcd": "vmd_iso1_dp5_dcd",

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

FONT_SIZE_LABEL = 32

TICK_SIZE       = 18

LEGEND_FONT     = 20

MAIN_LINE_WIDTH = 3.0

RAW_LINE_WIDTH  = 0.35

RAW_TRACE_ALPHA = 0.25

TICK_WIDTH      = 2.0

TICK_LENGTH     = 6

FIG_WIDTH       = 14

FIG_HEIGHT      = 8

# ============================================================
# FONT STYLE
# ============================================================

plt.rcParams['font.family']      = 'DejaVu Sans'

plt.rcParams['font.weight']      = 'bold'

plt.rcParams['axes.labelweight'] = 'bold'

plt.rcParams['axes.linewidth']   = 1.8

plt.rcParams['pdf.fonttype']     = 42

plt.rcParams['svg.fonttype']     = 'none'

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
# COMPUTE SASA
# ============================================================

print("\n================================================")

print("ISO1 | Protein SASA")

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

        ref = mda.Universe(

            str(pdb_p),

            topology_format="PDB"
        )

        prot = u.select_atoms(

            "protein"
        )

        # ----------------------------------------------------
        # ALIGNMENT
        # ----------------------------------------------------

        aligner = align.AlignTraj(

            u,

            ref,

            select='backbone',

            in_memory=True
        )

        aligner.run()

        # ----------------------------------------------------
        # TEMP FILES
        # ----------------------------------------------------

        tmp_xtc = tempfile.mktemp(

            suffix='.xtc'
        )

        tmp_pdb = tempfile.mktemp(

            suffix='.pdb'
        )

        # ----------------------------------------------------
        # WRITE TEMP PDB
        # ----------------------------------------------------

        prot.write(tmp_pdb)

        # ----------------------------------------------------
        # WRITE TEMP XTC
        # ----------------------------------------------------

        with XTCWriter(

            tmp_xtc,

            n_atoms=len(prot)

        ) as w:

            for i, ts in enumerate(u.trajectory):

                if i % STEP != 0:
                    continue

                w.write(prot)

        # ----------------------------------------------------
        # LOAD INTO MDTraj
        # ----------------------------------------------------

        traj = mdtraj.load(

            tmp_xtc,

            top=tmp_pdb
        )

        # ----------------------------------------------------
        # SASA
        # ----------------------------------------------------

        sasa_nm2 = mdtraj.shrake_rupley(

            traj,

            probe_radius=0.14,

            n_sphere_points=960,

            mode='residue'
        )

        # ----------------------------------------------------
        # TOTAL SASA
        # nm² → Å²
        # ----------------------------------------------------

        sasa_total = (

            sasa_nm2.sum(axis=1)

            * 100.0
        )

        results[name] = {

            "sasa": sasa_total
        }

        print(

            f"Mean SASA : "

            f"{sasa_total.mean():.1f} Å²"
        )

        # ----------------------------------------------------
        # CLEANUP
        # ----------------------------------------------------

        if os.path.exists(tmp_xtc):

            os.unlink(tmp_xtc)

        if os.path.exists(tmp_pdb):

            os.unlink(tmp_pdb)

    except Exception as e:

        print(f"[ERROR] {name} : {e}")

print("\nAll systems processed.\n")

# ============================================================
# PLOT
# ============================================================

print("Generating SASA plot...\n")

fig, ax = plt.subplots(

    figsize=(FIG_WIDTH, FIG_HEIGHT)
)

summary_rows = []

frame_df = pd.DataFrame()

for name in SYS_ORDER:

    if name not in results:
        continue

    y = results[name]["sasa"]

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

        "Mean_SASA": np.mean(y),

        "SD_SASA": np.std(y),

        "Min_SASA": np.min(y),

        "Max_SASA": np.max(y)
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
    # MOVING AVERAGE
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

    "Prot_SASA_Summary.csv",

    index=False
)

frame_df.to_csv(

    "Prot_SASA_FrameData.csv",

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

    all_values.extend(

        results[name]["sasa"]
    )

ymin = min(all_values)

ymax = max(all_values)

padding = (ymax - ymin) * 0.15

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

    "SASA (Å²)",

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

    alpha=0.25
)

# ============================================================
# BIG LEGEND
# ============================================================

legend = ax.legend(

    loc='upper right',

    frameon=False,

    fontsize=LEGEND_FONT,

    prop={

        'weight': 'bold',

        'size': LEGEND_FONT
    }
)

for text in legend.get_texts():

    text.set_fontweight('bold')

    text.set_fontsize(LEGEND_FONT)

# ============================================================
# LAYOUT
# ============================================================

plt.tight_layout()

# ============================================================
# SAVE FIGURE
# ============================================================

plt.savefig(

    "Prot_SASA_Final.png",

    dpi=600,

    bbox_inches='tight'
)

plt.savefig(

    "Prot_SASA_Final.svg",

    dpi=600,

    bbox_inches='tight'
)

# ============================================================
# SEPARATE LEGEND
# ============================================================

fig_leg, ax_leg = plt.subplots(

    figsize=(12, 2)
)

legend_elements = []

for name in SYS_ORDER:

    legend_elements.append(

        Line2D(

            [0],

            [0],

            color=SYSTEMS[name]["color"],

            lw=7,

            label=name
        )
    )

ax_leg.legend(

    handles=legend_elements,

    loc='center',

    ncol=3,

    frameon=False,

    fontsize=28
)

ax_leg.axis('off')

plt.tight_layout()

plt.savefig(

    "Prot_SASA_Legend.png",

    dpi=600,

    bbox_inches='tight',

    transparent=True
)

plt.savefig(

    "Prot_SASA_Legend.svg",

    dpi=600,

    bbox_inches='tight',

    transparent=True
)

print("\n================================================")

print("Protein SASA plot generated successfully.")

print("CSV files exported successfully.")

print("================================================\n")