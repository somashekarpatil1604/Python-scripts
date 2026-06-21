import warnings
warnings.filterwarnings("ignore")

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors

import MDAnalysis as mda
from MDAnalysis.analysis.dssp import DSSP

# ============================================================
# iso2 FILES
# ============================================================

SYSTEMS = {
    "Maltose": {
        "top": "vmd_iso2_dp2",
        "traj": "vmd_iso2_dp2_dcd"
    },
    "Maltotriose": {
        "top": "vmd_iso2_dp3",
        "traj": "vmd_iso2_dp3_dcd"
    },
    "Maltopentose": {
        "top": "vmd_iso2_dp5",
        "traj": "vmd_iso2_dp5_dcd"
    }
}

# ============================================================
# DSSP COLORS
# ============================================================

colors = [
    "#f2f2f2",  # Coil
    "#e41a1c",  # Helix
    "#377eb8",  # Sheet
    "#4daf4a"   # Turn
]

cmap = mcolors.ListedColormap(colors)

# ============================================================
# FIGURE
# ============================================================

fig, axes = plt.subplots(
    3,
    1,
    figsize=(20, 14),
    sharex=True
)

fig.suptitle(
    "iso2 Secondary Structure Evolution During 500 ns MD Simulation",
    fontsize=24,
    fontweight="bold"
)

# ============================================================
# PROCESS EACH SYSTEM
# ============================================================

for ax, (name, files) in zip(axes, SYSTEMS.items()):

    print(f"\nProcessing {name}")

    print("Topology :", files["top"])
    print("Trajectory :", files["traj"])

    u = mda.Universe(
        files["top"],
        files["traj"],
        topology_format="PDB",
        format="DCD"
    )

    print(f"Atoms : {len(u.atoms)}")
    print(f"Frames : {len(u.trajectory)}")

    protein = u.select_atoms("protein")

    dssp = DSSP(
        protein,
        guess_hydrogens=True
    )

    # Every 10th frame
    dssp.run(step=10)

    ss = dssp.results.dssp

    print("DSSP shape :", ss.shape)

    numeric = np.zeros(
        ss.shape,
        dtype=int
    )

    numeric[ss == "H"] = 1
    numeric[ss == "E"] = 2
    numeric[ss == "T"] = 3

    img = ax.imshow(
        numeric.T,
        aspect="auto",
        origin="lower",
        interpolation="none",
        cmap=cmap,
        vmin=0,
        vmax=3
    )

    ax.set_title(
        name,
        fontsize=18,
        fontweight="bold"
    )

    ax.set_ylabel(
        "Residue",
        fontsize=18,
        fontweight="bold"
    )

    ax.tick_params(
        axis="both",
        labelsize=12
    )

# ============================================================
# X AXIS (0–500 ns)
# ============================================================

nframes = numeric.shape[0]

xticks = np.linspace(
    0,
    nframes,
    6
)

axes[-1].set_xticks(xticks)

axes[-1].set_xticklabels(
    [0, 100, 200, 300, 400, 500],
    fontsize=16,
    fontweight="bold"
)

axes[-1].set_xlabel(
    "Time (ns)",
    fontsize=20,
    fontweight="bold"
)

# ============================================================
# COLORBAR
# ============================================================
fig.subplots_adjust(right=0.80)

cax = fig.add_axes([0.82, 0.20, 0.02, 0.60])

cbar = plt.colorbar(img, cax=cax)

cbar.set_ticks([0,1,2,3])

cbar.set_ticklabels([
    "Coil",
    "Helix",
    "Sheet",
    "Turn"
])

cbar.ax.tick_params(labelsize=16)

cbar.ax.tick_params(
    labelsize=14
)

cbar.set_ticks([0, 1, 2, 3])

cbar.set_ticklabels([
    "Coil",
    "Helix",
    "Sheet",
    "Turn"
])

cbar.ax.tick_params(
    labelsize=14
)

# ============================================================
# SAVE
# ============================================================

plt.tight_layout(
    rect=[0, 0, 0.80, 0.97]
)

plt.savefig(
    "iso2_DSSP_Final.png",
    dpi=600,
    bbox_inches="tight"
)

plt.savefig(
    "iso2_DSSP_Final.svg",
    bbox_inches="tight"
)

print("\n===================================")
print("iso2 DSSP GENERATED SUCCESSFULLY")
print("Saved:")
print("  iso2_DSSP_Final.png")
print("  iso2_DSSP_Final.svg")
print("===================================")

plt.show()