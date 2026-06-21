"""
iso2 | RMSD + Ligand RMSD + HBond Summary
"""

import warnings
warnings.filterwarnings("ignore")

import os
from pathlib import Path
import numpy as np
import pandas as pd

# ============================================================
# PATH
# ============================================================

BASE_DIR = "/home/deepak/4thsem/Plots/Iso2"

OUT_DIR = f"{BASE_DIR}/summary_output"
os.makedirs(OUT_DIR, exist_ok=True)

# ============================================================
# SYSTEMS
# ============================================================

SYSTEMS = {
    "Maltose": {
        "rmsd": f"{BASE_DIR}/iso2_dp2_PL_RMSD.dat",
        "lig":  f"{BASE_DIR}/iso2_dp2_L-Properties.dat",
        "hb":   f"{BASE_DIR}/iso2_dp2_PL-Contacts_HBond.dat",
    },

    "Maltotriose": {
        "rmsd": f"{BASE_DIR}/iso2_dp3_PL_RMSD.dat",
        "lig":  f"{BASE_DIR}/iso2_dp3_L-Properties.dat",
        "hb":   f"{BASE_DIR}/iso2_dp3_PL-Contacts_HBond.dat",
    },

    "Maltopentose": {
        "rmsd": f"{BASE_DIR}/iso2_dp5_PL_RMSD.dat",
        "lig":  f"{BASE_DIR}/iso2_dp5_L-Properties.dat",
        "hb":   f"{BASE_DIR}/iso2_dp5_PL-Contacts_HBond.dat",
    }
}

TOTAL_NS = 500
EQUIL_NS = 50

# ============================================================
# LOAD RMSD
# ============================================================

def load_rmsd(path):

    try:

        data = pd.read_csv(
            path,
            sep=r"\s+",
            comment="#",
            header=None,
            engine="python"
        )

        data = data.dropna(how="all")

        # keep only numeric rows
        data = data.apply(pd.to_numeric, errors="coerce")
        data = data.dropna()

        if len(data.columns) >= 2:

            data.columns = [
                "frame",
                "Prot_CA"
            ] + [f"c{i}" for i in range(len(data.columns)-2)]

            return data

        return None

    except Exception as e:
        print(f"RMSD ERROR : {e}")
        return None


# ============================================================
# LOAD LIGAND PROPERTIES
# ============================================================

def load_lig(path):

    try:

        # manually skip first line
        with open(path, "r") as f:
            lines = f.readlines()[1:]

        cleaned = []

        for line in lines:

            parts = line.strip().split()

            # keep only valid numeric rows
            if len(parts) >= 7:

                try:
                    nums = [float(x) for x in parts[:7]]
                    cleaned.append(nums)
                except:
                    continue

        if len(cleaned) == 0:
            return None

        data = pd.DataFrame(cleaned)

        data.columns = [
            "frame",
            "Lig_RMSD",
            "rGyr",
            "intraHB",
            "MolSA",
            "SASA",
            "PSA"
        ]

        return data

    except Exception as e:

        print(f"LIG ERROR : {e}")
        return None


# ============================================================
# LOAD HBONDS
# ============================================================

def load_hbond(path):

    try:

        data = pd.read_csv(
            path,
            sep=r"\s+",
            comment="#",
            header=None,
            engine="python"
        )

        data = data.dropna(how="all")

        if data.empty:
            return None

        frame_col = pd.to_numeric(
            data.iloc[:,0],
            errors="coerce"
        )

        data = data.loc[frame_col.notna()]

        frame_col = frame_col.dropna()

        counts = frame_col.value_counts().sort_index()

        return counts.values

    except Exception as e:
        print(f"HBOND ERROR : {e}")
        return None


# ============================================================
# STORAGE
# ============================================================

rmsd_rows = []
lig_rows = []
hb_rows = []

report_lines = []

# ============================================================
# PROCESS
# ============================================================

for system, files in SYSTEMS.items():

    print("\n" + "="*60)
    print(system)
    print("="*60)

    # ========================================================
    # RMSD
    # ========================================================

    rmsd = load_rmsd(files["rmsd"])

    if rmsd is not None:

        vals = rmsd["Prot_CA"].values

        eq = int(len(vals) * EQUIL_NS / TOTAL_NS)

        stable = vals[eq:]

        print(
            f"Protein RMSD : "
            f"{vals.mean():.3f} ± {vals.std():.3f}"
        )

        rmsd_rows.append({

            "System": system,

            "Mean_RMSD": round(vals.mean(),3),
            "SD_RMSD": round(vals.std(),3),

            "Min_RMSD": round(vals.min(),3),
            "Max_RMSD": round(vals.max(),3),

            "Stable_Mean": round(stable.mean(),3),
            "Stable_SD": round(stable.std(),3)
        })

        report_lines.append(
            f"{system} Protein RMSD = "
            f"{vals.mean():.3f} ± {vals.std():.3f} Å"
        )

    # ========================================================
    # LIGAND RMSD
    # ========================================================

    lig = load_lig(files["lig"])

    if lig is not None:

        vals = lig["Lig_RMSD"].values

        eq = int(len(vals) * EQUIL_NS / TOTAL_NS)

        stable = vals[eq:]

        print(
            f"Ligand RMSD : "
            f"{vals.mean():.3f} ± {vals.std():.3f}"
        )

        lig_rows.append({

            "System": system,

            "Mean_LigRMSD": round(vals.mean(),3),
            "SD_LigRMSD": round(vals.std(),3),

            "Min_LigRMSD": round(vals.min(),3),
            "Max_LigRMSD": round(vals.max(),3),

            "Stable_Mean": round(stable.mean(),3),
            "Stable_SD": round(stable.std(),3)
        })

        report_lines.append(
            f"{system} Ligand RMSD = "
            f"{vals.mean():.3f} ± {vals.std():.3f} Å"
        )

    # ========================================================
    # HBONDS
    # ========================================================

    hb = load_hbond(files["hb"])

    if hb is not None:

        eq = int(len(hb) * EQUIL_NS / TOTAL_NS)

        stable = hb[eq:]

        print(
            f"H-Bonds : "
            f"{hb.mean():.2f} ± {hb.std():.2f}"
        )

        hb_rows.append({

            "System": system,

            "Mean_HBond": round(hb.mean(),2),
            "SD_HBond": round(hb.std(),2),

            "Max_HBond": int(hb.max()),

            "Stable_Mean": round(stable.mean(),2),
            "Stable_SD": round(stable.std(),2)
        })

        report_lines.append(
            f"{system} H-Bonds = "
            f"{hb.mean():.2f} ± {hb.std():.2f}"
        )

# ============================================================
# SAVE CSV
# ============================================================

pd.DataFrame(rmsd_rows).to_csv(
    f"{OUT_DIR}/rmsd_summary.csv",
    index=False
)

pd.DataFrame(lig_rows).to_csv(
    f"{OUT_DIR}/lig_rmsd_summary.csv",
    index=False
)

pd.DataFrame(hb_rows).to_csv(
    f"{OUT_DIR}/hbond_summary.csv",
    index=False
)

# ============================================================
# SAVE REPORT
# ============================================================

with open(
    f"{OUT_DIR}/dat_report.txt",
    "w"
) as f:

    for line in report_lines:
        f.write(line + "\n")

print("\n")
print("="*60)
print("ALL SUMMARY FILES GENERATED")
print("="*60)