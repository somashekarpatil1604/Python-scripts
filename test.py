import MDAnalysis as mda

u = mda.Universe(
    "vmd_flo6_dp2",
    "vmd_flo6_dp2_dcd",
    topology_format="PDB"
)

print(u)