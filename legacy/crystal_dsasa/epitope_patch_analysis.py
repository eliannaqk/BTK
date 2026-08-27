"""
Epitope Patch Clustering for Conformation-Specific Antibody Design
====================================================================
Groups dSASA-increased residues into spatial clusters (patches) on the
BTK bound structure surface. Identifies the best contiguous epitope
patches for mber antibody design targeting.
"""

import numpy as np
import pandas as pd
from pathlib import Path
from scipy.spatial.distance import pdist, squareform
from scipy.cluster.hierarchy import fcluster, linkage

import biotite.structure as struc
import biotite.structure.io.pdbx as pdbx

BASE = Path(__file__).resolve().parent
BOUND_CIF = BASE / "structures" / "8fd9_btk_acalabrutinib.cif"
CSV = BASE / "dsasa_analysis_results.csv"


def load_bound_ca():
    """Load bound structure CA atoms."""
    cif = pdbx.CIFFile.read(str(BOUND_CIF))
    block = list(cif.values())[0]
    atoms = pdbx.get_structure(block, model=1)
    protein = atoms[struc.filter_amino_acids(atoms)]
    chain_a = protein[protein.chain_id == "A"]
    ca = chain_a[chain_a.atom_name == "CA"]
    return ca


def main():
    df = pd.read_csv(CSV)
    ca = load_bound_ca()

    # Get residues with increased exposure
    increased = df[(df["dsasa"] > 10.0) & (df["sasa_bound"] > 20.0)].copy()
    increased = increased.sort_values("dsasa", ascending=False)

    print(f"Residues with dSASA > 10 Å²: {len(increased)}")

    # Get CA coordinates for these residues
    res_ids = increased["res_id"].astype(int).values
    coords = []
    valid_res = []
    for rid in res_ids:
        mask = ca.res_id == rid
        if mask.any():
            coords.append(ca.coord[mask][0])
            valid_res.append(rid)

    coords = np.array(coords)
    valid_res = np.array(valid_res)

    # Hierarchical clustering with 15Å distance cutoff (typical antibody paratope span)
    dist_matrix = pdist(coords)
    Z = linkage(dist_matrix, method="average")
    clusters = fcluster(Z, t=15.0, criterion="distance")

    print(f"\nSpatial clusters (15Å cutoff):")
    print("=" * 70)

    cluster_info = []
    for cid in np.unique(clusters):
        mask = clusters == cid
        c_res = valid_res[mask]
        c_dsasa = []
        for r in c_res:
            row = increased[increased["res_id"] == r].iloc[0]
            c_dsasa.append(row["dsasa"])

        total_dsasa = sum(c_dsasa)
        cluster_info.append({
            "cluster": cid,
            "residues": c_res,
            "n_residues": len(c_res),
            "total_dsasa": total_dsasa,
            "mean_dsasa": np.mean(c_dsasa),
            "res_range": f"{c_res.min()}-{c_res.max()}",
        })

    # Sort by total dSASA (best patches first)
    cluster_info.sort(key=lambda x: -x["total_dsasa"])

    for i, ci in enumerate(cluster_info):
        if ci["n_residues"] < 2:
            continue
        res_details = []
        for r in sorted(ci["residues"]):
            row = increased[increased["res_id"] == r].iloc[0]
            res_details.append(f"  {row['res_name']}{int(r)} (dSASA={row['dsasa']:+.1f})")

        print(f"\n── Patch {i+1}: {ci['n_residues']} residues, total dSASA = {ci['total_dsasa']:.1f} Å² ──")
        print(f"   Range: {ci['res_range']}")
        for d in res_details:
            print(d)

        # mber region for this patch
        pad = 5
        rmin = int(ci["residues"].min()) - pad
        rmax = int(ci["residues"].max()) + pad
        hotspots = ",".join([f"A{int(r)}" for r in sorted(ci["residues"])[:5]])
        print(f"   mber region: \"A:{rmin}-{rmax}\"")
        print(f"   mber hotspots (top 5): \"{hotspots}\"")

    # ── Best overall recommendation ──
    best = cluster_info[0]
    print("\n" + "=" * 70)
    print("RECOMMENDED MBER CONFIGURATION")
    print("=" * 70)

    # Combine top 2-3 patches
    top_patches = [c for c in cluster_info if c["n_residues"] >= 3][:3]
    all_top_res = []
    regions = []
    for p in top_patches:
        rmin = int(p["residues"].min()) - 5
        rmax = int(p["residues"].max()) + 5
        regions.append(f"A:{rmin}-{rmax}")
        for r in sorted(p["residues"])[:3]:
            all_top_res.append(f"A{int(r)}")

    region_str = ",".join(regions)
    hotspot_str = ",".join(all_top_res[:10])

    print(f"""
# Target the BOUND conformation of BTK (8FD9 with acalabrutinib)
# These regions show maximal surface exposure CHANGE vs apo state

target_id = "8FD9"                    # BTK + acalabrutinib
region = "{region_str}"
target_hotspot_residues = "{hotspot_str}"

# find_hotspots call:
from mber.core.sasa import find_hotspots, HotspotSelectionStrategy

hotspots = find_hotspots(
    pdb_content=pdb_string,           # 8FD9 PDB content
    region_str="{region_str}",
    sasa_threshold=40.0,              # Lower threshold to capture dSASA residues
    hotspot_strategy=HotspotSelectionStrategy.top_k
)

# Or specify hotspots directly (pre-computed from dSASA analysis):
target_hotspot_residues = "{hotspot_str}"
""")

    # Distance from acalabrutinib binding site
    print("── Distance from acalabrutinib (residue XQQ) ──")
    cif = pdbx.CIFFile.read(str(BOUND_CIF))
    block = list(cif.values())[0]
    atoms = pdbx.get_structure(block, model=1)
    chain_a = atoms[atoms.chain_id == "A"]

    # Find ligand center of mass (non-protein, non-water)
    lig_mask = ~struc.filter_amino_acids(chain_a) & (chain_a.element != "O")  # rough ligand
    if lig_mask.any():
        lig_com = chain_a.coord[lig_mask].mean(axis=0)
        print(f"  Ligand center of mass: {lig_com}")

        for r in sorted(all_top_res[:10]):
            rid = int(r[1:])
            ca_mask = (ca.res_id == rid)
            if ca_mask.any():
                dist = np.linalg.norm(ca.coord[ca_mask][0] - lig_com)
                row = increased[increased["res_id"] == rid].iloc[0]
                print(f"  {row['res_name']}{rid}: {dist:.1f} Å from ligand (dSASA={row['dsasa']:+.1f})")


if __name__ == "__main__":
    main()
