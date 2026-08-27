"""
BTK Conformation-Specific Epitope Analysis
============================================
Compare BTK kinase domain in apo (1K2P) vs acalabrutinib-bound (8FD9) states.
Align structures, compute per-residue SASA, identify residues with increased
solvent exposure upon drug binding — candidate epitopes for conformation-specific
antibodies that only bind the drug-bound form.

Output: ranked residues by dSASA, mber-compatible region/hotspot strings.
"""

import os
import sys
import warnings
import numpy as np
import pandas as pd
from pathlib import Path

import biotite.structure as struc
import biotite.structure.io.pdbx as pdbx
from biotite.structure import sasa, superimpose, filter_amino_acids

warnings.filterwarnings("ignore")

# ── Paths ──────────────────────────────────────────────────────────────────────
BASE = Path(__file__).resolve().parent
BOUND_CIF = BASE / "structures" / "8fd9_btk_acalabrutinib.cif"
APO_CIF   = BASE / "extra_structures" / "1k2p_btk_apo.cif"

# ── Load structures ────────────────────────────────────────────────────────────

def load_cif_protein(path: Path) -> struc.AtomArray:
    """Load mmCIF, keep first model, protein atoms only."""
    cif = pdbx.CIFFile.read(str(path))
    block = list(cif.values())[0]  # first data block
    atoms = pdbx.get_structure(block, model=1)
    # Keep only amino acid atoms (no water, ligand, etc.)
    protein_mask = filter_amino_acids(atoms)
    return atoms[protein_mask]


def get_chain(atoms: struc.AtomArray, chain_id: str) -> struc.AtomArray:
    """Extract a single chain."""
    return atoms[atoms.chain_id == chain_id]


# ── Per-residue SASA ──────────────────────────────────────────────────────────

def residue_sasa(atoms: struc.AtomArray) -> dict:
    """Compute per-residue SASA (Å²). Returns {res_id: sasa_value}."""
    atom_sasa = sasa(atoms, probe_radius=1.4, point_number=100)
    res_ids = struc.get_residues(atoms)[0]
    result = {}
    for rid in res_ids:
        mask = atoms.res_id == rid
        val = np.nansum(atom_sasa[mask])
        # Get residue name
        res_name = atoms.res_name[mask][0]
        result[rid] = {"sasa": val, "res_name": res_name}
    return result


# ── Alignment ─────────────────────────────────────────────────────────────────

def align_by_ca(mobile: struc.AtomArray, target: struc.AtomArray):
    """Superimpose mobile onto target using shared CA atoms by residue number."""
    mob_ca = mobile[(mobile.atom_name == "CA")]
    tgt_ca = target[(target.atom_name == "CA")]

    # Find common residue IDs
    mob_rids = set(mob_ca.res_id)
    tgt_rids = set(tgt_ca.res_id)
    common = sorted(mob_rids & tgt_rids)
    print(f"  Common CA atoms for alignment: {len(common)} residues")
    print(f"  Residue range overlap: {min(common)}-{max(common)}")

    # Build matched atom arrays
    mob_matched = mob_ca[np.isin(mob_ca.res_id, common)]
    tgt_matched = tgt_ca[np.isin(tgt_ca.res_id, common)]

    # Sort by res_id to ensure correspondence
    mob_order = np.argsort(mob_matched.res_id)
    tgt_order = np.argsort(tgt_matched.res_id)
    mob_matched = mob_matched[mob_order]
    tgt_matched = tgt_matched[tgt_order]

    # Superimpose
    fitted, transform = superimpose(tgt_matched, mob_matched)
    rmsd = struc.rmsd(tgt_matched, fitted)
    print(f"  Alignment RMSD: {rmsd:.2f} Å")

    # Apply transform to full mobile structure
    mobile_aligned = transform.apply(mobile)
    return mobile_aligned, rmsd


# ── Main analysis ─────────────────────────────────────────────────────────────

def main():
    print("=" * 70)
    print("BTK Conformation-Specific Epitope Analysis")
    print("  Apo:   1K2P (unbound BTK kinase)")
    print("  Bound: 8FD9 (BTK kinase + acalabrutinib)")
    print("=" * 70)

    # Load structures
    print("\n[1] Loading structures...")
    bound_all = load_cif_protein(BOUND_CIF)
    apo_all = load_cif_protein(APO_CIF)

    # Inspect chains
    print(f"  8FD9 chains: {np.unique(bound_all.chain_id)}")
    print(f"  1K2P chains: {np.unique(apo_all.chain_id)}")

    # Extract kinase chain (chain A for both)
    bound_chains = np.unique(bound_all.chain_id)
    apo_chains = np.unique(apo_all.chain_id)

    # Use first protein chain from each
    bound = get_chain(bound_all, bound_chains[0])
    apo = get_chain(apo_all, apo_chains[0])

    print(f"  8FD9 chain {bound_chains[0]}: residues {bound.res_id.min()}-{bound.res_id.max()} ({len(np.unique(bound.res_id))} residues)")
    print(f"  1K2P chain {apo_chains[0]}: residues {apo.res_id.min()}-{apo.res_id.max()} ({len(np.unique(apo.res_id))} residues)")

    # Align apo onto bound
    print("\n[2] Aligning apo (1K2P) onto bound (8FD9)...")
    apo_aligned, rmsd = align_by_ca(apo, bound)

    # Compute SASA for both
    print("\n[3] Computing per-residue SASA...")
    sasa_bound = residue_sasa(bound)
    sasa_apo = residue_sasa(apo_aligned)

    # Compute dSASA for common residues
    common_res = sorted(set(sasa_bound.keys()) & set(sasa_apo.keys()))
    print(f"  Common residues for dSASA: {len(common_res)}")

    rows = []
    for rid in common_res:
        s_bound = sasa_bound[rid]["sasa"]
        s_apo = sasa_apo[rid]["sasa"]
        dsasa = s_bound - s_apo  # positive = MORE exposed when bound
        pct_change = (dsasa / s_apo * 100) if s_apo > 1.0 else 0.0
        rows.append({
            "res_id": rid,
            "res_name": sasa_bound[rid]["res_name"],
            "sasa_bound": round(s_bound, 2),
            "sasa_apo": round(s_apo, 2),
            "dsasa": round(dsasa, 2),
            "pct_change": round(pct_change, 1),
        })

    df = pd.DataFrame(rows)

    # ── Results ────────────────────────────────────────────────────────────
    print("\n" + "=" * 70)
    print("RESULTS: Residues MORE EXPOSED upon acalabrutinib binding (dSASA > 0)")
    print("  (candidates for conformation-specific antibody targeting)")
    print("=" * 70)

    # Filter: residues that become more exposed AND have meaningful surface area
    more_exposed = df[(df["dsasa"] > 5.0) & (df["sasa_bound"] > 20.0)].sort_values("dsasa", ascending=False)

    print(f"\n{'Res':>6} {'Name':>4} {'SASA_bound':>11} {'SASA_apo':>9} {'dSASA':>8} {'%Change':>8}")
    print("-" * 55)
    for _, r in more_exposed.head(30).iterrows():
        print(f"  {int(r['res_id']):>4} {r['res_name']:>4} {r['sasa_bound']:>11.1f} {r['sasa_apo']:>9.1f} {r['dsasa']:>8.1f} {r['pct_change']:>7.1f}%")

    # ── Also show residues that become LESS exposed (for completeness)
    print(f"\n{'─' * 70}")
    print("RESIDUES LESS EXPOSED upon binding (dSASA < -5, buried by drug):")
    print(f"{'─' * 70}")
    less_exposed = df[(df["dsasa"] < -5.0)].sort_values("dsasa")
    for _, r in less_exposed.head(15).iterrows():
        print(f"  {int(r['res_id']):>4} {r['res_name']:>4} {r['sasa_bound']:>11.1f} {r['sasa_apo']:>9.1f} {r['dsasa']:>8.1f} {r['pct_change']:>7.1f}%")

    # ── Top dSASA hotspots for mber ───────────────────────────────────────
    print("\n" + "=" * 70)
    print("MBER TARGETING RECOMMENDATIONS")
    print("=" * 70)

    # Top residues that are exposed ONLY in bound state
    top_hotspots = more_exposed.head(10)
    chain_id = bound_chains[0]

    # Build region string: contiguous ranges from top hits
    top_res_ids = sorted(top_hotspots["res_id"].astype(int).tolist())

    # Also find clusters of increased exposure
    all_increased = more_exposed["res_id"].astype(int).tolist()

    # Find contiguous segments
    def find_segments(residues, gap_tolerance=5):
        """Group residues into segments allowing small gaps."""
        if not residues:
            return []
        residues = sorted(residues)
        segments = []
        start = residues[0]
        end = residues[0]
        for r in residues[1:]:
            if r - end <= gap_tolerance:
                end = r
            else:
                segments.append((start, end))
                start = r
                end = r
        segments.append((start, end))
        return segments

    segments = find_segments(all_increased, gap_tolerance=5)

    print(f"\nTop 10 residues with INCREASED exposure (bound vs apo):")
    hotspot_strs = []
    for _, r in top_hotspots.iterrows():
        rid = int(r["res_id"])
        hotspot_strs.append(f"{chain_id}{rid}")
        print(f"  {r['res_name']}{rid}: dSASA = +{r['dsasa']:.1f} Å² ({r['pct_change']:.0f}% increase)")

    print(f"\n── mber hotspot string ──")
    hotspot_str = ",".join(hotspot_strs)
    print(f"  target_hotspot_residues = \"{hotspot_str}\"")

    print(f"\n── mber region string (exposure-enriched segments) ──")
    region_parts = []
    for start, end in segments:
        if end - start >= 3:  # Only meaningful segments
            # Add 5-residue padding
            region_parts.append(f"{chain_id}:{max(1, start-5)}-{end+5}")
    region_str = ",".join(region_parts) if region_parts else f"{chain_id}:{min(all_increased)}-{max(all_increased)}"
    print(f"  region = \"{region_str}\"")

    print(f"\n── mber find_hotspots() call ──")
    print(f"""
from mber.core.sasa import find_hotspots, HotspotSelectionStrategy

hotspots = find_hotspots(
    pdb_content=open("{BOUND_CIF}").read(),  # Use BOUND structure
    region_str="{region_str}",
    sasa_threshold=50.0,
    hotspot_strategy=HotspotSelectionStrategy.top_k
)
""")

    # Save full results
    out_csv = BASE / "dsasa_analysis_results.csv"
    df.sort_values("dsasa", ascending=False).to_csv(out_csv, index=False)
    print(f"Full results saved to: {out_csv}")

    # ── Summary statistics ────────────────────────────────────────────────
    print(f"\n{'=' * 70}")
    print("SUMMARY STATISTICS")
    print(f"{'=' * 70}")
    print(f"  Total common residues analyzed: {len(common_res)}")
    print(f"  Residues MORE exposed (dSASA > 5Å²): {len(more_exposed)}")
    print(f"  Residues LESS exposed (dSASA < -5Å²): {len(less_exposed)}")
    print(f"  Mean dSASA: {df['dsasa'].mean():.2f} Å²")
    print(f"  Max dSASA (most exposed in bound): {df['dsasa'].max():.2f} Å² (res {int(df.loc[df['dsasa'].idxmax(), 'res_id'])})")
    print(f"  Min dSASA (most buried in bound):  {df['dsasa'].min():.2f} Å² (res {int(df.loc[df['dsasa'].idxmin(), 'res_id'])})")
    print(f"  Alignment RMSD: {rmsd:.2f} Å")

    return df, more_exposed, hotspot_str, region_str


if __name__ == "__main__":
    df, more_exposed, hotspot_str, region_str = main()
