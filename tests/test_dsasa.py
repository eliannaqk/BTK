"""Tests for protein-only delta-SASA."""

from pathlib import Path

from btk_tki_nanobodies.dsasa import compute_delta_sasa, load_protein_chain


ROOT = Path(__file__).resolve().parents[1]


def _fasta_length(path: Path) -> int:
    return len(
        "".join(
            line.strip()
            for line in path.read_text(encoding="utf-8").splitlines()
            if line and not line.startswith(">")
        )
    )


def test_sequence_contracts() -> None:
    assert _fasta_length(ROOT / "data/btk_kinase_domain_8fd9_construct.fasta") == 271
    assert _fasta_length(ROOT / "data/btk_full_length_p35991.fasta") == 659


def test_structure_chain_contracts() -> None:
    holo = load_protein_chain(ROOT / "data/8fd9_btk_acalabrutinib_holo.cif", "A")
    full_length = load_protein_chain(ROOT / "data/full_length_btk_apo_af3.cif", "A")
    assert len(set(holo.res_id.tolist())) == 271
    assert len(set(full_length.res_id.tolist())) == 659


def test_crystal_pair_low_resolution_dsasa() -> None:
    rows, summary = compute_delta_sasa(
        ROOT / "data/8fd9_btk_acalabrutinib_holo.cif",
        ROOT / "data/1k2p_btk_apo.cif",
        holo_chain="A",
        apo_chain="A",
        point_number=20,
    )
    assert len(rows) >= 250
    assert summary["non_protein_atoms_included"] is False
    assert summary["identity_mismatch_count"] >= 1
    assert summary["positive_delta_ge_10_holo_sasa_ge_20_count"] >= 1
