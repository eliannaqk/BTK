"""CPU-only invariants for the ligand-aware BTK component layout."""

from __future__ import annotations

import unittest

import torch

from btk_holo_design import (
    btk_vhh_distogram_iptm_proxy,
    build_component_layout,
    full_soft_residue_types,
    protein_distogram,
)


class BtkHoloLayoutTest(unittest.TestCase):
    @staticmethod
    def features() -> dict[str, torch.Tensor]:
        # XQQ token count is deliberately non-singleton: the overlay may not
        # encode a fixed ligand length anywhere in its masks or extraction.
        asym = torch.tensor([0] * 271 + [1] * 35 + [2] * 122)
        mol = torch.tensor([0] * 271 + [3] * 35 + [0] * 122)
        res_type = torch.tensor([2] * 271 + [22] * 35 + [2] * 122)
        return {"asym_id": asym, "mol_type": mol, "res_type": res_type}

    def test_masks_and_protein_submatrix_exclude_ligand(self) -> None:
        layout = build_component_layout(self.features())
        self.assertEqual((layout.btk_length, layout.ligand_length, layout.binder_length), (271, 35, 122))
        self.assertFalse(set(layout.btk_indices.tolist()) & set(layout.ligand_indices.tolist()))
        self.assertFalse(set(layout.binder_indices.tolist()) & set(layout.ligand_indices.tolist()))
        distogram = torch.randn(1, 428, 428, 64)
        protein_only = protein_distogram(distogram, layout)
        self.assertEqual(tuple(protein_only.shape), (1, 393, 393, 64))
        self.assertTrue(torch.equal(protein_only[:, :271, :271], distogram[:, :271, :271]))

    def test_only_binder_soft_rows_carry_design_gradient(self) -> None:
        features = self.features()
        layout = build_component_layout(features)
        design = torch.softmax(torch.randn(1, 122, 20), dim=-1).requires_grad_()
        soft = full_soft_residue_types(
            prepared_res_type=features["res_type"], layout=layout, design=design, num_res_types=33
        )
        ligand_rows = soft[:, layout.ligand_indices]
        self.assertTrue(torch.equal(ligand_rows.argmax(dim=-1), torch.full((1, 35), 22)))
        soft[:, layout.binder_indices, :].sum().backward()
        self.assertIsNotNone(design.grad)
        self.assertGreater(float(design.grad.abs().sum()), 0.0)

    def test_rejects_nonfinal_binder_or_wrong_component_type(self) -> None:
        features = self.features()
        features["asym_id"] = torch.tensor([0] * 271 + [2] * 122 + [1] * 35)
        features["mol_type"] = torch.tensor([0] * 271 + [0] * 122 + [3] * 35)
        with self.assertRaisesRegex(ValueError, "contiguous final"):
            build_component_layout(features)

    def test_btk_vhh_proxy_supports_release_and_experimental_bin_counts(self) -> None:
        for bins in (64, 128):
            logits = torch.zeros(1, 393, 393, bins)
            value = btk_vhh_distogram_iptm_proxy(logits, 271, "A" * 122)
            self.assertGreaterEqual(value, 0.0)
            self.assertLessEqual(value, 1.0)

    def test_rebuilt_softmax_graph_supports_post_diagnostic_gradient(self) -> None:
        logits = torch.randn(1, 122, 20, requires_grad=True)
        temperature = 0.7
        diagnostic_design = torch.softmax(logits / temperature, dim=-1)
        torch.autograd.grad(diagnostic_design.square().sum(), logits)
        optimization_design = torch.softmax(logits / temperature, dim=-1)
        gradient = torch.autograd.grad(optimization_design.square().sum(), logits)[0]
        self.assertTrue(torch.isfinite(gradient).all())


if __name__ == "__main__":
    unittest.main()
