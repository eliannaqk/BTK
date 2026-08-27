"""Ligand-aware BTK VHH design without modifying the shared ESMFold2 tutorial.

The shared tutorial handles model loading, sequence logits, E3-B mathematics,
and SGD. This overlay supplies only the three-component input layout:
BTK protein A, XQQ ligand L, and mutable VHH B. Structural losses receive a
BTK+VHH distogram submatrix, so the unchanged OOB/E3-B functions cannot treat
atom-tokenized ligand entries as target residues.
"""

from __future__ import annotations

import math
import random
import time
from dataclasses import dataclass
from typing import Any

import torch
import torch.nn.functional as F


@dataclass(frozen=True)
class ComponentLayout:
    """Token indices for the fixed BTK, XQQ, and mutable-VHH components."""

    btk_indices: torch.Tensor
    ligand_indices: torch.Tensor
    binder_indices: torch.Tensor

    @property
    def protein_indices(self) -> torch.Tensor:
        return torch.cat((self.btk_indices, self.binder_indices))

    @property
    def btk_length(self) -> int:
        return int(self.btk_indices.numel())

    @property
    def ligand_length(self) -> int:
        return int(self.ligand_indices.numel())

    @property
    def binder_length(self) -> int:
        return int(self.binder_indices.numel())


def build_component_layout(features: dict[str, torch.Tensor]) -> ComponentLayout:
    """Derive and validate the exact A/L/B layout from prepared ESMFold2 input."""

    asym_id = features["asym_id"]
    mol_type = features["mol_type"]
    if asym_id.ndim == 2:
        if not torch.equal(asym_id, asym_id[:1].expand_as(asym_id)):
            raise ValueError("batched component layouts must be identical")
        asym_id = asym_id[0]
    if mol_type.ndim == 2:
        if not torch.equal(mol_type, mol_type[:1].expand_as(mol_type)):
            raise ValueError("batched molecular-type layouts must be identical")
        mol_type = mol_type[0]
    if asym_id.ndim != 1 or mol_type.ndim != 1 or asym_id.numel() != mol_type.numel():
        raise ValueError("prepared asym_id and mol_type must be matching one-dimensional token arrays")

    btk_indices = (asym_id == 0).nonzero(as_tuple=False).flatten()
    ligand_indices = (asym_id == 1).nonzero(as_tuple=False).flatten()
    binder_indices = (asym_id == 2).nonzero(as_tuple=False).flatten()
    if not (btk_indices.numel() and ligand_indices.numel() and binder_indices.numel()):
        raise ValueError("expected non-empty BTK A, XQQ L, and VHH B components")
    if not torch.all(mol_type[btk_indices] == 0):
        raise ValueError("component A must contain protein tokens only")
    if not torch.all(mol_type[ligand_indices] == 3):
        raise ValueError("component L must contain nonpolymer ligand tokens only")
    if not torch.all(mol_type[binder_indices] == 0):
        raise ValueError("component B must contain protein tokens only")
    expected_binder = torch.arange(
        asym_id.numel() - binder_indices.numel(), asym_id.numel(), device=asym_id.device
    )
    if not torch.equal(binder_indices, expected_binder):
        raise ValueError("VHH B must remain a contiguous final token block")
    if int(btk_indices.numel()) != 271 or int(binder_indices.numel()) != 122:
        raise ValueError(
            "BTK campaign contract requires 271 BTK protein tokens and 122 VHH protein tokens"
        )
    return ComponentLayout(
        btk_indices=btk_indices,
        ligand_indices=ligand_indices,
        binder_indices=binder_indices,
    )


def protein_distogram(distogram_logits: torch.Tensor, layout: ComponentLayout) -> torch.Tensor:
    """Return the ordered [BTK protein, VHH] square distogram, excluding XQQ."""

    if distogram_logits.ndim != 4 or distogram_logits.shape[1] != distogram_logits.shape[2]:
        raise ValueError("distogram_logits must have shape [batch, token, token, bins]")
    indices = layout.protein_indices.to(device=distogram_logits.device, dtype=torch.long)
    if int(indices.numel()) != 393:
        raise ValueError("expected a 271 + 122 protein-only distogram")
    return distogram_logits.index_select(1, indices).index_select(2, indices)


def full_soft_residue_types(
    *,
    prepared_res_type: torch.Tensor,
    layout: ComponentLayout,
    design: torch.Tensor,
    num_res_types: int,
) -> torch.Tensor:
    """Build [batch, all_tokens, residue_types] soft input with hard XQQ rows.

    The fixed BTK and ligand rows are exact one-hot prepared identities. The
    VHH protein rows receive the tutorial's padded 20-aa soft design tensor.
    This preserves gradients only through the VHH CDR logits.
    """

    if prepared_res_type.ndim == 1:
        prepared_res_type = prepared_res_type.unsqueeze(0)
    if prepared_res_type.ndim != 2 or design.ndim != 3:
        raise ValueError("prepared_res_type must be [batch, token] and design [batch, VHH, aa]")
    if prepared_res_type.shape[0] not in {1, design.shape[0]}:
        raise ValueError("prepared_res_type batch size does not match design batch size")
    if prepared_res_type.shape[0] == 1 and design.shape[0] > 1:
        prepared_res_type = prepared_res_type.expand(design.shape[0], -1)
    if design.shape[1] != layout.binder_length or design.shape[2] != 20:
        raise ValueError("design must be [batch, 122, 20] for the staged VHH prompt")
    if int(prepared_res_type.max()) >= num_res_types:
        raise ValueError("prepared residue type exceeds soft-input vocabulary")

    hard = F.one_hot(prepared_res_type.long(), num_classes=num_res_types).to(dtype=design.dtype)
    padded_design = F.pad(design, (2, num_res_types - 22), mode="constant", value=0.0)
    binder_indices = layout.binder_indices.to(device=hard.device, dtype=torch.long)
    hard[:, binder_indices, :] = padded_design
    return hard


def _holo_spi(tutorial: Any, target_sequence: str, binder_sequence: str) -> Any:
    """Create the fixed three-component structure-prediction input."""

    from esm.models.esmfold2 import LigandInput, ProteinInput, StructurePredictionInput

    del tutorial
    return StructurePredictionInput(
        sequences=[
            ProteinInput(id="A", sequence=target_sequence, msa=None),
            LigandInput(id="L", ccd=["XQQ"]),
            ProteinInput(id="B", sequence=binder_sequence, msa=None),
        ]
    )


def fold_holo_and_get_distogram(
    *,
    tutorial: Any,
    model: Any,
    target_sequence: str,
    design: torch.Tensor,
    layout_cache: ComponentLayout | None,
    num_loops: int,
    num_sampling_steps: int,
    calculate_confidence: bool,
    seed: int,
) -> tuple[dict[str, Any], ComponentLayout]:
    """Fold BTK+XQQ+VHH with differentiable VHH residues and explicit layout."""

    if design.shape[0] != 1:
        raise ValueError("BTK holo campaign currently supports batch_size=1 only")
    token_lists = torch.argmax(design, dim=-1)
    binder_sequence = "".join(
        tutorial.PROTEIN_3TO1[tutorial.TOKENS[int(token.item()) + 2]]
        for token in token_lists[0]
    )
    spi = _holo_spi(tutorial, target_sequence, binder_sequence)
    features = tutorial.prepare_esmfold2_tensors(spi, seed=seed)
    layout = build_component_layout(features)
    if layout_cache is not None:
        if (layout.btk_length, layout.ligand_length, layout.binder_length) != (
            layout_cache.btk_length,
            layout_cache.ligand_length,
            layout_cache.binder_length,
        ):
            raise RuntimeError("prepared BTK/XQQ/VHH layout changed within a trajectory")
    inputs = {key: value.unsqueeze(0).cuda() for key, value in features.items()}
    device_layout = ComponentLayout(
        btk_indices=layout.btk_indices.cuda(),
        ligand_indices=layout.ligand_indices.cuda(),
        binder_indices=layout.binder_indices.cuda(),
    )
    inputs["res_type_soft"] = full_soft_residue_types(
        prepared_res_type=inputs["res_type"],
        layout=device_layout,
        design=design,
        num_res_types=len(tutorial.TOKENS),
    )
    with tutorial.seed_context(seed):
        output = model(
            **inputs,
            num_diffusion_samples=1,
            num_sampling_steps=num_sampling_steps,
            num_loops=num_loops,
            calculate_confidence=calculate_confidence,
            seed=seed,
        )
    result: dict[str, Any] = {
        "distogram_logits": output["distogram_logits"],
        "protein_distogram_logits": protein_distogram(output["distogram_logits"], device_layout),
        "inputs": inputs,
        "output": output,
        "binder_sequence": binder_sequence,
        "sequence": f"{target_sequence}|XQQ|{binder_sequence}",
    }
    if calculate_confidence:
        result.update({"ptm": output.get("ptm"), "iptm": output.get("iptm"), "plddt": output.get("plddt")})
    return result, device_layout


def _as_float(value: Any) -> float | None:
    if value is None:
        return None
    if isinstance(value, torch.Tensor):
        if value.numel() != 1:
            return None
        return float(value.detach().cpu().item())
    return float(value)


def _gradient_diagnostic(grad: torch.Tensor, gradient_mask: torch.Tensor) -> dict[str, Any]:
    mutable = gradient_mask.bool()
    fixed = ~mutable
    return {
        "all_finite": bool(torch.isfinite(grad).all().item()),
        "mutable_l2": float(torch.linalg.norm(grad[mutable]).detach().cpu().item()),
        "fixed_l2_before_mask": float(torch.linalg.norm(grad[fixed]).detach().cpu().item()),
        "masked_fixed_l2": float(torch.linalg.norm((grad * gradient_mask)[fixed]).detach().cpu().item()),
        "mutable_nonzero": bool(torch.any(torch.abs((grad * gradient_mask)[mutable]) > 0).item()),
    }


def btk_vhh_distogram_iptm_proxy(
    protein_distogram_logits: torch.Tensor,
    btk_length: int,
    binder_sequence: str,
) -> float:
    """Score only the BTK--VHH protein interface, never XQQ or CDR labels.

    The shared tutorial proxy is fixed to 128 bins and optionally imports
    ``abnumber`` for a CDR-only statistic. The deployed critic panel contains
    both 128-bin experimental and 64-bin release models, so this overlay
    evaluates the same conditional-contact entropy construction against bin
    centers reconstructed for the actual final dimension. The contact cutoff
    remains 22 A, and the confidence is normalized by the number of eligible
    contact bins. ``protein_distogram_logits`` is already extracted in
    explicit ``[BTK protein A, VHH protein B]`` order.
    """

    if protein_distogram_logits.ndim == 4:
        if protein_distogram_logits.shape[0] != 1:
            raise ValueError("BTK campaign iPTM proxy currently supports batch size 1")
        protein_distogram_logits = protein_distogram_logits[0]
    expected_length = btk_length + len(binder_sequence)
    if protein_distogram_logits.ndim != 3 or tuple(protein_distogram_logits.shape[:2]) != (
        expected_length,
        expected_length,
    ):
        raise ValueError("BTK--VHH proxy expects [271 + VHH, 271 + VHH, bins] logits")
    bins = protein_distogram_logits.shape[-1]
    if bins < 2:
        raise ValueError("BTK--VHH proxy requires at least two distogram bins")
    # Matches the 2--52 A legacy center convention while adapting the number
    # of intervals to the critic's concrete distogram output width.
    boundaries = torch.linspace(
        2.0,
        52.0,
        bins - 1,
        device=protein_distogram_logits.device,
        dtype=protein_distogram_logits.dtype,
    )
    expanded_boundaries = torch.cat(
        (
            torch.tensor([1.0], device=protein_distogram_logits.device, dtype=protein_distogram_logits.dtype),
            boundaries,
            torch.tensor([57.0], device=protein_distogram_logits.device, dtype=protein_distogram_logits.dtype),
        )
    )
    bin_centers = (expanded_boundaries[:-1] + expanded_boundaries[1:]) / 2
    contact_mask = bin_centers < 22.0
    contact_bin_count = int(contact_mask.sum().item())
    if contact_bin_count < 2:
        raise RuntimeError("BTK--VHH proxy has too few 22 A contact bins")
    with torch.no_grad():
        binder_to_btk = protein_distogram_logits[btk_length:, :btk_length, :]
        probabilities = torch.softmax(binder_to_btk.float(), dim=-1)
        contact_probabilities = probabilities[..., contact_mask]
        contact_probabilities = contact_probabilities / (contact_probabilities.sum(dim=-1, keepdim=True) + 1e-8)
        entropies = -(contact_probabilities * torch.log(contact_probabilities + 1e-10)).sum(dim=-1)
        k = min(len(binder_sequence), int(entropies.numel()))
        mean_entropy = torch.sort(entropies.reshape(-1)).values[:k].mean()
        value = 1.0 - float(mean_entropy.detach().cpu().item()) / math.log(contact_bin_count)
    if not math.isfinite(value):
        raise RuntimeError("BTK--VHH distogram iPTM proxy is not finite")
    return float(max(0.0, min(1.0, value)))


def design_btk_holo_vhh(
    *,
    tutorial: Any,
    designer: Any,
    target_sequence: str,
    binder_prompt: str,
    hotspot_positions: tuple[int, ...],
    e3b_weight: float,
    seed: int,
) -> dict[str, Any]:
    """Run one deterministic BTK holo arm using unchanged SGD and E3-B math."""

    if binder_prompt.count("#") != 36:
        raise ValueError("BTK VHH prompt must retain exactly 36 mutable CDR positions")
    if any(position < 1 or position > len(target_sequence) for position in hotspot_positions):
        raise ValueError("C-lobe hotspot lies outside the BTK target sequence")
    device = "cuda"
    with tutorial.seed_context(seed), torch.device(device):
        logits = tutorial.build_initial_soft_sequence_logits(binder_prompt, batch_size=1)
        gradient_mask = tutorial.build_gradient_mask(binder_prompt, batch_size=1).to(device)
    config = tutorial.EpitopeLossConfig(
        hotspot_target_positions_1based=hotspot_positions,
        e3b_weight=e3b_weight,
        e3b_num_contacts=2,
        e3b_contact_cutoff=15.0,
    )
    config.validate(target_length=len(target_sequence))
    optimizer_config = tutorial.OptimizerConfig(name="sgd")
    if not optimizer_config.is_legacy_sgd():
        raise RuntimeError("BTK overlay requires the untouched legacy SGD path")
    optimizer = torch.optim.SGD([logits], lr=tutorial.LEARNING_RATE)
    trajectory: dict[int, dict[str, Any]] = {}
    best_btk_vhh_proxy = -1.0
    selected_sequence = ""
    selected_step: int | None = None
    layout_cache: ComponentLayout | None = None
    diagnostic: dict[str, Any] | None = None
    started = time.monotonic()

    for step in range(tutorial.STEPS):
        torch.cuda.reset_peak_memory_stats()
        started_step = time.monotonic()
        optimizer.zero_grad()
        random.seed(seed + step)
        model = list(designer.inversion_models.values())[random.randint(0, len(designer.inversion_models) - 1)]
        t = (step + 1) / tutorial.STEPS
        temperature = tutorial.TEMPERATURE_MIN + (1.0 - tutorial.TEMPERATURE_MIN) * 0.5 * (1.0 + math.cos(math.pi * t))
        design = torch.softmax(logits / temperature, dim=-1)
        if step == 0 and e3b_weight > 0.0:
            # The compiled fold model donates backward buffers, so a retained
            # graph for a second autograd call is invalid. Run the optional
            # E3-B gradient diagnostic on its own identically seeded forward;
            # the actual SGD forward below remains exactly one loss/gradient
            # evaluation per optimization step.
            diagnostic_folded, diagnostic_layout = fold_holo_and_get_distogram(
                tutorial=tutorial,
                model=model,
                target_sequence=target_sequence,
                design=design,
                layout_cache=layout_cache,
                num_loops=1,
                num_sampling_steps=1,
                calculate_confidence=False,
                seed=seed + step,
            )
            diagnostic_losses = tutorial.compute_structure_losses(
                diagnostic_folded["protein_distogram_logits"],
                diagnostic_layout.binder_length,
                epitope_loss_config=config,
            )
            e3_term = diagnostic_losses.get("e3b_hotspot_topk_contact_loss")
            if e3_term is None:
                raise RuntimeError("active E3-B arm did not return an E3-B loss")
            e3_grad = torch.autograd.grad(e3_term.mean(), logits)[0]
            diagnostic = {"e3b": _gradient_diagnostic(e3_grad, gradient_mask)}
            # ``e3_grad`` frees the softmax graph used by the diagnostic
            # forward. Recreate the unchanged design distribution for the
            # actual E3-B SGD forward below.
            design = torch.softmax(logits / temperature, dim=-1)
        folded, layout_cache = fold_holo_and_get_distogram(
            tutorial=tutorial,
            model=model,
            target_sequence=target_sequence,
            design=design,
            layout_cache=layout_cache,
            num_loops=1,
            num_sampling_steps=50 if temperature < 0.05 else 1,
            calculate_confidence=temperature < 0.05,
            seed=seed + step,
        )
        losses = tutorial.compute_structure_losses(
            folded["protein_distogram_logits"],
            layout_cache.binder_length,
            epitope_loss_config=config,
        )
        structure_loss = losses["total_loss"]
        structure_grad = torch.autograd.grad(structure_loss.mean(), logits)[0]
        design_for_plm = torch.softmax(logits / temperature, dim=-1)
        score_mask = gradient_mask.sum(dim=-1) > 0
        with tutorial.seed_context(seed + step):
            plm_loss = tutorial.compute_esmc_pseudoperplexity_nll(
                esmc_model=designer.esmc_model,
                binder_design=design_for_plm,
                score_mask=score_mask,
                batch_size=tutorial.LM_LOSS_BATCH_SIZE,
                n_passes=tutorial.LM_MASK_PASSES,
            )
        plm_grad = torch.autograd.grad(plm_loss.mean(), logits)[0]
        if step == 0:
            diagnostic = diagnostic or {}
            diagnostic["structure"] = _gradient_diagnostic(structure_grad, gradient_mask)
            diagnostic["plm"] = _gradient_diagnostic(plm_grad, gradient_mask)
            diagnostic["layout"] = {
                "btk_tokens": layout_cache.btk_length,
                "xqq_tokens": layout_cache.ligand_length,
                "vhh_tokens": layout_cache.binder_length,
                "ligand_excluded_from_loss_submatrix": True,
            }
        logits.grad = tutorial.normalized_gradient_tensor(structure_grad, gradient_mask) + 0.05 * tutorial.normalized_gradient_tensor(plm_grad, gradient_mask)
        for group in optimizer.param_groups:
            group["lr"] = tutorial.LEARNING_RATE * temperature
        optimizer.step()

        step_record = {
            key: float(value.detach().cpu().mean().item()) if isinstance(value, torch.Tensor) else float(value)
            for key, value in losses.items()
        }
        step_record["plm_loss"] = float(plm_loss.detach().cpu().mean().item())
        step_record["total_loss_with_plm"] = float((structure_loss + plm_loss).detach().cpu().mean().item())
        step_record["time"] = time.monotonic() - started_step
        step_record["peak_allocated_gib"] = torch.cuda.max_memory_allocated() / (1024**3)
        trajectory[step] = step_record
        if temperature < 0.05:
            btk_vhh_proxy = btk_vhh_distogram_iptm_proxy(
                folded["protein_distogram_logits"],
                layout_cache.btk_length,
                folded["binder_sequence"],
            )
        else:
            btk_vhh_proxy = None
        if btk_vhh_proxy is not None and btk_vhh_proxy > best_btk_vhh_proxy:
            best_btk_vhh_proxy = btk_vhh_proxy
            selected_sequence = folded["binder_sequence"]
            selected_step = step

    if not selected_sequence or selected_step is None:
        raise RuntimeError("holo inversion did not emit a late-step iPTM selection")
    selected_design = tutorial.sequence_to_one_hot(selected_sequence, device=device)[..., 2:22]
    critic_rows: list[dict[str, Any]] = []
    for critic_name, critic in designer.hf_critic_models.items():
        is_scaling = "ESMFold2-Experimental-Fast-base" in critic_name
        if is_scaling:
            critic.cuda()
        final_fold, final_layout = fold_holo_and_get_distogram(
            tutorial=tutorial,
            model=critic,
            target_sequence=target_sequence,
            design=selected_design,
            layout_cache=layout_cache,
            num_loops=3,
            num_sampling_steps=200,
            calculate_confidence=True,
            seed=seed,
        )
        if is_scaling:
            critic.cpu()
        btk_vhh_proxy = btk_vhh_distogram_iptm_proxy(
            final_fold["protein_distogram_logits"],
            final_layout.btk_length,
            selected_sequence,
        )
        critic_rows.append(
            {
                "critic_name": critic_name,
                "holo_complex_iptm": _as_float(final_fold.get("iptm")),
                "ptm": _as_float(final_fold.get("ptm")),
                "btk_vhh_distogram_iptm_proxy": btk_vhh_proxy,
            }
        )
    heldout = [
        float(row["btk_vhh_distogram_iptm_proxy"])
        for row in critic_rows
        if row["critic_name"] in {"ESMFold2-Experimental", "ESMFold2-Experimental-Cutoff2025"}
    ]
    if len(heldout) != 2:
        raise RuntimeError("both held-out hero critics must return a BTK--VHH proxy")
    return {
        "seed": seed,
        "selected_binder_sequence": selected_sequence,
        "selected_btk_vhh_inversion_distogram_iptm_proxy": best_btk_vhh_proxy,
        "selected_optimization_step": selected_step,
        "primary_heldout_btk_vhh_mean_distogram_iptm_proxy": sum(heldout) / len(heldout),
        "critics": critic_rows,
        "trajectory": trajectory,
        "gradient_diagnostic": diagnostic,
        "wall_seconds": time.monotonic() - started,
        "peak_allocated_gib_after_run": torch.cuda.max_memory_allocated() / (1024**3),
    }
