#!/usr/bin/env python3
"""CD2-local bindEcraft campaign runner with trajectory overrides and per-binder interface metrics."""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import jax
import jax.numpy as jnp

try:
    import yaml  # type: ignore
except Exception as exc:  # pragma: no cover
    raise RuntimeError("PyYAML is required for this runner") from exc

try:
    import wandb  # type: ignore
except Exception:  # pragma: no cover
    wandb = None

from mber_protocols.stable.VHH_binder_design.config import (  # type: ignore
    EnvironmentConfig,
    EvaluationConfig,
    LossConfig,
    ModelConfig,
    TemplateConfig,
    TrajectoryConfig,
)
from mber_protocols.stable.VHH_binder_design.evaluation import EvaluationModule  # type: ignore
from mber_protocols.stable.VHH_binder_design.state import DesignState, TemplateData  # type: ignore
from mber_protocols.stable.VHH_binder_design.template import TemplateModule  # type: ignore
from mber_protocols.stable.VHH_binder_design.trajectory import TrajectoryModule  # type: ignore
from mber_protocols.stable.VHH_binder_design.lead_optimization import (  # type: ignore
    LeadOptConfig,
    LeadOptRandomizer,
)


DEFAULT_NUM_ACCEPTED = 100
DEFAULT_MAX_TRAJ = 10000
DEFAULT_MIN_IPTM = 0.75
DEFAULT_MIN_PLDDT = 0.70
DEFAULT_MASKED_VHH = (
    "EVQLVESGGGLVQPGGSLRLSCAASG*********WFRQAPGKEREF***********NADSVKGRFTISRDNA"
    "KNTLYLQMNSLRAEDTAVYYC************WGQGTLVTVSS"
)

HBOND_ELEMENTS = {"N", "O", "S"}
HEAVY_EXCLUDE = {"H", "D"}
HBOND_DIST_CUTOFF_A = 3.5
HBOND_ANGLE_CUTOFF_DEG = 95.0
SALT_BRIDGE_DIST_CUTOFF_A = 4.0

POSITIVE_ATOMS = {
    ("ARG", "NE"),
    ("ARG", "NH1"),
    ("ARG", "NH2"),
    ("LYS", "NZ"),
    ("HIS", "ND1"),
    ("HIS", "NE2"),
}
NEGATIVE_ATOMS = {
    ("ASP", "OD1"),
    ("ASP", "OD2"),
    ("GLU", "OE1"),
    ("GLU", "OE2"),
}


@dataclass
class CD2LossConfig(LossConfig):
    """Local extension for knobs not yet exposed by the installed protocol."""

    weights_iptm_energy: float = 0.0
    iptmenergy_lambda: float = 1.0


def _compute_interface_mask(total_len: int, target_len: int) -> jnp.ndarray:
    target_mask = jnp.arange(total_len) < target_len
    binder_mask = jnp.logical_not(target_mask)
    return jnp.logical_or(
        jnp.logical_and(target_mask[:, None], binder_mask[None, :]),
        jnp.logical_and(binder_mask[:, None], target_mask[None, :]),
    )


def add_i_ptm_energy_loss(model: Any, weight: float = 0.0, tm_lambda: float = 1.0) -> None:
    """Approximate BindCraft-style iptmenergy from interface pAE logits."""

    def loss_fn(inputs: Dict[str, Any], outputs: Dict[str, Any]) -> Dict[str, jnp.ndarray]:
        logits = outputs["predicted_aligned_error"]["logits"]
        breaks = outputs["predicted_aligned_error"]["breaks"]
        step = breaks[1] - breaks[0]
        bin_centers = jnp.append(breaks + step / 2.0, breaks[-1] + step / 2.0)

        total_len = model._target_len + model._binder_len
        clipped_num_res = jnp.maximum(jnp.asarray(total_len, dtype=jnp.float32), 19.0)
        d0 = 1.24 * jnp.power(clipped_num_res - 15.0, 1.0 / 3.0) - 1.8
        tm_per_bin = 1.0 / (1.0 + jnp.square(bin_centers) / jnp.square(d0))

        log_probs = jax.nn.log_softmax(logits, axis=-1)
        pair_energy = -jax.nn.logsumexp(log_probs + tm_lambda * tm_per_bin, axis=-1)
        interface_mask = _compute_interface_mask(total_len=total_len, target_len=model._target_len)
        iptm_energy = (pair_energy * interface_mask).sum() / (interface_mask.sum() + 1e-8)
        return {"iptmenergy": iptm_energy}

    model._callbacks["model"]["loss"].append(loss_fn)
    model.opt["weights"]["iptmenergy"] = weight


class CD2TrajectoryModule(TrajectoryModule):
    """Trajectory module with optional iptmenergy support."""

    def _setup_loss(self) -> None:
        super()._setup_loss()
        weight = float(getattr(self.loss_config, "weights_iptm_energy", 0.0))
        if weight > 0.0:
            add_i_ptm_energy_loss(
                self.af_model,
                weight=weight,
                tm_lambda=float(getattr(self.loss_config, "iptmenergy_lambda", 1.0)),
            )


class CD2EvaluationModule(EvaluationModule):
    """Evaluation module with optional iptmenergy support."""

    def _setup_loss(self) -> None:
        super()._setup_loss()
        weight = float(getattr(self.loss_config, "weights_iptm_energy", 0.0))
        if weight > 0.0:
            add_i_ptm_energy_loss(
                self.af_complex_model,
                weight=weight,
                tm_lambda=float(getattr(self.loss_config, "iptmenergy_lambda", 1.0)),
            )


@dataclass(frozen=True)
class Atom:
    serial: int
    name: str
    resname: str
    chain: str
    resseq: int
    icode: str
    x: float
    y: float
    z: float
    element: str

    @property
    def residue_key(self) -> Tuple[str, int, str, str]:
        return (self.chain, self.resseq, self.icode, self.resname)


def _load_settings(path: Path) -> Dict[str, Any]:
    return yaml.safe_load(path.read_text())


def _normalize_hotspots(hotspots: Optional[Any]) -> Optional[str]:
    if hotspots is None:
        return None
    if isinstance(hotspots, str):
        cleaned = [h.strip() for h in hotspots.split(",") if h.strip()]
        return ",".join(cleaned) if cleaned else None
    if isinstance(hotspots, (list, tuple)):
        cleaned = [str(h).strip() for h in hotspots if str(h).strip()]
        return ",".join(cleaned) if cleaned else None
    return None


def _build_state_from_cfg(cfg: Dict[str, Any]) -> Dict[str, Any]:
    out_cfg = cfg["output"]
    out_dir = out_cfg["dir"]
    tgt = cfg["target"]
    binder_cfg = cfg.get("binder") or {}
    stopping = cfg.get("stopping", {})
    filters = cfg.get("filters", {})

    region = str(tgt.get("region", tgt.get("chains", "A")))
    hotspots = _normalize_hotspots(tgt.get("hotspots"))
    target_name = tgt.get("name") or Path(str(tgt["pdb"])).stem
    masked_sequence = binder_cfg.get("masked_sequence") or DEFAULT_MASKED_VHH

    num_accepted = int(stopping.get("num_accepted", DEFAULT_NUM_ACCEPTED))
    max_trajectories = int(stopping.get("max_trajectories", DEFAULT_MAX_TRAJ))
    min_iptm = float(filters.get("min_iptm", DEFAULT_MIN_IPTM))
    min_plddt = float(filters.get("min_plddt", DEFAULT_MIN_PLDDT))

    state = DesignState(
        template_data=TemplateData(
            target_id=str(tgt["pdb"]),
            target_name=target_name,
            masked_binder_seq=masked_sequence,
            region=region,
            target_hotspot_residues=hotspots,
        )
    )

    return {
        "output_dir": out_dir,
        "num_accepted": num_accepted,
        "max_trajectories": max_trajectories,
        "min_iptm": min_iptm,
        "min_plddt": min_plddt,
        "skip_animations": bool(out_cfg.get("skip_animations", False)),
        "skip_pickle": bool(out_cfg.get("skip_pickle", False)),
        "skip_png": bool(out_cfg.get("skip_png", False)),
        "state": state,
        "trajectory_overrides": dict(cfg.get("trajectory", {}) or {}),
        "model_overrides": dict(cfg.get("model", {}) or {}),
        "loss_overrides": dict(cfg.get("loss", {}) or {}),
        "template_overrides": dict(cfg.get("template", {}) or {}),
        "evaluation_overrides": dict(cfg.get("evaluation", {}) or {}),
        "environment_overrides": dict(cfg.get("environment", {}) or {}),
    }


def _apply_overrides(obj: Any, overrides: Dict[str, Any], label: str) -> Any:
    for key, value in overrides.items():
        if not hasattr(obj, key):
            raise ValueError(f"Unknown {label} override: {key}")
        setattr(obj, key, value)
    return obj


def _write_csv_header(csv_path: Path) -> None:
    if csv_path.exists() and csv_path.stat().st_size > 0:
        return
    with csv_path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "trajectory_name",
                "binder_index",
                "binder_seq",
                "i_ptm",
                "plddt",
                "ptm",
                "complex_pdb_path",
                "relaxed_pdb_path",
            ]
        )


def _count_existing_accepted(csv_path: Path) -> int:
    if not csv_path.exists():
        return 0
    with csv_path.open("r", newline="") as handle:
        reader = csv.reader(handle)
        next(reader, None)
        return sum(1 for _ in reader)


def _csv_i_ptm_stats(csv_path: Path) -> Dict[str, Optional[float] | int]:
    if not csv_path.exists():
        return {"sum": 0.0, "count": 0, "best": None}

    total = 0.0
    count = 0
    best = None
    with csv_path.open("r", newline="") as handle:
        for row in csv.DictReader(handle):
            raw_value = row.get("i_ptm")
            if raw_value in {None, ""}:
                continue
            value = float(raw_value)
            total += value
            count += 1
            if best is None or value > best:
                best = value
    return {"sum": total, "count": count, "best": best}


def _save_accepted_pdbs(
    output_dir: Path,
    trajectory_name: str,
    binder_index: int,
    i_ptm: float,
    complex_pdb: Optional[str],
    relaxed_pdb: Optional[str],
) -> Dict[str, Optional[str]]:
    accepted_dir = output_dir / "Accepted"
    accepted_dir.mkdir(parents=True, exist_ok=True)
    saved = {"complex": None, "relaxed": None}

    if complex_pdb:
        complex_name = f"{trajectory_name}_binder-{binder_index}_iptm-{i_ptm:.4f}_complex.pdb"
        complex_path = accepted_dir / complex_name
        complex_path.write_text(complex_pdb)
        saved["complex"] = str(complex_path)

    if relaxed_pdb:
        relaxed_name = f"{trajectory_name}_binder-{binder_index}_iptm-{i_ptm:.4f}_relaxed.pdb"
        relaxed_path = accepted_dir / relaxed_name
        relaxed_path.write_text(relaxed_pdb)
        saved["relaxed"] = str(relaxed_path)

    return saved


def _append_accepted(
    csv_path: Path,
    trajectory_name: str,
    binder_index: int,
    binder_seq: Optional[str],
    i_ptm: Optional[float],
    plddt: Optional[float],
    ptm: Optional[float],
    complex_path: Optional[str],
    relaxed_path: Optional[str],
) -> None:
    with csv_path.open("a", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                trajectory_name,
                binder_index,
                binder_seq or "",
                f"{i_ptm:.4f}" if isinstance(i_ptm, float) else "",
                f"{plddt:.4f}" if isinstance(plddt, float) else "",
                f"{ptm:.4f}" if isinstance(ptm, float) else "",
                complex_path or "",
                relaxed_path or "",
            ]
        )


def _run_one_trajectory(
    state: DesignState,
    *,
    template_overrides: Dict[str, Any],
    model_overrides: Dict[str, Any],
    loss_overrides: Dict[str, Any],
    trajectory_overrides: Dict[str, Any],
    evaluation_overrides: Dict[str, Any],
    environment_overrides: Dict[str, Any],
) -> DesignState:
    template_cfg = _apply_overrides(TemplateConfig(), template_overrides, "template")
    model_cfg = _apply_overrides(ModelConfig(), model_overrides, "model")
    loss_cfg = _apply_overrides(CD2LossConfig(), loss_overrides, "loss")
    traj_cfg = _apply_overrides(TrajectoryConfig(), trajectory_overrides, "trajectory")
    eval_cfg = _apply_overrides(EvaluationConfig(), evaluation_overrides, "evaluation")
    env_cfg = _apply_overrides(EnvironmentConfig(), environment_overrides, "environment")

    tmpl = TemplateModule(template_cfg, env_cfg)
    tmpl.setup(state)
    state = tmpl.run(state)
    tmpl.teardown(state)

    traj = CD2TrajectoryModule(model_cfg, loss_cfg, traj_cfg, env_cfg)
    traj.setup(state)
    state = traj.run(state)
    traj.teardown(state)

    ev = CD2EvaluationModule(model_cfg, loss_cfg, eval_cfg, env_cfg)
    ev.setup(state)
    state = ev.run(state)
    ev.teardown(state)

    return state


def _accept_binders(state: DesignState, min_iptm: float, min_plddt: float) -> Dict[int, Dict[str, Any]]:
    accepted: Dict[int, Dict[str, Any]] = {}
    binders = state.evaluation_data.binders or []
    for idx, binder in enumerate(binders):
        b_i_ptm = getattr(binder, "i_ptm", None)
        b_plddt = getattr(binder, "plddt", None)
        if b_i_ptm is None or b_plddt is None:
            continue
        if float(b_i_ptm) >= min_iptm and float(b_plddt) >= min_plddt:
            accepted[idx] = {
                "seq": getattr(binder, "binder_seq", None),
                "i_ptm": float(b_i_ptm),
                "plddt": float(b_plddt),
                "ptm": getattr(binder, "ptm", None),
                "complex_pdb": getattr(binder, "complex_pdb", None),
                "relaxed_pdb": getattr(binder, "relaxed_pdb", None),
            }
    return accepted


def _save_run_state(
    output_dir: Path,
    state: DesignState,
    *,
    skip_animations: bool,
    skip_pickle: bool,
    skip_png: bool,
) -> Path:
    traj_name = state.trajectory_data.trajectory_name or "trajectory"
    run_dir = output_dir / "runs" / traj_name
    run_dir.mkdir(parents=True, exist_ok=True)
    state.to_dir(
        str(run_dir),
        save_pickle=not skip_pickle,
        save_png=not skip_png,
        save_animations=not skip_animations,
    )
    return run_dir


def _parse_pdb_atoms(pdb_text: str) -> List[Atom]:
    atoms: List[Atom] = []
    for line in pdb_text.splitlines():
        rec = line[0:6].strip()
        if rec in {"ENDMDL", "END"}:
            if rec == "ENDMDL":
                break
            continue
        if rec not in {"ATOM", "HETATM"}:
            continue
        if rec == "HETATM":
            continue
        altloc = line[16].strip()
        if altloc not in {"", "A", "1"}:
            continue

        serial_text = line[6:11].strip()
        resseq_text = line[22:26].strip()
        if not serial_text or not resseq_text:
            continue

        atom_name = line[12:16].strip()
        resname = line[17:20].strip().upper()
        chain = line[21].strip() or "_"
        icode = line[26].strip()
        try:
            serial = int(serial_text)
            resseq = int(resseq_text)
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
        except ValueError:
            continue

        element = line[76:78].strip().upper()
        if not element:
            alpha = "".join(ch for ch in atom_name if ch.isalpha())
            element = alpha[0].upper() if alpha else ""

        atoms.append(
            Atom(
                serial=serial,
                name=atom_name,
                resname=resname,
                chain=chain,
                resseq=resseq,
                icode=icode,
                x=x,
                y=y,
                z=z,
                element=element,
            )
        )
    return atoms


def _is_heavy(atom: Atom) -> bool:
    return atom.element not in HEAVY_EXCLUDE and atom.element != ""


def _distance(a: Atom, b: Atom) -> float:
    dx = a.x - b.x
    dy = a.y - b.y
    dz = a.z - b.z
    return math.sqrt(dx * dx + dy * dy + dz * dz)


def _angle(a: Atom, b: Atom, c: Atom) -> float:
    bax = a.x - b.x
    bay = a.y - b.y
    baz = a.z - b.z
    bcx = c.x - b.x
    bcy = c.y - b.y
    bcz = c.z - b.z
    dot = bax * bcx + bay * bcy + baz * bcz
    mag_ba = math.sqrt(bax * bax + bay * bay + baz * baz)
    mag_bc = math.sqrt(bcx * bcx + bcy * bcy + bcz * bcz)
    if mag_ba == 0.0 or mag_bc == 0.0:
        return 0.0
    cosv = max(-1.0, min(1.0, dot / (mag_ba * mag_bc)))
    return math.degrees(math.acos(cosv))


def _group_residues(atoms: Iterable[Atom], chain_id: str) -> Dict[Tuple[str, int, str, str], List[Atom]]:
    grouped: Dict[Tuple[str, int, str, str], List[Atom]] = defaultdict(list)
    for atom in atoms:
        if atom.chain != chain_id or not _is_heavy(atom):
            continue
        grouped[atom.residue_key].append(atom)
    return dict(grouped)


def _neighbor_index(residues: Dict[Tuple[str, int, str, str], List[Atom]]) -> Dict[int, List[Atom]]:
    idx: Dict[int, List[Atom]] = {}
    for atoms in residues.values():
        for atom in atoms:
            neigh: List[Tuple[float, Atom]] = []
            for other in atoms:
                if atom.serial == other.serial:
                    continue
                d = _distance(atom, other)
                if 1.0 <= d <= 1.95:
                    neigh.append((d, other))
            neigh.sort(key=lambda t: t[0])
            idx[atom.serial] = [a for _, a in neigh[:3]]
    return idx


def _hbond_residue_pairs(
    target_res: Dict[Tuple[str, int, str, str], List[Atom]],
    binder_res: Dict[Tuple[str, int, str, str], List[Atom]],
) -> List[str]:
    neighbors = _neighbor_index(target_res)
    neighbors.update(_neighbor_index(binder_res))
    pairs = set()
    for t_key, t_atoms in target_res.items():
        for b_key, b_atoms in binder_res.items():
            found = False
            for a in t_atoms:
                if a.element not in HBOND_ELEMENTS:
                    continue
                for b in b_atoms:
                    if b.element not in HBOND_ELEMENTS:
                        continue
                    if _distance(a, b) > HBOND_DIST_CUTOFF_A:
                        continue
                    ok_a = True
                    ok_b = True
                    n_a = neighbors.get(a.serial, [])
                    n_b = neighbors.get(b.serial, [])
                    if n_a:
                        ok_a = max(_angle(n, a, b) for n in n_a) >= HBOND_ANGLE_CUTOFF_DEG
                    if n_b:
                        ok_b = max(_angle(a, b, n) for n in n_b) >= HBOND_ANGLE_CUTOFF_DEG
                    if ok_a and ok_b:
                        found = True
                        break
                if found:
                    break
            if found:
                t_lbl = f"{t_key[3]}{t_key[1]}{t_key[2]}".strip()
                b_lbl = f"{b_key[3]}{b_key[1]}{b_key[2]}".strip()
                pairs.add((t_key[1], b_key[1], f"{t_lbl}-{b_lbl}"))
    return [p[2] for p in sorted(pairs)]


def _salt_bridge_residue_pairs(
    target_res: Dict[Tuple[str, int, str, str], List[Atom]],
    binder_res: Dict[Tuple[str, int, str, str], List[Atom]],
) -> List[str]:
    pairs = set()
    for t_key, t_atoms in target_res.items():
        for b_key, b_atoms in binder_res.items():
            found = False
            for a in t_atoms:
                a_pos = (a.resname, a.name) in POSITIVE_ATOMS
                a_neg = (a.resname, a.name) in NEGATIVE_ATOMS
                if not (a_pos or a_neg):
                    continue
                for b in b_atoms:
                    b_pos = (b.resname, b.name) in POSITIVE_ATOMS
                    b_neg = (b.resname, b.name) in NEGATIVE_ATOMS
                    if not ((a_pos and b_neg) or (a_neg and b_pos)):
                        continue
                    if _distance(a, b) <= SALT_BRIDGE_DIST_CUTOFF_A:
                        found = True
                        break
                if found:
                    break
            if found:
                t_lbl = f"{t_key[3]}{t_key[1]}{t_key[2]}".strip()
                b_lbl = f"{b_key[3]}{b_key[1]}{b_key[2]}".strip()
                pairs.add((t_key[1], b_key[1], f"{t_lbl}-{b_lbl}"))
    return [p[2] for p in sorted(pairs)]


def _choose_binder_chain(atoms: Sequence[Atom], target_chain: str, hinted_chain: Optional[str]) -> str:
    chain_residues: Dict[str, set] = defaultdict(set)
    for atom in atoms:
        chain_residues[atom.chain].add((atom.resseq, atom.icode, atom.resname))

    if hinted_chain and hinted_chain in chain_residues:
        return hinted_chain

    candidates = [(ch, len(res)) for ch, res in chain_residues.items() if ch != target_chain]
    if not candidates:
        raise ValueError("No binder chain candidate found")
    candidates.sort(key=lambda x: x[1], reverse=True)
    return candidates[0][0]


def _compute_interface_metrics(
    complex_pdb: Optional[str],
    target_chain: str,
    binder_chain_hint: Optional[str],
) -> Dict[str, Any]:
    if not complex_pdb:
        return {
            "target_chain": target_chain,
            "binder_chain": binder_chain_hint or "",
            "hbond_pairs": [],
            "salt_bridge_pairs": [],
        }

    atoms = _parse_pdb_atoms(complex_pdb)
    binder_chain = _choose_binder_chain(atoms, target_chain, binder_chain_hint)
    target_res = _group_residues(atoms, target_chain)
    binder_res = _group_residues(atoms, binder_chain)

    hbond_pairs = _hbond_residue_pairs(target_res, binder_res)
    salt_pairs = _salt_bridge_residue_pairs(target_res, binder_res)

    return {
        "target_chain": target_chain,
        "binder_chain": binder_chain,
        "hbond_pairs": hbond_pairs,
        "salt_bridge_pairs": salt_pairs,
    }


def _init_metrics_csv(path: Path) -> None:
    if path.exists() and path.stat().st_size > 0:
        return
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "trajectory_name",
                "binder_index",
                "binder_seq",
                "i_ptm",
                "plddt",
                "ptm",
                "target_chain",
                "binder_chain",
                "hbond_residue_pair_count",
                "salt_bridge_residue_pair_count",
                "hbond_residue_pairs",
                "salt_bridge_residue_pairs",
                "run_dir",
            ]
        )


def _write_settings_snapshot(output_dir: Path, cfg: Dict[str, Any]) -> Path:
    snapshot_text = yaml.safe_dump(cfg, sort_keys=False)
    snapshot_path = output_dir / "run_settings_snapshot.yaml"
    legacy_path = output_dir / "settings_used.yml"
    snapshot_path.write_text(snapshot_text)
    legacy_path.write_text(snapshot_text)
    return snapshot_path


def _maybe_init_wandb(cfg: Dict[str, Any], output_dir: Path) -> Any:
    wandb_cfg = dict(cfg.get("wandb") or {})
    if not wandb_cfg or wandb is None:
        return None
    if str(wandb_cfg.get("mode", "")).lower() in {"disabled", "offline-disabled"}:
        return None

    try:
        return wandb.init(
            project=wandb_cfg.get("project"),
            entity=wandb_cfg.get("entity"),
            group=wandb_cfg.get("group"),
            name=wandb_cfg.get("name"),
            job_type=wandb_cfg.get("job_type"),
            tags=list(wandb_cfg.get("tags") or []),
            dir=str(output_dir),
            config=cfg,
        )
    except Exception as exc:  # pragma: no cover
        print(f"W&B init failed: {exc}")
        return None


def _best_binder_metrics(run_state: DesignState) -> Dict[str, Optional[float]]:
    binders = run_state.evaluation_data.binders or []
    best = None
    i_ptm_values = []
    plddt_values = []
    i_pae_values = []
    for binder in binders:
        i_ptm = getattr(binder, "i_ptm", None)
        if i_ptm is None:
            continue
        i_ptm_values.append(float(i_ptm))
        plddt = getattr(binder, "plddt", None)
        if plddt is not None:
            plddt_values.append(float(plddt))
        i_pae = getattr(binder, "i_pae", None)
        if i_pae is not None:
            i_pae_values.append(float(i_pae))
        if best is None or float(i_ptm) > float(getattr(best, "i_ptm", -1.0)):
            best = binder

    if best is None:
        return {
            "best_i_ptm": None,
            "avg_observed_i_ptm": None,
            "observed_i_ptm_count": 0,
            "best_plddt": None,
            "avg_observed_plddt": None,
            "best_i_pae": None,
            "avg_observed_i_pae": None,
        }
    return {
        "best_i_ptm": float(getattr(best, "i_ptm", None)),
        "avg_observed_i_ptm": (sum(i_ptm_values) / len(i_ptm_values)) if i_ptm_values else None,
        "observed_i_ptm_count": len(i_ptm_values),
        "best_plddt": float(getattr(best, "plddt", None)),
        "avg_observed_plddt": (sum(plddt_values) / len(plddt_values)) if plddt_values else None,
        "best_i_pae": float(getattr(best, "i_pae", None)),
        "avg_observed_i_pae": (sum(i_pae_values) / len(i_pae_values)) if i_pae_values else None,
    }


def _append_metrics_rows(metrics_csv: Path, run_state: DesignState, run_dir: Path) -> None:
    binders = run_state.evaluation_data.binders or []
    target_chain = run_state.template_data.target_chain or "A"
    binder_hint = run_state.template_data.binder_chain

    with metrics_csv.open("a", newline="") as handle:
        writer = csv.writer(handle)
        for idx, binder in enumerate(binders):
            metric = _compute_interface_metrics(
                complex_pdb=getattr(binder, "complex_pdb", None),
                target_chain=target_chain,
                binder_chain_hint=binder_hint,
            )
            writer.writerow(
                [
                    run_state.trajectory_data.trajectory_name or f"traj_{idx}",
                    idx,
                    getattr(binder, "binder_seq", "") or "",
                    getattr(binder, "i_ptm", ""),
                    getattr(binder, "plddt", ""),
                    getattr(binder, "ptm", ""),
                    metric["target_chain"],
                    metric["binder_chain"],
                    len(metric["hbond_pairs"]),
                    len(metric["salt_bridge_pairs"]),
                    ";".join(metric["hbond_pairs"]),
                    ";".join(metric["salt_bridge_pairs"]),
                    str(run_dir),
                ]
            )


def main() -> None:
    parser = argparse.ArgumentParser("run_cd2_bindecraft_campaign")
    parser.add_argument("--settings", required=True, help="YAML settings path")
    args = parser.parse_args()

    cfg = _load_settings(Path(args.settings))
    built = _build_state_from_cfg(cfg)

    output_dir = Path(built["output_dir"])
    output_dir.mkdir(parents=True, exist_ok=True)
    snapshot_path = _write_settings_snapshot(output_dir, cfg)
    wandb_run = _maybe_init_wandb(cfg, output_dir)

    accepted_csv = output_dir / "accepted.csv"
    metrics_csv = output_dir / "per_binder_interface_metrics.csv"
    _write_csv_header(accepted_csv)
    _init_metrics_csv(metrics_csv)

    # --- Lead Optimization (v1): per-trajectory randomization of
    # position_priors + prior_bias_temperature from a lead sequence. ---
    lead_opt_randomizer: Optional[LeadOptRandomizer] = None
    lead_opt_manifest_path: Optional[Path] = None
    lo_raw = built["trajectory_overrides"].get("lead_optimization")
    if lo_raw and lo_raw.get("enabled", False):
        lo_cfg = LeadOptConfig.from_dict(lo_raw)
        lead_opt_randomizer = LeadOptRandomizer(
            lo_cfg,
            masked_sequence_len=len(built["state"].template_data.masked_binder_seq),
        )
        lead_opt_manifest_path = output_dir / "lead_opt_manifest.tsv"
        if not lead_opt_manifest_path.exists():
            with lead_opt_manifest_path.open("w") as _fh:
                _fh.write(
                    "traj_idx\ttraj_name\tfreeze_fraction\tn_frozen\t"
                    "frozen_positions\tprior_bias_temperature\n"
                )
        print(
            f"[lead_opt] ENABLED | cdrs={lo_cfg.cdrs} "
            f"| freeze_range={lo_cfg.freeze_range} | temp_range={lo_cfg.temp_range} "
            f"| seed={lo_cfg.seed} | cdr_slots={len(lead_opt_randomizer.cdr_positions)}"
        )
        # lead_optimization key is our metadata only — never leak to traj_cfg setattr.
        built["trajectory_overrides"].pop("lead_optimization", None)

    existing_accepted = _count_existing_accepted(accepted_csv)
    remaining_needed = max(0, built["num_accepted"] - existing_accepted)
    if remaining_needed == 0:
        print(f"Target already met in {accepted_csv}; nothing to run.")
        print(f"Per-binder metrics path: {metrics_csv}")
        return

    print(
        "Running CD2 bindEcraft campaign with "
        f"target_accepted={built['num_accepted']} existing={existing_accepted} remaining={remaining_needed} "
        f"max_trajectories={built['max_trajectories']} min_iptm={built['min_iptm']} min_plddt={built['min_plddt']} "
        f"trajectory_overrides={json.dumps(built['trajectory_overrides'])} "
        f"template_overrides={json.dumps(built['template_overrides'])} "
        f"loss_overrides={json.dumps(built['loss_overrides'])}"
    )
    print(f"Settings snapshot: {snapshot_path}")

    accepted_new = 0
    trajectories = 0
    observed_stats = _csv_i_ptm_stats(metrics_csv)
    observed_i_ptm_sum = float(observed_stats["sum"] or 0.0)
    observed_i_ptm_count = int(observed_stats["count"] or 0)
    campaign_best_i_ptm = (
        float(observed_stats["best"]) if observed_stats["best"] is not None else None
    )
    accepted_stats = _csv_i_ptm_stats(accepted_csv)
    accepted_i_ptm_sum = float(accepted_stats["sum"] or 0.0)
    accepted_i_ptm_count = int(accepted_stats["count"] or 0)
    campaign_best_accepted_i_ptm = (
        float(accepted_stats["best"]) if accepted_stats["best"] is not None else None
    )
    state = built["state"]

    while accepted_new < remaining_needed and trajectories < built["max_trajectories"]:
        trajectories += 1
        # Lead Optimization (v1): roll new priors + ESM sampling T for this trajectory.
        if lead_opt_randomizer is not None:
            new_priors, new_T = lead_opt_randomizer.next()
            built["trajectory_overrides"]["position_priors"] = new_priors
            built["trajectory_overrides"]["prior_bias_temperature"] = new_T
            _roll = lead_opt_randomizer.last_roll or {}
            print(
                f"[lead_opt] traj {trajectories}: "
                f"freeze={_roll.get('freeze_fraction'):.2f} "
                f"({_roll.get('n_frozen')} pos), "
                f"T={_roll.get('prior_bias_temperature'):.2f}"
            )
        run_state = _run_one_trajectory(
            state,
            template_overrides=built["template_overrides"],
            model_overrides=built["model_overrides"],
            loss_overrides=built["loss_overrides"],
            trajectory_overrides=built["trajectory_overrides"],
            evaluation_overrides=built["evaluation_overrides"],
            environment_overrides=built["environment_overrides"],
        )

        run_dir = _save_run_state(
            output_dir,
            run_state,
            skip_animations=built["skip_animations"],
            skip_pickle=built["skip_pickle"],
            skip_png=built["skip_png"],
        )
        _append_metrics_rows(metrics_csv, run_state, run_dir)

        trajectory_name = run_state.trajectory_data.trajectory_name or f"traj_{trajectories}"

        # Lead Optimization manifest row (what was rolled for this trajectory)
        if lead_opt_randomizer is not None and lead_opt_manifest_path is not None:
            _roll = lead_opt_randomizer.last_roll or {}
            with lead_opt_manifest_path.open("a") as _fh:
                _fh.write(
                    f"{trajectories}\t{trajectory_name}\t"
                    f"{_roll.get('freeze_fraction','')}\t"
                    f"{_roll.get('n_frozen','')}\t"
                    f"{','.join(str(p) for p in _roll.get('frozen_positions', []))}\t"
                    f"{_roll.get('prior_bias_temperature','')}\n"
                )

        accepted = _accept_binders(
            run_state,
            min_iptm=built["min_iptm"],
            min_plddt=built["min_plddt"],
        )
        accepted_i_ptm_values = [
            float(info["i_ptm"])
            for info in accepted.values()
            if info.get("i_ptm") is not None
        ]
        if accepted_i_ptm_values:
            accepted_i_ptm_sum += sum(accepted_i_ptm_values)
            accepted_i_ptm_count += len(accepted_i_ptm_values)
            trajectory_best_accepted_i_ptm = max(accepted_i_ptm_values)
            if (
                campaign_best_accepted_i_ptm is None
                or trajectory_best_accepted_i_ptm > campaign_best_accepted_i_ptm
            ):
                campaign_best_accepted_i_ptm = trajectory_best_accepted_i_ptm

        for binder_idx, info in accepted.items():
            saved = _save_accepted_pdbs(
                output_dir=output_dir,
                trajectory_name=trajectory_name,
                binder_index=binder_idx,
                i_ptm=float(info.get("i_ptm", 0.0)),
                complex_pdb=info.get("complex_pdb"),
                relaxed_pdb=info.get("relaxed_pdb"),
            )
            _append_accepted(
                accepted_csv,
                trajectory_name=trajectory_name,
                binder_index=binder_idx,
                binder_seq=info.get("seq"),
                i_ptm=info.get("i_ptm"),
                plddt=info.get("plddt"),
                ptm=info.get("ptm"),
                complex_path=saved.get("complex"),
                relaxed_path=saved.get("relaxed"),
            )
            accepted_new += 1
            if accepted_new >= remaining_needed:
                break

        if wandb_run is not None:
            best_metrics = _best_binder_metrics(run_state)
            trajectory_best_i_ptm = best_metrics.get("best_i_ptm")
            trajectory_avg_observed_i_ptm = best_metrics.get("avg_observed_i_ptm")
            trajectory_observed_i_ptm_count = int(best_metrics.get("observed_i_ptm_count") or 0)
            trajectory_avg_accepted_i_ptm = (
                sum(accepted_i_ptm_values) / len(accepted_i_ptm_values)
                if accepted_i_ptm_values
                else None
            )
            if trajectory_avg_observed_i_ptm is not None and trajectory_observed_i_ptm_count:
                observed_i_ptm_sum += float(trajectory_avg_observed_i_ptm) * trajectory_observed_i_ptm_count
                observed_i_ptm_count += trajectory_observed_i_ptm_count
            if trajectory_best_i_ptm is not None and (
                campaign_best_i_ptm is None or float(trajectory_best_i_ptm) > campaign_best_i_ptm
            ):
                campaign_best_i_ptm = float(trajectory_best_i_ptm)
            wandb.log(
                {
                    "trajectory_index": trajectories,
                    "trajectory_observed_binder_count": len(run_state.evaluation_data.binders or []),
                    "trajectory_accepted_count": len(accepted),
                    "trajectory_best_i_ptm": trajectory_best_i_ptm,
                    "trajectory_avg_observed_i_ptm": trajectory_avg_observed_i_ptm,
                    "trajectory_avg_accepted_i_ptm": trajectory_avg_accepted_i_ptm,
                    "accepted_new_total": accepted_new,
                    "accepted_existing_total": existing_accepted,
                    "accepted_all_total": accepted_new + existing_accepted,
                    "best_i_ptm": campaign_best_i_ptm,
                    "avg_observed_i_ptm": (
                        observed_i_ptm_sum / observed_i_ptm_count if observed_i_ptm_count else None
                    ),
                    "avg_accepted_i_ptm": (
                        accepted_i_ptm_sum / accepted_i_ptm_count if accepted_i_ptm_count else None
                    ),
                    "campaign_avg_observed_i_ptm": (
                        observed_i_ptm_sum / observed_i_ptm_count if observed_i_ptm_count else None
                    ),
                    "campaign_avg_accepted_i_ptm": (
                        accepted_i_ptm_sum / accepted_i_ptm_count if accepted_i_ptm_count else None
                    ),
                    "trajectory_best_plddt": best_metrics.get("best_plddt"),
                    "trajectory_avg_observed_plddt": best_metrics.get("avg_observed_plddt"),
                    "trajectory_best_i_pae": best_metrics.get("best_i_pae"),
                    "trajectory_avg_observed_i_pae": best_metrics.get("avg_observed_i_pae"),
                },
                step=trajectories,
            )

        # New trajectory, retain processed template for speed and consistency.
        state = DesignState(template_data=run_state.template_data)

    print(
        f"Accepted designs: {accepted_new} new + {existing_accepted} existing = {accepted_new + existing_accepted} "
        f"after {trajectories} trajectories"
    )
    print(f"Accepted CSV: {accepted_csv}")
    print(f"Per-binder metrics CSV: {metrics_csv}")

    if wandb_run is not None:
        wandb_run.summary["accepted_new"] = accepted_new
        wandb_run.summary["accepted_existing"] = existing_accepted
        wandb_run.summary["accepted_total"] = accepted_new + existing_accepted
        wandb_run.summary["trajectories_completed"] = trajectories
        wandb_run.summary["best_i_ptm"] = campaign_best_i_ptm
        wandb_run.summary["best_accepted_i_ptm"] = campaign_best_accepted_i_ptm
        wandb_run.summary["avg_observed_i_ptm"] = (
            observed_i_ptm_sum / observed_i_ptm_count if observed_i_ptm_count else None
        )
        wandb_run.summary["avg_accepted_i_ptm"] = (
            accepted_i_ptm_sum / accepted_i_ptm_count if accepted_i_ptm_count else None
        )
        wandb_run.summary["observed_binder_total"] = observed_i_ptm_count
        wandb_run.summary["accepted_binder_total"] = accepted_i_ptm_count
        wandb_run.summary["accepted_csv"] = str(accepted_csv)
        wandb_run.summary["per_binder_metrics_csv"] = str(metrics_csv)
        wandb_run.summary["settings_snapshot"] = str(snapshot_path)
        wandb_run.finish()


if __name__ == "__main__":
    main()
