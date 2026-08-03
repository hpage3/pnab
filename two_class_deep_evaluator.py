"""Offline, non-short-circuiting evaluation of two-class candidate ledgers.

The compiled pNAB extension is deliberately imported only by the deep-evaluate
worker.  Loading, merging, ranking, and reporting enriched ledgers uses the
Python standard library alone.
"""

from __future__ import annotations

import argparse
import copy
import csv
import datetime as dt
import hashlib
import json
import math
import os
import platform
import socket
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import two_class_candidate_ledger as source_ledger


SOURCE_SCHEMA = "two_class_candidate_ledger_v1"
ENRICHED_SCHEMA = "two_class_candidate_enriched_ledger_v1"
METRICS = source_ledger.METRIC_NAMES
OBJECTIVES = source_ledger.PARETO_OBJECTIVES
CLUSTER_THRESHOLDS = (2.0, 5.0, 10.0)
REPLAY_ORDER = (
    ("cyp_closure", "CYP_closure"),
    ("mep_closure", "MEP_closure"),
    ("cyp_seam_bond", "CYP_bond"),
    ("mep_seam_bond", "MEP_bond"),
    ("cyp_seam_angle", "CYP_angle"),
    ("mep_seam_angle", "MEP_angle"),
    ("torsion", "torsion"),
    ("vdw", "VDW"),
    ("total", "total"),
)


class DeepEvaluatorError(ValueError):
    """Invalid input, selection, or enriched-ledger data."""


def _canonical(value: Any) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def _hash_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _git(root: Path, *args: str) -> str:
    try:
        return subprocess.run(
            ("git", *args), cwd=str(root), check=True, text=True,
            stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def _now() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat().replace("+00:00", "Z")


def _read_json(path: Path) -> Dict[str, Any]:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        raise DeepEvaluatorError(f"Cannot read JSON {path}: {error}") from error


def _discover_manifest(ledger_path: Path, supplied: Sequence[Path], index: int) -> Path:
    if supplied:
        if len(supplied) == 1:
            return supplied[0]
        if len(supplied) == index + 1:
            return supplied[index]
        if index < len(supplied):
            return supplied[index]
        raise DeepEvaluatorError("Each ledger requires a corresponding --manifest")
    candidate = ledger_path.parent / "run_manifest.json"
    if not candidate.is_file():
        raise DeepEvaluatorError(f"No source manifest discoverable for {ledger_path}")
    return candidate


def load_source_ledgers(
    paths: Sequence[os.PathLike], manifests: Sequence[os.PathLike] = (),
) -> List[Dict[str, Any]]:
    """Validate source ledgers and attach file provenance without changing records."""

    result: List[Dict[str, Any]] = []
    supplied = [Path(item).resolve() for item in manifests]
    for index, item in enumerate(paths):
        path = Path(item).resolve()
        manifest_path = _discover_manifest(path, supplied, index)
        manifest = _read_json(manifest_path)
        if manifest.get("schema_version") != SOURCE_SCHEMA:
            raise DeepEvaluatorError(
                f"Incompatible source manifest schema in {manifest_path}: "
                f"{manifest.get('schema_version')!r}"
            )
        ledger_hash = _hash_file(path)
        manifest_hash = _hash_file(manifest_path)
        with path.open(encoding="utf-8") as stream:
            for line_number, line in enumerate(stream, 1):
                if not line.strip():
                    continue
                try:
                    record = json.loads(line)
                except json.JSONDecodeError as error:
                    raise DeepEvaluatorError(f"Invalid JSON in {path}:{line_number}: {error}") from error
                try:
                    source_ledger.validate_record(record, f"{path}:{line_number}")
                except source_ledger.LedgerError as error:
                    raise DeepEvaluatorError(str(error)) from error
                result.append({
                    "record": record, "ledger_path": str(path),
                    "manifest_path": str(manifest_path), "manifest": manifest,
                    "source_ledger_sha256": ledger_hash,
                    "source_manifest_sha256": manifest_hash,
                })
    return sorted(result, key=lambda row: (
        row["record"]["run_id"], int(row["record"]["proposal_step"]),
        row["record"]["record_id"], row["source_ledger_sha256"],
    ))


def _field(record: Mapping[str, Any], dotted: str) -> Any:
    value: Any = record
    for part in dotted.split("."):
        if not isinstance(value, Mapping) or part not in value:
            raise DeepEvaluatorError(f"Unknown observational sort field: {dotted}")
        value = value[part]
    if isinstance(value, (Mapping, list)):
        raise DeepEvaluatorError(f"Sort field must be scalar: {dotted}")
    return value


def select_records(
    rows: Sequence[Mapping[str, Any]], selection: str = "all",
    failure_stages: Sequence[str] = (), record_ids: Sequence[str] = (),
    near_miss_max_ratio: Optional[float] = None, top_n: Optional[int] = None,
    sort_field: Optional[str] = None,
) -> List[Dict[str, Any]]:
    """Apply intersecting observational filters, with no implicit count cap."""

    selected = [dict(row) for row in rows]
    if selection not in ("all", "accepted", "rejected"):
        raise DeepEvaluatorError(f"Invalid selection: {selection}")
    if selection != "all":
        wanted = selection == "accepted"
        selected = [row for row in selected if row["record"]["outcome"]["accepted_under_current_rules"] is wanted]
    if failure_stages:
        wanted_stages = set(failure_stages)
        selected = [row for row in selected if row["record"]["outcome"]["first_failure_stage"] in wanted_stages]
    if record_ids:
        wanted_ids = set(record_ids)
        selected = [row for row in selected if row["record"]["record_id"] in wanted_ids]
    if near_miss_max_ratio is not None:
        if near_miss_max_ratio <= 0:
            raise DeepEvaluatorError("--near-miss-max-ratio must be positive")
        def near(row: Mapping[str, Any]) -> bool:
            record = row["record"]
            if record["outcome"]["accepted_under_current_rules"]:
                return False
            failures = [
                metric["ratio"] for name, metric in record["metrics"].items()
                if not name.startswith("maximum_class_") and metric["evaluated"]
                and metric["ratio"] is not None and metric["ratio"] > 1.0
            ]
            return bool(failures) and max(failures) <= near_miss_max_ratio
        selected = [row for row in selected if near(row)]
    if top_n is not None:
        if top_n < 0:
            raise DeepEvaluatorError("--top-n cannot be negative")
        if not sort_field:
            raise DeepEvaluatorError("--top-n requires --sort-field")
        selected.sort(key=lambda row: (
            _field(row["record"], sort_field) is None,
            _field(row["record"], sort_field), row["record"]["record_id"],
        ))
        selected = selected[:top_n]
    elif sort_field:
        raise DeepEvaluatorError("--sort-field requires --top-n")
    return selected


def _canonical_model(record: Mapping[str, Any], manifest: Mapping[str, Any]) -> Dict[str, Any]:
    """Resolve model metadata, including the committed ALA demo's canonical inputs."""

    configured = manifest.get("deep_evaluator_model")
    if configured:
        return copy.deepcopy(configured)
    model = record["model"]
    thresholds = model["energy_thresholds"]
    if (
        record.get("force_field") == "MMFF94" and model.get("chain_length") == 15
        and model.get("strand_assignment") == ["CYP", "MEP", "CYP", "MEP", "CYP", "MEP"]
    ):
        return {
            "backbone": {"path": "inputs/hexaplex/ala/pilot/left_parallel/backbone.pdb",
                         "interconnects": [15, 2], "linker": [1, 4], "fixed_bonds": [[5, 8]]},
            "bases": [
                {"name": "Y", "code": "CYP", "path": "inputs/hexaplex/ala/pilot/left_parallel/CYP_sidechain_aligned.pdb", "linker": [2, 1], "pair_name": "M"},
                {"name": "M", "code": "MEP", "path": "inputs/hexaplex/ala/pilot/left_parallel/MEP_sidechain_aligned.pdb", "linker": [2, 1], "pair_name": "Y"},
            ],
            "runtime": {
                "strand": ["Y"] * 15, "build_strand": [True] * 6,
                "strand_orientation": [True] * 6, "is_hexad": True,
                "ff_type": record["force_field"],
                "energy_filter": [thresholds["seam_bond_kcal_per_mol"], thresholds["seam_angle_kcal_per_mol"], thresholds["torsion_kcal_per_mol_per_nucleotide"], thresholds["vdw_kcal_per_mol_per_nucleotide"], thresholds["total_kcal_per_mol_per_nucleotide"]],
                "max_distance": model["max_distance_threshold_angstrom"],
            },
            "helical": {"h_rise": model["helical_rise_angstrom"], "h_twist": model["helical_twist_degrees"], "is_helical": True},
            "resolution": "canonical_committed_ala_two_class_model",
        }
    raise DeepEvaluatorError(
        f"Missing deep_evaluator_model metadata for source run {record.get('run_id')}"
    )


def _model_identity(model: Mapping[str, Any], root: Path) -> Tuple[Dict[str, Any], Dict[str, str]]:
    paths = [model["backbone"]["path"]] + [base["path"] for base in model["bases"]]
    hashes: Dict[str, str] = {}
    for relative in paths:
        path = (root / relative).resolve()
        if not path.is_file():
            raise DeepEvaluatorError(f"Missing repository-relative molecular input: {relative}")
        hashes[str(relative).replace("\\", "/")] = _hash_file(path)
    identity = {
        "molecular_input_hashes": hashes,
        "force_field": model["runtime"]["ff_type"],
        "helical_parameters": model["helical"],
        "topology_metadata": {"backbone": model["backbone"], "bases": model["bases"], "runtime": model["runtime"]},
    }
    return identity, hashes


def enriched_record_id(
    source_record: Mapping[str, Any], evaluator_commit: str,
    model_identity: Mapping[str, Any],
) -> str:
    identity = {
        "source_record_id": source_record["record_id"],
        "evaluator_repository_commit": evaluator_commit,
        **model_identity,
        "requested_cyp_vector_degrees": source_record["state"]["requested_cyp_vector_degrees"],
        "requested_mep_vector_degrees": source_record["state"]["requested_mep_vector_degrees"],
    }
    return hashlib.sha256(_canonical(identity).encode()).hexdigest()


def _make_inputs(model: Mapping[str, Any], root: Path) -> Tuple[Any, Any, List[Any], Any]:
    from pnab import bind
    runtime = bind.RuntimeParameters()
    for key, value in model["runtime"].items():
        setattr(runtime, key, value)
    backbone = bind.Backbone()
    for key, value in model["backbone"].items():
        setattr(backbone, "file_path" if key == "path" else key,
                str((root / value).resolve()) if key == "path" else value)
    bases = []
    for description in model["bases"]:
        base = bind.Base()
        for key, value in description.items():
            setattr(base, "file_path" if key == "path" else key,
                    str((root / value).resolve()) if key == "path" else value)
        bases.append(base)
    helical = bind.HelicalParameters()
    for key, value in model["helical"].items():
        setattr(helical, key, value)
    return runtime, backbone, bases, helical


def _deep_metrics(result: Mapping[str, Any], source: Mapping[str, Any]) -> Dict[str, Dict[str, Any]]:
    thresholds = {name: source["metrics"][name]["threshold"] for name in METRICS}
    closure = result["closure_distances_angstrom"]
    seam = result["class_seam_energies"]
    whole = result["whole_system_energies"]
    available = result["metric_availability"]
    values = {
        "cyp_closure": closure["CYP"], "mep_closure": closure["MEP"],
        "maximum_class_closure": max(closure["CYP"], closure["MEP"]),
        "cyp_seam_bond": seam["CYP_bond_kcal_per_mol"],
        "mep_seam_bond": seam["MEP_bond_kcal_per_mol"],
        "maximum_class_seam_bond": seam["maximum_class_bond_kcal_per_mol"],
        "cyp_seam_angle": seam["CYP_angle_kcal_per_mol"],
        "mep_seam_angle": seam["MEP_angle_kcal_per_mol"],
        "maximum_class_seam_angle": seam["maximum_class_angle_kcal_per_mol"],
        "torsion": whole["torsion_kcal_per_mol_per_nucleotide"],
        "vdw": whole["vdw_kcal_per_mol_per_nucleotide"],
        "total": whole["total_kcal_per_mol_per_nucleotide"],
    }
    flags = {
        "cyp_closure": True, "mep_closure": True, "maximum_class_closure": True,
        "cyp_seam_bond": available["CYP_bond"], "mep_seam_bond": available["MEP_bond"],
        "maximum_class_seam_bond": available["CYP_bond"] and available["MEP_bond"],
        "cyp_seam_angle": available["CYP_angle"], "mep_seam_angle": available["MEP_angle"],
        "maximum_class_seam_angle": available["CYP_angle"] and available["MEP_angle"],
        "torsion": available["torsion"], "vdw": available["vdw"], "total": available["total"],
    }
    return {name: source_ledger._metric(values[name], thresholds[name], flags[name]) for name in METRICS}


def replay(metrics: Mapping[str, Mapping[str, Any]]) -> Tuple[bool, str]:
    for metric_name, stage in REPLAY_ORDER:
        metric = metrics[metric_name]
        if not metric["evaluated"] or metric["value"] is None:
            return False, f"{stage}_unavailable"
        if metric["ratio"] > 1.0:
            return False, stage
    return True, "none"


def _failure_metric(stage: str) -> Optional[str]:
    return dict((stage_name, metric_name) for metric_name, stage_name in REPLAY_ORDER).get(stage)


def _comparison(source: Mapping[str, Any], metrics: Mapping[str, Mapping[str, Any]], replay_accepted: bool, replay_stage: str) -> Dict[str, Any]:
    source_accepted = bool(source["outcome"]["accepted_under_current_rules"])
    source_stage = source["outcome"]["first_failure_stage"]
    agreement = source_accepted == replay_accepted and source_stage == replay_stage
    if agreement:
        reason = None
    elif source_accepted != replay_accepted:
        reason = f"accepted_flag_disagrees:source={source_accepted},replay={replay_accepted}"
    else:
        reason = f"first_failure_disagrees:source={source_stage},replay={replay_stage}"
    source_index = next((i for i, (_, stage) in enumerate(REPLAY_ORDER) if stage == source_stage), -1)
    later_defects = [
        name for i, (name, _) in enumerate(REPLAY_ORDER)
        if i > source_index and metrics[name]["ratio"] is not None and metrics[name]["ratio"] > 1.0
    ] if source_index >= 0 else []
    failure_name = _failure_metric(source_stage)
    failure_ratio = metrics[failure_name]["ratio"] if failure_name else None
    worst_name = max(
        (name for name in METRICS if metrics[name]["ratio"] is not None),
        key=lambda name: (metrics[name]["ratio"], name), default=None,
    )
    worst_ratio = metrics[worst_name]["ratio"] if worst_name else None
    return {
        "agrees_with_source_outcome": agreement,
        "disagreement_reason": reason,
        "additional_later_defects": later_defects,
        "source_first_failure_remains_worst_defect": bool(
            failure_ratio is not None and failure_ratio == worst_ratio
        ),
        "later_metric_worse_than_source_first_failure": bool(
            failure_ratio is not None and any(
                metrics[name]["ratio"] is not None and metrics[name]["ratio"] > failure_ratio
                for name in later_defects
            )
        ),
        "worst_deep_metric": worst_name,
    }


def _empty_metrics(source: Mapping[str, Any]) -> Dict[str, Dict[str, Any]]:
    return {name: source_ledger._metric(None, source["metrics"][name]["threshold"], False) for name in METRICS}


def _omega_observations(geometry: Optional[Mapping[str, Any]]) -> Dict[str, Any]:
    """Flatten ranking-only omega observations without changing Pareto objectives."""

    empty = {
        "maximum_periodic_omega_trans_deviation_degrees": None,
        "mean_periodic_omega_trans_deviation_degrees": None,
        "cyp_maximum_periodic_omega_trans_deviation_degrees": None,
        "mep_maximum_periodic_omega_trans_deviation_degrees": None,
        "periodic_omega_count_within_5_degrees_of_trans": None,
        "periodic_omega_count_within_10_degrees_of_trans": None,
        "periodic_omega_count_within_20_degrees_of_trans": None,
        "periodic_omega_count_within_30_degrees_of_trans": None,
    }
    if not geometry:
        return empty
    summaries = geometry["summaries"]
    overall = summaries["overall"]
    by_class = summaries["by_class"]
    return {
        "maximum_periodic_omega_trans_deviation_degrees": overall["maximum_trans_deviation_degrees"],
        "mean_periodic_omega_trans_deviation_degrees": overall["mean_trans_deviation_degrees"],
        "cyp_maximum_periodic_omega_trans_deviation_degrees": by_class["CYP"]["maximum_trans_deviation_degrees"],
        "mep_maximum_periodic_omega_trans_deviation_degrees": by_class["MEP"]["maximum_trans_deviation_degrees"],
        "periodic_omega_count_within_5_degrees_of_trans": overall["count_within_5_degrees_of_trans"],
        "periodic_omega_count_within_10_degrees_of_trans": overall["count_within_10_degrees_of_trans"],
        "periodic_omega_count_within_20_degrees_of_trans": overall["count_within_20_degrees_of_trans"],
        "periodic_omega_count_within_30_degrees_of_trans": overall["count_within_30_degrees_of_trans"],
    }


def _orientation_observations(geometry: Optional[Mapping[str, Any]]) -> Dict[str, Any]:
    """Stable observational scalars; never Pareto objectives or replay filters."""

    fields = {}
    for label in ("cyp", "mep"):
        for name in ("closure_distance_angstrom", "tangent_mismatch_degrees",
                     "nh_mismatch_degrees", "plane_normal_mismatch_degrees",
                     "frame_rotation_degrees", "periodic_omega_trans_deviation_degrees"):
            fields[f"{label}_{name}"] = None
    fields.update({
        "maximum_tangent_mismatch_degrees": None,
        "maximum_nh_mismatch_degrees": None,
        "maximum_plane_normal_mismatch_degrees": None,
        "maximum_frame_rotation_degrees": None,
    })
    if not geometry or not geometry.get("evaluated"):
        return fields
    for class_name, label in (("CYP", "cyp"), ("MEP", "mep")):
        value = geometry["class_results"][class_name]
        fields[f"{label}_closure_distance_angstrom"] = value["positional_closure"]["distance_angstrom"]
        fields[f"{label}_tangent_mismatch_degrees"] = value["tangent"]["unsigned_angle_degrees"]
        fields[f"{label}_nh_mismatch_degrees"] = value["nh_direction"]["unsigned_angle_degrees"]
        fields[f"{label}_plane_normal_mismatch_degrees"] = value["plane_normals"]["orientation_insensitive_angle_degrees"]
        fields[f"{label}_frame_rotation_degrees"] = value["endpoint_frames"]["rotation_angle_degrees"]
        fields[f"{label}_periodic_omega_trans_deviation_degrees"] = value["post_assembly_context"]["periodic_omega_trans_deviation_degrees"]
    summaries = geometry["summaries"]
    for name in ("maximum_tangent_mismatch_degrees", "maximum_nh_mismatch_degrees",
                 "maximum_plane_normal_mismatch_degrees", "maximum_frame_rotation_degrees"):
        fields[name] = summaries.get(name)
    return fields


def _evaluate_job(job: Mapping[str, Any]) -> Dict[str, Any]:
    source = job["record"]
    started = time.perf_counter()
    metrics = _empty_metrics(source)
    error = None
    result = None
    try:
        inputs = _make_inputs(job["model"], Path(job["root"]))
        from pnab import bind
        result = bind.evaluate_two_class(
            *inputs, source["state"]["requested_cyp_vector_degrees"],
            source["state"]["requested_mep_vector_degrees"],
            True, True,
        )
        metrics = _deep_metrics(result, source)
        if not all(item["evaluated"] and item["value"] is not None for item in metrics.values()):
            raise RuntimeError("deterministic evaluator did not populate every required metric")
        succeeded = True
    except Exception as exc:  # Per-record failures are data, not batch termination.
        succeeded = False
        error = {"type": type(exc).__name__, "message": str(exc)[:500]}
    replay_accepted, replay_stage = replay(metrics) if succeeded else (False, "evaluation_error")
    comparison = _comparison(source, metrics, replay_accepted, replay_stage) if succeeded else {
        "agrees_with_source_outcome": False, "disagreement_reason": "deep_evaluation_failed",
        "additional_later_defects": [], "source_first_failure_remains_worst_defect": False,
        "later_metric_worse_than_source_first_failure": False, "worst_deep_metric": None,
    }
    elapsed = time.perf_counter() - started
    periodic_geometry = result.get("periodic_seam_geometry") if result else None
    orientation_geometry = result.get("endpoint_orientation_geometry") if result else None
    omega_observations = _omega_observations(periodic_geometry)
    orientation_observations = _orientation_observations(orientation_geometry)
    return {
        "schema_version": ENRICHED_SCHEMA,
        "source_schema_version": source["schema_version"],
        "source_record_id": source["record_id"],
        "enriched_record_id": job["enriched_record_id"],
        "source_ledger_sha256": job["source_ledger_sha256"],
        "source_manifest_sha256": job["source_manifest_sha256"],
        "repository_branch": job["repository_branch"],
        "repository_commit": job["repository_commit"],
        "evaluator_commit": job["evaluator_commit"],
        "source_run_id": source["run_id"],
        "source_host": {"source_platform": source["source_platform"], "host_name": source["host_name"], "operating_system": source["operating_system"], "architecture": source["architecture"]},
        "evaluation_host": {"host_name": socket.gethostname(), "operating_system": platform.platform(), "architecture": platform.machine()},
        "evaluation_timestamp_utc": job["evaluation_timestamp_utc"],
        "model_provenance": {"molecular_input_hashes": job["input_hashes"], "force_field": source["force_field"], "resolution": job["model"].get("resolution", "manifest")},
        "source_record": copy.deepcopy(source),
        "source_outcome": {"first_failure_stage": source["outcome"]["first_failure_stage"], "accepted": source["outcome"]["accepted_under_current_rules"], "duplicate": source["outcome"]["duplicate_under_current_production_rule"], "metric_availability": {name: item["evaluated"] for name, item in source["metrics"].items()}, "metrics": copy.deepcopy(source["metrics"])},
        "deep_evaluation": {
            "succeeded": succeeded, "error": error,
            "requested_cyp_vector_degrees": source["state"]["requested_cyp_vector_degrees"],
            "measured_cyp_vector_degrees": result["measured_angles_degrees"]["CYP"] if result else None,
            "requested_mep_vector_degrees": source["state"]["requested_mep_vector_degrees"],
            "measured_mep_vector_degrees": result["measured_angles_degrees"]["MEP"] if result else None,
            "metrics": metrics, "replay_accepted": replay_accepted,
            "replay_first_failure_stage": replay_stage, **comparison,
            "periodic_seam_geometry_evaluated": periodic_geometry is not None,
            "periodic_seam_geometry": periodic_geometry,
            "endpoint_orientation_geometry_evaluated": orientation_geometry is not None,
            "endpoint_orientation_geometry": orientation_geometry,
            "runtime_seconds": elapsed,
        },
        "ranking": {
            "worst_normalized_ratio": None, "minimum_threshold_margin": None,
            "pareto_front_member": False, "dominance_count": None,
            "number_dominated": None, "cluster_id_2_degrees": None,
            "cluster_id_5_degrees": None, "cluster_id_10_degrees": None,
            "maximum_wrapped_angular_distance_from_source_initial_seed_degrees": source["state"]["maximum_wrapped_component_distance_to_initial_seed_degrees"],
            **omega_observations,
            **orientation_observations,
        },
    }


def _annotate(records: List[Dict[str, Any]]) -> Dict[str, Any]:
    successful = [record for record in records if record["deep_evaluation"]["succeeded"]]
    for record in successful:
        metrics = record["deep_evaluation"]["metrics"]
        record["ranking"]["worst_normalized_ratio"] = max(metrics[name]["ratio"] for name in METRICS)
        record["ranking"]["minimum_threshold_margin"] = min(metrics[name]["margin"] for name in METRICS)
    for candidate in successful:
        values = [candidate["deep_evaluation"]["metrics"][name]["ratio"] for name in OBJECTIVES]
        dominates = dominated_by = 0
        for other in successful:
            if other is candidate:
                continue
            other_values = [other["deep_evaluation"]["metrics"][name]["ratio"] for name in OBJECTIVES]
            dominated_by += int(all(a <= b for a, b in zip(other_values, values)) and any(a < b for a, b in zip(other_values, values)))
            dominates += int(all(a <= b for a, b in zip(values, other_values)) and any(a < b for a, b in zip(values, other_values)))
        candidate["ranking"].update({"pareto_front_member": dominated_by == 0, "dominance_count": dominated_by, "number_dominated": dominates})
    cluster_input = [
        {"candidate_id": record["enriched_record_id"],
         "record_id": record["enriched_record_id"],
         "state": {"requested_eight_angle_vector_degrees":
                   record["source_record"]["state"]["requested_eight_angle_vector_degrees"]}}
        for record in successful
    ]
    reused_clustering = source_ledger.clustering_analysis(cluster_input)
    by_id = {record["enriched_record_id"]: record for record in successful}
    for key, analysis in reused_clustering.items():
        for assignment in analysis["assignments"]:
            by_id[assignment["record_id"]]["ranking"][f"cluster_id_{key}"] = assignment["cluster_id"]
    front = [record for record in successful if record["ranking"]["pareto_front_member"]]
    return {
        "schema_version": ENRICHED_SCHEMA,
        "candidate_count": len(records), "successful_count": len(successful),
        "error_count": len(records) - len(successful),
        "source_accepted_count": sum(r["source_outcome"]["accepted"] for r in records),
        "source_rejected_count": sum(not r["source_outcome"]["accepted"] for r in records),
        "replay_accepted_count": sum(r["deep_evaluation"]["replay_accepted"] for r in successful),
        "replay_rejected_count": sum(not r["deep_evaluation"]["replay_accepted"] for r in successful),
        "agreement_count": sum(r["deep_evaluation"]["agrees_with_source_outcome"] for r in successful),
        "disagreement_count": sum(not r["deep_evaluation"]["agrees_with_source_outcome"] for r in successful),
        "disagreements_by_type": _counts(r["deep_evaluation"]["disagreement_reason"] for r in successful if r["deep_evaluation"]["disagreement_reason"]),
        "records_with_additional_later_defects": [r["enriched_record_id"] for r in successful if r["deep_evaluation"]["additional_later_defects"]],
        "source_first_failure_remains_worst_count": sum(r["deep_evaluation"]["source_first_failure_remains_worst_defect"] for r in successful),
        "later_metric_worse_count": sum(r["deep_evaluation"]["later_metric_worse_than_source_first_failure"] for r in successful),
        "rankings": {
            label: {
                "by_worst_normalized_ratio": [r["enriched_record_id"] for r in sorted((x for x in successful if x["source_outcome"]["accepted"] is accepted), key=lambda x: (x["ranking"]["worst_normalized_ratio"], x["enriched_record_id"]))],
                "by_minimum_threshold_margin": [r["enriched_record_id"] for r in sorted((x for x in successful if x["source_outcome"]["accepted"] is accepted), key=lambda x: (-x["ranking"]["minimum_threshold_margin"], x["enriched_record_id"]))],
                "by_maximum_periodic_omega_trans_deviation": [r["enriched_record_id"] for r in sorted((x for x in successful if x["source_outcome"]["accepted"] is accepted and x["ranking"].get("maximum_periodic_omega_trans_deviation_degrees") is not None), key=lambda x: (x["ranking"]["maximum_periodic_omega_trans_deviation_degrees"], x["enriched_record_id"]))],
                "by_mean_periodic_omega_trans_deviation": [r["enriched_record_id"] for r in sorted((x for x in successful if x["source_outcome"]["accepted"] is accepted and x["ranking"].get("mean_periodic_omega_trans_deviation_degrees") is not None), key=lambda x: (x["ranking"]["mean_periodic_omega_trans_deviation_degrees"], x["enriched_record_id"]))],
                "by_maximum_tangent_mismatch": [r["enriched_record_id"] for r in sorted((x for x in successful if x["source_outcome"]["accepted"] is accepted and x["ranking"].get("maximum_tangent_mismatch_degrees") is not None), key=lambda x: (x["ranking"]["maximum_tangent_mismatch_degrees"], x["enriched_record_id"]))],
                "by_maximum_frame_rotation": [r["enriched_record_id"] for r in sorted((x for x in successful if x["source_outcome"]["accepted"] is accepted and x["ranking"].get("maximum_frame_rotation_degrees") is not None), key=lambda x: (x["ranking"]["maximum_frame_rotation_degrees"], x["enriched_record_id"]))],
            } for accepted, label in ((True, "source_accepted"), (False, "source_rejected"))
        },
        "pareto": {"objectives": list(OBJECTIVES), "eligible_count": len(successful), "front_size": len(front), "accepted_on_front": sum(r["source_outcome"]["accepted"] for r in front), "rejected_on_front": sum(not r["source_outcome"]["accepted"] for r in front), "front_enriched_record_ids": sorted(r["enriched_record_id"] for r in front)},
        "clustering": {f"{int(t)}_degrees": {"threshold_degrees": t, "cluster_count": len({r["ranking"][f"cluster_id_{int(t)}_degrees"] for r in successful})} for t in CLUSTER_THRESHOLDS},
    }


def _counts(values: Iterable[str]) -> Dict[str, int]:
    result: Dict[str, int] = {}
    for value in values:
        result[value] = result.get(value, 0) + 1
    return dict(sorted(result.items()))


def validate_enriched(record: Mapping[str, Any], source: str = "enriched ledger") -> None:
    if record.get("schema_version") != ENRICHED_SCHEMA:
        raise DeepEvaluatorError(f"Incompatible enriched schema in {source}: {record.get('schema_version')!r}")
    required = ("source_record_id", "enriched_record_id", "source_record", "source_outcome", "deep_evaluation", "ranking")
    missing = [name for name in required if name not in record]
    if missing:
        raise DeepEvaluatorError(f"Missing enriched fields in {source}: {', '.join(missing)}")


def load_enriched(paths: Sequence[os.PathLike]) -> List[Dict[str, Any]]:
    by_id: Dict[str, Dict[str, Any]] = {}
    payloads: Dict[str, str] = {}
    for supplied in paths:
        path = Path(supplied)
        with path.open(encoding="utf-8") as stream:
            for number, line in enumerate(stream, 1):
                if not line.strip(): continue
                try: record = json.loads(line)
                except json.JSONDecodeError as error: raise DeepEvaluatorError(f"Invalid JSON in {path}:{number}: {error}") from error
                validate_enriched(record, f"{path}:{number}")
                identifier = record["enriched_record_id"]; payload = _canonical(record)
                if identifier in payloads and payloads[identifier] != payload:
                    raise DeepEvaluatorError(f"Enriched record ID collision: {identifier}")
                by_id[identifier] = record; payloads[identifier] = payload
    return [by_id[key] for key in sorted(by_id)]


def _flatten(prefix: str, value: Any, output: Dict[str, Any]) -> None:
    if isinstance(value, Mapping):
        for key in sorted(value): _flatten(f"{prefix}.{key}" if prefix else key, value[key], output)
    elif isinstance(value, list): output[prefix] = _canonical(value)
    else: output[prefix] = value


def _write_outputs(records: List[Dict[str, Any]], output_dir: os.PathLike, performance: Optional[Mapping[str, Any]] = None) -> Dict[str, Any]:
    records.sort(key=lambda record: record["enriched_record_id"])
    summary = _annotate(records)
    if performance: summary["performance"] = dict(performance)
    destination = Path(output_dir); destination.mkdir(parents=True, exist_ok=True)
    ledger_path = destination / "enriched_candidates.jsonl"
    ledger_path.write_text("".join(_canonical(r) + "\n" for r in records), encoding="utf-8")
    rows = []
    for record in records:
        row: Dict[str, Any] = {}; _flatten("", record, row); rows.append(row)
    fields = sorted({key for row in rows for key in row})
    with (destination / "enriched_candidates.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields); writer.writeheader(); writer.writerows(rows)
    (destination / "enriched_ranking_summary.json").write_text(_canonical(summary) + "\n", encoding="utf-8")
    _write_report(records, summary, destination / "enriched_report.md")
    manifest = {
        "schema_version": ENRICHED_SCHEMA, "record_count": len(records),
        "source_runs": sorted({r["source_run_id"] for r in records}),
        "source_and_evaluator_provenance_preserved": True,
        "artifacts": {name: {"sha256": _hash_file(destination / name)} for name in (
            "enriched_candidates.jsonl", "enriched_candidates.csv", "enriched_ranking_summary.json", "enriched_report.md")},
    }
    if performance: manifest["performance"] = dict(performance)
    (destination / "enriched_run_manifest.json").write_text(_canonical(manifest) + "\n", encoding="utf-8")
    return summary


def _write_report(records: Sequence[Mapping[str, Any]], summary: Mapping[str, Any], path: Path) -> None:
    lines = [
        "# Offline Two-Class Deep Evaluator Report", "",
        f"- Records selected: {len(records)}", f"- Records successfully evaluated: {summary['successful_count']}",
        f"- Source outcomes: {summary['source_accepted_count']} accepted, {summary['source_rejected_count']} rejected",
        f"- Replay outcomes: {summary['replay_accepted_count']} accepted, {summary['replay_rejected_count']} rejected",
        f"- Exact source/replay agreements: {summary['agreement_count']}", f"- Disagreements: {summary['disagreement_count']}", "",
        "## Complete deep metric table", "",
        "| Source record | Replay | " + " | ".join(METRICS) + " | Runtime (s) |",
        "|---|---|" + "---:|" * len(METRICS) + "---:|",
    ]
    for record in records:
        deep = record["deep_evaluation"]
        values = [deep["metrics"][name]["value"] for name in METRICS]
        rendered = ["null" if value is None else f"{value:.8g}" for value in values]
        lines.append(f"| `{record['source_record_id'][:12]}` | `{deep['replay_first_failure_stage']}` | " + " | ".join(rendered) + f" | {deep['runtime_seconds']:.6f} |")
    lines += ["", "## Worst-ratio ranking", ""]
    for group, data in summary["rankings"].items():
        lines.append(f"- {group}: " + ", ".join(f"`{identifier[:12]}`" for identifier in data["by_worst_normalized_ratio"]))
    lines += ["", "## Periodic omega observations", ""]
    for record in records:
        ranking = record["ranking"]
        maximum = ranking.get("maximum_periodic_omega_trans_deviation_degrees")
        mean = ranking.get("mean_periodic_omega_trans_deviation_degrees")
        if maximum is not None:
            lines.append(
                f"- `{record['source_record_id'][:12]}`: maximum trans deviation {maximum:.6f}°, "
                f"mean {mean:.6f}°; CYP maximum {ranking['cyp_maximum_periodic_omega_trans_deviation_degrees']:.6f}°, "
                f"MEP maximum {ranking['mep_maximum_periodic_omega_trans_deviation_degrees']:.6f}°; "
                f"within 5°/10°/20°/30° = {ranking['periodic_omega_count_within_5_degrees_of_trans']}/"
                f"{ranking['periodic_omega_count_within_10_degrees_of_trans']}/"
                f"{ranking['periodic_omega_count_within_20_degrees_of_trans']}/"
                f"{ranking['periodic_omega_count_within_30_degrees_of_trans']}."
            )
    lines += ["", "## Endpoint-orientation observations", ""]
    for record in records:
        ranking = record["ranking"]
        if ranking.get("maximum_tangent_mismatch_degrees") is not None:
            lines.append(
                f"- `{record['source_record_id'][:12]}`: CYP/MEP tangent "
                f"{ranking['cyp_tangent_mismatch_degrees']:.6f}°/{ranking['mep_tangent_mismatch_degrees']:.6f}°; "
                f"N-H {ranking['cyp_nh_mismatch_degrees']:.6f}°/{ranking['mep_nh_mismatch_degrees']:.6f}°; "
                f"plane {ranking['cyp_plane_normal_mismatch_degrees']:.6f}°/{ranking['mep_plane_normal_mismatch_degrees']:.6f}°; "
                f"frame {ranking['cyp_frame_rotation_degrees']:.6f}°/{ranking['mep_frame_rotation_degrees']:.6f}°."
            )
    lines += ["", "## Pareto and clustering", "", f"- Pareto front: {summary['pareto']['front_size']} of {summary['pareto']['eligible_count']} complete records ({summary['pareto']['accepted_on_front']} source accepted; {summary['pareto']['rejected_on_front']} source rejected)."]
    for key, data in summary["clustering"].items(): lines.append(f"- {data['threshold_degrees']:g}°: {data['cluster_count']} clusters")
    lines += ["", "## Source-versus-deep findings", "", f"- Records with later defects unavailable after the original first failure: {len(summary['records_with_additional_later_defects'])}", f"- Original first failure remains the worst normalized defect: {summary['source_first_failure_remains_worst_count']}", f"- A later metric is worse than the original first-failure metric: {summary['later_metric_worse_count']}"]
    if summary.get("performance"):
        perf = summary["performance"]
        lines += ["", "## Performance", "", f"- Evaluator initialization: {perf['evaluator_initialization_seconds']:.6f} s", f"- Average deep evaluation per record: {perf['average_deep_evaluation_seconds']:.6f} s", f"- Total runtime: {perf['total_runtime_seconds']:.6f} s", f"- Force-field/topology state reused across records: {str(perf['force_field_and_topology_reused']).lower()}"]
    lines += ["", "## Interpretation limits", "", "Deep values are offline observations. Source metrics remain the only values known to production at decision time. Replay applies the unchanged threshold order to the complete deep metric set; it does not alter proposals, RNG use, transitions, gates, thresholds, duplicates, or acceptance. Wrapped-angle clusters are proximity groups, not physical basins.", ""]
    path.write_text("\n".join(lines), encoding="utf-8")


def deep_evaluate(rows: Sequence[Mapping[str, Any]], output_dir: os.PathLike, root: os.PathLike, workers: int = 1, evaluation_timestamp: Optional[str] = None) -> Dict[str, Any]:
    if workers < 1: raise DeepEvaluatorError("--workers must be at least 1")
    root_path = Path(root).resolve(); started = time.perf_counter(); init_started = time.perf_counter()
    # Fail the batch only if the binding itself cannot initialize.
    try:
        from pnab import bind  # noqa: F401
    except Exception as error:
        raise DeepEvaluatorError(f"Complete failure to initialize evaluator: {error}") from error
    initialization = time.perf_counter() - init_started
    repository_commit = _git(root_path, "rev-parse", "HEAD")
    repository_branch = _git(root_path, "branch", "--show-current")
    timestamp = evaluation_timestamp or _now()
    jobs = []
    for row in rows:
        model = _canonical_model(row["record"], row["manifest"])
        identity, hashes = _model_identity(model, root_path)
        jobs.append({**row, "model": model, "root": str(root_path), "input_hashes": hashes,
                     "repository_commit": repository_commit, "repository_branch": repository_branch,
                     "evaluator_commit": repository_commit, "evaluation_timestamp_utc": timestamp,
                     "enriched_record_id": enriched_record_id(row["record"], repository_commit, identity)})
    if workers == 1:
        records = [_evaluate_job(job) for job in jobs]
    else:
        with ProcessPoolExecutor(max_workers=workers) as executor:
            records = list(executor.map(_evaluate_job, jobs))
    elapsed = time.perf_counter() - started
    runtimes = [record["deep_evaluation"]["runtime_seconds"] for record in records]
    performance = {"evaluator_initialization_seconds": initialization,
                   "average_deep_evaluation_seconds": sum(runtimes) / len(runtimes) if runtimes else 0.0,
                   "total_runtime_seconds": elapsed,
                   "force_field_and_topology_reused": False,
                   "reuse_explanation": "The current deterministic binding constructs force-field and topology state per call; no unsafe optimization was introduced."}
    return _write_outputs(records, output_dir, performance)


def report_only(paths: Sequence[os.PathLike], output_dir: os.PathLike) -> Dict[str, Any]:
    return _write_outputs(load_enriched(paths), output_dir)


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Offline two-class deep evaluator and enriched-ledger reporter")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--deep-evaluate", action="store_true")
    mode.add_argument("--report-only", action="store_true")
    parser.add_argument("--ledger", action="append", default=[])
    parser.add_argument("--manifest", action="append", default=[])
    parser.add_argument("--enriched-ledger", action="append", default=[])
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--selection", choices=("all", "accepted", "rejected"), default="all")
    parser.add_argument("--failure-stage", action="append", default=[])
    parser.add_argument("--record-id", action="append", default=[])
    parser.add_argument("--near-miss-max-ratio", type=float)
    parser.add_argument("--top-n", type=int)
    parser.add_argument("--sort-field")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args(argv)
    try:
        if args.deep_evaluate:
            if not args.ledger: parser.error("--deep-evaluate requires --ledger")
            rows = load_source_ledgers(args.ledger, args.manifest)
            rows = select_records(rows, args.selection, args.failure_stage, args.record_id,
                                  args.near_miss_max_ratio, args.top_n, args.sort_field)
            deep_evaluate(rows, args.output_dir, Path(__file__).resolve().parent, args.workers)
        else:
            if not args.enriched_ledger: parser.error("--report-only requires --enriched-ledger")
            report_only(args.enriched_ledger, args.output_dir)
        return 0
    except (DeepEvaluatorError, OSError) as error:
        parser.exit(2, f"error: {error}\n")


if __name__ == "__main__":
    raise SystemExit(main())
