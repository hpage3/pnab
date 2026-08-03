"""Observational two-class candidate ledger capture, merge, and reporting.

The reporting functions in this module use only the Python standard library.
The compiled :mod:`pnab.bind` extension is imported lazily and only by
``run_two_class_monte_carlo`` when ledger capture is requested.

Schema ``two_class_candidate_ledger_v1`` records only the initial seed and
proposals that passed both class closure gates and reached the existing energy
evaluation path. Metric objects always contain ``evaluated``, ``value``,
``threshold``, ``margin``, and ``ratio``. Unavailable values, margins, and
ratios are JSON ``null``.
"""

from __future__ import annotations

import argparse
import copy
import csv
import dataclasses
import datetime as _datetime
import hashlib
import json
import math
import os
import platform
import shutil
import socket
import subprocess
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple


SCHEMA_VERSION = "two_class_candidate_ledger_v1"
DEFAULT_NEAR_MISS_TIERS = (1.02, 1.05, 1.10)
CLUSTER_THRESHOLDS_DEGREES = (2.0, 5.0, 10.0)
METRIC_NAMES = (
    "cyp_closure",
    "mep_closure",
    "maximum_class_closure",
    "cyp_seam_bond",
    "mep_seam_bond",
    "maximum_class_seam_bond",
    "cyp_seam_angle",
    "mep_seam_angle",
    "maximum_class_seam_angle",
    "torsion",
    "vdw",
    "total",
)
PARETO_OBJECTIVES = (
    "maximum_class_closure",
    "maximum_class_seam_bond",
    "maximum_class_seam_angle",
    "torsion",
    "vdw",
    "total",
)
PRODUCTION_FAILURE_ORDER = (
    "CYP_bond",
    "MEP_bond",
    "CYP_angle",
    "MEP_angle",
    "torsion",
    "VDW",
    "total",
    "none",
)


class LedgerError(ValueError):
    """Raised for an invalid or incompatible candidate ledger."""


@dataclasses.dataclass(frozen=True)
class LedgerOptions:
    """Opt-in controls for observational two-class ledger capture."""

    enabled: bool = False
    output_path: Optional[os.PathLike] = None
    run_id: Optional[str] = None
    source_platform: Optional[str] = None
    capture_periodic_seam_geometry: bool = False
    capture_endpoint_orientation_geometry: bool = False


def _canonical_json(value: Any) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def _sha256(path: Path) -> Optional[str]:
    try:
        digest = hashlib.sha256()
        with path.open("rb") as stream:
            for block in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(block)
        return digest.hexdigest()
    except (OSError, PermissionError):
        return None


def _run_command(arguments: Sequence[str], cwd: Optional[Path] = None) -> Optional[str]:
    try:
        return subprocess.run(
            list(arguments), cwd=str(cwd) if cwd else None, check=True,
            stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True,
        ).stdout.strip() or None
    except (OSError, subprocess.CalledProcessError):
        return None


def _repository_root(start: Path) -> Optional[Path]:
    value = _run_command(("git", "rev-parse", "--show-toplevel"), start)
    return Path(value).resolve() if value else None


def _relative_identifier(path: Optional[Path], root: Optional[Path]) -> Optional[str]:
    if path is None or root is None:
        return None
    try:
        return path.resolve().relative_to(root.resolve()).as_posix()
    except ValueError:
        return None


def _open_babel_metadata(binding_path: Path) -> Dict[str, Optional[str]]:
    library_path = None
    if platform.system() == "Linux":
        linked = _run_command(("ldd", str(binding_path)))
        if linked:
            for line in linked.splitlines():
                if "openbabel" in line.lower() and "=>" in line:
                    candidate = line.split("=>", 1)[1].strip().split(" ", 1)[0]
                    if candidate and candidate != "not":
                        library_path = str(Path(candidate).resolve())
                        break
    executable = shutil.which("obabel")
    if not executable and library_path:
        adjacent = Path(library_path).parent.parent / "bin" / "obabel"
        if adjacent.is_file():
            executable = str(adjacent)
    version = _run_command((executable, "-V")) if executable else None
    record = {
        "version": version,
        "library_path": library_path,
        "library_sha256": _sha256(Path(library_path)) if library_path else None,
    }


def collect_run_metadata(binding_path: os.PathLike, source_platform: str) -> Dict[str, Any]:
    """Collect portable provenance for one ledger-producing run."""

    binding = Path(binding_path).resolve()
    root = _repository_root(Path.cwd()) or _repository_root(binding.parent)
    babel = _open_babel_metadata(binding)
    babel_path = Path(babel["library_path"]) if babel["library_path"] else None
    return {
        "source_platform": source_platform,
        "host_name": socket.gethostname(),
        "operating_system": platform.platform(),
        "architecture": platform.machine(),
        "repository_url": _run_command(("git", "config", "--get", "remote.origin.url"), root),
        "git_branch": _run_command(("git", "branch", "--show-current"), root),
        "git_commit": _run_command(("git", "rev-parse", "HEAD"), root),
        "pnab_binding": {
            "path": str(binding),
            "repository_relative_path": _relative_identifier(binding, root),
            "sha256": _sha256(binding),
        },
        "open_babel": {
            **babel,
            "repository_relative_library_path": _relative_identifier(babel_path, root),
        },
    }


def wrapped_angular_difference(a: float, b: float) -> float:
    """Return the shortest component difference in degrees."""

    delta = abs((float(a) - float(b)) % 360.0)
    return min(delta, 360.0 - delta)


def wrap_signed_degrees(angle: float) -> float:
    """Wrap an angle to [-180, 180]."""

    wrapped = (float(angle) + 180.0) % 360.0 - 180.0
    return 180.0 if wrapped == -180.0 and float(angle) > 0.0 else wrapped


def trans_deviation_degrees(angle: float) -> float:
    """Return wrapped absolute deviation from peptide trans (±180°)."""

    wrapped = wrap_signed_degrees(angle)
    return min(abs(wrapped - 180.0), abs(wrapped + 180.0))


def circular_mean_degrees(angles: Sequence[float]) -> Optional[float]:
    """Return a signed circular mean, avoiding arithmetic averaging at ±180°."""

    if not angles:
        return None
    sine = sum(math.sin(math.radians(float(angle))) for angle in angles)
    cosine = sum(math.cos(math.radians(float(angle))) for angle in angles)
    return math.degrees(math.atan2(sine, cosine))


def maximum_wrapped_component_distance(a: Sequence[float], b: Sequence[float]) -> float:
    if len(a) != len(b):
        raise LedgerError("Angular vectors must have the same length")
    return max((wrapped_angular_difference(x, y) for x, y in zip(a, b)), default=0.0)


def _finite_or_none(value: Any, evaluated: bool = True) -> Optional[float]:
    if not evaluated or value is None:
        return None
    number = float(value)
    return number if math.isfinite(number) else None


def _metric(value: Any, threshold: float, evaluated: bool) -> Dict[str, Any]:
    observed = _finite_or_none(value, evaluated)
    was_evaluated = bool(evaluated)
    return {
        "evaluated": was_evaluated,
        "value": observed,
        "threshold": float(threshold),
        "margin": float(threshold) - observed if observed is not None else None,
        "ratio": observed / float(threshold) if observed is not None and threshold != 0 else None,
    }


def stable_record_id(
    run_id: str, proposal_step: int, requested_cyp: Sequence[float],
    requested_mep: Sequence[float], repository_commit: str, seed: int,
) -> str:
    """Content-derived proposal identity; vector matches alone never deduplicate."""

    identity = {
        "run_id": run_id,
        "proposal_step": int(proposal_step),
        "requested_cyp_vector_degrees": list(requested_cyp),
        "requested_mep_vector_degrees": list(requested_mep),
        "repository_commit": repository_commit,
        "seed": int(seed),
    }
    return hashlib.sha256(_canonical_json(identity).encode("utf-8")).hexdigest()


def _build_record(
    raw: Mapping[str, Any], *, run_id: str, source_metadata: Mapping[str, Any],
    runtime: Any, helical: Any, timestamp_utc: str,
    initial_vector: Sequence[float],
) -> Dict[str, Any]:
    requested_cyp = list(raw["requested_angles_degrees"]["CYP"])
    requested_mep = list(raw["requested_angles_degrees"]["MEP"])
    measured_cyp = list(raw["measured_angles_degrees"]["CYP"])
    measured_mep = list(raw["measured_angles_degrees"]["MEP"])
    closures = raw["closure_distances_angstrom"]
    energy = raw["energies"]
    available = raw["metric_availability"]
    thresholds = list(runtime.energy_filter)
    max_distance = float(runtime.max_distance)

    cyp_closure = _finite_or_none(closures["CYP"])
    mep_closure = _finite_or_none(closures["MEP"])
    maximum_closure = max(cyp_closure, mep_closure)

    cyp_bond = _finite_or_none(energy.get("CYP_bond_kcal_per_mol"), available["CYP_bond"])
    mep_bond = _finite_or_none(energy.get("MEP_bond_kcal_per_mol"), available["MEP_bond"])
    cyp_angle = _finite_or_none(energy.get("CYP_angle_kcal_per_mol"), available["CYP_angle"])
    mep_angle = _finite_or_none(energy.get("MEP_angle_kcal_per_mol"), available["MEP_angle"])
    maximum_bond = max(cyp_bond, mep_bond) if cyp_bond is not None and mep_bond is not None else None
    maximum_angle = max(cyp_angle, mep_angle) if cyp_angle is not None and mep_angle is not None else None

    metrics = {
        "cyp_closure": _metric(cyp_closure, max_distance, True),
        "mep_closure": _metric(mep_closure, max_distance, True),
        "maximum_class_closure": _metric(maximum_closure, max_distance, True),
        "cyp_seam_bond": _metric(cyp_bond, thresholds[0], available["CYP_bond"]),
        "mep_seam_bond": _metric(mep_bond, thresholds[0], available["MEP_bond"]),
        "maximum_class_seam_bond": _metric(
            maximum_bond, thresholds[0], available["CYP_bond"] and available["MEP_bond"]),
        "cyp_seam_angle": _metric(cyp_angle, thresholds[1], available["CYP_angle"]),
        "mep_seam_angle": _metric(mep_angle, thresholds[1], available["MEP_angle"]),
        "maximum_class_seam_angle": _metric(
            maximum_angle, thresholds[1], available["CYP_angle"] and available["MEP_angle"]),
        "torsion": _metric(energy.get("torsion_kcal_per_mol_per_nucleotide"), thresholds[2], available["torsion"]),
        "vdw": _metric(energy.get("vdw_kcal_per_mol_per_nucleotide"), thresholds[3], available["VDW"]),
        "total": _metric(energy.get("total_kcal_per_mol_per_nucleotide"), thresholds[4], available["total"]),
    }
    step = int(raw["proposal_index"])
    commit = source_metadata.get("git_commit") or "unknown"
    record_id = stable_record_id(run_id, step, requested_cyp, requested_mep, commit, runtime.seed)
    vector = requested_cyp + requested_mep
    accepted = bool(raw["accepted_under_current_rules"])
    stage = str(raw["first_failure_stage"])
    return {
        "schema_version": SCHEMA_VERSION,
        "record_id": record_id,
        "candidate_id": f"{run_id}:{'initial' if raw['initial_seed'] else f'proposal-{step}'}",
        "run_id": run_id,
        "source_platform": source_metadata["source_platform"],
        "host_name": source_metadata["host_name"],
        "operating_system": source_metadata["operating_system"],
        "architecture": source_metadata["architecture"],
        "repository_url": source_metadata.get("repository_url"),
        "git_branch": source_metadata.get("git_branch"),
        "git_commit": commit,
        "pnab_binding": dict(source_metadata["pnab_binding"]),
        "open_babel": dict(source_metadata["open_babel"]),
        "force_field": runtime.ff_type,
        "run_seed": int(runtime.seed),
        "proposal_step": step,
        "candidate_sequence_number": int(raw["candidate_sequence_number"]),
        "timestamp_utc": timestamp_utc,
        "initial_seed": bool(raw["initial_seed"]),
        "model": {
            "helical_rise_angstrom": float(helical.h_rise),
            "helical_twist_degrees": float(helical.h_twist),
            "chain_length": len(runtime.strand),
            "strand_assignment": ["CYP" if i % 2 == 0 else "MEP" for i, enabled in enumerate(runtime.build_strand) if enabled],
            "max_distance_threshold_angstrom": max_distance,
            "energy_thresholds": {
                "seam_bond_kcal_per_mol": float(thresholds[0]),
                "seam_angle_kcal_per_mol": float(thresholds[1]),
                "torsion_kcal_per_mol_per_nucleotide": float(thresholds[2]),
                "vdw_kcal_per_mol_per_nucleotide": float(thresholds[3]),
                "total_kcal_per_mol_per_nucleotide": float(thresholds[4]),
            },
        },
        "state": {
            "requested_cyp_vector_degrees": requested_cyp,
            "measured_cyp_vector_degrees": measured_cyp,
            "requested_mep_vector_degrees": requested_mep,
            "measured_mep_vector_degrees": measured_mep,
            "requested_eight_angle_vector_degrees": vector,
            "maximum_wrapped_component_distance_to_initial_seed_degrees":
                maximum_wrapped_component_distance(vector, initial_vector),
        },
        "metrics": metrics,
        "outcome": {
            "first_failure_stage": stage,
            "accepted_under_current_rules": accepted,
            "duplicate_under_current_production_rule": None,
            "reason": "accepted" if accepted else f"failed:{stage}",
            "duplicate_rule_reason": "not_applicable_to_two_class_monte_carlo",
        },
    }
    if "periodic_seam_geometry_evaluated" in raw:
        geometry = copy.deepcopy(raw.get("periodic_seam_geometry"))
        record["periodic_seam_geometry"] = {
            "evaluated": bool(raw["periodic_seam_geometry_evaluated"]),
            "value": geometry,
        }
    if "endpoint_orientation_geometry_evaluated" in raw:
        geometry = copy.deepcopy(raw.get("endpoint_orientation_geometry"))
        record["endpoint_orientation_geometry"] = {
            "evaluated": bool(raw["endpoint_orientation_geometry_evaluated"]),
            "value": geometry,
        }
    return record


def _ledger_path(output_path: os.PathLike) -> Path:
    path = Path(output_path)
    return path if path.suffix.lower() == ".jsonl" else path / "candidates.jsonl"


def _append_records(path: Path, records: Sequence[Mapping[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    existing_ids = set()
    if path.exists():
        for record in load_ledgers([path]):
            existing_ids.add(record["record_id"])
    pending = [record for record in records if record["record_id"] not in existing_ids]
    if pending:
        with path.open("a", encoding="utf-8", newline="\n") as stream:
            stream.writelines(_canonical_json(record) + "\n" for record in pending)


def run_two_class_monte_carlo(
    runtime: Any, backbone: Any, bases: Any, helical: Any,
    initial_cyp_angles: Sequence[float], initial_mep_angles: Sequence[float],
    output_prefix: str = "", ledger_options: Optional[LedgerOptions] = None,
) -> Mapping[str, Any]:
    """Run the existing opt-in search, optionally writing its observational ledger."""

    options = ledger_options or LedgerOptions()
    from pnab import bind  # Lazy: report-only use never imports the extension.

    if not options.enabled:
        return bind.run_two_class_monte_carlo(
            runtime, backbone, bases, helical, list(initial_cyp_angles),
            list(initial_mep_angles), output_prefix,
        )
    if not options.output_path or not options.run_id or not options.source_platform:
        raise LedgerError("Enabled ledger capture requires output_path, run_id, and source_platform")

    result = bind.run_two_class_monte_carlo(
        runtime, backbone, bases, helical, list(initial_cyp_angles),
        list(initial_mep_angles), output_prefix, True, False,
        options.capture_periodic_seam_geometry,
        False, options.capture_endpoint_orientation_geometry,
    )
    metadata = collect_run_metadata(bind.__file__, options.source_platform)
    captured = result.get("ledger_candidates", [])
    initial_vector = list(initial_cyp_angles) + list(initial_mep_angles)
    timestamp = _datetime.datetime.now(_datetime.timezone.utc).isoformat().replace("+00:00", "Z")
    records = [
        _build_record(
            raw, run_id=options.run_id, source_metadata=metadata,
            runtime=runtime, helical=helical, timestamp_utc=timestamp,
            initial_vector=initial_vector,
        )
        for raw in captured
    ]
    path = _ledger_path(options.output_path)
    _append_records(path, records)
    build_reports([path], path.parent)
    return result


def validate_record(record: Mapping[str, Any], source: str = "ledger") -> None:
    version = record.get("schema_version")
    if version != SCHEMA_VERSION:
        raise LedgerError(
            f"Incompatible ledger schema in {source}: expected {SCHEMA_VERSION!r}, got {version!r}"
        )
    required = (
        "record_id", "candidate_id", "run_id", "source_platform", "host_name",
        "operating_system", "architecture", "git_commit", "run_seed",
        "proposal_step", "candidate_sequence_number", "timestamp_utc",
        "initial_seed", "pnab_binding", "open_babel", "model", "state",
        "metrics", "outcome",
    )
    missing = [name for name in required if name not in record]
    if missing:
        raise LedgerError(f"Missing required fields in {source}: {', '.join(missing)}")
    metrics = record["metrics"]
    missing_metrics = [name for name in METRIC_NAMES if name not in metrics]
    if missing_metrics:
        raise LedgerError(f"Missing required metrics in {source}: {', '.join(missing_metrics)}")
    for name in METRIC_NAMES:
        metric = metrics[name]
        for field in ("evaluated", "value", "threshold", "margin", "ratio"):
            if field not in metric:
                raise LedgerError(f"Metric {name!r} lacks {field!r} in {source}")
        if not metric["evaluated"] and any(metric[field] is not None for field in ("value", "margin", "ratio")):
            raise LedgerError(f"Unavailable metric {name!r} must use null value, margin, and ratio in {source}")
    geometry = record.get("periodic_seam_geometry")
    if geometry is not None:
        if "evaluated" not in geometry or "value" not in geometry:
            raise LedgerError(f"Optional periodic_seam_geometry lacks evaluated/value in {source}")
        if not geometry["evaluated"] and geometry["value"] is not None:
            raise LedgerError(f"Unevaluated periodic_seam_geometry must use null value in {source}")
    orientation = record.get("endpoint_orientation_geometry")
    if orientation is not None:
        if "evaluated" not in orientation or "value" not in orientation:
            raise LedgerError(f"Optional endpoint_orientation_geometry lacks evaluated/value in {source}")
        if not orientation["evaluated"] and orientation["value"] is not None:
            raise LedgerError(f"Unevaluated endpoint_orientation_geometry must use null value in {source}")


def load_ledgers(paths: Iterable[os.PathLike]) -> List[Dict[str, Any]]:
    """Load, validate, exactly deduplicate, and deterministically sort ledgers."""

    by_id: Dict[str, Dict[str, Any]] = {}
    canonical: Dict[str, str] = {}
    for supplied in paths:
        path = Path(supplied)
        with path.open("r", encoding="utf-8") as stream:
            for line_number, line in enumerate(stream, 1):
                if not line.strip():
                    continue
                try:
                    record = json.loads(line)
                except json.JSONDecodeError as error:
                    raise LedgerError(f"Invalid JSON in {path}:{line_number}: {error}") from error
                source = f"{path}:{line_number}"
                validate_record(record, source)
                record_id = record["record_id"]
                payload = _canonical_json(record)
                if record_id in by_id and canonical[record_id] != payload:
                    raise LedgerError(f"Record ID collision with differing content: {record_id}")
                by_id[record_id] = record
                canonical[record_id] = payload
    return sorted(
        by_id.values(),
        key=lambda record: (record["run_id"], int(record["proposal_step"]), record["record_id"]),
    )


def classify_near_miss(record: Mapping[str, Any], tiers: Sequence[float] = DEFAULT_NEAR_MISS_TIERS) -> Optional[str]:
    """Classify an observational near miss without affecting acceptance."""

    if len(tiers) != 3 or not (0 < tiers[0] < tiers[1] < tiers[2]):
        raise LedgerError("Near-miss tiers must contain three strictly increasing positive ratios")
    if record["outcome"]["accepted_under_current_rules"]:
        return None
    if record["metrics"]["cyp_closure"]["ratio"] > 1 or record["metrics"]["mep_closure"]["ratio"] > 1:
        return None
    failures = [
        metric["ratio"] for name, metric in record["metrics"].items()
        if name not in ("cyp_closure", "mep_closure", "maximum_class_closure")
        and metric["evaluated"] and metric["ratio"] is not None and metric["ratio"] > 1
        and not name.startswith("maximum_class_")
    ]
    if len(failures) != 1 or failures[0] > tiers[2]:
        return None
    ratio = failures[0]
    if ratio <= tiers[0]:
        return f"<= {tiers[0]:g}"
    if ratio <= tiers[1]:
        return f"> {tiers[0]:g} and <= {tiers[1]:g}"
    return f"> {tiers[1]:g} and <= {tiers[2]:g}"


def _rankings(records: Sequence[Mapping[str, Any]]) -> Dict[str, Any]:
    rows = []
    for record in records:
        ratios = [metric["ratio"] for metric in record["metrics"].values() if metric["ratio"] is not None]
        margins = [metric["margin"] for metric in record["metrics"].values() if metric["margin"] is not None]
        rows.append({
            "candidate_id": record["candidate_id"],
            "record_id": record["record_id"],
            "accepted": record["outcome"]["accepted_under_current_rules"],
            "worst_ratio": max(ratios) if ratios else None,
            "minimum_margin": min(margins) if margins else None,
        })
    groups = {}
    for accepted, label in ((True, "accepted"), (False, "rejected")):
        subset = [row for row in rows if row["accepted"] is accepted]
        groups[label] = {
            "by_worst_ratio": sorted(subset, key=lambda row: (math.inf if row["worst_ratio"] is None else row["worst_ratio"], row["candidate_id"])),
            "by_minimum_margin": sorted(
                subset,
                key=lambda row: (
                    row["minimum_margin"] is None,
                    -(row["minimum_margin"] if row["minimum_margin"] is not None else 0.0),
                    row["candidate_id"],
                ),
            ),
        }
    return groups


def _pareto_group(records: Sequence[Mapping[str, Any]]) -> Dict[str, Any]:
    eligible = [
        record for record in records
        if all(record["metrics"][name]["ratio"] is not None for name in PARETO_OBJECTIVES)
    ]
    result = []
    for candidate in eligible:
        values = [candidate["metrics"][name]["ratio"] for name in PARETO_OBJECTIVES]
        dominance_count = 0
        dominated_count = 0
        for other in eligible:
            if other is candidate:
                continue
            other_values = [other["metrics"][name]["ratio"] for name in PARETO_OBJECTIVES]
            if all(a <= b for a, b in zip(other_values, values)) and any(a < b for a, b in zip(other_values, values)):
                dominance_count += 1
            if all(a <= b for a, b in zip(values, other_values)) and any(a < b for a, b in zip(values, other_values)):
                dominated_count += 1
        result.append({
            "candidate_id": candidate["candidate_id"],
            "record_id": candidate["record_id"],
            "pareto_front_member": dominance_count == 0,
            "dominance_count": dominance_count,
            "number_of_candidates_dominated": dominated_count,
            "objectives": dict(zip(PARETO_OBJECTIVES, values)),
        })
    result.sort(key=lambda row: row["candidate_id"])
    return {
        "eligible_count": len(eligible),
        "pareto_front_size": sum(row["pareto_front_member"] for row in result),
        "candidates": result,
    }


def pareto_analysis(records: Sequence[Mapping[str, Any]]) -> Dict[str, Any]:
    return {
        "objectives": list(PARETO_OBJECTIVES),
        "accepted": _pareto_group([r for r in records if r["outcome"]["accepted_under_current_rules"]]),
        "rejected": _pareto_group([r for r in records if not r["outcome"]["accepted_under_current_rules"]]),
    }


def _components(records: Sequence[Mapping[str, Any]], threshold: float) -> List[List[int]]:
    adjacency = [[] for _ in records]
    vectors = [record["state"]["requested_eight_angle_vector_degrees"] for record in records]
    for left in range(len(records)):
        for right in range(left + 1, len(records)):
            if maximum_wrapped_component_distance(vectors[left], vectors[right]) <= threshold:
                adjacency[left].append(right)
                adjacency[right].append(left)
    seen = set()
    result = []
    for start in range(len(records)):
        if start in seen:
            continue
        stack = [start]
        component = []
        seen.add(start)
        while stack:
            index = stack.pop()
            component.append(index)
            for neighbor in adjacency[index]:
                if neighbor not in seen:
                    seen.add(neighbor)
                    stack.append(neighbor)
        result.append(sorted(component, key=lambda i: records[i]["candidate_id"]))
    return sorted(result, key=lambda component: records[component[0]]["candidate_id"])


def clustering_analysis(records: Sequence[Mapping[str, Any]]) -> Dict[str, Any]:
    output = {}
    for threshold in CLUSTER_THRESHOLDS_DEGREES:
        components = _components(records, threshold)
        assignments = []
        for component in components:
            identifiers = sorted(records[index]["candidate_id"] for index in component)
            cluster_id = identifiers[0]
            for index in component:
                assignments.append({
                    "candidate_id": records[index]["candidate_id"],
                    "record_id": records[index]["record_id"],
                    "cluster_id": cluster_id,
                    "cluster_size": len(component),
                    "representative_candidate": cluster_id,
                })
        exact_components = _components(records, 0.0)
        exact_duplicates = [
            sorted(records[index]["candidate_id"] for index in component)
            for component in exact_components if len(component) > 1
        ]
        key = f"{int(threshold)}_degrees"
        output[key] = {
            "threshold_degrees": threshold,
            "cluster_count": len(components),
            "singleton_count": sum(len(component) == 1 for component in components),
            "largest_cluster_size": max((len(component) for component in components), default=0),
            "exact_duplicate_families": exact_duplicates,
            "assignments": sorted(assignments, key=lambda row: row["candidate_id"]),
        }
    return output


def summarize(records: Sequence[Mapping[str, Any]], near_miss_tiers: Sequence[float] = DEFAULT_NEAR_MISS_TIERS) -> Dict[str, Any]:
    near_miss_counts = {f"<= {near_miss_tiers[0]:g}": 0,
                        f"> {near_miss_tiers[0]:g} and <= {near_miss_tiers[1]:g}": 0,
                        f"> {near_miss_tiers[1]:g} and <= {near_miss_tiers[2]:g}": 0}
    first_failures: Dict[str, int] = {}
    near_miss_assignments = []
    for record in records:
        stage = record["outcome"]["first_failure_stage"]
        first_failures[stage] = first_failures.get(stage, 0) + 1
        tier = classify_near_miss(record, near_miss_tiers)
        if tier:
            near_miss_counts[tier] += 1
            near_miss_assignments.append({"candidate_id": record["candidate_id"], "tier": tier})
    pareto = pareto_analysis(records)
    clustering = clustering_analysis(records)
    return {
        "schema_version": SCHEMA_VERSION,
        "candidate_count": len(records),
        "accepted_count": sum(record["outcome"]["accepted_under_current_rules"] for record in records),
        "rejected_count": sum(not record["outcome"]["accepted_under_current_rules"] for record in records),
        "first_failure_counts": dict(sorted(first_failures.items())),
        "near_miss_tiers": list(near_miss_tiers),
        "near_miss_counts": near_miss_counts,
        "near_miss_assignments": sorted(near_miss_assignments, key=lambda row: row["candidate_id"]),
        "rankings": _rankings(records),
        "pareto": pareto,
        "clustering": clustering,
    }


def _flatten(prefix: str, value: Any, output: Dict[str, Any]) -> None:
    if isinstance(value, Mapping):
        for key in sorted(value):
            _flatten(f"{prefix}.{key}" if prefix else key, value[key], output)
    elif isinstance(value, list):
        output[prefix] = _canonical_json(value)
    else:
        output[prefix] = value


def _write_csv(records: Sequence[Mapping[str, Any]], path: Path, summary: Mapping[str, Any]) -> None:
    rows = []
    rank_by_id = {}
    for group in summary["rankings"].values():
        for row in group["by_worst_ratio"]:
            rank_by_id[row["record_id"]] = row
    clusters = {
        key: {row["record_id"]: row["cluster_id"] for row in value["assignments"]}
        for key, value in summary["clustering"].items()
    }
    near_miss = {row["candidate_id"]: row["tier"] for row in summary["near_miss_assignments"]}
    for record in records:
        flat: Dict[str, Any] = {}
        _flatten("", record, flat)
        rank = rank_by_id[record["record_id"]]
        flat["reporting.worst_ratio"] = rank["worst_ratio"]
        flat["reporting.minimum_margin"] = rank["minimum_margin"]
        flat["reporting.near_miss_tier"] = near_miss.get(record["candidate_id"])
        for key in sorted(clusters):
            flat[f"reporting.cluster_id_{key}"] = clusters[key][record["record_id"]]
        rows.append(flat)
    fields = sorted({field for row in rows for field in row})
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def _write_markdown(records: Sequence[Mapping[str, Any]], summary: Mapping[str, Any], path: Path) -> None:
    lines = [
        "# Observational Two-Class Candidate Ledger Report", "",
        f"- Schema: `{SCHEMA_VERSION}`",
        f"- Candidates passing both closure gates and reaching energy evaluation: {len(records)}",
        f"- Accepted: {summary['accepted_count']}",
        f"- Rejected: {summary['rejected_count']}", "",
        "## First-failure counts", "",
        "| Stage | Count |", "|---|---:|",
    ]
    lines.extend(f"| `{stage}` | {count} |" for stage, count in summary["first_failure_counts"].items())
    lines.extend(["", "## Near misses", "", "| Tier | Count |", "|---|---:|"])
    lines.extend(f"| {tier} | {count} |" for tier, count in summary["near_miss_counts"].items())
    lines.extend(["", "## Pareto analysis", ""])
    for group in ("accepted", "rejected"):
        data = summary["pareto"][group]
        lines.append(f"- {group.capitalize()}: {data['pareto_front_size']} front members among {data['eligible_count']} eligible candidates")
    lines.extend(["", "## Requested-torsion clustering", "", "| Threshold | Clusters | Singletons | Largest cluster |", "|---:|---:|---:|---:|"])
    for key, data in summary["clustering"].items():
        lines.append(f"| {data['threshold_degrees']:g}° | {data['cluster_count']} | {data['singleton_count']} | {data['largest_cluster_size']} |")
    lines.extend([
        "", "## Interpretation limits", "",
        "This ledger and every ranking, Pareto, near-miss, and clustering result are observational. They do not alter proposal generation, Monte Carlo transitions, closure or energy gates, threshold values, first-failure ordering, duplicate handling, or acceptance decisions. Connected torsion families are proximity clusters, not separate physical basins.", "",
    ])
    path.write_text("\n".join(lines), encoding="utf-8")


def build_reports(
    ledger_paths: Sequence[os.PathLike], output_dir: os.PathLike,
    near_miss_tiers: Sequence[float] = DEFAULT_NEAR_MISS_TIERS,
) -> Dict[str, Any]:
    """Merge ledgers and regenerate portable ledger, CSV, JSON, and Markdown views."""

    paths = [Path(path).resolve() for path in ledger_paths]
    records = load_ledgers(paths)
    destination = Path(output_dir)
    destination.mkdir(parents=True, exist_ok=True)
    ledger_output = (destination / "candidates.jsonl").resolve()
    if not (len(paths) == 1 and paths[0] == ledger_output):
        with ledger_output.open("w", encoding="utf-8", newline="\n") as stream:
            stream.writelines(_canonical_json(record) + "\n" for record in records)
    summary = summarize(records, near_miss_tiers)
    summary_path = destination / "ranking_summary.json"
    summary_path.write_text(_canonical_json(summary) + "\n", encoding="utf-8")
    _write_csv(records, destination / "candidates.csv", summary)
    _write_markdown(records, summary, destination / "report.md")
    runs = {}
    for record in records:
        runs.setdefault(record["run_id"], {
            "run_id": record["run_id"], "source_platform": record["source_platform"],
            "host_name": record["host_name"], "operating_system": record["operating_system"],
            "architecture": record["architecture"], "git_commit": record["git_commit"],
            "run_seed": record["run_seed"], "pnab_binding": record["pnab_binding"],
            "open_babel": record["open_babel"],
        })
    manifest = {
        "schema_version": SCHEMA_VERSION,
        "record_count": len(records),
        "source_runs": [runs[key] for key in sorted(runs)],
        "artifacts": {},
    }
    repository_root = _repository_root(destination.resolve())
    for name, artifact in (
        ("ledger", ledger_output), ("csv", destination / "candidates.csv"),
        ("ranking_summary", summary_path), ("report", destination / "report.md"),
    ):
        manifest["artifacts"][name] = {
            "output_directory_relative_path": artifact.name,
            "repository_relative_path": _relative_identifier(artifact, repository_root),
            "sha256": _sha256(artifact),
        }
    (destination / "run_manifest.json").write_text(_canonical_json(manifest) + "\n", encoding="utf-8")
    return summary


def _parse_tiers(value: str) -> Tuple[float, float, float]:
    try:
        tiers = tuple(float(item) for item in value.split(","))
    except ValueError as error:
        raise argparse.ArgumentTypeError("near-miss tiers must be comma-separated numbers") from error
    if len(tiers) != 3 or not (0 < tiers[0] < tiers[1] < tiers[2]):
        raise argparse.ArgumentTypeError("near-miss tiers must be three strictly increasing positive numbers")
    return tiers  # type: ignore[return-value]


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Merge and report observational two-class candidate ledgers")
    parser.add_argument("--ledger", action="append", required=True, help="Input JSON Lines ledger; repeat to merge")
    parser.add_argument("--output-dir", required=True, help="Directory for merged ledger and reports")
    parser.add_argument("--near-miss-tiers", type=_parse_tiers, default=DEFAULT_NEAR_MISS_TIERS,
                        help="Three observational ratio cutoffs (default: 1.02,1.05,1.10)")
    arguments = parser.parse_args(argv)
    build_reports(arguments.ledger, arguments.output_dir, arguments.near_miss_tiers)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
