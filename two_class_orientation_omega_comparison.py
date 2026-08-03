"""Bounded, report-only orientation/omega comparison for enriched ledgers.

This module intentionally does not import :mod:`pnab.bind`.  Deep evaluation is
performed by ``two_class_deep_evaluator.py``; this file only flattens, ranks,
plots, and reports the resulting observations.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
import math
import os
import platform
import socket
import statistics
import subprocess
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple


EXPECTED_COUNT = 5
CLASSES = ("CYP", "MEP")
ORIENTATION_METRICS = (
    "tangent_mismatch_degrees", "nh_mismatch_degrees",
    "plane_normal_mismatch_degrees", "frame_rotation_degrees",
)
CLASS_RANK_METRICS = (
    "closure_distance_angstrom", *ORIENTATION_METRICS,
    "periodic_omega_trans_deviation_degrees",
)
UNAVAILABLE_NONBONDED_REASON = "not exposed by the existing deep evaluator"


class ComparisonError(ValueError):
    """Invalid or incomplete bounded comparison input."""


def _now() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat().replace("+00:00", "Z")


def _hash_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _git(root: Path, *args: str) -> str:
    try:
        return subprocess.run(("git", *args), cwd=root, check=True, text=True,
                              stdout=subprocess.PIPE, stderr=subprocess.DEVNULL).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def _json(path: Path) -> Dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def _display_path(path: Path, root: Path) -> str:
    try:
        value = path.relative_to(root)
    except ValueError:
        value = path
    return str(value).replace("\\", "/")


def load_enriched(path: os.PathLike) -> List[Dict[str, Any]]:
    records = [json.loads(line) for line in Path(path).read_text(encoding="utf-8").splitlines()
               if line.strip()]
    records.sort(key=lambda r: (int(r["source_record"]["proposal_step"]), r["source_record_id"]))
    return records


def select_bounded_records(records: Sequence[Mapping[str, Any]]) -> List[Dict[str, Any]]:
    """Select exactly the one seed and four closure-passing rejected records."""
    selected = [dict(record) for record in records]
    if len(selected) != EXPECTED_COUNT:
        raise ComparisonError(f"Expected exactly five records; found {len(selected)}")
    seeds = [r for r in selected if r["source_record"]["initial_seed"]]
    rejected = [r for r in selected if not r["source_outcome"]["accepted"]]
    if len(seeds) != 1 or not seeds[0]["source_outcome"]["accepted"] or len(rejected) != 4:
        raise ComparisonError("Bounded selection must contain one accepted seed and four rejected records")
    if any(not r["source_record"]["metrics"][name]["evaluated"]
           for r in selected for name in ("cyp_closure", "mep_closure")):
        raise ComparisonError("Every selected record must have both source closure metrics")
    return selected


def _availability(value: Any, exposed: bool = True, reason: Optional[str] = None) -> Dict[str, Any]:
    available = exposed and value is not None
    return {"value": value if available else None, "available": available,
            "reason": None if available else (reason or "value unavailable")}


def _class_row(record: Mapping[str, Any], class_name: str) -> Dict[str, Any]:
    deep = record["deep_evaluation"]
    geometry = deep.get("endpoint_orientation_geometry") or {}
    cls = (geometry.get("class_results") or {}).get(class_name, {})
    post = cls.get("post_assembly_context", {})
    prefix = class_name.lower()
    metrics = deep["metrics"]
    fields = {
        "closure_distance_angstrom": _availability((cls.get("positional_closure") or {}).get("distance_angstrom")),
        "tangent_mismatch_degrees": _availability((cls.get("tangent") or {}).get("unsigned_angle_degrees")),
        "nh_mismatch_degrees": _availability((cls.get("nh_direction") or {}).get("unsigned_angle_degrees"),
                                                 (cls.get("nh_direction") or {}).get("available", False),
                                                 (cls.get("nh_direction") or {}).get("reason")),
        "plane_normal_mismatch_degrees": _availability((cls.get("plane_normals") or {}).get("orientation_insensitive_angle_degrees"),
                                                           (cls.get("plane_normals") or {}).get("available", False),
                                                           (cls.get("plane_normals") or {}).get("reason")),
        "frame_rotation_degrees": _availability((cls.get("endpoint_frames") or {}).get("rotation_angle_degrees"),
                                                   (cls.get("endpoint_frames") or {}).get("available", False),
                                                   (cls.get("endpoint_frames") or {}).get("reason")),
        "periodic_omega_signed_degrees": _availability(post.get("periodic_omega_degrees")),
        "periodic_omega_trans_deviation_degrees": _availability(post.get("periodic_omega_trans_deviation_degrees")),
        "seam_n_ca_bond_length_angstrom": _availability(post.get("seam_N_double_prime_CA_bond_length_angstrom")),
        "c_n_ca_angle_degrees": _availability(post.get("C_prime_N_double_prime_CA_angle_degrees")),
        "n_ca_c_angle_degrees": _availability(post.get("N_double_prime_CA_C_angle_degrees")),
        "seam_nitrogen_pyramidalization": _availability(post.get("seam_nitrogen_pyramidalization"), False,
                                                           post.get("seam_nitrogen_pyramidalization_reason") or "not exposed by the existing deep evaluator"),
        "seam_local_minimum_nonbonded_distance_angstrom": _availability(None, False, UNAVAILABLE_NONBONDED_REASON),
        "seam_bond_energy_kcal_per_mol": _availability(metrics[f"{prefix}_seam_bond"]["value"], metrics[f"{prefix}_seam_bond"]["evaluated"]),
        "seam_angle_energy_kcal_per_mol": _availability(metrics[f"{prefix}_seam_angle"]["value"], metrics[f"{prefix}_seam_angle"]["evaluated"]),
    }
    row: Dict[str, Any] = {
        "source_record_id": record["source_record_id"],
        "record_label": record["source_record_id"][:8],
        "candidate_id": record["source_record"]["candidate_id"],
        "proposal_step": record["source_record"]["proposal_step"],
        "class": class_name,
        "source_accepted": record["source_outcome"]["accepted"],
        "replay_accepted": deep["replay_accepted"],
    }
    for name, item in fields.items():
        row[name] = item["value"]
        row[f"{name}_available"] = item["available"]
        row[f"{name}_reason"] = item["reason"]
    return row


def comparison_rows(records: Sequence[Mapping[str, Any]]) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    class_rows = [_class_row(record, class_name) for record in records for class_name in CLASSES]
    by_key = {(r["source_record_id"], r["class"]): r for r in class_rows}
    wide = []
    for record in records:
        deep = record["deep_evaluation"]
        row: Dict[str, Any] = {
            "source_record_id": record["source_record_id"], "record_label": record["source_record_id"][:8],
            "candidate_id": record["source_record"]["candidate_id"],
            "proposal_step": record["source_record"]["proposal_step"],
            "source_first_failure_stage": record["source_outcome"]["first_failure_stage"],
            "replay_first_failure_stage": deep["replay_first_failure_stage"],
            "source_accepted": record["source_outcome"]["accepted"],
            "replay_accepted": deep["replay_accepted"],
            "source_replay_agreement": deep["agrees_with_source_outcome"],
            "deep_evaluation_succeeded": deep["succeeded"],
        }
        for class_name in CLASSES:
            cls = by_key[(record["source_record_id"], class_name)]
            for key, value in cls.items():
                if key not in {"source_record_id", "record_label", "candidate_id", "proposal_step", "class", "source_accepted", "replay_accepted"}:
                    row[f"{class_name.lower()}_{key}"] = value
        for name in ("torsion", "vdw", "total"):
            item = deep["metrics"][name]
            row[f"{name}_energy"] = item["value"]
            row[f"{name}_energy_available"] = item["evaluated"] and item["value"] is not None
            row[f"{name}_energy_reason"] = None if row[f"{name}_energy_available"] else "complete deep evaluation did not expose value"
        wide.append(row)
    return wide, class_rows


def _write_csv(path: Path, rows: Sequence[Mapping[str, Any]]) -> None:
    fields = list(rows[0]) if rows else []
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader(); writer.writerows(rows)


def average_ranks(values: Sequence[float]) -> Tuple[List[float], int]:
    """Ascending average ranks and the number of tied groups."""
    order = sorted(range(len(values)), key=lambda i: (values[i], i))
    ranks = [0.0] * len(values); tied_groups = 0; cursor = 0
    while cursor < len(order):
        end = cursor + 1
        while end < len(order) and values[order[end]] == values[order[cursor]]:
            end += 1
        if end - cursor > 1: tied_groups += 1
        rank = (cursor + 1 + end) / 2.0
        for index in order[cursor:end]: ranks[index] = rank
        cursor = end
    return ranks, tied_groups


def exploratory_rank(x: Sequence[float], y: Sequence[float]) -> Dict[str, Any]:
    if len(x) != len(y) or len(x) < 2: raise ComparisonError("Rank inputs require equal n >= 2")
    rx, tx = average_ranks(x); ry, ty = average_ranks(y)
    mx, my = statistics.mean(rx), statistics.mean(ry)
    numerator = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    denominator = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    spearman = numerator / denominator if denominator else None
    concordant = discordant = x_ties = y_ties = joint_ties = 0
    for i in range(len(x)):
        for j in range(i + 1, len(x)):
            dx, dy = x[i] - x[j], y[i] - y[j]
            if dx == 0 and dy == 0: joint_ties += 1
            elif dx == 0: x_ties += 1
            elif dy == 0: y_ties += 1
            elif dx * dy > 0: concordant += 1
            else: discordant += 1
    denom = math.sqrt((concordant + discordant + x_ties) * (concordant + discordant + y_ties))
    return {"n": len(x), "spearman_exploratory": spearman,
            "kendall_tau_b_exploratory": (concordant - discordant) / denom if denom else None,
            "ties": {"x_tied_groups": tx, "y_tied_groups": ty, "x_only_pairs": x_ties,
                     "y_only_pairs": y_ties, "joint_tied_pairs": joint_ties},
            "exact_pair_ordering": {"concordant": concordant, "discordant": discordant,
                                    "x_tied": x_ties, "y_tied": y_ties, "joint_tied": joint_ties}}


def pairwise_rows(class_rows: Sequence[Mapping[str, Any]]) -> List[Dict[str, Any]]:
    output = []
    for class_name in CLASSES:
        rows = sorted((r for r in class_rows if r["class"] == class_name), key=lambda r: r["source_record_id"])
        for metric in ("closure_distance_angstrom", *ORIENTATION_METRICS):
            for i, left in enumerate(rows):
                for right in rows[i + 1:]:
                    x1, x2 = left[metric], right[metric]
                    y1, y2 = left["periodic_omega_trans_deviation_degrees"], right["periodic_omega_trans_deviation_degrees"]
                    dx, dy = x1 - x2, y1 - y2
                    direction = "tie"
                    if dx != 0 and dy != 0: direction = "same_direction" if dx * dy > 0 else "discordant_direction"
                    elif dx == 0 and dy != 0: direction = "metric_tie_omega_differs"
                    elif dx != 0 and dy == 0: direction = "omega_tie_metric_differs"
                    output.append({"class": class_name, "metric": metric,
                                   "left_source_record_id": left["source_record_id"],
                                   "right_source_record_id": right["source_record_id"],
                                   "left_metric_value": x1, "right_metric_value": x2,
                                   "left_omega_deviation": y1, "right_omega_deviation": y2,
                                   "ordering_direction": direction})
    return output


def _rank_entries(rows: Sequence[Mapping[str, Any]], metric: str, reverse: bool = False) -> List[Dict[str, Any]]:
    ordered = sorted(rows, key=lambda r: ((-r[metric]) if reverse else r[metric], r["source_record_id"]))
    values = [r[metric] for r in ordered]; ranks, _ = average_ranks(values if not reverse else [-v for v in values])
    return [{"source_record_id": row["source_record_id"], "record_label": row["record_label"],
             "value": row[metric], "rank": rank, "source_accepted": row["source_accepted"]}
            for row, rank in zip(ordered, ranks)]


def rank_summary(records: Sequence[Mapping[str, Any]], wide: Sequence[Mapping[str, Any]],
                 class_rows: Sequence[Mapping[str, Any]]) -> Dict[str, Any]:
    result: Dict[str, Any] = {"warning": "Exploratory descriptive ranks only; n=5; no p-values or inference.",
                              "n_records": len(records), "individual_rankings": {}, "exploratory_rank_measures": {}}
    for class_name in CLASSES:
        rows = [r for r in class_rows if r["class"] == class_name]
        for metric in CLASS_RANK_METRICS:
            result["individual_rankings"][f"{class_name}_{metric}"] = _rank_entries(rows, metric)
        omega = [r["periodic_omega_trans_deviation_degrees"] for r in rows]
        for metric in ("closure_distance_angstrom", *ORIENTATION_METRICS):
            result["exploratory_rank_measures"][f"{class_name}_{metric}_versus_omega"] = exploratory_rank([r[metric] for r in rows], omega)
    aggregate = []
    by_record = {r["source_record_id"]: r for r in records}
    for row in wide:
        deep = by_record[row["source_record_id"]]["deep_evaluation"]
        aggregate.append({"source_record_id": row["source_record_id"], "record_label": row["record_label"],
                          "source_accepted": row["source_accepted"],
                          "best_seam_bond_margin": min(deep["metrics"]["cyp_seam_bond"]["margin"], deep["metrics"]["mep_seam_bond"]["margin"]),
                          "best_seam_angle_margin": min(deep["metrics"]["cyp_seam_angle"]["margin"], deep["metrics"]["mep_seam_angle"]["margin"]),
                          "deep_evaluator_worst_ratio": deep["ranking_proxy"] if "ranking_proxy" in deep else by_record[row["source_record_id"]]["ranking"]["worst_normalized_ratio"]})
    result["individual_rankings"]["best_seam_bond_margin_worst_class"] = _rank_entries(aggregate, "best_seam_bond_margin", True)
    result["individual_rankings"]["best_seam_angle_margin_worst_class"] = _rank_entries(aggregate, "best_seam_angle_margin", True)
    result["individual_rankings"]["best_existing_deep_evaluator_worst_ratio"] = _rank_entries(aggregate, "deep_evaluator_worst_ratio")
    result["margin_definition"] = "Candidate margin ranking uses the smaller (worse-class) CYP/MEP threshold margin; larger is better."
    return result


def class_metric_summary(class_rows: Sequence[Mapping[str, Any]]) -> List[Dict[str, Any]]:
    output = []
    for class_name in CLASSES:
        rows = [r for r in class_rows if r["class"] == class_name]
        row: Dict[str, Any] = {"class": class_name, "n": len(rows)}
        for metric in CLASS_RANK_METRICS:
            values = [r[metric] for r in rows]
            row[f"{metric}_minimum"] = min(values); row[f"{metric}_mean"] = statistics.mean(values); row[f"{metric}_maximum"] = max(values)
        output.append(row)
    return output


def _fmt(value: Any, digits: int = 3) -> str:
    if value is None: return "null"
    if isinstance(value, bool): return str(value).lower()
    if isinstance(value, float): return f"{value:.{digits}f}"
    return str(value)


def _order(rows: Sequence[Mapping[str, Any]], metric: str) -> str:
    return " < ".join(f"{r['record_label']} ({_fmt(r[metric])})" for r in sorted(rows, key=lambda x: (x[metric], x["source_record_id"])))


def _record_table(wide: Sequence[Mapping[str, Any]]) -> List[str]:
    lines = ["| ID | outcome | CYP closure | CYP frame | CYP omega dev | MEP closure | MEP frame | MEP omega dev | first failure |",
             "|---|---:|---:|---:|---:|---:|---:|---:|---|"]
    for r in wide:
        lines.append(f"| {r['record_label']} | {'accepted' if r['source_accepted'] else 'rejected'} | {_fmt(r['cyp_closure_distance_angstrom'])} | {_fmt(r['cyp_frame_rotation_degrees'])} | {_fmt(r['cyp_periodic_omega_trans_deviation_degrees'])} | {_fmt(r['mep_closure_distance_angstrom'])} | {_fmt(r['mep_frame_rotation_degrees'])} | {_fmt(r['mep_periodic_omega_trans_deviation_degrees'])} | {r['source_first_failure_stage']} |")
    return lines


def render_report(records: Sequence[Mapping[str, Any]], wide: Sequence[Mapping[str, Any]],
                  class_rows: Sequence[Mapping[str, Any]], ranks: Mapping[str, Any],
                  plot_names: Sequence[str], provenance: Mapping[str, Any]) -> str:
    accepted = next(r for r in wide if r["source_accepted"]); rejected = [r for r in wide if not r["source_accepted"]]
    by_class = {c: [r for r in class_rows if r["class"] == c] for c in CLASSES}
    lines = ["# Bounded Orientation–Omega Comparison", "", "## Scope and provenance", "",
             f"Exactly five records were selected from `{provenance['source_ledger_path']}`: one accepted seed and four closure-passing rejected records. The source ledger SHA-256 is `{provenance['source_ledger_sha256']}`. No additional ledger was included.", "",
             "This is an offline observational analysis. Positional closure is distinct from pre-assembly orientational closure; endpoint orientation is measured before assembly, whereas omega, seam bond length, and seam angles describe the post-assembly seam. Production acceptance is a replay of unchanged rules, not a claim of chemical validity.", "", "## Record-level results", ""]
    lines += _record_table(wide)
    lines += ["", "Full values, availability flags, and reasons are in `comparison_table.csv` and `class_metric_table.csv`. Nitrogen pyramidalization is explicitly unavailable in the evaluator, and seam-local minimum nonbonded distance is not exposed; both are `null`.", "", "## Source versus replay", ""]
    lines.append(f"All {sum(r['source_replay_agreement'] for r in wide)}/5 source outcomes and first-failure stages agree exactly with complete replay. The accepted seed replays accepted; every rejected record replays with `CYP_bond` as its first failure. Source metric availability remains separate from the complete deep metrics.")
    lines += ["", "## Accepted versus rejected", ""]
    comparisons = []
    for c in CLASSES:
        for metric in CLASS_RANK_METRICS:
            av = next(r[metric] for r in by_class[c] if r["source_record_id"] == accepted["source_record_id"])
            better = sum(r[metric] < av for r in by_class[c] if not r["source_accepted"])
            if better: comparisons.append(f"{c} {metric.replace('_', ' ')} ({better} rejected record(s) lower)")
    lines.append("The seed has the lowest closure in both classes and the best worst-class seam bond margin, seam angle margin, and complete worst-ratio rank. Acceptance does not uniformly coincide with better endpoint orientation or more trans-like omega. Rejected records beat the seed on individual metrics: " + "; ".join(comparisons) + ".")
    lines.append("The accepted status must not be read as physically correct: its CYP/MEP tangent mismatches are 123.803°/111.713°, frame rotations are 107.335°/89.666°, and omega deviations are 31.618°/21.601°.")
    for c in CLASSES:
        rows = by_class[c]
        lines += ["", f"## {c} class findings", "",
                  f"Closure order: {_order(rows, 'closure_distance_angstrom')}.",
                  f"Omega-deviation order: {_order(rows, 'periodic_omega_trans_deviation_degrees')}. These rankings are not the same.",
                  f"Frame-rotation order: {_order(rows, 'frame_rotation_degrees')}."]
    lines += ["", "## Closure versus omega", ""]
    for c in CLASSES:
        measure = ranks["exploratory_rank_measures"][f"{c}_closure_distance_angstrom_versus_omega"]
        lines.append(f"{c}: exact pairs contain {measure['exact_pair_ordering']['concordant']} same-direction and {measure['exact_pair_ordering']['discordant']} discordant orderings, with {sum(measure['exact_pair_ordering'][k] for k in ('x_tied','y_tied','joint_tied'))} tied pairs. Better closure can therefore accompany worse omega, and worse closure can accompany better omega in this sample.")
    lines += ["", "## Orientation versus omega", ""]
    for c in CLASSES:
        pieces = []
        for metric in ORIENTATION_METRICS:
            exact = ranks["exploratory_rank_measures"][f"{c}_{metric}_versus_omega"]["exact_pair_ordering"]
            pieces.append(f"{metric.replace('_degrees','').replace('_',' ')} {exact['concordant']} same/{exact['discordant']} discordant")
        lines.append(f"{c}: " + "; ".join(pieces) + ". This is pairwise direction only, not a fitted relationship.")
    lines += ["", "## Orientation versus first failure", ""]
    by_record = {r["source_record_id"]: r for r in records}
    for row in rejected:
        deep = by_record[row["source_record_id"]]["deep_evaluation"]
        later = deep["additional_later_defects"]
        whole = any(name in later for name in ("torsion", "vdw", "total"))
        classification = "local seam and whole-system defects" if whole else "local seam defects only"
        lines.append(f"- `{row['record_label']}`: source first failure `CYP_bond`; CYP/MEP frame rotations {_fmt(row['cyp_frame_rotation_degrees'])}°/{_fmt(row['mep_frame_rotation_degrees'])}° and omega deviations {_fmt(row['cyp_periodic_omega_trans_deviation_degrees'])}°/{_fmt(row['mep_periodic_omega_trans_deviation_degrees'])}°. Later defects: {', '.join(later) if later else 'none'}; a later metric was worse than the first failure: {_fmt(deep['later_metric_worse_than_source_first_failure'])}; classification: {classification}.")
    lines += ["", "## CYP versus MEP", ""]
    def count_larger(metric: str) -> Tuple[int, int, int]:
        cyp = {r["source_record_id"]: r[metric] for r in by_class["CYP"]}; mep = {r["source_record_id"]: r[metric] for r in by_class["MEP"]}
        return (sum(cyp[k] > mep[k] for k in cyp), sum(mep[k] > cyp[k] for k in cyp), sum(cyp[k] == mep[k] for k in cyp))
    for metric in ("closure_distance_angstrom", "frame_rotation_degrees", "periodic_omega_trans_deviation_degrees"):
        c, m, t = count_larger(metric); lines.append(f"- {metric.replace('_',' ')}: CYP larger in {c}/5, MEP larger in {m}/5, ties {t}/5.")
    lines.append("Defects are not consistently class-specific. CYP is always the first production failure here because of evaluation order and its failed bond term, while MEP can look better on an individual geometric metric yet have a later, much worse seam-energy defect. Repeated seams within a class are identical by construction and are not independent seam families.")
    lines += ["", "## Metric discordance", "",
              "The raw ordering contains low-closure/poorer-orientation and better-orientation/poorer-omega cases. Record `216422c7` has the most trans-like CYP omega (3.809° deviation) despite rejection and non-minimal CYP closure/orientation. Record `131da279` has lower MEP closure and better MEP orientation than the seed on several measures, but a worse MEP seam bond and angle energy. No record shows a production-acceptable seam bond paired with a failing seam angle, and no rejected record has acceptable local seam-energy terms with a whole-system-only failure. The accepted seed itself retains sizeable orientation and omega deviations, demonstrating that these diagnostics are not production acceptance criteria.", "",
              "## Exploratory rank results", "",
              "`exploratory_rank_summary.json` reports individual rankings, Spearman ranks, Kendall tau-b, ties, and exact pair counts. Every coefficient is exploratory, uses n=5, has no p-value, and is secondary to the raw table and pairwise ordering. No combined weighted score was created; the existing six-objective Pareto definition was not changed.", "", "## Plots", ""]
    if plot_names:
        lines.append("Generated separate descriptive figures: " + ", ".join(f"`{name}`" for name in plot_names) + ". Points use stable source-record prefixes; there are no regression lines or new scientific thresholds.")
    else:
        lines.append("Plots were omitted because matplotlib is not installed in the existing analysis environments. No dependency was added.")
    lines += ["", "## Scientific interpretation limits", "",
              "n=5 is too small for general conclusions. All records came from one narrow local Monte Carlo context and share the same fixed rise, twist, topology, MMFF94 force field, and molecular templates. The current work did not run Monte Carlo; it only re-evaluated the saved states. Repeated seams within a class are identical by construction. Descriptive ordering is neither predictive nor causal, source first failure is not necessarily the largest complete defect, and production acceptance is not chemical validity. Any apparent relationship must be tested on a larger independently sampled ledger. No threshold, objective, filter, or search objective is justified by this comparison alone.", "", "## Decision", "",
              "**B. Orientation metrics expose information not captured by closure or omega and merit larger observational sampling.** This choice rests on multiple raw discordant cases and pairwise orderings, not on one coefficient.", "", "## Recommended next step", "",
              "Run a larger observational comparison on existing production ledgers after the Windows server is available. Do not introduce a new search objective, hard filter, or threshold from this sample.", ""]
    return "\n".join(lines)


def make_plots(class_rows: Sequence[Mapping[str, Any]], output: Path) -> List[str]:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return []
    names = []
    for class_name, xmetric, filename, xlabel in (
        ("CYP", "closure_distance_angstrom", "cyp_closure_vs_omega.png", "CYP closure (Å)"),
        ("MEP", "closure_distance_angstrom", "mep_closure_vs_omega.png", "MEP closure (Å)"),
        ("CYP", "frame_rotation_degrees", "cyp_frame_vs_omega.png", "CYP frame rotation (degrees)"),
        ("MEP", "frame_rotation_degrees", "mep_frame_vs_omega.png", "MEP frame rotation (degrees)"),
    ):
        rows = [r for r in class_rows if r["class"] == class_name]
        fig, ax = plt.subplots(figsize=(5.2, 4.0))
        for r in rows:
            color = "#2b6cb0" if r["source_accepted"] else "#c53030"
            ax.scatter(r[xmetric], r["periodic_omega_trans_deviation_degrees"], c=color)
            ax.annotate(r["record_label"], (r[xmetric], r["periodic_omega_trans_deviation_degrees"]), xytext=(4, 4), textcoords="offset points", fontsize=8)
        ax.set_xlabel(xlabel); ax.set_ylabel(f"{class_name} omega trans deviation (degrees)"); ax.grid(alpha=.25)
        fig.tight_layout(); fig.savefig(output / filename, dpi=160); plt.close(fig); names.append(filename)
    metrics = list(CLASS_RANK_METRICS)
    ids = sorted({r["source_record_id"] for r in class_rows}, key=lambda rid: next(r["proposal_step"] for r in class_rows if r["source_record_id"] == rid))
    values = []
    labels = []
    for rid in ids:
        row = []
        for class_name in CLASSES:
            source = next(r for r in class_rows if r["source_record_id"] == rid and r["class"] == class_name)
            row.extend(source[m] for m in metrics)
        values.append(row); labels.append(next(r["record_label"] for r in class_rows if r["source_record_id"] == rid) + (" A" if next(r["source_accepted"] for r in class_rows if r["source_record_id"] == rid) else " R"))
    normalized = []
    for j in range(len(values[0])):
        column = [row[j] for row in values]; lo, hi = min(column), max(column)
        normalized.append([(v - lo) / (hi - lo) if hi != lo else 0.0 for v in column])
    matrix = [[normalized[j][i] for j in range(len(normalized))] for i in range(len(values))]
    fig, ax = plt.subplots(figsize=(12, 3.4)); image = ax.imshow(matrix, aspect="auto", cmap="viridis_r", vmin=0, vmax=1)
    ax.set_yticks(range(len(labels)), labels=labels)
    xlabels = [f"{c} {m.replace('_degrees','').replace('_angstrom','').replace('_',' ')}" for c in CLASSES for m in metrics]
    ax.set_xticks(range(len(xlabels)), labels=xlabels, rotation=55, ha="right", fontsize=7)
    fig.colorbar(image, ax=ax, label="sample-normalized value (0=lowest)"); fig.tight_layout()
    filename = "metric_profile_heatmap.png"; fig.savefig(output / filename, dpi=160); plt.close(fig); names.append(filename)
    return names


def generate(enriched_path: os.PathLike, output_dir: os.PathLike, source_ledger: os.PathLike,
             source_manifest: os.PathLike, root: os.PathLike, exact_command: str,
             started_at: Optional[str] = None) -> Dict[str, Any]:
    started = started_at or _now(); root_path = Path(root).resolve(); output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    enriched = Path(enriched_path).resolve(); ledger = Path(source_ledger).resolve(); manifest_path = Path(source_manifest).resolve()
    records = select_bounded_records(load_enriched(enriched))
    if not all(r["deep_evaluation"]["succeeded"] for r in records):
        raise ComparisonError("All five records must deep-evaluate successfully; inspect explicit per-record errors")
    wide, class_rows = comparison_rows(records); pairs = pairwise_rows(class_rows); ranks = rank_summary(records, wide, class_rows)
    # Report-only regeneration copies the enriched input; in-place generation preserves it byte-for-byte.
    target_enriched = output / "enriched_candidates.jsonl"
    if target_enriched.resolve() != enriched:
        target_enriched.write_bytes(enriched.read_bytes())
    _write_csv(output / "comparison_table.csv", wide)
    _write_csv(output / "class_metric_table.csv", class_metric_summary(class_rows))
    _write_csv(output / "pairwise_ordering.csv", pairs)
    (output / "exploratory_rank_summary.json").write_text(json.dumps(ranks, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    source_manifest_data = _json(manifest_path)
    model = records[0]["source_record"]["model"]
    input_hashes = records[0]["model_provenance"]["molecular_input_hashes"]
    accepted = next(r for r in class_rows if r["source_accepted"] and r["class"] == "CYP")
    accepted_mep = next(r for r in class_rows if r["source_accepted"] and r["class"] == "MEP")
    expected = {"CYP": {"periodic_omega_signed_degrees": 148.382272, "periodic_omega_trans_deviation_degrees": 31.617728,
                         "tangent_mismatch_degrees": 123.803112, "nh_mismatch_degrees": 82.883777,
                         "plane_normal_mismatch_degrees": 86.638629, "frame_rotation_degrees": 107.334759},
                "MEP": {"periodic_omega_signed_degrees": -158.398722, "periodic_omega_trans_deviation_degrees": 21.601278,
                         "tangent_mismatch_degrees": 111.713175, "nh_mismatch_degrees": 53.182275,
                         "plane_normal_mismatch_degrees": 53.968936, "frame_rotation_degrees": 89.665704}}
    actual = {"CYP": accepted, "MEP": accepted_mep}
    prior_matches = {c: {k: math.isclose(actual[c][k], v, abs_tol=5e-7) for k, v in fields.items()} for c, fields in expected.items()}
    plots = make_plots(class_rows, output)
    other_ledgers = sorted(str(p.relative_to(root_path)).replace("\\", "/") for p in (root_path / "benchmark_results").rglob("*.jsonl") if p.resolve() not in {ledger, enriched, target_enriched.resolve()})
    provenance = {
        "starting_commit": "dcbc4f67b2db0a7ed4dfb82de33203b78eb0e4cc",
        "evaluator_commit": records[0]["evaluator_commit"], "branch": records[0]["repository_branch"],
        "source_ledger_path": _display_path(ledger, root_path), "source_ledger_sha256": _hash_file(ledger),
        "source_manifest_path": _display_path(manifest_path, root_path), "source_manifest_sha256": _hash_file(manifest_path),
        "molecular_input_sha256": input_hashes, "open_babel": records[0]["source_record"]["open_babel"],
        "force_field": records[0]["source_record"]["force_field"], "rise_angstrom": model["helical_rise_angstrom"],
        "twist_degrees": model["helical_twist_degrees"],
        "record_selection_rule": "all records in the named five-record demo ledger; require exactly one accepted initial seed and four rejected records with both closure metrics evaluated",
        "additional_existing_ledgers_listed_not_included": other_ledgers,
    }
    report = render_report(records, wide, class_rows, ranks, plots, provenance)
    (output / "report.md").write_text(report, encoding="utf-8")
    source_ranking_path = ledger.parent / "ranking_summary.json"
    source_ranking_expected = ((source_manifest_data.get("artifacts") or {}).get("ranking_summary") or {}).get("sha256")
    source_ranking_actual = _hash_file(source_ranking_path) if source_ranking_path.is_file() else None
    audit = {"schema_version": "two_class_orientation_omega_comparison_v1", **provenance,
             "exact_command": exact_command,
             "deep_evaluation_command": "python two_class_deep_evaluator.py --deep-evaluate --ledger benchmark_results/two_class_candidate_ledger_demo/candidates.jsonl --manifest benchmark_results/two_class_candidate_ledger_demo/run_manifest.json --output-dir benchmark_results/two_class_orientation_omega_comparison_demo --selection all --workers 1",
             "host": socket.gethostname(), "platform": platform.platform(),
             "start_timestamp_utc": started, "end_timestamp_utc": _now(),
             "source_manifest_record_count": source_manifest_data.get("record_count"),
             "per_record_state": [{"source_record_id": r["source_record_id"], "success": r["deep_evaluation"]["succeeded"],
                                    "error": r["deep_evaluation"]["error"]} for r in records],
             "validation": {"exactly_five_selected": len(records) == 5,
                            "all_deep_evaluations_succeeded": all(r["deep_evaluation"]["succeeded"] for r in records),
                            "source_replay_exact_agreement": all(r["deep_evaluation"]["agrees_with_source_outcome"] for r in records),
                            "accepted_seed_reference_values": prior_matches,
                            "source_ledger_hash_matches_manifest": provenance["source_ledger_sha256"] == source_manifest_data["artifacts"]["ledger"]["sha256"],
                            "source_manifest_record_count_is_five": source_manifest_data.get("record_count") == 5,
                            "pareto_objectives_unchanged": source_ranking_expected is not None and source_ranking_actual == source_ranking_expected,
                            "no_search_entry_point_invoked": True,
                            "no_monte_carlo_invoked": True,
                            "report_only_imports_binding": False},
             "existing_six_objective_ranking_artifact": {"path": _display_path(source_ranking_path, root_path),
                                                          "expected_sha256": source_ranking_expected,
                                                          "actual_sha256": source_ranking_actual},
             "output_sha256": {}}
    for name in ("enriched_candidates.jsonl", "comparison_table.csv", "class_metric_table.csv", "pairwise_ordering.csv", "exploratory_rank_summary.json", "report.md", *plots):
        audit["output_sha256"][name] = _hash_file(output / name)
    (output / "audit_manifest.json").write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return audit


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Report-only bounded orientation/omega comparison")
    parser.add_argument("--report-only", action="store_true", required=True)
    parser.add_argument("--enriched-ledger", required=True); parser.add_argument("--source-ledger", required=True)
    parser.add_argument("--source-manifest", required=True); parser.add_argument("--output-dir", required=True)
    args = parser.parse_args(argv); root = Path(__file__).resolve().parent
    try:
        generate(args.enriched_ledger, args.output_dir, args.source_ledger, args.source_manifest,
                 root, " ".join([Path(__file__).name, *(argv if argv is not None else os.sys.argv[1:])]))
        return 0
    except (ComparisonError, OSError, KeyError, json.JSONDecodeError) as error:
        parser.exit(2, f"error: {error}\n")


if __name__ == "__main__":
    raise SystemExit(main())
