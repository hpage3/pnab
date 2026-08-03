"""Generate the bounded accepted-seed endpoint-orientation demonstration."""

import csv
import json
import time
from pathlib import Path

from pnab import bind
from tests.test_two_class_evaluator import CANDIDATE_360_VECTOR, evaluator_inputs
from tests.test_two_class_monte_carlo import MEP_SEED


def main() -> None:
    destination = Path("benchmark_results/endpoint_orientation_demo")
    destination.mkdir(parents=True, exist_ok=False)
    baseline, diagnostic = [], []
    result = None
    for _ in range(2):
        started = time.perf_counter()
        bind.evaluate_two_class(*evaluator_inputs(), CANDIDATE_360_VECTOR, MEP_SEED, False, False)
        baseline.append(time.perf_counter() - started)
        started = time.perf_counter()
        result = bind.evaluate_two_class(*evaluator_inputs(), CANDIDATE_360_VECTOR, MEP_SEED, False, True)
        diagnostic.append(time.perf_counter() - started)
    geometry = result["endpoint_orientation_geometry"]
    runtime = {
        "baseline_seconds": baseline,
        "diagnostic_seconds": diagnostic,
        "baseline_mean_seconds": sum(baseline) / len(baseline),
        "diagnostic_mean_seconds": sum(diagnostic) / len(diagnostic),
    }
    runtime["overhead_seconds"] = runtime["diagnostic_mean_seconds"] - runtime["baseline_mean_seconds"]
    runtime["overhead_percent"] = 100 * runtime["overhead_seconds"] / runtime["baseline_mean_seconds"]
    payload = {
        "schema_version": "endpoint_orientation_demo_v1",
        "accepted_seed": {"CYP": CANDIDATE_360_VECTOR, "MEP": MEP_SEED,
                          "rise_angstrom": 3.4, "twist_degrees": -30.0},
        "endpoint_orientation_geometry": geometry,
        "runtime_overhead": runtime,
    }
    (destination / "endpoint_orientation.json").write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    _write_csv(geometry, destination / "endpoint_orientation.csv")
    _write_report(geometry, runtime, destination / "report.md")
    print(json.dumps(runtime, indent=2))


def _write_csv(geometry, path: Path) -> None:
    rows = []
    for class_name, value in geometry["class_results"].items():
        tangent, nh = value["tangent"], value["nh_direction"]
        plane, frames, post = value["plane_normals"], value["endpoint_frames"], value["post_assembly_context"]
        rows.append({
            "class": class_name,
            "closure_distance_angstrom": value["positional_closure"]["distance_angstrom"],
            "tangent_mismatch_degrees": tangent["unsigned_angle_degrees"],
            "nh_mismatch_degrees": nh["unsigned_angle_degrees"],
            "plane_normal_mismatch_degrees": plane["orientation_insensitive_angle_degrees"],
            "frame_rotation_degrees": frames["rotation_angle_degrees"],
            "periodic_omega_degrees": post["periodic_omega_degrees"],
            "periodic_omega_trans_deviation_degrees": post["periodic_omega_trans_deviation_degrees"],
            "seam_bond_length_angstrom": post["seam_N_double_prime_CA_bond_length_angstrom"],
            "c_n_ca_angle_degrees": post["C_prime_N_double_prime_CA_angle_degrees"],
            "n_ca_c_angle_degrees": post["N_double_prime_CA_C_angle_degrees"],
            "retained_tangent": json.dumps(tangent["retained_vector"]),
            "duplicate_tangent": json.dumps(tangent["duplicate_side_vector"]),
            "retained_nh": json.dumps(nh["retained_vector"]),
            "duplicate_nh": json.dumps(nh["duplicate_side_vector"]),
            "retained_normal": json.dumps(plane["retained_normal"]),
            "duplicate_normal": json.dumps(plane["duplicate_side_normal"]),
            "retained_frame": json.dumps(frames["retained_frame"]),
            "duplicate_frame": json.dumps(frames["duplicate_side_frame"]),
            "relative_rotation": json.dumps(frames["relative_rotation_matrix"]),
            "axis": json.dumps(frames["axis_angle"]["axis"]),
            "quaternion_wxyz": json.dumps(frames["quaternion_wxyz"]),
            "rigid_rotation_max_variation_degrees": value["invariance_checks"]["maximum_rigid_60_degree_rotation_scalar_variation_degrees"],
            "repeated_seam_max_variation_degrees": value["invariance_checks"]["maximum_repeated_seam_scalar_variation_degrees"],
        })
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _write_report(geometry, runtime, path: Path) -> None:
    lines = [
        "# Accepted-Seed Endpoint-Orientation Demonstration", "", "## Scope", "",
        "Observational deterministic evaluation only; no conformational search, minimization, relaxation, MD, or acceptance modification was performed.",
        "", "## Coordinate-state definition", "", geometry["coordinate_state"]["definition"] +
        " This pre-assembly state is distinct from the separately labeled post-assembly seam context.", "",
    ]
    for class_name, value in geometry["class_results"].items():
        lines += [f"## {class_name}", "", "### Atom mapping", "",
                  "| Role | Name | Template serial | BaseUnit index | Assembled index | Repeat/strand role | Confidence/evidence |",
                  "|---|---|---:|---:|---:|---|---|"]
        for atom in value["atom_mapping"]:
            assembled = atom["assembled_chain_runtime_index"]
            lines.append(f"| {atom['atom_role']} | {atom['atom_name']} | {atom['template_serial']} | {atom['base_unit_runtime_index']} | {assembled if assembled is not None else 'unavailable/deleted'} | {atom['repeat_role']} / {atom['strand_role']} | {atom['confidence_level']}: {atom['evidence_source']} |")
        tangent, nh = value["tangent"], value["nh_direction"]
        plane, frames, post = value["plane_normals"], value["endpoint_frames"], value["post_assembly_context"]
        lines += [
            "", "### Pre-assembly metrics", "",
            f"- Positional closure: {value['positional_closure']['distance_angstrom']:.9f} Å",
            f"- Tangent vectors: retained {tangent['retained_vector']}; duplicate-side {tangent['duplicate_side_vector']}; dot {tangent['dot_product']:.9f}; mismatch {tangent['unsigned_angle_degrees']:.6f}°; signed projected {tangent['signed_projected_angle_degrees']:.6f}°.",
            f"- Chain-progression duplicate N→CA vector: {tangent['chain_progression_duplicate_N_to_CA_vector']}; alternate angle {tangent['chain_progression_reversed_duplicate_vector_angle_degrees']:.6f}°.",
            f"- N-H vectors: retained {nh['retained_vector']}; duplicate {nh['duplicate_side_vector']}; dot {nh['dot_product']:.9f}; mismatch {nh['unsigned_angle_degrees']:.6f}°. Duplicate H1 is deleted during assembly; retained H″ is not. This is not a hydrogen-bond angle.",
            f"- Plane normals ({plane['atom_order_retained']} / {plane['atom_order_duplicate']}): retained {plane['retained_normal']}; duplicate {plane['duplicate_side_normal']}; dot {plane['dot_product']:.9f}; ordered angle {plane['ordered_normal_angle_degrees']:.6f}°; orientation-insensitive mismatch {plane['orientation_insensitive_angle_degrees']:.6f}°.",
            "", "### Endpoint frames", "", f"Construction: {frames['construction']}; matrices use {frames['matrix_layout']}.", "",
            f"- Retained frame: `{json.dumps(frames['retained_frame'])}`",
            f"- Duplicate frame: `{json.dumps(frames['duplicate_side_frame'])}`",
            f"- Relative rotation: `{json.dumps(frames['relative_rotation_matrix'])}`",
            f"- Rotation angle: {frames['rotation_angle_degrees']:.6f}°",
            f"- Axis-angle: axis {frames['axis_angle']['axis']}, angle {frames['axis_angle']['angle_degrees']:.6f}°",
            f"- Quaternion (w,x,y,z): {frames['quaternion_wxyz']}",
            f"- Orthonormality max errors: retained {frames['retained_orthonormality_max_error']:.3e}, duplicate {frames['duplicate_orthonormality_max_error']:.3e}; relative determinant {frames['relative_rotation_determinant']:.12f}.",
            "", "### Post-assembly context", "",
            f"These are post-assembly observations, not endpoint-orientation metrics: periodic omega {post['periodic_omega_degrees']:.6f}° (trans deviation {post['periodic_omega_trans_deviation_degrees']:.6f}°); seam N″–CA {post['seam_N_double_prime_CA_bond_length_angstrom']:.6f} Å; C′–N″–CA {post['C_prime_N_double_prime_CA_angle_degrees']:.6f}°; N″–CA–C {post['N_double_prime_CA_C_angle_degrees']:.6f}°. Pyramidalization is unavailable because the existing implementation does not expose it.",
            "", f"Invariance maxima: rigid 60° strand rotations {value['invariance_checks']['maximum_rigid_60_degree_rotation_scalar_variation_degrees']:.3e}°; repeated seams {value['invariance_checks']['maximum_repeated_seam_scalar_variation_degrees']:.3e}°.", "",
        ]
    summaries = geometry["summaries"]
    lines += [
        "## Class comparison", "", f"- Maximum tangent mismatch: {summaries['maximum_tangent_mismatch_degrees']:.6f}°",
        f"- Maximum N-H mismatch: {summaries['maximum_nh_mismatch_degrees']:.6f}°",
        f"- Maximum plane-normal mismatch: {summaries['maximum_plane_normal_mismatch_degrees']:.6f}°",
        f"- Maximum frame rotation: {summaries['maximum_frame_rotation_degrees']:.6f}°", "",
        "## Runtime overhead", "", f"Two paired evaluations: baseline mean {runtime['baseline_mean_seconds']:.6f} s; diagnostic mean {runtime['diagnostic_mean_seconds']:.6f} s; observed difference {runtime['overhead_seconds']:.6f} s ({runtime['overhead_percent']:.3f}%). This bounded wall-time sample includes ordinary run-to-run noise and is not a performance claim.", "",
        "## Scientific interpretation limits", "",
        "The metrics are observational and are not calibrated acceptance thresholds. Vector and normal signs affect signed representations; the fixed conventions are recorded in JSON. Positional closure and endpoint orientation are separate quantities. A short endpoint distance with a large orientation mismatch can rationalize non-trans or pyramidalized seam geometry, but this single seed cannot establish a universal relationship with omega. No orientation-aware search objective, filter, trans-specific rule, threshold, or weighted score was added, and no individual metric is claimed sufficient for chemically valid closure.", "",
    ]
    path.write_text("\n".join(lines))


if __name__ == "__main__":
    main()
