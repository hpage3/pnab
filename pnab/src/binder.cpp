/**@file
 * @brief A file for exporting classes and functions to python using pybind11
 */

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/stl_bind.h>
#include <pybind11/iostream.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>

#include "ConformationSearch.h"
#include "TwoClassEvaluator.h"

namespace py = pybind11;

namespace PNAB {
    namespace {
        py::list schemaToPython(const std::vector<RotorSchemaEntry> &schema) {
            py::list output;
            for (const auto &entry : schema) {
                py::dict item;
                item["quartet_indices"] = entry.quartet_indices;
                item["quartet_roles"] = entry.quartet_roles;
                item["central_atom_roles"] = entry.central_atom_roles;
                item["bond_order"] = entry.bond_order;
                item["rotating_atom_indices"] = entry.rotating_atom_indices;
                item["rotating_atom_name_mask"] = entry.rotating_atom_name_mask;
                output.append(item);
            }
            return output;
        }

        py::dict periodicSeamSummary(
            const std::vector<const PeriodicSeamGeometry *> &seams) {
            py::dict summary;
            summary["seam_count"] = seams.size();
            if (seams.empty())
                return summary;
            double minimum_omega = std::numeric_limits<double>::infinity();
            double maximum_omega = -std::numeric_limits<double>::infinity();
            double minimum_deviation = std::numeric_limits<double>::infinity();
            double maximum_deviation = -std::numeric_limits<double>::infinity();
            double deviation_sum = 0.0, sine_sum = 0.0, cosine_sum = 0.0;
            std::array<unsigned, 4> within{{0, 0, 0, 0}};
            for (const auto *seam : seams) {
                minimum_omega = std::min(minimum_omega, seam->omega_degrees);
                maximum_omega = std::max(maximum_omega, seam->omega_degrees);
                minimum_deviation = std::min(minimum_deviation, seam->omega_trans_deviation_degrees);
                maximum_deviation = std::max(maximum_deviation, seam->omega_trans_deviation_degrees);
                deviation_sum += seam->omega_trans_deviation_degrees;
                double radians = seam->omega_degrees * M_PI / 180.0;
                sine_sum += std::sin(radians);
                cosine_sum += std::cos(radians);
                const std::array<double, 4> thresholds{{5.0, 10.0, 20.0, 30.0}};
                for (unsigned i = 0; i < thresholds.size(); ++i)
                    within[i] += seam->omega_trans_deviation_degrees <= thresholds[i];
            }
            summary["minimum_omega_degrees"] = minimum_omega;
            summary["maximum_omega_degrees"] = maximum_omega;
            summary["mean_signed_omega_degrees_circular"] =
                std::atan2(sine_sum, cosine_sum) * 180.0 / M_PI;
            summary["minimum_trans_deviation_degrees"] = minimum_deviation;
            summary["maximum_trans_deviation_degrees"] = maximum_deviation;
            summary["mean_trans_deviation_degrees"] = deviation_sum / seams.size();
            summary["count_within_5_degrees_of_trans"] = within[0];
            summary["count_within_10_degrees_of_trans"] = within[1];
            summary["count_within_20_degrees_of_trans"] = within[2];
            summary["count_within_30_degrees_of_trans"] = within[3];
            summary["count_greater_than_30_degrees_from_trans"] = seams.size() - within[3];
            return summary;
        }

        py::dict periodicSeamGeometryToPython(const PeriodicSeamGeometryData &geometry) {
            py::dict output;
            output["schema_version"] = "periodic_seam_geometry_v1";
            output["seam_count"] = geometry.seams.size();
            py::list seams;
            std::map<std::string, std::vector<const PeriodicSeamGeometry *>> by_class;
            std::map<std::string, std::vector<const PeriodicSeamGeometry *>> by_strand;
            std::vector<const PeriodicSeamGeometry *> all;
            for (const auto &seam : geometry.seams) {
                py::dict item;
                item["class"] = seam.residue_class;
                item["strand"] = seam.strand;
                item["source_repeat_index"] = seam.source_repeat_index;
                item["destination_repeat_index"] = seam.destination_repeat_index;
                py::dict omega;
                omega["label"] = "periodic_omega";
                omega["atom_indices"] = seam.omega_atom_indices;
                omega["atom_names"] = seam.omega_atom_names;
                omega["signed_degrees"] = seam.omega_degrees;
                omega["trans_deviation_degrees"] = seam.omega_trans_deviation_degrees;
                item["periodic_omega"] = omega;
                py::dict phi;
                phi["label"] = "periodic_phi";
                phi["atom_indices"] = seam.phi_atom_indices;
                phi["atom_names"] = seam.phi_atom_names;
                phi["signed_degrees"] = seam.phi_degrees;
                item["periodic_phi"] = phi;
                seams.append(item);
                all.push_back(&seam);
                by_class[seam.residue_class].push_back(&seam);
                by_strand[seam.strand].push_back(&seam);
            }
            output["seams"] = seams;
            py::dict summaries;
            py::dict overall = periodicSeamSummary(all);
            summaries["overall"] = overall;
            py::dict class_summaries, strand_summaries, class_counts, strand_counts;
            py::dict class_maxima;
            for (const auto &entry : by_class) {
                py::dict value = periodicSeamSummary(entry.second);
                class_summaries[py::str(entry.first)] = value;
                class_counts[py::str(entry.first)] = entry.second.size();
                class_maxima[py::str(entry.first)] =
                    value["maximum_trans_deviation_degrees"];
            }
            for (const auto &entry : by_strand) {
                strand_summaries[py::str(entry.first)] = periodicSeamSummary(entry.second);
                strand_counts[py::str(entry.first)] = entry.second.size();
            }
            summaries["by_class"] = class_summaries;
            summaries["by_strand"] = strand_summaries;
            summaries["class_counts"] = class_counts;
            summaries["strand_counts"] = strand_counts;
            summaries["class_maximum_trans_deviation_degrees"] = class_maxima;
            if (geometry.seams.empty())
                summaries["whole_system_maximum_trans_deviation_degrees"] = py::none();
            else
                summaries["whole_system_maximum_trans_deviation_degrees"] =
                    overall["maximum_trans_deviation_degrees"];
            output["summaries"] = summaries;
            return output;
        }

        std::string rejectionStageName(RejectionStage stage) {
            switch (stage) {
                case RejectionStage::distance_transition: return "distance_transition";
                case RejectionStage::distance: return "distance";
                case RejectionStage::duplicate: return "duplicate";
                case RejectionStage::bond: return "bond";
                case RejectionStage::angle: return "angle";
                case RejectionStage::torsion: return "torsion";
                case RejectionStage::vdw: return "vdw";
                case RejectionStage::vdw_nan: return "vdw_nan";
                case RejectionStage::total: return "total";
                case RejectionStage::total_nan: return "total_nan";
                default: return "none";
            }
        }

        py::dict twoClassResultToPython(const TwoClassEvaluationResult &result) {
            py::dict output;
            py::dict requested;
            requested["CYP"] = result.requested_cyp_angles;
            requested["MEP"] = result.requested_mep_angles;
            output["requested_angles_degrees"] = requested;
            py::dict measured;
            measured["CYP"] = result.measured_cyp_angles;
            measured["MEP"] = result.measured_mep_angles;
            output["measured_angles_degrees"] = measured;
            py::dict closures;
            closures["CYP"] = result.cyp_closure_distance;
            closures["MEP"] = result.mep_closure_distance;
            output["closure_distances_angstrom"] = closures;
            output["maximum_closure_objective_angstrom"] =
                std::max(result.cyp_closure_distance, result.mep_closure_distance);
            py::dict endpoints;
            endpoints["CYP"] = result.cyp_closure_endpoints;
            endpoints["MEP"] = result.mep_closure_endpoints;
            output["closure_endpoint_indices"] = endpoints;

            py::dict schemas;
            schemas["CYP"] = schemaToPython(result.cyp_rotor_schema);
            schemas["MEP"] = schemaToPython(result.mep_rotor_schema);
            output["rotor_schemas"] = schemas;
            output["rotor_schemas_correspond"] = result.rotor_schemas_correspond;
            output["coordinate_buffers_distinct"] = result.coordinate_buffers_distinct;
            py::dict atom_counts;
            atom_counts["CYP"] = result.cyp_base_unit_atom_count;
            atom_counts["MEP"] = result.mep_base_unit_atom_count;
            output["base_unit_atom_counts"] = atom_counts;

            const auto &energy = result.two_class_energy;
            py::dict seam;
            seam["CYP_bond_kcal_per_mol"] = energy.cyp_bond_energy;
            seam["CYP_angle_kcal_per_mol"] = energy.cyp_angle_energy;
            seam["MEP_bond_kcal_per_mol"] = energy.mep_bond_energy;
            seam["MEP_angle_kcal_per_mol"] = energy.mep_angle_energy;
            seam["maximum_class_bond_kcal_per_mol"] = energy.maximum_class_bond_energy;
            seam["maximum_class_angle_kcal_per_mol"] = energy.maximum_class_angle_energy;
            output["class_seam_energies"] = seam;
            py::dict whole;
            whole["torsion_kcal_per_mol_per_nucleotide"] = energy.torsion_energy;
            whole["vdw_kcal_per_mol_per_nucleotide"] = energy.vdw_energy;
            whole["total_kcal_per_mol_per_nucleotide"] = energy.total_energy;
            output["whole_system_energies"] = whole;
            py::dict availability;
            availability["CYP_bond"] = energy.cyp_bond_available;
            availability["CYP_angle"] = energy.cyp_angle_available;
            availability["MEP_bond"] = energy.mep_bond_available;
            availability["MEP_angle"] = energy.mep_angle_available;
            availability["torsion"] = energy.torsion_available;
            availability["vdw"] = energy.vdw_available;
            availability["total"] = energy.total_available;
            output["metric_availability"] = availability;
            output["failure_stage"] = energy.failure_stage;
            output["strand_coordinate_classes"] = energy.strand_coordinate_classes;
            output["strand_backbone_probe_coordinates"] = energy.strand_backbone_probe_coordinates;
            output["strand_atom_counts"] = energy.strand_atom_counts;
            output["combined_atom_count"] = energy.combined_atom_count;
            output["torsion_constraints_validity"] =
                "valid: constructed from unchanged class-specific topology and atom indices; coordinate-buffer selection does not change torsion groups";
            if (energy.periodic_seam_geometry.evaluated)
                output["periodic_seam_geometry"] =
                    periodicSeamGeometryToPython(energy.periodic_seam_geometry);

            const auto &legacy = result.legacy_shared_coordinate_reference;
            py::dict legacy_output;
            legacy_output["bond_kcal_per_mol"] = legacy.bondE;
            legacy_output["angle_kcal_per_mol"] = legacy.angleE;
            legacy_output["torsion_kcal_per_mol_per_nucleotide"] = legacy.torsionE;
            legacy_output["vdw_kcal_per_mol_per_nucleotide"] = legacy.VDWE;
            legacy_output["total_kcal_per_mol_per_nucleotide"] = legacy.total_energy;
            legacy_output["accepted_with_unbounded_filters"] = legacy.accepted;
            legacy_output["failure_stage"] = rejectionStageName(legacy.rejection_stage);
            legacy_output["combined_atom_count"] = legacy.molecule.NumAtoms();
            output["legacy_shared_coordinate_reference"] = legacy_output;
            return output;
        }

        py::dict twoClassEnergyToPython(const TwoClassEnergyData &energy) {
            py::dict output;
            output["CYP_bond_kcal_per_mol"] = energy.cyp_bond_energy;
            output["CYP_angle_kcal_per_mol"] = energy.cyp_angle_energy;
            output["MEP_bond_kcal_per_mol"] = energy.mep_bond_energy;
            output["MEP_angle_kcal_per_mol"] = energy.mep_angle_energy;
            output["torsion_kcal_per_mol_per_nucleotide"] = energy.torsion_energy;
            output["vdw_kcal_per_mol_per_nucleotide"] = energy.vdw_energy;
            output["total_kcal_per_mol_per_nucleotide"] = energy.total_energy;
            return output;
        }

        py::dict twoClassLedgerCandidateToPython(const TwoClassLedgerCandidate &item) {
            py::dict candidate;
            candidate["proposal_index"] = item.proposal_index;
            candidate["candidate_sequence_number"] = item.candidate_sequence_number;
            candidate["initial_seed"] = item.initial_seed;
            py::dict requested;
            requested["CYP"] = item.requested_cyp_angles;
            requested["MEP"] = item.requested_mep_angles;
            candidate["requested_angles_degrees"] = requested;
            py::dict measured;
            measured["CYP"] = item.measured_cyp_angles;
            measured["MEP"] = item.measured_mep_angles;
            candidate["measured_angles_degrees"] = measured;
            py::dict closures;
            closures["CYP"] = item.cyp_closure_distance;
            closures["MEP"] = item.mep_closure_distance;
            candidate["closure_distances_angstrom"] = closures;
            candidate["energies"] = twoClassEnergyToPython(item.energy);
            py::dict availability;
            availability["CYP_bond"] = item.energy.cyp_bond_available;
            availability["MEP_bond"] = item.energy.mep_bond_available;
            availability["CYP_angle"] = item.energy.cyp_angle_available;
            availability["MEP_angle"] = item.energy.mep_angle_available;
            availability["torsion"] = item.energy.torsion_available;
            availability["VDW"] = item.energy.vdw_available;
            availability["total"] = item.energy.total_available;
            candidate["metric_availability"] = availability;
            candidate["first_failure_stage"] = item.first_failure_stage;
            candidate["accepted_under_current_rules"] = item.accepted;
            if (item.periodic_seam_geometry.evaluated) {
                candidate["periodic_seam_geometry_evaluated"] = true;
                candidate["periodic_seam_geometry"] =
                    periodicSeamGeometryToPython(item.periodic_seam_geometry);
            }
            return candidate;
        }

        py::dict twoClassMonteCarloToPython(const TwoClassMonteCarloResult &result) {
            py::dict output;
            output["mode"] = "two_class_monte_carlo";
            output["component_labels"] = std::vector<std::string>{
                "CYP:1", "CYP:2", "CYP:3", "CYP:4",
                "MEP:1", "MEP:2", "MEP:3", "MEP:4"};
            output["initial_evaluation"] = twoClassResultToPython(result.initial_evaluation);
            output["initial_accepted"] = result.initial_accepted;
            output["initial_first_failure_stage"] = result.initial_first_failure_stage;
            output["proposals"] = result.proposals;
            py::dict proposal_counts;
            proposal_counts["CYP"] = result.cyp_rotor_proposal_counts;
            proposal_counts["MEP"] = result.mep_rotor_proposal_counts;
            output["proposal_counts_by_class_and_rotor"] = proposal_counts;
            py::dict rollbacks;
            rollbacks["transitions"] = result.rollback_count;
            rollbacks["CYP_coordinate_buffer"] = result.cyp_coordinate_rollback_count;
            rollbacks["MEP_coordinate_buffer"] = result.mep_coordinate_rollback_count;
            rollbacks["exact"] = result.exact_rollback_count;
            output["rollback_counts"] = rollbacks;
            output["first_failure_distribution"] = result.first_failure_counts;
            output["runtime_seconds"] = result.runtime_seconds;

            py::list trace;
            for (const auto &item : result.proposal_trace) {
                py::dict diagnostic;
                diagnostic["proposal_index"] = item.proposal_index;
                diagnostic["changed_components"] = item.changed_components;
                py::dict requested;
                requested["CYP"] = item.requested_cyp_angles;
                requested["MEP"] = item.requested_mep_angles;
                diagnostic["requested_angles_degrees"] = requested;
                py::dict measured;
                measured["CYP"] = item.measured_cyp_angles;
                measured["MEP"] = item.measured_mep_angles;
                diagnostic["measured_angles_degrees"] = measured;
                py::dict closures;
                closures["CYP"] = item.cyp_closure_distance;
                closures["MEP"] = item.mep_closure_distance;
                diagnostic["closure_distances_angstrom"] = closures;
                diagnostic["maximum_closure_objective_angstrom"] =
                    item.maximum_closure_distance;
                diagnostic["previous_maximum_closure_objective_angstrom"] =
                    item.previous_maximum_closure_distance;
                diagnostic["transition_probability"] = item.transition_probability;
                diagnostic["sampled_random"] = item.sampled_random;
                diagnostic["transition_accepted"] = item.transition_accepted;
                diagnostic["rollback"] = item.rollback;
                diagnostic["rollback_exact"] = item.rollback_exact;
                diagnostic["first_failure_stage"] = item.first_failure_stage;
                trace.append(diagnostic);
            }
            output["proposal_trace"] = trace;

            py::list accepted;
            for (const auto &item : result.accepted_candidates) {
                py::dict candidate;
                candidate["proposal_index"] = item.proposal_index;
                py::dict requested;
                requested["CYP"] = item.requested_cyp_angles;
                requested["MEP"] = item.requested_mep_angles;
                candidate["requested_angles_degrees"] = requested;
                std::vector<double> combined = item.requested_cyp_angles;
                combined.insert(combined.end(), item.requested_mep_angles.begin(),
                                item.requested_mep_angles.end());
                candidate["eight_component_vector_degrees"] = combined;
                py::dict measured;
                measured["CYP"] = item.measured_cyp_angles;
                measured["MEP"] = item.measured_mep_angles;
                candidate["measured_angles_degrees"] = measured;
                py::dict closures;
                closures["CYP"] = item.cyp_closure_distance;
                closures["MEP"] = item.mep_closure_distance;
                candidate["closure_distances_angstrom"] = closures;
                candidate["maximum_closure_objective_angstrom"] =
                    item.maximum_closure_distance;
                candidate["energies"] = twoClassEnergyToPython(item.energy);
                if (item.energy.periodic_seam_geometry.evaluated)
                    candidate["periodic_seam_geometry"] =
                        periodicSeamGeometryToPython(item.energy.periodic_seam_geometry);
                candidate["pdb_path"] = item.pdb_path;
                accepted.append(candidate);
            }
            output["accepted_candidates"] = accepted;
            if (result.ledger_capture_enabled) {
                py::list ledger;
                for (const auto &item : result.ledger_candidates)
                    ledger.append(twoClassLedgerCandidateToPython(item));
                output["ledger_candidates"] = ledger;
            }
            return output;
        }
    }
    /**
     * @brief A wrapper function to run the search algorithm code from python
     *
     * @param runtime_params The runtime parameters defined in the python script
     * @param py_backbone The backbone defined in the python script
     * @param py_bases A vector of the bases defined in the python script
     * @param hp The helical parameters defined in the python script
     * @param prefix A string the prepends the names of the output PDB files, default to "run"
     * @param verbose Whether to print progress report to screen, default to true
     *
     * @returns A CSV string containing the properties of the accepted candidates
     */ 
    std::string run(PNAB::RuntimeParameters runtime_params, PNAB::Backbone &py_backbone,
                    std::vector<PNAB::Base> py_bases, PNAB::HelicalParameters hp, std::string prefix="run", bool verbose=true) {
        Backbone backbone(py_backbone.file_path, py_backbone.interconnects, py_backbone.linker, py_backbone.fixed_bonds);
        Bases bases(py_bases);

        hp.computeHelicalParameters();

        ConformationSearch search(runtime_params, backbone, hp,  bases, prefix, verbose);
        std::string output = search.run();

        return output;

    }

    /** Deterministically evaluate independent CYP and MEP four-angle vectors. */
    py::dict evaluate_two_class(PNAB::RuntimeParameters runtime_params,
                                PNAB::Backbone &py_backbone,
                                std::vector<PNAB::Base> py_bases,
                                PNAB::HelicalParameters hp,
                                std::vector<double> cyp_angles,
                                std::vector<double> mep_angles,
                                bool include_all_seam_geometry = false) {
        Backbone backbone(py_backbone.file_path, py_backbone.interconnects,
                          py_backbone.linker, py_backbone.fixed_bonds);
        Bases bases(py_bases);
        hp.computeHelicalParameters();
        TwoClassEvaluator evaluator(runtime_params, backbone, hp, bases);
        return twoClassResultToPython(evaluator.evaluate(
            cyp_angles, mep_angles, include_all_seam_geometry));
    }

    /** Run the explicit opt-in two-class Monte Carlo search. */
    py::dict run_two_class_monte_carlo(PNAB::RuntimeParameters runtime_params,
                                       PNAB::Backbone &py_backbone,
                                       std::vector<PNAB::Base> py_bases,
                                       PNAB::HelicalParameters hp,
                                       std::vector<double> initial_cyp_angles,
                                       std::vector<double> initial_mep_angles,
                                       std::string output_prefix = "",
                                       bool capture_ledger = false,
                                       bool include_all_seam_geometry = false,
                                       bool capture_ledger_seam_geometry = false) {
        Backbone backbone(py_backbone.file_path, py_backbone.interconnects,
                          py_backbone.linker, py_backbone.fixed_bonds);
        Bases bases(py_bases);
        hp.computeHelicalParameters();
        TwoClassEvaluator evaluator(runtime_params, backbone, hp, bases);
        return twoClassMonteCarloToPython(evaluator.runMonteCarlo(
            initial_cyp_angles, initial_mep_angles, output_prefix, capture_ledger,
            include_all_seam_geometry, capture_ledger_seam_geometry));
    }

    /**
     * @brief Exports certain classes to python to allow the user to run the code from python
     * 
     * This pybind11 scheme exports only the input runtime, helical, base, and backbone parameters.
     * It exports a single run funtion that can be called from python to run the code.
     *
     * @sa RuntimeParameters
     * @sa HelicalParameters
     * @sa Base
     * @sa Backbone
     * @sa run
     */ 
    PYBIND11_MODULE(bind, m) {
        m.doc() = "Nucleic Acid Builder";

        py::class_<PNAB::RuntimeParameters>(m, "RuntimeParameters")
            .def(py::init())
            .def_readwrite("energy_filter", &PNAB::RuntimeParameters::energy_filter)
            .def_readwrite("max_distance", &PNAB::RuntimeParameters::max_distance)
            .def_readwrite("ff_type", &PNAB::RuntimeParameters::ff_type)
            .def_readwrite("search_algorithm", &PNAB::RuntimeParameters::search_algorithm)
            .def_readwrite("num_steps", &PNAB::RuntimeParameters::num_steps)
            .def_readwrite("seed", &PNAB::RuntimeParameters::seed)
            .def_readwrite("dihedral_step", &PNAB::RuntimeParameters::dihedral_step)
            .def_readwrite("weighting_temperature", &PNAB::RuntimeParameters::weighting_temperature)
            .def_readwrite("monte_carlo_temperature", &PNAB::RuntimeParameters::monte_carlo_temperature)
            .def_readwrite("population_size", &PNAB::RuntimeParameters::population_size)
            .def_readwrite("mutation_rate", &PNAB::RuntimeParameters::mutation_rate)
            .def_readwrite("crossover_rate", &PNAB::RuntimeParameters::crossover_rate)
            .def_readwrite("strand", &PNAB::RuntimeParameters::strand)
            .def_readwrite("build_strand", &PNAB::RuntimeParameters::build_strand)
            .def_readwrite("strand_orientation", &PNAB::RuntimeParameters::strand_orientation)
            .def_readwrite("is_hexad", &PNAB::RuntimeParameters::is_hexad)
            .def_readwrite("glycosidic_bond_distance", &PNAB::RuntimeParameters::glycosidic_bond_distance)
            .def_readwrite("num_candidates", &PNAB::RuntimeParameters::num_candidates)
            .def_readwrite("diagnostics", &PNAB::RuntimeParameters::diagnostics)
            .def_readwrite("diagnostics_trace", &PNAB::RuntimeParameters::diagnostics_trace)
            .def_readwrite("diagnostics_file", &PNAB::RuntimeParameters::diagnostics_file)
            ;

        py::class_<PNAB::HelicalParameters>(m, "HelicalParameters")
            .def(py::init())
            .def_readwrite("h_twist", &PNAB::HelicalParameters::h_twist)
            .def_readwrite("h_rise", &PNAB::HelicalParameters::h_rise)
            .def_readwrite("inclination", &PNAB::HelicalParameters::inclination)
            .def_readwrite("tip", &PNAB::HelicalParameters::tip)
            .def_readwrite("x_displacement", &PNAB::HelicalParameters::x_displacement)
            .def_readwrite("y_displacement", &PNAB::HelicalParameters::y_displacement)
            .def_readwrite("twist", &PNAB::HelicalParameters::twist)
            .def_readwrite("rise", &PNAB::HelicalParameters::rise)
            .def_readwrite("roll", &PNAB::HelicalParameters::roll)
            .def_readwrite("tilt", &PNAB::HelicalParameters::tilt)
            .def_readwrite("slide", &PNAB::HelicalParameters::slide)
            .def_readwrite("shift", &PNAB::HelicalParameters::shift)
            .def_readwrite("buckle", &PNAB::HelicalParameters::buckle)
            .def_readwrite("propeller", &PNAB::HelicalParameters::propeller)
            .def_readwrite("opening", &PNAB::HelicalParameters::opening)
            .def_readwrite("shear", &PNAB::HelicalParameters::shear)
            .def_readwrite("stretch", &PNAB::HelicalParameters::stretch)
            .def_readwrite("stagger", &PNAB::HelicalParameters::stagger)
            .def_readwrite("is_helical", &PNAB::HelicalParameters::is_helical)
            ;

        py::class_<PNAB::Backbone>(m, "Backbone")
            .def(py::init())
            .def_readwrite("file_path", &PNAB::Backbone::file_path)
            .def_readwrite("interconnects", &PNAB::Backbone::interconnects)
            .def_readwrite("linker", &PNAB::Backbone::linker)
            .def_readwrite("fixed_bonds", &PNAB::Backbone::fixed_bonds)
            ;        

        py::class_<PNAB::Base>(m, "Base")
            .def(py::init())
            .def_readwrite("name", &PNAB::Base::name)
            .def_readwrite("code", &PNAB::Base::code)
            .def_readwrite("pair_name", &PNAB::Base::pair_name)
            .def_readwrite("file_path", &PNAB::Base::file_path)
            .def_readwrite("linker", &PNAB::Base::linker)
            ;        

        m.def("run", &PNAB::run, py::arg("runtime_params"), py::arg("backbone"), py::arg("bases"),
                                 py::arg("helical_params"), py::arg("prefix") = "run", py::arg("verbose") = true,
                                 py::call_guard<py::scoped_ostream_redirect, py::scoped_estream_redirect>());
        m.def("evaluate_two_class", &PNAB::evaluate_two_class,
              py::arg("runtime_params"), py::arg("backbone"), py::arg("bases"),
              py::arg("helical_params"), py::arg("cyp_angles"), py::arg("mep_angles"),
              py::arg("include_all_seam_geometry") = false,
              py::call_guard<py::scoped_ostream_redirect, py::scoped_estream_redirect>(),
              "Deterministically evaluate independent CYP and MEP four-angle vectors in degrees.");
        m.def("run_two_class_monte_carlo", &PNAB::run_two_class_monte_carlo,
              py::arg("runtime_params"), py::arg("backbone"), py::arg("bases"),
              py::arg("helical_params"), py::arg("initial_cyp_angles"),
              py::arg("initial_mep_angles"), py::arg("output_prefix") = "",
              py::arg("capture_ledger") = false,
              py::arg("include_all_seam_geometry") = false,
              py::arg("capture_ledger_seam_geometry") = false,
              py::call_guard<py::scoped_ostream_redirect, py::scoped_estream_redirect>(),
              "Run the opt-in independent CYP/MEP eight-component Monte Carlo search.");
    }
}
