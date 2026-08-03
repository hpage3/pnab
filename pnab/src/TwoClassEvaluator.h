/**@file
 * @brief Deterministic two-class CYP/MEP conformer evaluation.
 */

#ifndef PNAB_TWO_CLASS_EVALUATOR_H
#define PNAB_TWO_CLASS_EVALUATOR_H

#include <array>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <vector>
#include <openbabel/rotor.h>
#include "Chain.h"

namespace PNAB {

    struct EndpointAtomMapping {
        std::string role;
        std::string atom_name;
        unsigned template_serial = 0;
        unsigned base_unit_index = 0;
        unsigned assembled_chain_index = 0;
        bool assembled_chain_index_available = false;
        std::string repeat_role;
        std::string strand_role;
        std::string confidence;
        std::string evidence_source;
    };

    struct EndpointVectorMetric {
        bool available = false;
        std::string reason;
        std::array<double, 3> retained_vector{{0, 0, 0}};
        std::array<double, 3> duplicate_vector{{0, 0, 0}};
        double dot_product = std::numeric_limits<double>::quiet_NaN();
        double unsigned_angle_degrees = std::numeric_limits<double>::quiet_NaN();
        bool signed_projected_angle_available = false;
        double signed_projected_angle_degrees = std::numeric_limits<double>::quiet_NaN();
    };

    struct EndpointPlaneMetric {
        bool available = false;
        bool degenerate = false;
        std::string reason;
        std::array<double, 3> retained_normal{{0, 0, 0}};
        std::array<double, 3> duplicate_normal{{0, 0, 0}};
        double dot_product = std::numeric_limits<double>::quiet_NaN();
        double ordered_angle_degrees = std::numeric_limits<double>::quiet_NaN();
        double orientation_insensitive_angle_degrees = std::numeric_limits<double>::quiet_NaN();
    };

    struct EndpointFrameMetric {
        bool available = false;
        bool degenerate = false;
        std::string reason;
        std::string construction;
        std::array<std::array<double, 3>, 3> retained_frame{};
        std::array<std::array<double, 3>, 3> duplicate_frame{};
        std::array<std::array<double, 3>, 3> relative_rotation{};
        double rotation_angle_degrees = std::numeric_limits<double>::quiet_NaN();
        std::array<double, 3> axis{{0, 0, 0}};
        std::array<double, 4> quaternion_wxyz{{1, 0, 0, 0}};
        double retained_orthonormality_error = std::numeric_limits<double>::quiet_NaN();
        double duplicate_orthonormality_error = std::numeric_limits<double>::quiet_NaN();
        double relative_rotation_determinant = std::numeric_limits<double>::quiet_NaN();
    };

    struct EndpointClassGeometry {
        bool evaluated = false;
        std::string residue_class;
        std::vector<EndpointAtomMapping> atom_mapping;
        double positional_closure_angstrom = std::numeric_limits<double>::quiet_NaN();
        EndpointVectorMetric tangent;
        double reversed_tangent_angle_degrees = std::numeric_limits<double>::quiet_NaN();
        EndpointVectorMetric nh_direction;
        bool retained_hydrogen_deleted_during_assembly = false;
        bool duplicate_hydrogen_deleted_during_assembly = true;
        EndpointPlaneMetric plane_normals;
        EndpointFrameMetric endpoint_frames;
        double periodic_omega_degrees = std::numeric_limits<double>::quiet_NaN();
        double periodic_omega_trans_deviation_degrees = std::numeric_limits<double>::quiet_NaN();
        double seam_n_ca_bond_length_angstrom = std::numeric_limits<double>::quiet_NaN();
        double c_n_ca_angle_degrees = std::numeric_limits<double>::quiet_NaN();
        double n_ca_c_angle_degrees = std::numeric_limits<double>::quiet_NaN();
        double maximum_rigid_rotation_scalar_variation = std::numeric_limits<double>::quiet_NaN();
        double maximum_repeated_seam_scalar_variation = std::numeric_limits<double>::quiet_NaN();
    };

    struct EndpointOrientationGeometryData {
        bool evaluated = false;
        std::map<std::string, EndpointClassGeometry> class_results;
    };

    struct RotorSchemaEntry {
        std::vector<int> quartet_indices;
        std::vector<std::string> quartet_roles;
        std::vector<std::string> central_atom_roles;
        unsigned bond_order = 0;
        std::vector<int> rotating_atom_indices;
        std::vector<std::string> rotating_atom_name_mask;
    };

    struct TwoClassEvaluationResult {
        std::vector<double> requested_cyp_angles;
        std::vector<double> requested_mep_angles;
        std::vector<double> measured_cyp_angles;
        std::vector<double> measured_mep_angles;
        double cyp_closure_distance = std::numeric_limits<double>::quiet_NaN();
        double mep_closure_distance = std::numeric_limits<double>::quiet_NaN();
        std::vector<RotorSchemaEntry> cyp_rotor_schema;
        std::vector<RotorSchemaEntry> mep_rotor_schema;
        bool rotor_schemas_correspond = false;
        bool coordinate_buffers_distinct = false;
        unsigned cyp_base_unit_atom_count = 0;
        unsigned mep_base_unit_atom_count = 0;
        std::array<unsigned, 2> cyp_closure_endpoints{{0, 0}};
        std::array<unsigned, 2> mep_closure_endpoints{{0, 0}};
        TwoClassEnergyData two_class_energy;
        EndpointOrientationGeometryData endpoint_orientation_geometry;
        ConformerData legacy_shared_coordinate_reference;
    };

    struct TwoClassProposalDiagnostic {
        std::uint64_t proposal_index = 0;
        std::vector<std::string> changed_components;
        std::vector<double> requested_cyp_angles;
        std::vector<double> requested_mep_angles;
        std::vector<double> measured_cyp_angles;
        std::vector<double> measured_mep_angles;
        double cyp_closure_distance = std::numeric_limits<double>::quiet_NaN();
        double mep_closure_distance = std::numeric_limits<double>::quiet_NaN();
        double maximum_closure_distance = std::numeric_limits<double>::quiet_NaN();
        double previous_maximum_closure_distance = std::numeric_limits<double>::quiet_NaN();
        double transition_probability = std::numeric_limits<double>::quiet_NaN();
        double sampled_random = std::numeric_limits<double>::quiet_NaN();
        bool transition_accepted = false;
        bool rollback = false;
        bool rollback_exact = false;
        std::string first_failure_stage = "none";
    };

    struct TwoClassAcceptedCandidate {
        std::uint64_t proposal_index = 0;
        std::vector<double> requested_cyp_angles;
        std::vector<double> requested_mep_angles;
        std::vector<double> measured_cyp_angles;
        std::vector<double> measured_mep_angles;
        double cyp_closure_distance = std::numeric_limits<double>::quiet_NaN();
        double mep_closure_distance = std::numeric_limits<double>::quiet_NaN();
        double maximum_closure_distance = std::numeric_limits<double>::quiet_NaN();
        TwoClassEnergyData energy;
        EndpointOrientationGeometryData endpoint_orientation_geometry;
        std::string pdb_path;
    };

    /** Scalar-only observational snapshot of a candidate that reached energy evaluation. */
    struct TwoClassLedgerCandidate {
        std::uint64_t proposal_index = 0;
        std::uint64_t candidate_sequence_number = 0;
        bool initial_seed = false;
        std::vector<double> requested_cyp_angles;
        std::vector<double> requested_mep_angles;
        std::vector<double> measured_cyp_angles;
        std::vector<double> measured_mep_angles;
        double cyp_closure_distance = std::numeric_limits<double>::quiet_NaN();
        double mep_closure_distance = std::numeric_limits<double>::quiet_NaN();
        TwoClassEnergyData energy;
        PeriodicSeamGeometryData periodic_seam_geometry;
        EndpointOrientationGeometryData endpoint_orientation_geometry;
        std::string first_failure_stage = "none";
        bool accepted = false;
    };

    struct TwoClassMonteCarloResult {
        TwoClassEvaluationResult initial_evaluation;
        bool initial_accepted = false;
        std::string initial_first_failure_stage = "none";
        std::uint64_t proposals = 0;
        std::array<std::uint64_t, 4> cyp_rotor_proposal_counts{{0, 0, 0, 0}};
        std::array<std::uint64_t, 4> mep_rotor_proposal_counts{{0, 0, 0, 0}};
        std::uint64_t rollback_count = 0;
        std::uint64_t cyp_coordinate_rollback_count = 0;
        std::uint64_t mep_coordinate_rollback_count = 0;
        std::uint64_t exact_rollback_count = 0;
        std::map<std::string, std::uint64_t> first_failure_counts;
        std::vector<TwoClassProposalDiagnostic> proposal_trace;
        std::vector<TwoClassAcceptedCandidate> accepted_candidates;
        bool ledger_capture_enabled = false;
        std::vector<TwoClassLedgerCandidate> ledger_candidates;
        double runtime_seconds = 0.0;
    };

    /**
     * @brief Opt-in deterministic evaluator for one CYP and one MEP vector.
     *
     * Angles are supplied and reported in degrees. No search proposals are
     * generated and production acceptance logic is not changed.
     */
    class TwoClassEvaluator {
    public:
        TwoClassEvaluator(RuntimeParameters runtime_params, Backbone backbone,
                          HelicalParameters helical_params, Bases bases);

        TwoClassEvaluationResult evaluate(const std::vector<double> &cyp_angles,
                                          const std::vector<double> &mep_angles,
                                          bool include_all_seam_geometry = false,
                                          bool include_seam_geometry_if_closure_passes = false,
                                          bool include_endpoint_orientation_geometry = false,
                                          bool include_endpoint_orientation_if_closure_passes = false);

        TwoClassMonteCarloResult runMonteCarlo(
            const std::vector<double> &initial_cyp_angles,
            const std::vector<double> &initial_mep_angles,
            const std::string &output_prefix = "",
            bool capture_ledger = false,
            bool include_all_seam_geometry = false,
            bool capture_ledger_seam_geometry = false,
            bool include_endpoint_orientation_geometry = false,
            bool capture_ledger_endpoint_orientation_geometry = false);

    private:
        struct ClassUnitState {
            std::string label;
            BaseUnit base_unit;
            OpenBabel::OBMol molecule;
            OpenBabel::OBRotorList rotor_list;
            std::vector<OpenBabel::OBRotor *> retained_rotors;
            std::vector<RotorSchemaEntry> schema;
            std::vector<std::string> atom_roles; // 1-based BaseUnit index -> source PDB atom name
            std::vector<unsigned> template_serials; // 1-based BaseUnit index -> source PDB serial
            std::vector<std::string> template_sources;
            std::array<unsigned, 2> closure_endpoints{{0, 0}};
        };

        RuntimeParameters runtime_params_;
        Backbone backbone_;
        HelicalParameters helical_params_;
        Bases bases_;
        Base cyp_base_;
        Base mep_base_;

        std::unique_ptr<ClassUnitState> makeClassUnit(const std::string &label, Base base);
        void validateSchemas(const ClassUnitState &cyp, const ClassUnitState &mep) const;
        std::vector<double> applyAngles(ClassUnitState &state, const std::vector<double> &angles) const;
        std::vector<double> measuredAngles(const ClassUnitState &state) const;
        double closureDistance(const ClassUnitState &state);
        EndpointClassGeometry endpointOrientationGeometry(
            const ClassUnitState &state, double positional_closure);
        std::string acceptanceFailureStage(double cyp_closure, double mep_closure,
                                           const TwoClassEnergyData *energy) const;
        void writeAcceptedCandidate(TwoClassAcceptedCandidate &candidate,
                                    const std::string &output_prefix) const;
        void captureLedgerCandidate(TwoClassMonteCarloResult &result,
                                    std::uint64_t proposal_index, bool initial_seed,
                                    const std::vector<double> &requested_cyp,
                                    const std::vector<double> &requested_mep,
                                    const std::vector<double> &measured_cyp,
                                    const std::vector<double> &measured_mep,
                                    double cyp_closure, double mep_closure,
                                    const TwoClassEnergyData &energy,
                                    const EndpointOrientationGeometryData *endpoint_orientation,
                                    const std::string &failure_stage) const;
    };
}

#endif
