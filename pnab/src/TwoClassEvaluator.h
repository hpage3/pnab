/**@file
 * @brief Deterministic two-class CYP/MEP conformer evaluation.
 */

#ifndef PNAB_TWO_CLASS_EVALUATOR_H
#define PNAB_TWO_CLASS_EVALUATOR_H

#include <array>
#include <limits>
#include <memory>
#include <string>
#include <vector>
#include <openbabel/rotor.h>
#include "Chain.h"

namespace PNAB {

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
        ConformerData legacy_shared_coordinate_reference;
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
                                          const std::vector<double> &mep_angles);

    private:
        struct ClassUnitState {
            std::string label;
            BaseUnit base_unit;
            OpenBabel::OBMol molecule;
            OpenBabel::OBRotorList rotor_list;
            std::vector<OpenBabel::OBRotor *> retained_rotors;
            std::vector<RotorSchemaEntry> schema;
            std::vector<std::string> atom_roles; // 1-based BaseUnit index -> source PDB atom name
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
        double closureDistance(const ClassUnitState &state);
    };
}

#endif
