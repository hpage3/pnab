/**@file
 * @brief A file for defining various methods for building and evaluating nucleic acid strands
 */

#include "Chain.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <sstream>
#include <openbabel/plugin.h>

using namespace std;
using namespace PNAB;
using namespace OpenBabel;

namespace {
struct LocalAttachmentFrame {
    vector3 origin;
    vector3 x;
    vector3 y;
    vector3 z;
};

LocalAttachmentFrame attachmentFrame(BaseUnit &unit, OBMol &molecule) {
    const auto base_range = unit.getBaseIndexRange();
    OBAtom *backbone_linker = molecule.GetAtom(static_cast<int>(unit.getBaseConnectIndex()));
    OBAtom *base_linker = nullptr;
    FOR_NBORS_OF_ATOM(neighbor, backbone_linker) {
        if (neighbor->GetIdx() >= base_range[0] && neighbor->GetIdx() <= base_range[1]) {
            if (base_linker)
                throw runtime_error("Class-relative frame has multiple base atoms bonded to the backbone linker");
            base_linker = &*neighbor;
        }
    }
    if (!base_linker)
        throw runtime_error("Class-relative frame cannot find the base atom bonded to the backbone linker");

    vector<OBAtom *> candidates;
    FOR_NBORS_OF_ATOM(neighbor, base_linker) {
        if (neighbor->GetIdx() >= base_range[0] && neighbor->GetIdx() <= base_range[1])
            candidates.push_back(&*neighbor);
    }
    sort(candidates.begin(), candidates.end(), [](OBAtom *left, OBAtom *right) {
        const bool left_heavy = left->GetAtomicNum() != 1;
        const bool right_heavy = right->GetAtomicNum() != 1;
        return left_heavy != right_heavy ? left_heavy : left->GetIdx() < right->GetIdx();
    });

    LocalAttachmentFrame frame;
    frame.origin = backbone_linker->GetVector();
    frame.x = base_linker->GetVector() - frame.origin;
    const double epsilon = 1.0e-10;
    if (!(frame.x.length() > epsilon))
        throw runtime_error("Class-relative frame has a zero-length backbone-to-base linker axis");
    frame.x /= frame.x.length();

    bool found_secondary = false;
    for (OBAtom *candidate : candidates) {
        vector3 secondary = candidate->GetVector() - base_linker->GetVector();
        secondary -= OpenBabel::dot(secondary, frame.x) * frame.x;
        if (secondary.length() > epsilon) {
            frame.y = secondary / secondary.length();
            found_secondary = true;
            break;
        }
    }
    if (!found_secondary)
        throw runtime_error("Class-relative frame has no non-collinear base neighbor for its secondary axis");
    frame.z = OpenBabel::cross(frame.x, frame.y);
    if (!(frame.z.length() > epsilon))
        throw runtime_error("Class-relative frame is degenerate");
    frame.z /= frame.z.length();
    // Recompute y so accumulated roundoff cannot change the right-handed convention.
    frame.y = OpenBabel::cross(frame.z, frame.x);
    frame.y /= frame.y.length();
    return frame;
}

bool sameAttachmentFrame(const LocalAttachmentFrame &left, const LocalAttachmentFrame &right) {
    return (left.origin - right.origin).length() < 1.0e-12 &&
           (left.x - right.x).length() < 1.0e-12 &&
           (left.y - right.y).length() < 1.0e-12 &&
           (left.z - right.z).length() < 1.0e-12;
}

void alignBaseToFrame(BaseUnit &unit, OBMol &molecule,
                      const LocalAttachmentFrame &source,
                      const LocalAttachmentFrame &target) {
    if (sameAttachmentFrame(source, target))
        return;
    const auto base_range = unit.getBaseIndexRange();
    for (size_t index = base_range[0]; index <= base_range[1]; ++index) {
        OBAtom *atom = molecule.GetAtom(static_cast<int>(index));
        vector3 displacement = atom->GetVector() - source.origin;
        vector3 transformed = target.origin +
            OpenBabel::dot(displacement, source.x) * target.x +
            OpenBabel::dot(displacement, source.y) * target.y +
            OpenBabel::dot(displacement, source.z) * target.z;
        atom->SetVector(transformed);
    }
}

double vectorAngleDegrees(const vector3 &left, const vector3 &right) {
    const double denominator = left.length() * right.length();
    if (!(denominator > 1.0e-12))
        return numeric_limits<double>::quiet_NaN();
    const double cosine = max(-1.0, min(1.0, OpenBabel::dot(left, right) / denominator));
    return acos(cosine) / DEG_TO_RAD;
}

vector<OBAtom *> orderedNonSeamNeighbors(OBAtom *endpoint, OBAtom *other_endpoint) {
    vector<OBAtom *> neighbors;
    FOR_NBORS_OF_ATOM(neighbor, endpoint) {
        if (neighbor->GetIdx() != other_endpoint->GetIdx())
            neighbors.push_back(&*neighbor);
    }
    sort(neighbors.begin(), neighbors.end(), [](OBAtom *left, OBAtom *right) {
        const bool left_heavy = left->GetAtomicNum() != 1;
        const bool right_heavy = right->GetAtomicNum() != 1;
        return left_heavy != right_heavy ? left_heavy : left->GetIdx() < right->GetIdx();
    });
    return neighbors;
}

bool endpointDiagnosticFrame(OBAtom *endpoint, OBAtom *other_endpoint,
                             const vector<OBAtom *> &neighbors, bool departure,
                             LocalAttachmentFrame &frame) {
    if (neighbors.empty())
        return false;
    frame.origin = endpoint->GetVector();
    frame.x = departure ? neighbors[0]->GetVector() - frame.origin
                        : frame.origin - neighbors[0]->GetVector();
    if (!(frame.x.length() > 1.0e-10))
        return false;
    frame.x /= frame.x.length();
    vector<vector3> secondary_candidates;
    secondary_candidates.push_back(other_endpoint->GetVector() - frame.origin);
    for (size_t index = 1; index < neighbors.size(); ++index)
        secondary_candidates.push_back(neighbors[index]->GetVector() - frame.origin);
    for (vector3 secondary : secondary_candidates) {
        secondary -= OpenBabel::dot(secondary, frame.x) * frame.x;
        if (secondary.length() > 1.0e-10) {
            frame.y = secondary / secondary.length();
            frame.z = OpenBabel::cross(frame.x, frame.y);
            frame.z /= frame.z.length();
            frame.y = OpenBabel::cross(frame.z, frame.x);
            frame.y /= frame.y.length();
            return true;
        }
    }
    return false;
}

string trimAtomName(string value) {
    const auto first = value.find_first_not_of(" \t\r\n");
    if (first == string::npos)
        return "";
    const auto last = value.find_last_not_of(" \t\r\n");
    return value.substr(first, last - first + 1);
}

string sourceValue(OBAtom *atom, const char *attribute) {
    if (!atom)
        return "";
    auto *data = dynamic_cast<OBPairData *>(atom->GetData(attribute));
    return data ? data->GetValue() : "";
}
}

// Native MSVC can expose a separate inline typed plugin map in bind.pyd.
// Use the generic registry plus dynamic_cast on Windows; do not use reinterpret_cast.
OpenBabel::OBForceField* PNAB::findForceField(const std::string& name) {
#ifdef _WIN32
    OpenBabel::OBPlugin* plugin =
        OpenBabel::OBPlugin::GetPlugin("forcefields", name.c_str());

    if (!plugin) {
        return nullptr;
    }

    return dynamic_cast<OpenBabel::OBForceField*>(plugin);
#else
    return OpenBabel::OBForceField::FindForceField(name);
#endif
}

Chain::Chain(Bases bases, const Backbone &backbone, std::vector<std::string> strand, std::string ff_type,
             std::array<unsigned, 2> &range, bool hexad, std::vector<bool> build_strand, std::vector<bool> strand_orientation,
             double glycosidic_bond_distance, bool prepare_periodic_seam_geometry) {

    // Set some variables
    glycosidic_bond_distance_ = glycosidic_bond_distance;
    prepare_periodic_seam_geometry_ = prepare_periodic_seam_geometry;
    build_strand_ = build_strand;
    strand_orientation_ = strand_orientation;
    hexad_ = hexad;
    ff_type_ = ff_type;
    backbone_source_file_ = backbone.file_path;
    OBMol source_backbone = backbone.backbone;
    FOR_ATOMS_OF_MOL(atom, source_backbone) {
        OBResidue *residue = atom->GetResidue();
        const string atom_name = residue ? trimAtomName(residue->GetAtomID(&*atom)) : "";
        if (!atom_name.empty())
            backbone_source_atom_indices_[atom_name] = atom->GetIdx();
    }
    monomer_bb_index_range_ = range;
    chain_length_ = static_cast<unsigned>(strand.size());

    // Get the openbabel force field
    pFF_ = PNAB::findForceField(ff_type_);
    // Make sure we have a valid pointer
    if (!pFF_) {
        throw std::runtime_error("Cannot find force field.");
    }
    // Check whether the force field uses kcal/mol or kJ/mol
    isKCAL_ = pFF_->GetUnit().find("kcal") != string::npos;

    // Get the bases for the strand and the complimentary strand for duplexed and hexads
    auto bases_A = bases.getBasesFromStrand(strand);
    // Check complimentary bases if the secondary strand in a duplex or secondary strands in a hexad are to be built
    std::vector<Base> bases_B;
    if (build_strand_[1] || build_strand_[3] || build_strand_[5]) {
        bases_B = bases.getComplimentBasesFromStrand(strand);
    }
    std::vector<std::vector<Base>> v_bases{bases_A, bases_B};

    n_chains_ = 0;
    for (auto i: build_strand_) {
        if (i)
            n_chains_ += 1;
    }

//    // Determine the number of chains
    unsigned offset = 0;

    // Setup all chains
    for (unsigned i=0; i < 6; i++) {
        if (build_strand_[i]) {
            setupChain(v_bases[i%2], v_chain_[i], v_new_bond_ids_[i], v_deleted_atoms_ids_[i], v_num_bu_A_mol_atoms_[i], v_bb_start_index_[i],
                       v_base_coords_vec_[i], v_fixed_bonds[i], backbone, i);
            std::sort(v_deleted_atoms_ids_[i].begin(), v_deleted_atoms_ids_[i].end());
            setupFFConstraints(v_chain_[i], v_new_bond_ids_[i], v_fixed_bonds[i], offset, i);
            FOR_ATOMS_OF_MOL(atom, v_chain_[i]) {
                atom->DeleteData("pnab_source_molecule");
                atom->DeleteData("pnab_source_unit");
                atom->DeleteData("pnab_source_atom_index");
                atom->DeleteData("pnab_source_atom_name");
                atom->DeleteData("pnab_constructed_residue");
                atom->DeleteData("pnab_constructed_repeat");
                atom->DeleteData("pnab_constructed_chain");
            }
            offset += v_chain_[i].NumAtoms();
            combined_chain_ += v_chain_[i];
        }
    }
    setupClassSeamConstraints();
}


ConformerData Chain::generateConformerData(double *conf, HelicalParameters &hp, vector<double> energy_filter,
                                           SearchDiagnostics *diagnostics) {

    // Set the correct number of coordinates
    unsigned num_cooords = 0;
    for (int i=0; i<6; i++) {
        if (build_strand_[i])
            num_cooords += v_chain_[i].NumAtoms() * 3;
    }

    auto *xyz = new double[num_cooords];

    // Set the coordinates
    auto construction_start = chrono::steady_clock::now();
    for (unsigned i=0; i < 6; i++) {
        if (build_strand_[i])
            setCoordsForChain(xyz,conf,hp,v_num_bu_A_mol_atoms_[i],v_bb_start_index_[i], v_base_coords_vec_[i],v_deleted_atoms_ids_[i], i);
    }
    if (diagnostics) {
        diagnostics->full_chain_constructions++;
        diagnostics->full_chain_construction_seconds +=
            chrono::duration<double>(chrono::steady_clock::now() - construction_start).count();
    }

    // Fill in the energy data
    ConformerData data;
    fillConformerEnergyData(xyz, data, energy_filter, diagnostics);

    if (data.accepted) {
        data.molecule = combined_chain_;
        data.molecule.SetChainsPerceived();
        // Reorder atoms
        orderResidues(&data.molecule);
    }

    delete[] xyz;

    return data;
}

TwoClassEnergyData Chain::generateTwoClassConformerData(double *cyp_conf, double *mep_conf,
                                                        HelicalParameters &hp,
                                                        const vector<double> *energy_filter,
                                                        bool include_all_seam_geometry) {
    unsigned num_coords = 0;
    for (unsigned i = 0; i < 6; ++i) {
        if (build_strand_[i])
            num_coords += v_chain_[i].NumAtoms() * 3;
    }
    vector<double> xyz(num_coords);

    TwoClassEnergyData data;
    for (unsigned i = 0; i < 6; ++i) {
        if (!build_strand_[i])
            continue;
        double *class_conf = (i % 2 == 0) ? cyp_conf : mep_conf;
        setCoordsForChain(xyz.data(), class_conf, hp, v_num_bu_A_mol_atoms_[i],
                          v_bb_start_index_[i], v_base_coords_vec_[i],
                          v_deleted_atoms_ids_[i], i, true);
        data.strand_coordinate_classes.push_back(i % 2 == 0 ? "CYP" : "MEP");
        data.strand_atom_counts.push_back(v_chain_[i].NumAtoms());
    }

    combined_chain_.SetCoordinates(xyz.data());
    data.combined_atom_count = combined_chain_.NumAtoms();
    if (include_all_seam_geometry)
        data.periodic_seam_geometry = evaluatePeriodicSeamGeometry();

    unsigned offset = 0;
    for (unsigned i = 0; i < 6; ++i) {
        if (!build_strand_[i])
            continue;
        unsigned probe_index = offset + v_bb_start_index_[i][0];
        vector3 probe = combined_chain_.GetAtom(probe_index)->GetVector();
        data.strand_backbone_probe_coordinates.push_back(
            {{probe.GetX(), probe.GetY(), probe.GetZ()}});
        offset += v_chain_[i].NumAtoms();
    }

    evaluateClassSeamTerms(0, data.cyp_bond_energy, data.cyp_angle_energy,
                           data.cyp_bond_available, data.cyp_angle_available,
                           data.failure_stage);
    if (energy_filter &&
        (!data.cyp_bond_available || !isfinite(data.cyp_bond_energy) ||
         data.cyp_bond_energy > (*energy_filter)[0]))
        return data;
    evaluateClassSeamTerms(1, data.mep_bond_energy, data.mep_angle_energy,
                           data.mep_bond_available, data.mep_angle_available,
                           data.failure_stage);

    if (energy_filter &&
        ((!data.mep_bond_available || !isfinite(data.mep_bond_energy) ||
          data.mep_bond_energy > (*energy_filter)[0]) ||
         (!data.cyp_angle_available || !isfinite(data.cyp_angle_energy) ||
          data.cyp_angle_energy > (*energy_filter)[1]) ||
         (!data.mep_angle_available || !isfinite(data.mep_angle_energy) ||
          data.mep_angle_energy > (*energy_filter)[1])))
        return data;

    if (data.cyp_bond_available && data.mep_bond_available)
        data.maximum_class_bond_energy = max(data.cyp_bond_energy, data.mep_bond_energy);
    if (data.cyp_angle_available && data.mep_angle_available)
        data.maximum_class_angle_energy = max(data.cyp_angle_energy, data.mep_angle_energy);

    unsigned nucleotide_count = n_chains_ * chain_length_;
    for (int i = 0; i < static_cast<int>(all_torsions_.size()); ++i) {
        if (is_fixed_bond[i])
            continue;
        OBBitVec bit;
        for (auto atom_index : all_torsions_[i])
            bit.SetBitOn(atom_index);
        pFF_->AddIntraGroup(bit);
    }
    constraintsTor_.AddIgnore(0);
    if (pFF_->Setup(combined_chain_, constraintsTor_)) {
        data.torsion_energy = pFF_->E_Torsion(false) / nucleotide_count;
        if (!isKCAL_)
            data.torsion_energy *= KJ_TO_KCAL;
        data.torsion_available = true;
    } else if (data.failure_stage == "none") {
        data.failure_stage = "torsion_setup";
    }
    pFF_->ClearGroups();
    if (energy_filter &&
        (!data.torsion_available || !isfinite(data.torsion_energy) ||
         data.torsion_energy > (*energy_filter)[2]))
        return data;

    if (pFF_->Setup(combined_chain_, constraintsTot_)) {
        data.vdw_energy = pFF_->E_VDW(false) / nucleotide_count;
        if (!isKCAL_)
            data.vdw_energy *= KJ_TO_KCAL;
        data.vdw_available = true;
        if (energy_filter &&
            (isnan(data.vdw_energy) || data.vdw_energy > (*energy_filter)[3]))
            return data;
        data.total_energy = pFF_->Energy(false) / nucleotide_count;
        if (!isKCAL_)
            data.total_energy *= KJ_TO_KCAL;
        data.total_available = true;
        if (isnan(data.vdw_energy) && data.failure_stage == "none")
            data.failure_stage = "vdw_nan";
        if (isnan(data.total_energy) && data.failure_stage == "none")
            data.failure_stage = "total_nan";
    } else if (data.failure_stage == "none") {
        data.failure_stage = "whole_system_setup";
    }

    data.molecule = combined_chain_;
    data.molecule.SetChainsPerceived();
    orderResidues(&data.molecule);

    return data;
}

PeriodicSeamGeometryData Chain::evaluatePeriodicSeamGeometry() const {
    PeriodicSeamGeometryData result;
    for (auto seam : periodic_seam_topology_) {
        const auto &omega_indices = seam.omega_atom_indices;
        const auto &phi_indices = seam.phi_atom_indices;
        OBMol &combined = const_cast<OBMol &>(combined_chain_);
        seam.omega_degrees = combined.GetTorsion(
            omega_indices[0], omega_indices[1], omega_indices[2], omega_indices[3]);
        seam.omega_degrees = remainder(seam.omega_degrees, 360.0);
        seam.omega_trans_deviation_degrees = min(
            abs(seam.omega_degrees - 180.0), abs(seam.omega_degrees + 180.0));
        seam.phi_degrees = combined.GetTorsion(
            phi_indices[0], phi_indices[1], phi_indices[2], phi_indices[3]);
        seam.phi_degrees = remainder(seam.phi_degrees, 360.0);
        result.seams.push_back(seam);
    }
    if (chain_length_ > 1 && result.seams.empty()) {
        throw runtime_error("No periodic peptide seams found in assembled topology");
    }
    result.evaluated = true;
    return result;
}

void Chain::orderResidues(OBMol* molecule) {
    // Reorder residues in the chain; improves the PDB formatting of systems with inverted chains
    // Basically, this function inverts the order of the residues for inverted chains
    vector<int> order;
    int index = 0;

    for (int i=0; i<6; i++) {
        if (!build_strand_[i])
            continue;

        if (strand_orientation_[i]) {
            for (int j=1; j < v_chain_[i].NumAtoms() + 1; j++)
                order.push_back(j + index);
            index += v_chain_[i].NumAtoms();
        }

        else {
            int residue_per_nucleotide = v_chain_[i].NumResidues() / chain_length_;
            for (int j = v_chain_[i].NumResidues() - 1; j > -1; j = j-residue_per_nucleotide) {
                for (int k=residue_per_nucleotide-1; k > -1; k--) {
                    OBResidue* res = v_chain_[i].GetResidue(j-k);
                    FOR_ATOMS_OF_RESIDUE(atom, res)
                        order.push_back(atom->GetIdx() + index);
                }
            }
            index += v_chain_[i].NumAtoms();
        }
    }

    molecule->RenumberAtoms(order);
}

void Chain::fillConformerEnergyData(double *xyz, PNAB::ConformerData &conf_data,
                                    vector<double> energy_filter, SearchDiagnostics *diagnostics) {

    // Set the molecule
    OBMol *current_mol;
    current_mol = &combined_chain_;
    current_mol->SetCoordinates(xyz);

    // Determine the number of nucleotides in the system
    unsigned n = 0;
    for (auto i: build_strand_) {
        if(i)
            n += chain_length_; 
    }

    // Get bond energy. We set the constraint to ignore all bonds except the 
    // one bond between the first and second nucleotides in the first strand
    // The other bonds will have the same energy
    auto energy_start = chrono::steady_clock::now();
    pFF_->Setup(*current_mol, constraintsBond_);
    conf_data.bondE = pFF_->E_Bond(false);

    if (!isKCAL_)
        conf_data.bondE *= KJ_TO_KCAL;
    if (diagnostics) {
        diagnostics->bond_evaluations++;
        diagnostics->bond_energy_seconds +=
            chrono::duration<double>(chrono::steady_clock::now() - energy_start).count();
        diagnostics->minimum_bond_energy = min(diagnostics->minimum_bond_energy, conf_data.bondE);
    }

    // if not accepted, return
    if (energy_filter[0] < conf_data.bondE) {
        conf_data.accepted = false;
        conf_data.rejection_stage = RejectionStage::bond;
        if (diagnostics)
            diagnostics->bond_rejected++;
        return;
    }

    // Get angle energy. We compute the energy only between the first and 
    // second nucleotides in the first strand. The other angles will have the same energy

    // We use energy groups here
    // Set the energy groups for the required angles
    energy_start = chrono::steady_clock::now();
    OBBitVec bit = OBBitVec();
    pFF_->AddIntraGroup(bit); // Add empty bit in case only one nucleotide per strand is requested
    for (auto i: all_angles_) {
        OBBitVec bit = OBBitVec();
        for (auto j: i)
            bit.SetBitOn(j);
        pFF_->AddIntraGroup(bit);
    }

    pFF_->Setup(*current_mol, constraintsAng_); // empty constraint
    conf_data.angleE = pFF_->E_Angle(false);

    pFF_->ClearGroups();

    if (!isKCAL_)
        conf_data.angleE *= KJ_TO_KCAL;
    if (diagnostics) {
        diagnostics->angle_evaluations++;
        diagnostics->angle_energy_seconds +=
            chrono::duration<double>(chrono::steady_clock::now() - energy_start).count();
        if (conf_data.angleE < diagnostics->minimum_angle_energy) {
            captureAngleEnergyTerms(*current_mol, conf_data.angleE, energy_filter[1], *diagnostics);
            captureSeamOrientationDiagnostics(*diagnostics);
        }
        diagnostics->minimum_angle_energy = min(diagnostics->minimum_angle_energy, conf_data.angleE);
    }

    // if not accepted, return
    if (energy_filter[1] < conf_data.angleE) {
        conf_data.accepted = false;
        conf_data.rejection_stage = RejectionStage::angle;
        if (diagnostics)
            diagnostics->angle_rejected++;
        return;
    }

    // Get torsion energy
    // Add interaction groups for rotatable torsions
    energy_start = chrono::steady_clock::now();
    bool is_there_fixed_bond = false;
    for (int i=0; i < all_torsions_.size(); i++) {
        // Determine whether we have fixed bonds
        if (is_fixed_bond[i]) {
            is_there_fixed_bond = true;
            continue;
            }
        OBBitVec bit = OBBitVec();
        for (auto j: all_torsions_[i]) {
            bit.SetBitOn(j);
        }
        pFF_->AddIntraGroup(bit);
    }

    constraintsTor_.AddIgnore(0); // A trick to trigger a setup with the new interaction groups
    pFF_->Setup(*current_mol, constraintsTor_);

    conf_data.torsionE = pFF_->E_Torsion(false)/n; // Divide by the number of nucleotides

    pFF_->ClearGroups();

    if (!isKCAL_)
        conf_data.torsionE *= KJ_TO_KCAL;
    if (diagnostics) {
        diagnostics->torsion_evaluations++;
        diagnostics->torsion_energy_seconds +=
            chrono::duration<double>(chrono::steady_clock::now() - energy_start).count();
        diagnostics->minimum_torsion_energy = min(diagnostics->minimum_torsion_energy, conf_data.torsionE);
    }

    // if not accepted, return
    if (energy_filter[2] < conf_data.torsionE) {
        conf_data.accepted = false;
        conf_data.rejection_stage = RejectionStage::torsion;
        if (diagnostics)
            diagnostics->torsion_rejected++;
        return;
    }

    // Get VDW energy
    energy_start = chrono::steady_clock::now();
    pFF_->Setup(*current_mol, constraintsTot_); //empty constraint

    conf_data.VDWE = pFF_->E_VDW(false) / n; // Divide by the number of nucleotides

    if (!isKCAL_)
        conf_data.VDWE *= KJ_TO_KCAL;
    if (diagnostics) {
        diagnostics->vdw_evaluations++;
        diagnostics->vdw_energy_seconds +=
            chrono::duration<double>(chrono::steady_clock::now() - energy_start).count();
        if (!isnan(conf_data.VDWE))
            diagnostics->minimum_vdw_energy = min(diagnostics->minimum_vdw_energy, conf_data.VDWE);
    }

    // if not accepted, return
    if (energy_filter[3] < conf_data.VDWE || isnan(conf_data.VDWE)) { // nan energies happen when two atoms are in exactly the same position
        conf_data.accepted = false;
        if (isnan(conf_data.VDWE)) {
            conf_data.rejection_stage = RejectionStage::vdw_nan;
            if (diagnostics)
                diagnostics->vdw_nan++;
        } else {
            conf_data.rejection_stage = RejectionStage::vdw;
            if (diagnostics)
                diagnostics->vdw_rejected++;
        }
        return;
    }

    // Get total energy
    energy_start = chrono::steady_clock::now();
    conf_data.total_energy = pFF_->Energy(false) / n;

    if (!isKCAL_)
        conf_data.total_energy *= KJ_TO_KCAL;
    if (diagnostics) {
        diagnostics->total_energy_evaluations++;
        diagnostics->total_energy_seconds +=
            chrono::duration<double>(chrono::steady_clock::now() - energy_start).count();
        if (!isnan(conf_data.total_energy))
            diagnostics->minimum_total_energy = min(diagnostics->minimum_total_energy, conf_data.total_energy);
    }

    if (energy_filter[4] < conf_data.total_energy || isnan(conf_data.total_energy)) {
        conf_data.accepted = false;
        if (isnan(conf_data.total_energy)) {
            conf_data.rejection_stage = RejectionStage::total_nan;
            if (diagnostics)
                diagnostics->total_nan++;
        } else {
            conf_data.rejection_stage = RejectionStage::total;
            if (diagnostics)
                diagnostics->total_rejected++;
        }
        return;
    }

    // If it passes all energy thresholds, accept backbone candidate
    conf_data.accepted = true;
}

void Chain::captureAngleEnergyTerms(OBMol &molecule, double aggregate_energy,
                                    double aggregate_threshold, SearchDiagnostics &diagnostics) {
    diagnostics.angle_energy_terms.clear();
    diagnostics.angle_terms_aggregate_energy = aggregate_energy;
    diagnostics.angle_terms_aggregate_threshold = aggregate_threshold;
    diagnostics.angle_terms_sum = 0.0;

    const int original_log_level = pFF_->GetLogLevel();
    ostringstream log_stream;
    pFF_->SetLogFile(&log_stream);
    pFF_->SetLogLevel(OBFF_LOGLVL_HIGH);

    for (size_t term_index = 0; term_index < all_angles_.size(); ++term_index) {
        const auto &triple = all_angles_[term_index];
        pFF_->ClearGroups();
        // Force Open Babel to rebuild its calculation list after the group changes.
        // Setup otherwise reuses the prior list when the ignored-atom bit vector is unchanged.
        pFF_->Setup(molecule, constraintsBond_);
        OBBitVec empty_group;
        pFF_->AddIntraGroup(empty_group);
        OBBitVec term_group;
        for (unsigned atom_index : triple)
            term_group.SetBitOn(atom_index);
        pFF_->AddIntraGroup(term_group);
        pFF_->Setup(molecule, constraintsAng_);

        log_stream.str("");
        log_stream.clear();
        const double term_energy = pFF_->E_Angle(false) * (isKCAL_ ? 1.0 : KJ_TO_KCAL);

        AngleEnergyTermDiagnostic term;
        term.term_index = term_index;
        term.stable_identifier = "periodic_interconnect_angle_" + to_string(term_index);
        term.energy_contribution = term_energy;
        diagnostics.angle_terms_sum += term_energy;

        for (size_t atom_position = 0; atom_position < 3; ++atom_position) {
            auto &identity = term.atoms[atom_position];
            identity = angle_term_atom_identities_[term_index][atom_position];
            if (identity.source_unit != "common_backbone") {
                term.involves_recognition_unit = true;
                term.structural_location = "periodic_interconnect_adjacent_to_base_backbone_linker";
            }
        }
        term.measured_angle_degrees = molecule.GetAngle(
            molecule.GetAtom(triple[0]), molecule.GetAtom(triple[1]), molecule.GetAtom(triple[2]));

        istringstream lines(log_stream.str());
        string line;
        double best_difference = numeric_limits<double>::infinity();
        while (getline(lines, line)) {
            istringstream fields(line);
            int type_a, type_b, type_c, angle_class;
            double theta, theta0, force_constant, delta, logged_energy;
            if (!(fields >> type_a >> type_b >> type_c >> angle_class >> theta >> theta0
                         >> force_constant >> delta >> logged_energy))
                continue;
            const double logged_term_energy = logged_energy * (isKCAL_ ? 1.0 : KJ_TO_KCAL);
            const double difference = fabs(logged_term_energy - term_energy);
            if (difference < best_difference) {
                best_difference = difference;
                term.mmff94_atom_types = {{type_a, type_b, type_c}};
                term.mmff94_angle_class = angle_class;
                term.reference_angle_degrees = theta0;
                term.force_constant = force_constant;
            }
        }
        diagnostics.angle_energy_terms.push_back(term);
    }

    pFF_->ClearGroups();
    pFF_->SetLogLevel(original_log_level);
    pFF_->SetLogFile(&cerr);
}

void Chain::captureSeamOrientationDiagnostics(SearchDiagnostics &diagnostics) {
    SeamOrientationDiagnostic result;
    const vector<unsigned> *seam_indices = nullptr;
    for (size_t class_index = 0; class_index < class_bond_atoms_.size(); ++class_index) {
        if (class_seam_available_[class_index] && class_bond_atoms_[class_index].size() == 2) {
            seam_indices = &class_bond_atoms_[class_index];
            break;
        }
    }
    if (!seam_indices) {
        result.reason = "no representative periodic seam is available";
        diagnostics.seam_orientation = result;
        return;
    }

    OBAtom *retained = combined_chain_.GetAtom((*seam_indices)[0]);
    OBAtom *duplicate_side = combined_chain_.GetAtom((*seam_indices)[1]);
    if (!retained || !duplicate_side) {
        result.reason = "representative periodic seam atom is unavailable";
        diagnostics.seam_orientation = result;
        return;
    }
    result.available = true;
    result.seam_atom_indices = {{retained->GetIdx(), duplicate_side->GetIdx()}};
    result.seam_bond_length = (retained->GetVector() - duplicate_side->GetVector()).length();
    vector<OBAtom *> retained_neighbors = orderedNonSeamNeighbors(retained, duplicate_side);
    vector<OBAtom *> duplicate_neighbors = orderedNonSeamNeighbors(duplicate_side, retained);
    for (OBAtom *neighbor : retained_neighbors) {
        result.adjacent_angle_atom_indices.push_back(
            {{neighbor->GetIdx(), retained->GetIdx(), duplicate_side->GetIdx()}});
        result.adjacent_angles_degrees.push_back(
            combined_chain_.GetAngle(neighbor, retained, duplicate_side));
        result.adjacent_outer_bond_lengths.push_back(
            (neighbor->GetVector() - retained->GetVector()).length());
    }
    for (OBAtom *neighbor : duplicate_neighbors) {
        result.adjacent_angle_atom_indices.push_back(
            {{retained->GetIdx(), duplicate_side->GetIdx(), neighbor->GetIdx()}});
        result.adjacent_angles_degrees.push_back(
            combined_chain_.GetAngle(retained, duplicate_side, neighbor));
        result.adjacent_outer_bond_lengths.push_back(
            (duplicate_side->GetVector() - neighbor->GetVector()).length());
    }

    if (!retained_neighbors.empty() && !duplicate_neighbors.empty()) {
        const vector3 retained_tangent = retained->GetVector() - retained_neighbors[0]->GetVector();
        const vector3 duplicate_tangent = duplicate_neighbors[0]->GetVector() - duplicate_side->GetVector();
        result.endpoint_bond_vector_mismatch_degrees =
            vectorAngleDegrees(retained_tangent, duplicate_tangent);
        result.endpoint_vectors_available = isfinite(result.endpoint_bond_vector_mismatch_degrees);
    }

    LocalAttachmentFrame retained_frame, duplicate_frame;
    if (endpointDiagnosticFrame(retained, duplicate_side, retained_neighbors, false, retained_frame) &&
        endpointDiagnosticFrame(duplicate_side, retained, duplicate_neighbors, true, duplicate_frame)) {
        const double normal_dot = max(-1.0, min(1.0,
            OpenBabel::dot(retained_frame.z, duplicate_frame.z)));
        result.plane_normal_mismatch_degrees = acos(abs(normal_dot)) / DEG_TO_RAD;
        result.plane_normals_available = true;
        const double trace = OpenBabel::dot(retained_frame.x, duplicate_frame.x) +
                             OpenBabel::dot(retained_frame.y, duplicate_frame.y) +
                             OpenBabel::dot(retained_frame.z, duplicate_frame.z);
        result.linker_frame_rotation_mismatch_degrees =
            acos(max(-1.0, min(1.0, (trace - 1.0) / 2.0))) / DEG_TO_RAD;
        result.linker_frames_available = true;
        const vector3 relative_x(OpenBabel::dot(duplicate_frame.x, retained_frame.x),
                                 OpenBabel::dot(duplicate_frame.x, retained_frame.y),
                                 OpenBabel::dot(duplicate_frame.x, retained_frame.z));
        const vector3 relative_y(OpenBabel::dot(duplicate_frame.y, retained_frame.x),
                                 OpenBabel::dot(duplicate_frame.y, retained_frame.y),
                                 OpenBabel::dot(duplicate_frame.y, retained_frame.z));
        const vector3 relative_z(OpenBabel::dot(duplicate_frame.z, retained_frame.x),
                                 OpenBabel::dot(duplicate_frame.z, retained_frame.y),
                                 OpenBabel::dot(duplicate_frame.z, retained_frame.z));
        result.relative_frame_determinant = OpenBabel::dot(
            relative_x, OpenBabel::cross(relative_y, relative_z));
    }
    diagnostics.seam_orientation = result;
}

void Chain::setupChain(std::vector<PNAB::Base> &strand, OpenBabel::OBMol &chain, std::vector<unsigned> &new_bond_ids,
                       std::vector<unsigned> &deleted_atoms_ids, std::vector<unsigned> &num_base_unit_atoms,
                       std::vector<unsigned> &bb_start_index, std::vector<double *> &base_coords_vec,
                       std::vector<std::vector<unsigned>> &fixed_bonds_vec, const Backbone &backbone, unsigned chain_index) {

    // Set some variables
    auto bases_A = strand;
    unsigned neighbor_id;
    vector<unsigned> head_ids, tail_ids;
    OBAtom *head, *tail;

    // Get base units
    vector<BaseUnit> bu_A;
    vector<string> base_codes;
    vector<string> base_names;
    for (auto v : bases_A) {
        bu_A.emplace_back(BaseUnit(v, backbone, glycosidic_bond_distance_));
        base_codes.emplace_back(v.getCode());
        base_names.emplace_back(v.getName());
    }

    vector<OBMol> bu_A_mol;
    vector<array<size_t, 2>> bu_linkers_vec;
    vector<vector<vector<unsigned>>> base_fixed_bonds;
    OBMol reference_molecule = bu_A.front().getMol();
    LocalAttachmentFrame reference_frame = attachmentFrame(bu_A.front(), reference_molecule);
    for (size_t unit_index = 0; unit_index < bu_A.size(); ++unit_index) {
        BaseUnit &v = bu_A[unit_index];
        // We want a list of linkers for deletion
        bu_linkers_vec.emplace_back(v.getBackboneLinkers());

        // We need to know when the backbone starts in the BaseUnit
        auto bb_r = v.getBackboneIndexRange();
        bb_start_index.emplace_back(static_cast<unsigned>(bb_r[0]));

        // We want some information from each of the molecules, specifically the size
        auto mol = v.getMol();
        if (unit_index != 0) {
            LocalAttachmentFrame source_frame = attachmentFrame(v, mol);
            alignBaseToFrame(v, mol, source_frame, reference_frame);
        }
        num_base_unit_atoms.emplace_back(mol.NumAtoms());
        bu_A_mol.emplace_back(mol);
        auto *xyz = new double[num_base_unit_atoms.back() * 3];
        memcpy(xyz,mol.GetCoordinates(),sizeof(double) * num_base_unit_atoms.back() * 3);
        base_coords_vec.emplace_back(xyz);

        // Fixed bonds
        base_fixed_bonds.push_back(v.getFixedBonds());
    }

    // Get correct residue number
    int resnum = 0;
    for (int i = 0; i < chain_index; i++) {
        if (build_strand_[i])
            resnum += chain_length_;
    }

    // Create chain by adding all the nucleotides
    auto chain_letter = static_cast<char>('A' + chain_index);
    unsigned c = 0;
    for (auto v : bu_A_mol) {
        for (auto it = v.BeginResidues(); it != v.EndResidues(); ++it) {
            OBResidue *r = *it;
            r->SetName(base_codes[c]);
            r->SetChainNum(chain_index);
            r->SetChain(chain_letter);
            r->SetTitle(base_names[c].c_str());
            if (strand_orientation_[chain_index])
                r->SetNum(resnum + c + 1);
            else
                r->SetNum(resnum + chain_length_ - c);
        }
        FOR_ATOMS_OF_MOL(atom, v) {
            const array<pair<string, string>, 3> fields{{
                pair<string, string>("pnab_constructed_residue", base_codes[c]),
                pair<string, string>("pnab_constructed_repeat", to_string(c + 1)),
                pair<string, string>("pnab_constructed_chain", string(1, chain_letter))
            }};
            for (const auto &field : fields) {
                OBPairData data;
                data.SetAttribute(field.first);
                data.SetValue(field.second);
                atom->CloneData(&data);
            }
        }
        chain += v;
        c++;
    }

    // Mark fixed bonds; we want to extract them later
    int num_atoms = 0, n_fixed = 0;
    for (int i=0; i < base_fixed_bonds.size(); i++) {
        for (auto bonds: base_fixed_bonds[i]) {
            OBAtom* a1 = chain.GetAtom(bonds[0] + num_atoms);
            OBAtom* a2 = chain.GetAtom(bonds[1] + num_atoms);
            OBPairData *label1 = new OBPairData;
            OBPairData *label2 = new OBPairData;
            label1->SetAttribute(to_string(n_fixed));
            label2->SetAttribute(to_string(n_fixed));
            a1->CloneData(label1);
            a2->CloneData(label2);
            delete label1;
            delete label2;
            n_fixed++;
        }
        num_atoms += num_base_unit_atoms[i];
    }

    bu_linkers_vec.pop_back();

    std::vector<long int> center_ids;
    unsigned count = 0, index = 0;

    // Determine the connection based on the strand orientation
    if (strand_orientation_[chain_index]) {
        for (unsigned i = 0; i < bu_linkers_vec.size(); ++i) {
            head_ids.push_back(static_cast<int>(chain.GetAtom(count + bu_linkers_vec[i][0])->GetId()));
            count += num_base_unit_atoms[index++];
            tail_ids.push_back(static_cast<int>(chain.GetAtom(count + bu_linkers_vec[i + 1][1])->GetId()));
        }
    }

    else {
        for (unsigned i = 0; i < bu_linkers_vec.size(); ++i) {
            tail_ids.push_back(static_cast<int>(chain.GetAtom(count + bu_linkers_vec[i    ][1])->GetId()));
            count += num_base_unit_atoms[index++];
            head_ids.push_back(static_cast<int>(chain.GetAtom(count + bu_linkers_vec[i + 1][0])->GetId()));
        }
    }

    // Delete extra hydrogen atoms that remain after connecting the nucleotides
    for (unsigned i = 0; i < head_ids.size(); i++) {
        head = chain.GetAtomById(head_ids[i]);
        tail = chain.GetAtomById(tail_ids[i]);

        // Get indices of the hydrogen atoms
        vector<vector<unsigned long>> hydrogens = {{}, {}};
        FOR_NBORS_OF_ATOM(nbr, tail) {
            if (nbr->GetAtomicNum() == 1)
                hydrogens[0].push_back(nbr->GetId());
        }

        FOR_NBORS_OF_ATOM(nbr, head) {
            if (nbr->GetAtomicNum() == 1)
                hydrogens[1].push_back(nbr->GetId());
        }

        // Delete all the hydrogen atoms from the tail
        for (auto i: hydrogens[0]) {
            deleted_atoms_ids.push_back(i);
            chain.DeleteAtom(chain.GetAtomById(i));
        }

        // Delete hydrogen atoms from the head until you have the correct number of bonds - 1
        // One more bond will be added to the next nucleotide
        int degree = head->GetTotalDegree();
        for (auto i: hydrogens[1]) {
            if (head->GetExplicitDegree() == degree - 1)
                break;

            deleted_atoms_ids.push_back(i);
            chain.DeleteAtom(chain.GetAtomById(i));
        }

        FOR_NBORS_OF_ATOM(nbr, tail) {
            neighbor_id = nbr->GetId();
            break;
        }

        deleted_atoms_ids.push_back(tail->GetId());
        chain.DeleteAtom(tail);
        new_bond_ids.push_back(head->GetId());
        new_bond_ids.push_back(neighbor_id);
        chain.AddBond(head->GetIdx(), chain.GetAtomById(neighbor_id)->GetIdx(), 1);

    }


    // Get the indices of the fixed bonds after deletion of other atoms
    for (int i=0; i < n_fixed; i++) {
        fixed_bonds_vec.push_back({});
        FOR_ATOMS_OF_MOL(a, chain) {
            if (a->HasData(to_string(i))) {
                fixed_bonds_vec[i].push_back(a->GetIdx());
            }
        }
    }

};

void Chain::setupFFConstraints(OpenBabel::OBMol &chain, std::vector<unsigned> &new_bond_ids,
                               std::vector<std::vector<unsigned>> &fixed_bonds_vec,
                               unsigned offset, unsigned chain_index) {

    map<unsigned, unsigned> residue_map;
    FOR_RESIDUES_OF_MOL(r, chain) {
        FOR_ATOMS_OF_RESIDUE(a,&*r) {
            residue_map[a->GetIdx()] = r->GetNum();
        }
    }

    vector<int> bond_atoms;

    // Retain every actual inter-repeat peptide quartet while the strand-local
    // topology and stable atom IDs are available. new_bond_ids has one N''-CA
    // pair per covalently assembled seam; no terminal pair is synthesized.
    if (prepare_periodic_seam_geometry_) {
    for (unsigned seam_index = 0; seam_index + 1 < new_bond_ids.size(); seam_index += 2) {
        OBAtom *n_double_prime = chain.GetAtomById(new_bond_ids[seam_index]);
        OBAtom *next_ca = chain.GetAtomById(new_bond_ids[seam_index + 1]);
        OBAtom *c_prime = nullptr;
        FOR_NBORS_OF_ATOM(neighbor, n_double_prime) {
            if (neighbor->GetIdx() != next_ca->GetIdx() && neighbor->GetAtomicNum() == 6) {
                c_prime = &*neighbor;
                break;
            }
        }
        OBAtom *ca_prime = nullptr;
        if (c_prime) {
            FOR_NBORS_OF_ATOM(neighbor, c_prime) {
                if (neighbor->GetIdx() != n_double_prime->GetIdx() && neighbor->GetAtomicNum() == 6) {
                    ca_prime = &*neighbor;
                    break;
                }
            }
        }
        OBAtom *next_c = nullptr;
        FOR_NBORS_OF_ATOM(neighbor, next_ca) {
            if (neighbor->GetIdx() == n_double_prime->GetIdx() || neighbor->GetAtomicNum() != 6)
                continue;
            bool has_oxygen = false;
            FOR_NBORS_OF_ATOM(second_neighbor, &*neighbor) {
                if (second_neighbor->GetAtomicNum() == 8) {
                    has_oxygen = true;
                    break;
                }
            }
            if (has_oxygen) {
                next_c = &*neighbor;
                break;
            }
        }
        if (!ca_prime || !c_prime || !n_double_prime || !next_ca || !next_c)
            throw runtime_error("Cannot map periodic peptide omega/phi quartet from assembled seam topology");
        OBAtom *h_double_prime = nullptr, *o_prime = nullptr, *next_cb = nullptr;
        FOR_NBORS_OF_ATOM(neighbor, n_double_prime) {
            if (neighbor->GetAtomicNum() == 1) { h_double_prime = &*neighbor; break; }
        }
        FOR_NBORS_OF_ATOM(neighbor, c_prime) {
            if (neighbor->GetAtomicNum() == 8) { o_prime = &*neighbor; break; }
        }
        FOR_NBORS_OF_ATOM(neighbor, next_ca) {
            if (neighbor->GetIdx() != n_double_prime->GetIdx() &&
                neighbor->GetIdx() != next_c->GetIdx() && neighbor->GetAtomicNum() == 6) {
                next_cb = &*neighbor; break;
            }
        }
        PeriodicSeamGeometry seam;
        seam.residue_class = chain_index % 2 == 0 ? "CYP" : "MEP";
        seam.strand = string(1, static_cast<char>('A' + chain_index));
        unsigned ordinal = seam_index / 2;
        seam.source_repeat_index = strand_orientation_[chain_index] ? ordinal + 1 : ordinal + 2;
        seam.destination_repeat_index = strand_orientation_[chain_index] ? ordinal + 2 : ordinal + 1;
        seam.omega_atom_indices = {{ca_prime->GetIdx() + offset, c_prime->GetIdx() + offset,
                                     n_double_prime->GetIdx() + offset, next_ca->GetIdx() + offset}};
        seam.omega_atom_names = {{"CA'", "C'", "N''", "CA"}};
        seam.phi_atom_indices = {{c_prime->GetIdx() + offset, n_double_prime->GetIdx() + offset,
                                   next_ca->GetIdx() + offset, next_c->GetIdx() + offset}};
        seam.phi_atom_names = {{"C'", "N''", "CA", "C"}};
        seam.endpoint_auxiliary_atom_indices = {{
            h_double_prime ? h_double_prime->GetIdx() + offset : 0,
            o_prime ? o_prime->GetIdx() + offset : 0,
            next_cb ? next_cb->GetIdx() + offset : 0}};
        periodic_seam_topology_.push_back(seam);
    }
    }

    unsigned class_index = chain_index % 2;
    if (!class_seam_available_[class_index] && chain_length_ != 1 && new_bond_ids.size() >= 2) {
        OBAtom* atom1 = chain.GetAtomById(new_bond_ids[0]);
        OBAtom* atom2 = chain.GetAtomById(new_bond_ids[1]);
        class_bond_atoms_[class_index] = {atom1->GetIdx() + offset, atom2->GetIdx() + offset};
        FOR_NBORS_OF_ATOM(nbr, atom2) {
            if (nbr->GetIdx() != atom1->GetIdx())
                class_angles_[class_index].push_back(
                    {atom1->GetIdx() + offset, atom2->GetIdx() + offset, nbr->GetIdx() + offset});
        }
        FOR_NBORS_OF_ATOM(nbr, atom1) {
            if (nbr->GetIdx() != atom2->GetIdx())
                class_angles_[class_index].push_back(
                    {atom2->GetIdx() + offset, atom1->GetIdx() + offset, nbr->GetIdx() + offset});
        }
        class_seam_available_[class_index] = true;
    }

    // Determine the bond and angle atoms only for the first strand
    if (offset == 0) {

        const size_t first_new_angle = all_angles_.size();

        if (chain_length_ != 1) {
            // The bond and angle terms are computed only between the first and second nucleotides
            OBAtom* atom1 = chain.GetAtomById(new_bond_ids[0]);
            OBAtom* atom2 = chain.GetAtomById(new_bond_ids[1]);
            bond_atoms.push_back(atom1->GetIdx());
            bond_atoms.push_back(atom2->GetIdx());

            // The angle atoms are between all triples involving the two linkers and the neighboring atoms
            FOR_NBORS_OF_ATOM(nbr, atom2) {
                if (nbr->GetIdx() != atom1->GetIdx())
                    all_angles_.push_back({atom1->GetIdx() + offset, atom2->GetIdx() + offset, nbr->GetIdx() + offset});
            }
            FOR_NBORS_OF_ATOM(nbr, atom1) {
                if (nbr->GetIdx() != atom2->GetIdx())
                all_angles_.push_back({atom2->GetIdx() + offset, atom1->GetIdx() + offset, nbr->GetIdx() + offset});
            }
        }

        for (size_t angle_index = first_new_angle; angle_index < all_angles_.size(); ++angle_index) {
            array<AngleTermAtomDiagnostic, 3> identities;
            for (size_t atom_position = 0; atom_position < 3; ++atom_position) {
                const unsigned atom_index = all_angles_[angle_index][atom_position];
                OBAtom *atom = chain.GetAtom(atom_index - offset);
                OBResidue *residue = atom ? atom->GetResidue() : nullptr;
                auto &identity = identities[atom_position];
                identity.atom_index = atom_index;
                identity.atom_name = sourceValue(atom, "pnab_source_atom_name");
                if (identity.atom_name.empty())
                    identity.atom_name = residue ? trimAtomName(residue->GetAtomID(atom)) : "";
                identity.residue_name = sourceValue(atom, "pnab_constructed_residue");
                identity.residue_number = static_cast<int>(stoul(sourceValue(atom, "pnab_constructed_repeat")));
                identity.chain_identifier = sourceValue(atom, "pnab_constructed_chain");
                identity.source_molecule = sourceValue(atom, "pnab_source_molecule");
                if (identity.source_molecule.empty())
                    identity.source_molecule = backbone_source_file_;
                identity.source_atom_name = identity.atom_name;
                identity.source_unit = sourceValue(atom, "pnab_source_unit");
                const string source_index = sourceValue(atom, "pnab_source_atom_index");
                if (!source_index.empty())
                    identity.source_atom_index = static_cast<unsigned>(stoul(source_index));
                else {
                    const auto source = backbone_source_atom_indices_.find(identity.atom_name);
                    if (source != backbone_source_atom_indices_.end())
                        identity.source_atom_index = source->second;
                }
            }
            angle_term_atom_identities_.push_back(identities);
        }

        // Ignore all other atoms in the bond calculation
        FOR_ATOMS_OF_MOL(a, chain) {
            if (!(find(bond_atoms.begin(), bond_atoms.end(), a->GetIdx()) != bond_atoms.end()))
                constraintsBond_.AddIgnore(a->GetIdx() + offset);
        }
    }

    // ignore all atoms in the bond calculation for the other strands
    else {
        FOR_ATOMS_OF_MOL(a, chain)
            constraintsBond_.AddIgnore(a->GetIdx() + offset);
    }

    // Determine torsion atoms in the strand
    OBRotorList rl;
    OBBitVec fix_bonds(chain.NumAtoms());
    rl.Setup(chain);
    rl.SetRotAtomsByFix(chain);
    OBRotorIterator ri;
    OBRotor *r = rl.BeginRotor(ri);

    while(r) {
        vector<int> v = r->GetDihedralAtoms();
        FOR_NBORS_OF_ATOM(nbr, chain.GetAtom(v[1])) {
            if (nbr->GetIdx() == v[2])
                continue;
            FOR_NBORS_OF_ATOM(nbr2, chain.GetAtom(v[2])) {
                if (nbr2->GetIdx() == v[1])
                    continue;
                unsigned num = residue_map[nbr->GetIdx()];
                // Exclude dihedral angles in two different residues as these bonds are not
                // rotated in the conformation search
                if ((residue_map[v[1]] == num) &&
                    (residue_map[v[2]] == num) &&
                    (residue_map[nbr2->GetIdx()] == num)) {
                    // These are the correct torsional angles that we want to compute energies for
                    bool fixed = false;
                    // Determine whether this angle is fixed
                    for (auto bond: fixed_bonds_vec) {
                        if ((find(bond.begin(), bond.end(), v[1]) != bond.end()) && (find(bond.begin(), bond.end(), v[2]) != bond.end())) {
                            is_fixed_bond.push_back(true);
                            fixed = true;
                            break;
                        }
                    }
                    if (!fixed)
                        is_fixed_bond.push_back(false);
                    all_torsions_.push_back({nbr->GetIdx() + offset, v[1] + offset, v[2] + offset, nbr2->GetIdx() + offset});
                }
            }
        }

        r = rl.NextRotor(ri);
    }
}

void Chain::setupClassSeamConstraints() {
    for (unsigned class_index = 0; class_index < 2; ++class_index) {
        if (!class_seam_available_[class_index])
            continue;
        FOR_ATOMS_OF_MOL(atom, combined_chain_) {
            if (find(class_bond_atoms_[class_index].begin(), class_bond_atoms_[class_index].end(),
                     atom->GetIdx()) == class_bond_atoms_[class_index].end())
                class_bond_constraints_[class_index].AddIgnore(atom->GetIdx());
        }
    }
}

bool Chain::evaluateClassSeamTerms(unsigned class_index, double &bond_energy, double &angle_energy,
                                   bool &bond_available, bool &angle_available,
                                   string &failure_stage) {
    string label = class_index == 0 ? "cyp" : "mep";
    if (!class_seam_available_[class_index]) {
        if (failure_stage == "none")
            failure_stage = label + "_seam_unavailable";
        return false;
    }

    if (pFF_->Setup(combined_chain_, class_bond_constraints_[class_index])) {
        bond_energy = pFF_->E_Bond(false);
        if (!isKCAL_)
            bond_energy *= KJ_TO_KCAL;
        bond_available = true;
    } else if (failure_stage == "none") {
        failure_stage = label + "_bond_setup";
    }

    OBBitVec empty_group;
    pFF_->AddIntraGroup(empty_group);
    for (auto triple : class_angles_[class_index]) {
        OBBitVec bit;
        for (auto atom_index : triple)
            bit.SetBitOn(atom_index);
        pFF_->AddIntraGroup(bit);
    }
    if (pFF_->Setup(combined_chain_, constraintsAng_)) {
        angle_energy = pFF_->E_Angle(false);
        if (!isKCAL_)
            angle_energy *= KJ_TO_KCAL;
        angle_available = true;
    } else if (failure_stage == "none") {
        failure_stage = label + "_angle_setup";
    }
    pFF_->ClearGroups();
    return bond_available && angle_available;
}

void Chain::setCoordsForChain(double *xyz, double *conf, PNAB::HelicalParameters &hp,
                              std::vector<unsigned> &num_bu_atoms,
                              std::vector<unsigned> &bb_start_index, std::vector<double *> &base_coords_vec,
                              std::vector<unsigned> &deleted_atoms_ids, unsigned chain_index,
                              bool class_specific_backbone) {

    // Rotation for hexad
    double twist = chain_index * 60.0 * DEG_TO_RAD;
    matrix3x3 z_rot = {{cos(twist), -sin(twist), 0},{sin(twist), cos(twist), 0}, {0, 0, 1}};

    // Reflection for both the duplex and the hexad
    matrix3x3 change_sign = {{1, 0, 0},{0, -1, 0}, {0, 0, -1}};

    //// Reflection that we can apply if we want the same orientation as that of 3DNA
    //matrix3x3 change_sign2 = {{-1, 0, 0},{0, 1, 0}, {0, 0, -1}};

    // Get the global rotation and translations
    auto g_rot = hp.getGlobalRotationMatrix(false, false);
    auto g_trans = hp.getGlobalTranslationVec(false, false);
    unsigned xyzI = 0, local_offset = 0, deleted_atom_index = 0;

    // Get the correct beginning index for the duplex and the hexad
    for (int i=0; i<chain_index; i++) {
        if (build_strand_[i])
            xyzI += 3 * v_chain_[i].NumAtoms();
    }

    // Setup the coordinates for each nucleotide
    for (unsigned i = 0; i < chain_length_; ++i) {
        auto n = num_bu_atoms[i];
        auto r = bb_start_index[i];
        // Get the step translation and rotation 
        auto s_trans = hp.getStepTranslationVec(i, false, false);
        auto s_rot   = hp.getStepRotationMatrix(i, false, false);

        // Set the coordinates for the nucleobases
        double *base_coords = base_coords_vec[i];
        for (unsigned baseI = 0; baseI < r - 1; ++baseI) {
            vector3 v3;
            v3.Set(base_coords + 3 * baseI);

            if (!strand_orientation_[chain_index])
                v3 *= change_sign;

            v3 *= hp.getStepRotationMatrix(1, true, (bool) chain_index);
            v3 *= hp.getGlobalRotationMatrix(true, (bool) chain_index);
            v3 += hp.getStepTranslationVec(1, true, (bool) chain_index);
            v3 += hp.getGlobalTranslationVec(true, (bool) chain_index);
            
            v3 *= g_rot;
            v3 += g_trans;
            v3 *= s_rot;
            v3 += s_trans;

            if (hexad_)
                v3 *= z_rot;

            //// Reflect to get the orientation that agrees with 3DNA for DNA/RNA
            //v3 *=  change_sign2;

            v3.Get(xyz + xyzI);
            xyzI += 3;
        }

        // Set the coordinates for backbone
        unsigned monomer_index = class_specific_backbone ? r - 1 : monomer_bb_index_range_[0] - 1;
        for (unsigned bbI = r - 1; bbI < n; bbI++) {
            if (deleted_atoms_ids.empty() || bbI + local_offset + 1 != deleted_atoms_ids[deleted_atom_index] + 1) {
                vector3 v3;
                v3.Set(conf + 3 * monomer_index);

                if (!strand_orientation_[chain_index])
                     v3 *= change_sign;

                v3 *= hp.getStepRotationMatrix(1, true, (bool) chain_index);
                v3 *= hp.getGlobalRotationMatrix(true, (bool) chain_index);
                v3 += hp.getStepTranslationVec(1, true, (bool) chain_index);
                v3 += hp.getGlobalTranslationVec(true, (bool) chain_index);
 
                v3 *= g_rot;
                v3 += g_trans;
                v3 *= s_rot;
                v3 += s_trans;

                if (hexad_)
                    v3 *= z_rot;

                //// Reflect to get the orientation that agrees with 3DNA for DNA/RNA
                //v3 *=  change_sign2;

                v3.Get(xyz + xyzI);
                xyzI += 3;
            } else {
                deleted_atom_index++;
            }
            monomer_index++;
        }
        local_offset += n;
    }

}
