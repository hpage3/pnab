/**@file
 * @brief Deterministic two-class CYP/MEP conformer evaluation.
 */

#include "TwoClassEvaluator.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <fstream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <openbabel/obconversion.h>
#include <openbabel/obiter.h>

using namespace std;
using namespace PNAB;
using namespace OpenBabel;

namespace {
using Vec3 = array<double, 3>;
using Mat3 = array<array<double, 3>, 3>;

Vec3 add(Vec3 a, Vec3 b) { return {{a[0]+b[0], a[1]+b[1], a[2]+b[2]}}; }
Vec3 sub(Vec3 a, Vec3 b) { return {{a[0]-b[0], a[1]-b[1], a[2]-b[2]}}; }
Vec3 scale(Vec3 a, double s) { return {{a[0]*s, a[1]*s, a[2]*s}}; }
double dot(Vec3 a, Vec3 b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
Vec3 cross(Vec3 a, Vec3 b) { return {{a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]}}; }
double norm(Vec3 a) { return sqrt(dot(a,a)); }
bool normalize(Vec3 a, Vec3 &out) { double n=norm(a); if (!(n>1e-12) || !isfinite(n)) return false; out=scale(a,1.0/n); return true; }
double clampDot(double value) { return max(-1.0, min(1.0, value)); }
double angleDeg(Vec3 a, Vec3 b) { return acos(clampDot(dot(a,b))) / DEG_TO_RAD; }
Vec3 asArray(const vector3 &v) { return {{v.GetX(), v.GetY(), v.GetZ()}}; }
double pointAngle(Vec3 a, Vec3 b, Vec3 c) { Vec3 u,v; if(!normalize(sub(a,b),u)||!normalize(sub(c,b),v)) return numeric_limits<double>::quiet_NaN(); return angleDeg(u,v); }
double torsionDeg(Vec3 p1, Vec3 p2, Vec3 p3, Vec3 p4) {
    Vec3 b1=sub(p2,p1), b2=sub(p3,p2), b3=sub(p4,p3), n1,n2,b2u;
    if(!normalize(cross(b1,b2),n1)||!normalize(cross(b2,b3),n2)||!normalize(b2,b2u)) return numeric_limits<double>::quiet_NaN();
    return remainder(atan2(dot(cross(n1,n2),b2u),dot(n1,n2))/DEG_TO_RAD,360.0);
}
Mat3 multiply(Mat3 a, Mat3 b) { Mat3 o{}; for(int i=0;i<3;i++) for(int j=0;j<3;j++) for(int k=0;k<3;k++) o[i][j]+=a[i][k]*b[k][j]; return o; }
Mat3 transpose(Mat3 a) { Mat3 o{}; for(int i=0;i<3;i++) for(int j=0;j<3;j++) o[i][j]=a[j][i]; return o; }
double determinant(Mat3 m) { return m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])-m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])+m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]); }
double orthonormalError(Mat3 m) { Mat3 q=multiply(m,transpose(m)); double e=0; for(int i=0;i<3;i++) for(int j=0;j<3;j++) e=max(e,abs(q[i][j]-(i==j?1.0:0.0))); return e; }
bool makeFrame(Vec3 x_direction, Vec3 secondary, Mat3 &frame) {
    Vec3 x,y,z;
    if(!normalize(x_direction,x)) return false;
    Vec3 projected=sub(secondary,scale(x,dot(secondary,x)));
    if(!normalize(projected,y)||!normalize(cross(x,y),z)) return false;
    frame={{x,y,z}}; return true;
}
void rotationRepresentations(Mat3 r, double &angle, Vec3 &axis, array<double,4> &q) {
    double c=clampDot((r[0][0]+r[1][1]+r[2][2]-1.0)/2.0);
    double rad=acos(c); angle=rad/DEG_TO_RAD;
    double qw=sqrt(max(0.0,1.0+r[0][0]+r[1][1]+r[2][2]))/2.0;
    double qx=sqrt(max(0.0,1.0+r[0][0]-r[1][1]-r[2][2]))/2.0;
    double qy=sqrt(max(0.0,1.0-r[0][0]+r[1][1]-r[2][2]))/2.0;
    double qz=sqrt(max(0.0,1.0-r[0][0]-r[1][1]+r[2][2]))/2.0;
    qx=copysign(qx,r[2][1]-r[1][2]); qy=copysign(qy,r[0][2]-r[2][0]); qz=copysign(qz,r[1][0]-r[0][1]);
    q={{qw,qx,qy,qz}};
    Vec3 av{{qx,qy,qz}}; if(!normalize(av,axis)) axis={{1,0,0}};
}

void enrichEndpointFromSeams(EndpointOrientationGeometryData &geometry,
                             const PeriodicSeamGeometryData &seams) {
    for (const auto &seam : seams.seams) {
        const string canonical_strand = seam.residue_class == "CYP" ? "A" : "B";
        if (seam.source_repeat_index != 1 || seam.strand != canonical_strand)
            continue;
        auto &class_result = geometry.class_results[seam.residue_class];
        class_result.periodic_omega_degrees = seam.omega_degrees;
        class_result.periodic_omega_trans_deviation_degrees = seam.omega_trans_deviation_degrees;
        for (auto &mapping : class_result.atom_mapping) {
            if (mapping.role == "retained_CA_prime") { mapping.assembled_chain_index_available=true; mapping.assembled_chain_index=seam.omega_atom_indices[0]; }
            else if (mapping.role == "retained_C_prime") { mapping.assembled_chain_index_available=true; mapping.assembled_chain_index=seam.omega_atom_indices[1]; }
            else if (mapping.role == "retained_N_double_prime") { mapping.assembled_chain_index_available=true; mapping.assembled_chain_index=seam.omega_atom_indices[2]; }
            else if (mapping.role == "duplicate_CA") { mapping.assembled_chain_index_available=true; mapping.assembled_chain_index=seam.omega_atom_indices[3]; }
            else if (mapping.role == "duplicate_C") { mapping.assembled_chain_index_available=true; mapping.assembled_chain_index=seam.phi_atom_indices[3]; }
            else if (mapping.role == "retained_H_double_prime" && seam.endpoint_auxiliary_atom_indices[0]) { mapping.assembled_chain_index_available=true; mapping.assembled_chain_index=seam.endpoint_auxiliary_atom_indices[0]; }
            else if (mapping.role == "retained_O_prime" && seam.endpoint_auxiliary_atom_indices[1]) { mapping.assembled_chain_index_available=true; mapping.assembled_chain_index=seam.endpoint_auxiliary_atom_indices[1]; }
            else if (mapping.role == "duplicate_class_attachment_CB" && seam.endpoint_auxiliary_atom_indices[2]) { mapping.assembled_chain_index_available=true; mapping.assembled_chain_index=seam.endpoint_auxiliary_atom_indices[2]; }
        }
    }
}

string trimAtomName(const string &value) {
    size_t first = value.find_first_not_of(" \t\r\n");
    if (first == string::npos)
        return "";
    size_t last = value.find_last_not_of(" \t\r\n");
    return value.substr(first, last - first + 1);
}

string sourceAtomRole(OBMol &molecule, int index) {
    OBAtom *atom = molecule.GetAtom(index);
    OBResidue *residue = atom ? atom->GetResidue() : nullptr;
    if (!residue)
        return "";
    return trimAtomName(residue->GetAtomID(atom));
}

string schemaMismatch(size_t rotor_index, const string &field) {
    ostringstream message;
    message << "CYP/MEP rotor schema mismatch at retained rotor "
            << rotor_index + 1 << ": " << field;
    return message.str();
}
}

TwoClassEvaluator::TwoClassEvaluator(RuntimeParameters runtime_params, Backbone backbone,
                                     HelicalParameters helical_params, Bases bases)
    : runtime_params_(runtime_params), backbone_(backbone),
      helical_params_(helical_params), bases_(bases) {
    if (runtime_params_.strand.empty())
        throw runtime_error("Two-class evaluator requires a non-empty strand");
    if (!runtime_params_.is_hexad)
        throw runtime_error("Two-class evaluator requires is_hexad=true");
    if (runtime_params_.build_strand.size() != 6 ||
        any_of(runtime_params_.build_strand.begin(), runtime_params_.build_strand.end(),
               [](bool value) { return !value; }))
        throw runtime_error("Two-class evaluator requires all six strands A-F");

    string cyp_name = runtime_params_.strand[0];
    transform(cyp_name.begin(), cyp_name.end(), cyp_name.begin(), ::tolower);
    cyp_base_ = bases_.getBaseFromName(cyp_name);
    mep_base_ = bases_.getBaseFromName(cyp_base_.getBasePairName());
    if (cyp_base_.getCode() != "CYP" || mep_base_.getCode() != "MEP")
        throw runtime_error("Two-class evaluator requires strand[0]=CYP and its pair=MEP");
}

unique_ptr<TwoClassEvaluator::ClassUnitState>
TwoClassEvaluator::makeClassUnit(const string &label, Base base) {
    unique_ptr<ClassUnitState> state(new ClassUnitState());
    state->label = label;
    state->atom_roles.push_back("");
    state->template_serials.push_back(0);
    state->template_sources.push_back("");
    OBMol base_source = base.getMolecule();
    for (unsigned index = 1; index <= base_source.NumAtoms(); ++index) {
        if (index != base.linker[1]) {
            state->atom_roles.push_back(sourceAtomRole(base_source, index));
            state->template_serials.push_back(index);
            state->template_sources.push_back("class template PDB");
        }
    }
    OBMol backbone_source = backbone_.getMolecule();
    for (unsigned index = 1; index <= backbone_source.NumAtoms(); ++index) {
        if (index != backbone_.linker[1]) {
            state->atom_roles.push_back(sourceAtomRole(backbone_source, index));
            state->template_serials.push_back(index);
            state->template_sources.push_back("backbone PDB");
        }
    }
    state->base_unit = BaseUnit(base, backbone_, runtime_params_.glycosidic_bond_distance);
    state->molecule = state->base_unit.getMol();
    if (state->atom_roles.size() != state->molecule.NumAtoms() + 1)
        throw runtime_error(label + " source atom-role mapping does not match BaseUnit atom count");
    auto endpoints = state->base_unit.getBackboneLinkers();
    state->closure_endpoints = {{static_cast<unsigned>(endpoints[0]),
                                 static_cast<unsigned>(endpoints[1])}};

    auto base_range = state->base_unit.getBaseIndexRange();
    OBBitVec fixed_atoms(state->molecule.NumAtoms());
    for (unsigned i = static_cast<unsigned>(base_range[0]); i <= base_range[1]; ++i)
        fixed_atoms.SetBitOn(i);

    if (!state->rotor_list.Setup(state->molecule))
        throw runtime_error(label + " OBRotorList setup failed");
    state->rotor_list.SetFixAtoms(fixed_atoms);
    state->rotor_list.SetRotAtomsByFix(state->molecule);

    auto fixed_bonds = state->base_unit.getFixedBonds();
    OBRotorIterator iterator;
    OBRotor *rotor = state->rotor_list.BeginRotor(iterator);
    while (rotor) {
        vector<int> quartet = rotor->GetDihedralAtoms();
        unsigned a1 = static_cast<unsigned>(quartet[1]);
        unsigned a2 = static_cast<unsigned>(quartet[2]);
        bool retain = true;
        for (auto fixed : fixed_bonds) {
            if ((a1 == fixed[0] && a2 == fixed[1]) ||
                (a1 == fixed[1] && a2 == fixed[0]))
                retain = false;
        }
        if (a1 < base_range[1] && a2 < base_range[1])
            retain = false;

        if (retain) {
            state->retained_rotors.push_back(rotor);
            RotorSchemaEntry entry;
            entry.quartet_indices = quartet;
            for (int index : quartet)
                entry.quartet_roles.push_back(state->atom_roles[index]);
            entry.central_atom_roles = {entry.quartet_roles[1], entry.quartet_roles[2]};
            OBBond *bond = state->molecule.GetBond(a1, a2);
            entry.bond_order = bond ? bond->GetBondOrder() : 0;
            const vector<int> &rotating_atoms =
                static_cast<const OBRotor *>(rotor)->GetRotAtoms();
            for (int coordinate_offset : rotating_atoms) {
                int atom_index = coordinate_offset / 3 + 1;
                entry.rotating_atom_indices.push_back(atom_index);
                entry.rotating_atom_name_mask.push_back(state->atom_roles[atom_index]);
            }
            state->schema.push_back(entry);
        }
        rotor = state->rotor_list.NextRotor(iterator);
    }
    return state;
}

void TwoClassEvaluator::validateSchemas(const ClassUnitState &cyp,
                                        const ClassUnitState &mep) const {
    if (cyp.schema.size() != mep.schema.size())
        throw runtime_error("CYP/MEP rotor schema mismatch: retained rotor counts differ");
    if (cyp.schema.size() != 4)
        throw runtime_error("Two-class evaluator requires exactly four retained rotors per class");
    for (size_t i = 0; i < cyp.schema.size(); ++i) {
        if (cyp.schema[i].central_atom_roles != mep.schema[i].central_atom_roles)
            throw runtime_error(schemaMismatch(i, "central atom roles differ"));
        if (cyp.schema[i].bond_order != mep.schema[i].bond_order)
            throw runtime_error(schemaMismatch(i, "central bond orders differ"));
        if (cyp.schema[i].quartet_roles != mep.schema[i].quartet_roles)
            throw runtime_error(schemaMismatch(i, "complete quartet roles differ"));
        if (cyp.schema[i].rotating_atom_name_mask != mep.schema[i].rotating_atom_name_mask)
            throw runtime_error(schemaMismatch(i, "rotating-side atom-name masks differ"));
    }
}

vector<double> TwoClassEvaluator::applyAngles(ClassUnitState &state,
                                               const vector<double> &angles) const {
    if (angles.size() != state.retained_rotors.size()) {
        ostringstream message;
        message << state.label << " angle vector has " << angles.size()
                << " values; expected " << state.retained_rotors.size();
        throw runtime_error(message.str());
    }
    double *coordinates = state.molecule.GetCoordinates();
    for (size_t i = 0; i < angles.size(); ++i)
        state.retained_rotors[i]->SetToAngle(coordinates, angles[i] * DEG_TO_RAD);
    return measuredAngles(state);
}

vector<double> TwoClassEvaluator::measuredAngles(const ClassUnitState &state) const {
    double *coordinates = const_cast<OBMol &>(state.molecule).GetCoordinates();
    vector<double> measured;
    for (auto rotor : state.retained_rotors)
        measured.push_back(rotor->CalcTorsion(coordinates) / DEG_TO_RAD);
    return measured;
}

double TwoClassEvaluator::closureDistance(const ClassUnitState &state) {
    vector3 head = state.molecule.GetAtom(state.closure_endpoints[0])->GetVector();
    vector3 tail = state.molecule.GetAtom(state.closure_endpoints[1])->GetVector();
    auto global_rotation = helical_params_.getGlobalRotationMatrix(false, false);
    auto global_translation = helical_params_.getGlobalTranslationVec(false, false);
    tail *= global_rotation;
    tail += global_translation;
    head *= global_rotation;
    head += global_translation;
    tail *= helical_params_.getStepRotationMatrix(1, false, false);
    tail += helical_params_.getStepTranslationVec(1, false, false);
    return sqrt(head.distSq(tail));
}

EndpointClassGeometry TwoClassEvaluator::endpointOrientationGeometry(
    const ClassUnitState &state, double positional_closure) {
    EndpointClassGeometry out;
    out.evaluated = true;
    out.residue_class = state.label;
    out.positional_closure_angstrom = positional_closure;

    auto find_index = [&](const string &name) -> unsigned {
        unsigned found = 0;
        for (unsigned i = 1; i < state.atom_roles.size(); ++i) {
            if (state.atom_roles[i] == name) {
                if (found)
                    return 0;
                found = i;
            }
        }
        return found;
    };
    auto add_mapping = [&](const string &role, const string &name,
                           const string &repeat_role, const string &strand_role) {
        EndpointAtomMapping item;
        item.role = role; item.atom_name = name; item.repeat_role = repeat_role;
        item.strand_role = strand_role;
        unsigned index = find_index(name);
        if (index) {
            item.base_unit_index = index;
            item.template_serial = state.template_serials[index];
            item.confidence = "high";
            item.evidence_source = state.template_sources[index] +
                "; unique runtime atom name; BaseUnit covalent topology";
        } else {
            item.confidence = "unavailable";
            item.evidence_source = "atom name missing or ambiguous in BaseUnit";
        }
        out.atom_mapping.push_back(item);
    };
    add_mapping("retained_N_double_prime", "N''", "repeat_i_retained", "canonical_class_strand");
    add_mapping("retained_C_prime", "C'", "repeat_i_retained", "canonical_class_strand");
    add_mapping("retained_H_double_prime", "H''", "repeat_i_retained", "canonical_class_strand");
    add_mapping("retained_CA_prime", "CA'", "repeat_i_retained", "canonical_class_strand");
    add_mapping("retained_O_prime", "O'", "repeat_i_retained", "canonical_class_strand");
    add_mapping("duplicate_N", "N", "repeat_i_plus_1_pre_deletion", "canonical_class_strand");
    add_mapping("duplicate_CA", "CA", "repeat_i_plus_1_pre_deletion", "canonical_class_strand");
    add_mapping("duplicate_H1", "H1", "repeat_i_plus_1_pre_deletion", "canonical_class_strand");
    add_mapping("duplicate_C", "C", "repeat_i_plus_1_pre_deletion", "canonical_class_strand");
    add_mapping("duplicate_class_attachment_CB", "CB", "repeat_i_plus_1_pre_deletion", "class_template_attachment");

    auto idx = [&](const string &name) { return find_index(name); };
    unsigned n2=idx("N''"), cp=idx("C'"), h2=idx("H''"), cap=idx("CA'"), op=idx("O'");
    unsigned n=idx("N"), ca=idx("CA"), h1=idx("H1"), c=idx("C"), cb=idx("CB");
    auto bonded = [&](unsigned a, unsigned b) { return a && b && state.molecule.GetBond(a,b); };
    auto point = [&](unsigned atom_index, bool duplicate) {
        vector3 v=state.molecule.GetAtom(atom_index)->GetVector();
        v *= helical_params_.getGlobalRotationMatrix(false,false);
        v += helical_params_.getGlobalTranslationVec(false,false);
        if (duplicate) {
            v *= helical_params_.getStepRotationMatrix(1,false,false);
            v += helical_params_.getStepTranslationVec(1,false,false);
        }
        return asArray(v);
    };
    bool core = bonded(cp,n2) && bonded(cap,cp) && bonded(n,ca) && bonded(ca,c);
    if (!core) {
        out.tangent.reason = "required named atoms are unavailable or fail covalent-bond validation";
        out.nh_direction.reason = out.tangent.reason;
        out.plane_normals.reason = out.tangent.reason;
        out.endpoint_frames.reason = out.tangent.reason;
        return out;
    }
    Vec3 Pcp=point(cp,false), Pn2=point(n2,false), Pcap=point(cap,false), Pop=point(op,false);
    Vec3 Pn=point(n,true), Pca=point(ca,true), Pc=point(c,true);
    bool hydrogens_ok=bonded(n2,h2)&&bonded(n,h1);
    Vec3 Ph2=hydrogens_ok ? point(h2,false) : Vec3{{0,0,0}};
    Vec3 Ph1=hydrogens_ok ? point(h1,true) : Vec3{{0,0,0}};
    Vec3 retained_tangent, duplicate_tangent;
    if (normalize(sub(Pn2,Pcp),retained_tangent) && normalize(sub(Pca,Pn),duplicate_tangent)) {
        out.tangent.available=true;
        // Canonical seam-approach vectors point from each adjacent heavy atom
        // toward its seam nitrogen: C'->N'' and CA->N.  The chemically useful
        // chain-progression reversal N->CA is reported separately.
        Vec3 duplicate_approach=scale(duplicate_tangent,-1);
        out.tangent.retained_vector=retained_tangent; out.tangent.duplicate_vector=duplicate_approach;
        out.tangent.dot_product=dot(retained_tangent,duplicate_approach);
        out.tangent.unsigned_angle_degrees=angleDeg(retained_tangent,duplicate_approach);
        out.reversed_tangent_angle_degrees=angleDeg(retained_tangent,duplicate_tangent);
    } else out.tangent.reason="zero-length tangent";

    Vec3 retained_normal, duplicate_normal;
    bool normals_ok=hydrogens_ok &&
                    normalize(cross(sub(Pn2,Pcp),sub(Ph2,Pcp)),retained_normal) &&
                    normalize(cross(sub(Pca,Pn),sub(Ph1,Pn)),duplicate_normal);
    if (normals_ok) {
        out.plane_normals.available=true;
        out.plane_normals.retained_normal=retained_normal;
        out.plane_normals.duplicate_normal=duplicate_normal;
        out.plane_normals.dot_product=dot(retained_normal,duplicate_normal);
        out.plane_normals.ordered_angle_degrees=angleDeg(retained_normal,duplicate_normal);
        out.plane_normals.orientation_insensitive_angle_degrees=
            acos(clampDot(abs(out.plane_normals.dot_product)))/DEG_TO_RAD;
        Vec3 duplicate_approach=scale(duplicate_tangent,-1);
        Vec3 projected=sub(duplicate_approach,scale(retained_normal,dot(duplicate_approach,retained_normal))), projected_u;
        if(out.tangent.available && normalize(projected,projected_u)) {
            out.tangent.signed_projected_angle_available=true;
            out.tangent.signed_projected_angle_degrees=atan2(dot(retained_normal,cross(retained_tangent,projected_u)),dot(retained_tangent,projected_u))/DEG_TO_RAD;
        }
    } else { out.plane_normals.degenerate=true; out.plane_normals.reason="collinear or coincident plane atoms"; }

    Vec3 retained_nh, duplicate_nh;
    if(hydrogens_ok && normalize(sub(Ph2,Pn2),retained_nh) && normalize(sub(Ph1,Pn),duplicate_nh)) {
        out.nh_direction.available=true;
        out.nh_direction.retained_vector=retained_nh; out.nh_direction.duplicate_vector=duplicate_nh;
        out.nh_direction.dot_product=dot(retained_nh,duplicate_nh);
        out.nh_direction.unsigned_angle_degrees=angleDeg(retained_nh,duplicate_nh);
    } else out.nh_direction.reason="H'' or H1 unavailable, ambiguous, unbonded, or degenerate";

    Mat3 retained_frame{}, duplicate_frame{};
    Vec3 retained_secondary = out.nh_direction.available ? retained_nh : sub(Pcap,Pn2);
    Vec3 duplicate_secondary = out.nh_direction.available ? duplicate_nh : sub(Pc,Pn);
    if(out.tangent.available && makeFrame(retained_tangent,retained_secondary,retained_frame) &&
       makeFrame(duplicate_tangent,duplicate_secondary,duplicate_frame)) {
        out.endpoint_frames.available=true;
        out.endpoint_frames.construction=out.nh_direction.available ? "hydrogen_based" : "heavy_atom_fallback";
        out.endpoint_frames.retained_frame=retained_frame; out.endpoint_frames.duplicate_frame=duplicate_frame;
        out.endpoint_frames.relative_rotation=multiply(duplicate_frame,transpose(retained_frame));
        out.endpoint_frames.retained_orthonormality_error=orthonormalError(retained_frame);
        out.endpoint_frames.duplicate_orthonormality_error=orthonormalError(duplicate_frame);
        out.endpoint_frames.relative_rotation_determinant=determinant(out.endpoint_frames.relative_rotation);
        rotationRepresentations(out.endpoint_frames.relative_rotation,out.endpoint_frames.rotation_angle_degrees,
                                out.endpoint_frames.axis,out.endpoint_frames.quaternion_wxyz);
    } else { out.endpoint_frames.degenerate=true; out.endpoint_frames.reason="primary or projected secondary frame direction is degenerate"; }

    out.periodic_omega_degrees=torsionDeg(Pcap,Pcp,Pn2,Pca);
    out.periodic_omega_trans_deviation_degrees=min(abs(out.periodic_omega_degrees-180.0),abs(out.periodic_omega_degrees+180.0));
    out.seam_n_ca_bond_length_angstrom=norm(sub(Pn2,Pca));
    out.c_n_ca_angle_degrees=pointAngle(Pcp,Pn2,Pca);
    out.n_ca_c_angle_degrees=pointAngle(Pn2,Pca,Pc);

    double max_rigid=0.0, max_repeat=0.0;
    auto rotated=[&](Vec3 v,double degrees){ double a=degrees*DEG_TO_RAD; return Vec3{{cos(a)*v[0]-sin(a)*v[1],sin(a)*v[0]+cos(a)*v[1],v[2]}}; };
    Vec3 duplicate_approach=scale(duplicate_tangent,-1);
    for(int k=1;k<6;k++) max_rigid=max(max_rigid,abs(angleDeg(rotated(retained_tangent,60*k),rotated(duplicate_approach,60*k))-out.tangent.unsigned_angle_degrees));
    auto step=helical_params_.getStepRotationMatrix(1,false,false);
    vector3 rt(retained_tangent[0],retained_tangent[1],retained_tangent[2]), dt(duplicate_approach[0],duplicate_approach[1],duplicate_approach[2]);
    for(int k=1;k<15;k++){ rt*=step; dt*=step; max_repeat=max(max_repeat,abs(angleDeg(asArray(rt),asArray(dt))-out.tangent.unsigned_angle_degrees)); }
    out.maximum_rigid_rotation_scalar_variation=max_rigid;
    out.maximum_repeated_seam_scalar_variation=max_repeat;
    (void)Pop; (void)cb;
    return out;
}

TwoClassEvaluationResult TwoClassEvaluator::evaluate(const vector<double> &cyp_angles,
                                                     const vector<double> &mep_angles,
                                                     bool include_all_seam_geometry,
                                                     bool include_seam_geometry_if_closure_passes,
                                                     bool include_endpoint_orientation_geometry,
                                                     bool include_endpoint_orientation_if_closure_passes) {
    auto cyp = makeClassUnit("CYP", cyp_base_);
    auto mep = makeClassUnit("MEP", mep_base_);
    validateSchemas(*cyp, *mep);

    TwoClassEvaluationResult result;
    result.requested_cyp_angles = cyp_angles;
    result.requested_mep_angles = mep_angles;
    result.measured_cyp_angles = applyAngles(*cyp, cyp_angles);
    result.measured_mep_angles = applyAngles(*mep, mep_angles);
    result.cyp_closure_distance = closureDistance(*cyp);
    result.mep_closure_distance = closureDistance(*mep);
    bool evaluate_endpoint_orientation = include_endpoint_orientation_geometry ||
        (include_endpoint_orientation_if_closure_passes &&
         result.cyp_closure_distance <= runtime_params_.max_distance &&
         result.mep_closure_distance <= runtime_params_.max_distance);
    if (evaluate_endpoint_orientation) {
        result.endpoint_orientation_geometry.evaluated = true;
        result.endpoint_orientation_geometry.class_results["CYP"] =
            endpointOrientationGeometry(*cyp, result.cyp_closure_distance);
        result.endpoint_orientation_geometry.class_results["MEP"] =
            endpointOrientationGeometry(*mep, result.mep_closure_distance);
    }
    result.cyp_rotor_schema = cyp->schema;
    result.mep_rotor_schema = mep->schema;
    result.rotor_schemas_correspond = true;
    result.coordinate_buffers_distinct =
        cyp->molecule.GetCoordinates() != mep->molecule.GetCoordinates();
    result.cyp_base_unit_atom_count = cyp->molecule.NumAtoms();
    result.mep_base_unit_atom_count = mep->molecule.NumAtoms();
    result.cyp_closure_endpoints = cyp->closure_endpoints;
    result.mep_closure_endpoints = mep->closure_endpoints;

    auto backbone_range = cyp->base_unit.getBackboneIndexRange();
    array<unsigned, 2> chain_range{{static_cast<unsigned>(backbone_range[0]),
                                    static_cast<unsigned>(backbone_range[1])}};
    bool evaluate_seam_geometry = include_all_seam_geometry || evaluate_endpoint_orientation ||
        (include_seam_geometry_if_closure_passes &&
         result.cyp_closure_distance <= runtime_params_.max_distance &&
         result.mep_closure_distance <= runtime_params_.max_distance);
    Chain two_class_chain(bases_, backbone_, runtime_params_.strand, runtime_params_.ff_type,
                          chain_range, runtime_params_.is_hexad, runtime_params_.build_strand,
                          runtime_params_.strand_orientation,
                          runtime_params_.glycosidic_bond_distance, evaluate_seam_geometry);
    result.two_class_energy = two_class_chain.generateTwoClassConformerData(
        cyp->molecule.GetCoordinates(), mep->molecule.GetCoordinates(), helical_params_,
        nullptr, evaluate_seam_geometry);
    if (evaluate_endpoint_orientation) {
        enrichEndpointFromSeams(result.endpoint_orientation_geometry,
                                result.two_class_energy.periodic_seam_geometry);
    }

    // Exercise the unmodified legacy single-buffer path deterministically for
    // regression comparison. It intentionally sends the CYP coordinate buffer
    // to all six strands, exactly as ConformationSearch does.
    Chain legacy_chain(bases_, backbone_, runtime_params_.strand, runtime_params_.ff_type,
                       chain_range, runtime_params_.is_hexad, runtime_params_.build_strand,
                       runtime_params_.strand_orientation,
                       runtime_params_.glycosidic_bond_distance);
    vector<double> unbounded_filters(5, numeric_limits<double>::infinity());
    result.legacy_shared_coordinate_reference = legacy_chain.generateConformerData(
        cyp->molecule.GetCoordinates(), helical_params_, unbounded_filters);
    return result;
}

string TwoClassEvaluator::acceptanceFailureStage(double cyp_closure, double mep_closure,
                                                  const TwoClassEnergyData *energy) const {
    if (!isfinite(cyp_closure) || cyp_closure > runtime_params_.max_distance)
        return "CYP_closure";
    if (!isfinite(mep_closure) || mep_closure > runtime_params_.max_distance)
        return "MEP_closure";
    if (!energy)
        return "none";
    if (!energy->cyp_bond_available || !isfinite(energy->cyp_bond_energy))
        return "CYP_bond_unavailable";
    if (energy->cyp_bond_energy > runtime_params_.energy_filter[0])
        return "CYP_bond";
    if (!energy->mep_bond_available || !isfinite(energy->mep_bond_energy))
        return "MEP_bond_unavailable";
    if (energy->mep_bond_energy > runtime_params_.energy_filter[0])
        return "MEP_bond";
    if (!energy->cyp_angle_available || !isfinite(energy->cyp_angle_energy))
        return "CYP_angle_unavailable";
    if (energy->cyp_angle_energy > runtime_params_.energy_filter[1])
        return "CYP_angle";
    if (!energy->mep_angle_available || !isfinite(energy->mep_angle_energy))
        return "MEP_angle_unavailable";
    if (energy->mep_angle_energy > runtime_params_.energy_filter[1])
        return "MEP_angle";
    if (!energy->torsion_available || !isfinite(energy->torsion_energy))
        return "torsion_unavailable";
    if (energy->torsion_energy > runtime_params_.energy_filter[2])
        return "torsion";
    if (!energy->vdw_available)
        return "VDW_unavailable";
    if (isnan(energy->vdw_energy))
        return "VDW_nan";
    if (energy->vdw_energy > runtime_params_.energy_filter[3])
        return "VDW";
    if (!energy->total_available)
        return "total_unavailable";
    if (isnan(energy->total_energy))
        return "total_nan";
    if (energy->total_energy > runtime_params_.energy_filter[4])
        return "total";
    return "none";
}

void TwoClassEvaluator::writeAcceptedCandidate(TwoClassAcceptedCandidate &candidate,
                                                const string &output_prefix) const {
    if (output_prefix.empty())
        return;
    ostringstream path;
    path << output_prefix << "_" << candidate.proposal_index << ".pdb";
    ofstream stream(path.str().c_str());
    if (!stream)
        throw runtime_error("Cannot open two-class candidate output: " + path.str());
    OBConversion conversion;
    if (!conversion.SetOutFormat("PDB"))
        throw runtime_error("Cannot initialize PDB output for two-class candidate");
    candidate.energy.molecule.SetTitle(path.str().c_str());
    conversion.SetOutStream(&stream);
    if (!conversion.Write(&candidate.energy.molecule))
        throw runtime_error("Cannot write two-class candidate output: " + path.str());
    candidate.pdb_path = path.str();
}

void TwoClassEvaluator::captureLedgerCandidate(
    TwoClassMonteCarloResult &result, uint64_t proposal_index, bool initial_seed,
    const vector<double> &requested_cyp, const vector<double> &requested_mep,
    const vector<double> &measured_cyp, const vector<double> &measured_mep,
    double cyp_closure, double mep_closure, const TwoClassEnergyData &energy,
    const EndpointOrientationGeometryData *endpoint_orientation,
    const string &failure_stage) const {
    if (!result.ledger_capture_enabled)
        return;
    TwoClassLedgerCandidate candidate;
    candidate.proposal_index = proposal_index;
    candidate.candidate_sequence_number = result.ledger_candidates.size() + 1;
    candidate.initial_seed = initial_seed;
    candidate.requested_cyp_angles = requested_cyp;
    candidate.requested_mep_angles = requested_mep;
    candidate.measured_cyp_angles = measured_cyp;
    candidate.measured_mep_angles = measured_mep;
    candidate.cyp_closure_distance = cyp_closure;
    candidate.mep_closure_distance = mep_closure;
    // Copy only scalar observations. In particular, do not retain or copy the
    // full six-strand molecule merely to serialize the ledger.
    candidate.energy.cyp_bond_energy = energy.cyp_bond_energy;
    candidate.energy.mep_bond_energy = energy.mep_bond_energy;
    candidate.energy.cyp_angle_energy = energy.cyp_angle_energy;
    candidate.energy.mep_angle_energy = energy.mep_angle_energy;
    candidate.energy.maximum_class_bond_energy = energy.maximum_class_bond_energy;
    candidate.energy.maximum_class_angle_energy = energy.maximum_class_angle_energy;
    candidate.energy.torsion_energy = energy.torsion_energy;
    candidate.energy.vdw_energy = energy.vdw_energy;
    candidate.energy.total_energy = energy.total_energy;
    candidate.energy.cyp_bond_available = energy.cyp_bond_available;
    candidate.energy.mep_bond_available = energy.mep_bond_available;
    candidate.energy.cyp_angle_available = energy.cyp_angle_available;
    candidate.energy.mep_angle_available = energy.mep_angle_available;
    candidate.energy.torsion_available = energy.torsion_available;
    candidate.energy.vdw_available = energy.vdw_available;
    candidate.energy.total_available = energy.total_available;
    candidate.periodic_seam_geometry = energy.periodic_seam_geometry;
    if (endpoint_orientation)
        candidate.endpoint_orientation_geometry = *endpoint_orientation;
    candidate.first_failure_stage = failure_stage;
    candidate.accepted = failure_stage == "none";
    result.ledger_candidates.push_back(candidate);
}

TwoClassMonteCarloResult TwoClassEvaluator::runMonteCarlo(
    const vector<double> &initial_cyp_angles,
    const vector<double> &initial_mep_angles,
    const string &output_prefix,
    bool capture_ledger,
    bool include_all_seam_geometry,
    bool capture_ledger_seam_geometry,
    bool include_endpoint_orientation_geometry,
    bool capture_ledger_endpoint_orientation_geometry) {
    if (runtime_params_.energy_filter.size() != 5)
        throw runtime_error("Two-class Monte Carlo requires exactly five energy thresholds");
    if (!(runtime_params_.monte_carlo_temperature > 0.0))
        throw runtime_error("Two-class Monte Carlo temperature must be positive");

    auto wall_start = chrono::steady_clock::now();
    TwoClassMonteCarloResult result;
    result.ledger_capture_enabled = capture_ledger;
    result.initial_evaluation = evaluate(
        initial_cyp_angles, initial_mep_angles,
        include_all_seam_geometry,
        capture_ledger && capture_ledger_seam_geometry,
        include_endpoint_orientation_geometry,
        capture_ledger && capture_ledger_endpoint_orientation_geometry);
    result.initial_first_failure_stage = acceptanceFailureStage(
        result.initial_evaluation.cyp_closure_distance,
        result.initial_evaluation.mep_closure_distance,
        &result.initial_evaluation.two_class_energy);
    result.initial_accepted = result.initial_first_failure_stage == "none";
    if (result.initial_evaluation.cyp_closure_distance <= runtime_params_.max_distance &&
        result.initial_evaluation.mep_closure_distance <= runtime_params_.max_distance) {
        captureLedgerCandidate(
            result, 0, true, initial_cyp_angles, initial_mep_angles,
            result.initial_evaluation.measured_cyp_angles,
            result.initial_evaluation.measured_mep_angles,
            result.initial_evaluation.cyp_closure_distance,
            result.initial_evaluation.mep_closure_distance,
            result.initial_evaluation.two_class_energy,
            result.initial_evaluation.endpoint_orientation_geometry.evaluated ?
                &result.initial_evaluation.endpoint_orientation_geometry : nullptr,
            result.initial_first_failure_stage);
    }
    if (runtime_params_.num_steps == 0) {
        result.runtime_seconds = chrono::duration<double>(
            chrono::steady_clock::now() - wall_start).count();
        return result;
    }

    auto cyp = makeClassUnit("CYP", cyp_base_);
    auto mep = makeClassUnit("MEP", mep_base_);
    validateSchemas(*cyp, *mep);
    vector<double> current_cyp = initial_cyp_angles;
    vector<double> current_mep = initial_mep_angles;
    applyAngles(*cyp, current_cyp);
    applyAngles(*mep, current_mep);

    auto backbone_range = cyp->base_unit.getBackboneIndexRange();
    array<unsigned, 2> chain_range{{static_cast<unsigned>(backbone_range[0]),
                                    static_cast<unsigned>(backbone_range[1])}};
    Chain chain(bases_, backbone_, runtime_params_.strand, runtime_params_.ff_type,
                chain_range, runtime_params_.is_hexad, runtime_params_.build_strand,
                runtime_params_.strand_orientation,
                runtime_params_.glycosidic_bond_distance,
                include_all_seam_geometry ||
                    (capture_ledger && capture_ledger_seam_geometry) ||
                    include_endpoint_orientation_geometry ||
                    (capture_ledger && capture_ledger_endpoint_orientation_geometry));

    double current_cyp_closure = closureDistance(*cyp);
    double current_mep_closure = closureDistance(*mep);
    double best_distance = max(current_cyp_closure, current_mep_closure);
    mt19937_64 rng(runtime_params_.seed);
    uniform_real_distribution<double> angle_distribution(0.0, 2.0 * M_PI);
    uniform_real_distribution<double> unit_distribution(0.0, 1.0);
    vector<int> component_indices(8);
    iota(component_indices.begin(), component_indices.end(), 0);
    const double force_constant = 300.0;
    const double kT = runtime_params_.monte_carlo_temperature * 0.0019872041;

    for (size_t search_index = 0; search_index < runtime_params_.num_steps; ++search_index) {
        vector<double> old_cyp_coordinates(cyp->molecule.GetCoordinates(),
                                           cyp->molecule.GetCoordinates() + cyp->molecule.NumAtoms() * 3);
        vector<double> old_mep_coordinates(mep->molecule.GetCoordinates(),
                                           mep->molecule.GetCoordinates() + mep->molecule.NumAtoms() * 3);
        vector<double> old_cyp = current_cyp;
        vector<double> old_mep = current_mep;
        double previous_distance = best_distance;

        iota(component_indices.begin(), component_indices.end(), 0);
        shuffle(component_indices.begin(), component_indices.end(), rng);
        vector<int> changed{component_indices[0], component_indices[1]};
        vector<string> changed_labels;
        for (int component : changed) {
            const bool is_cyp = component < 4;
            const int rotor_index = is_cyp ? component : component - 4;
            double angle = angle_distribution(rng);
            if (is_cyp) {
                cyp->retained_rotors[rotor_index]->SetToAngle(cyp->molecule.GetCoordinates(), angle);
                current_cyp[rotor_index] = angle / DEG_TO_RAD;
                result.cyp_rotor_proposal_counts[rotor_index]++;
                changed_labels.push_back("CYP:" + to_string(rotor_index + 1));
            } else {
                mep->retained_rotors[rotor_index]->SetToAngle(mep->molecule.GetCoordinates(), angle);
                current_mep[rotor_index] = angle / DEG_TO_RAD;
                result.mep_rotor_proposal_counts[rotor_index]++;
                changed_labels.push_back("MEP:" + to_string(rotor_index + 1));
            }
        }

        vector<double> measured_cyp = measuredAngles(*cyp);
        vector<double> measured_mep = measuredAngles(*mep);
        double proposed_cyp_closure = closureDistance(*cyp);
        double proposed_mep_closure = closureDistance(*mep);
        double proposed_distance = max(proposed_cyp_closure, proposed_mep_closure);
        bool transition_accepted = false;
        double transition_probability = numeric_limits<double>::quiet_NaN();
        double sampled_random = numeric_limits<double>::quiet_NaN();
        if (proposed_distance < best_distance || proposed_distance < 1.0) {
            transition_accepted = true;
        } else {
            transition_probability = exp(
                -force_constant * pow(proposed_distance - best_distance, 2) / kT);
            sampled_random = unit_distribution(rng);
            transition_accepted = sampled_random < transition_probability;
        }

        result.proposals++;
        TwoClassProposalDiagnostic diagnostic;
        diagnostic.proposal_index = result.proposals;
        diagnostic.changed_components = changed_labels;
        diagnostic.requested_cyp_angles = current_cyp;
        diagnostic.requested_mep_angles = current_mep;
        diagnostic.measured_cyp_angles = measured_cyp;
        diagnostic.measured_mep_angles = measured_mep;
        diagnostic.cyp_closure_distance = proposed_cyp_closure;
        diagnostic.mep_closure_distance = proposed_mep_closure;
        diagnostic.maximum_closure_distance = proposed_distance;
        diagnostic.previous_maximum_closure_distance = previous_distance;
        diagnostic.transition_probability = transition_probability;
        diagnostic.sampled_random = sampled_random;
        diagnostic.transition_accepted = transition_accepted;

        string failure_stage;
        if (!transition_accepted) {
            memcpy(cyp->molecule.GetCoordinates(), old_cyp_coordinates.data(),
                   old_cyp_coordinates.size() * sizeof(double));
            memcpy(mep->molecule.GetCoordinates(), old_mep_coordinates.data(),
                   old_mep_coordinates.size() * sizeof(double));
            current_cyp = old_cyp;
            current_mep = old_mep;
            diagnostic.rollback = true;
            diagnostic.rollback_exact =
                memcmp(cyp->molecule.GetCoordinates(), old_cyp_coordinates.data(),
                       old_cyp_coordinates.size() * sizeof(double)) == 0 &&
                memcmp(mep->molecule.GetCoordinates(), old_mep_coordinates.data(),
                       old_mep_coordinates.size() * sizeof(double)) == 0 &&
                current_cyp == old_cyp && current_mep == old_mep;
            result.rollback_count++;
            result.cyp_coordinate_rollback_count++;
            result.mep_coordinate_rollback_count++;
            if (diagnostic.rollback_exact)
                result.exact_rollback_count++;
            failure_stage = "distance_transition";
        } else {
            best_distance = proposed_distance;
            current_cyp_closure = proposed_cyp_closure;
            current_mep_closure = proposed_mep_closure;
            failure_stage = acceptanceFailureStage(current_cyp_closure,
                                                   current_mep_closure, nullptr);
            if (failure_stage == "none") {
                TwoClassEnergyData energy = chain.generateTwoClassConformerData(
                    cyp->molecule.GetCoordinates(), mep->molecule.GetCoordinates(),
                    helical_params_, &runtime_params_.energy_filter);
                failure_stage = acceptanceFailureStage(current_cyp_closure,
                                                       current_mep_closure, &energy);
                if ((failure_stage == "none" && include_all_seam_geometry) ||
                    (capture_ledger && capture_ledger_seam_geometry))
                    energy.periodic_seam_geometry = chain.evaluatePeriodicSeamGeometry();
                EndpointOrientationGeometryData endpoint_orientation;
                if ((failure_stage == "none" && include_endpoint_orientation_geometry) ||
                    (capture_ledger && capture_ledger_endpoint_orientation_geometry)) {
                    endpoint_orientation.evaluated = true;
                    endpoint_orientation.class_results["CYP"] =
                        endpointOrientationGeometry(*cyp, current_cyp_closure);
                    endpoint_orientation.class_results["MEP"] =
                        endpointOrientationGeometry(*mep, current_mep_closure);
                    PeriodicSeamGeometryData endpoint_seams = energy.periodic_seam_geometry.evaluated ?
                        energy.periodic_seam_geometry : chain.evaluatePeriodicSeamGeometry();
                    enrichEndpointFromSeams(endpoint_orientation, endpoint_seams);
                }
                captureLedgerCandidate(
                    result, result.proposals, false, current_cyp, current_mep,
                    measured_cyp, measured_mep, current_cyp_closure,
                    current_mep_closure, energy,
                    endpoint_orientation.evaluated ? &endpoint_orientation : nullptr,
                    failure_stage);
                if (failure_stage == "none") {
                    TwoClassAcceptedCandidate candidate;
                    candidate.proposal_index = result.proposals;
                    candidate.requested_cyp_angles = current_cyp;
                    candidate.requested_mep_angles = current_mep;
                    candidate.measured_cyp_angles = measured_cyp;
                    candidate.measured_mep_angles = measured_mep;
                    candidate.cyp_closure_distance = current_cyp_closure;
                    candidate.mep_closure_distance = current_mep_closure;
                    candidate.maximum_closure_distance = best_distance;
                    candidate.energy = energy;
                    candidate.endpoint_orientation_geometry = endpoint_orientation;
                    writeAcceptedCandidate(candidate, output_prefix);
                    result.accepted_candidates.push_back(candidate);
                }
            }
        }
        diagnostic.first_failure_stage = failure_stage;
        result.first_failure_counts[failure_stage]++;
        if (result.proposal_trace.size() < 100)
            result.proposal_trace.push_back(diagnostic);
        if (runtime_params_.num_candidates > 0 &&
            result.accepted_candidates.size() >= runtime_params_.num_candidates)
            break;
    }

    result.runtime_seconds = chrono::duration<double>(
        chrono::steady_clock::now() - wall_start).count();
    return result;
}
