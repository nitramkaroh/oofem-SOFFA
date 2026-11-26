/*
 * Whole-element surface tangent and bending-status checkpoint tests.
 * Usage: surface_mechanics <absolute fixture.in> <absolute scratch-directory>
 * The fixture is generally weighted, curved and deformed; its energy references
 * are generated independently by tests/reference/generate_nurbs_surface.ps1.
 */
#include "oofemtxtdatareader.h"
#include "util.h"
#include "engngm.h"
#include "domain.h"
#include "element.h"
#include "dofmanager.h"
#include "dof.h"
#include "integrationrule.h"
#include "gausspoint.h"
#include "datastream.h"
#include "contextioerr.h"
#include "floatarray.h"
#include "floatmatrix.h"
#include "sm/Materials/structuralsurfacems.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

using namespace oofem;
namespace {
void require(bool condition, const std::string &message)
{
    if (!condition) {
        throw std::runtime_error(message);
    }
}

void compare(const FloatArray &expected, const FloatArray &actual, const std::string &name)
{
    require(expected.giveSize() == actual.giveSize(), name + ": array size changed");
    for (int i = 0; i < expected.giveSize(); ++i) {
        require(std::isfinite(expected[i]) && std::isfinite(actual[i]), name + ": non-finite state");
        require(expected[i] == actual[i], name + ": checkpoint did not preserve committed values");
    }
}

std::vector<FloatArray> committed(const StructuralSurfaceMaterialStatus &s)
{
    return {s.giveStrainVector(), s.giveStressVector(), s.giveFVector(), s.givePVector(),
            s.giveCVector(), s.giveGVector(), s.giveKVector(), s.givedIVector()};
}

void checkState(const std::vector<FloatArray> &expected, const StructuralSurfaceMaterialStatus &s)
{
    const auto values = committed(s);
    const std::vector<FloatArray> temporary = {
        s.giveTempStrainVector(), s.giveTempStressVector(), s.giveTempFVector(), s.giveTempPVector(),
        s.giveTempCVector(), s.giveTempGVector(), s.giveTempKVector(), s.giveTempdIVector()
    };
    for (std::size_t i = 0; i < expected.size(); ++i) {
        compare(expected[i], values[i], "committed state " + std::to_string(i));
        compare(expected[i], temporary[i], "temporary state " + std::to_string(i));
    }
}

void dirtyTemporaryState(StructuralSurfaceMaterialStatus &s)
{
    auto dirty = [](FloatArray value) {
        require(value.giveSize() > 0, "fixture must have nonempty constitutive state");
        value[0] += .123;
        return value;
    };
    s.letTempFVectorBe(dirty(s.giveTempFVector()));
    s.letTempPVectorBe(dirty(s.giveTempPVector()));
    s.letTempCVectorBe(dirty(s.giveTempCVector()));
    s.letTempGVectorBe(dirty(s.giveTempGVector()));
    s.letTempKVectorBe(dirty(s.giveTempKVector()));
    s.letTempdIVectorBe(dirty(s.giveTempdIVector()));
}

double relativeDifference(const FloatMatrix &a, const FloatMatrix &b)
{
    require(a.giveNumberOfRows() == b.giveNumberOfRows() &&
            a.giveNumberOfColumns() == b.giveNumberOfColumns(), "matrix dimensions changed");
    double delta = 0., scale = 0.;
    for (int i = 0; i < a.giveNumberOfRows(); ++i) {
        for (int j = 0; j < a.giveNumberOfColumns(); ++j) {
            require(std::isfinite(a(i,j)) && std::isfinite(b(i,j)), "non-finite matrix");
            delta += (a(i,j)-b(i,j))*(a(i,j)-b(i,j));
            scale += a(i,j)*a(i,j);
        }
    }
    require(scale > 0., "fixture must have a nonzero tangent");
    return std::sqrt(delta/scale);
}

void writeLegacy(StructuralSurfaceMaterialStatus &s, const std::string &path)
{
    FileDataStream stream(path, true);
    s.StructuralMaterialStatus::saveContext(stream, CM_State);
    for (const FloatArray *a : {&s.giveGVector(), &s.giveKVector(), &s.givedIVector()}) {
        require(a->storeYourself(stream) == CIO_OK, "legacy fixture write failed");
    }
    const int sentinel = 71329;
    require(stream.write(&sentinel, 1), "legacy sentinel write failed");
}

void checkLegacy(StructuralSurfaceMaterialStatus &expected, GaussPoint *gp, const std::string &path)
{
    writeLegacy(expected, path);
    StructuralSurfaceMaterialStatus restored(gp);
    FileDataStream stream(path, false);
    restored.restoreContext(stream, CM_State);
    compare(expected.giveGVector(), restored.giveGVector(), "legacy grad F");
    compare(expected.giveKVector(), restored.giveKVector(), "legacy curvature");
    compare(expected.givedIVector(), restored.givedIVector(), "legacy grad I");
    compare(expected.giveGVector(), restored.giveTempGVector(), "legacy temporary grad F");
    compare(expected.giveKVector(), restored.giveTempKVector(), "legacy temporary curvature");
    compare(expected.givedIVector(), restored.giveTempdIVector(), "legacy temporary grad I");
    int sentinel = 0;
    require(stream.read(&sentinel, 1) && sentinel == 71329, "legacy restore consumed the next record");
    // Legacy contexts did not contain F/P/C. Only their stored gradient fields can roundtrip.
}
}

int main(int argc, char **argv)
{
    try {
        require(argc == 3, "usage: surface_mechanics <fixture.in> <scratch-directory>");
        const auto fixture = std::filesystem::absolute(argv[1]);
        const auto scratch = std::filesystem::absolute(argv[2]);
        std::filesystem::create_directories(scratch);
        std::ifstream input(fixture);
        require(input.good(), "could not open fixture");
        std::string firstLine, line;
        std::getline(input, firstLine);
        std::ofstream local(scratch / "surface-mechanics.in");
        local << "surface-mechanics.out\n";
        while (std::getline(input, line)) {
            local << line << '\n';
        }
        local.close();
        std::filesystem::current_path(scratch);

        OOFEMTXTDataReader reader("surface-mechanics.in");
        auto model = InstanciateProblem(reader, _processor, 0);
        reader.finish();
        model->checkProblemConsistency();
        model->init();
        model->solveYourself();
        auto elem = model->giveDomain(1)->giveElement(1);
        auto step = model->giveCurrentStep();
        require(elem->computeNumberOfDofs() == 60, "fixture must exercise a 60-DOF surface");
        FloatArray force;
        elem->giveCharacteristicVector(force, InternalForcesVector, VM_Total, step);
        FloatMatrix tangent;
        elem->giveCharacteristicMatrix(tangent, TangentStiffnessMatrix, step);

        std::vector<GaussPoint *> points;
        std::vector<std::vector<FloatArray>> saved;
        double deformed = 0.;
        for (auto &rule : elem->giveIntegrationRulesArray()) {
            for (auto gp : *rule) {
                auto s = dynamic_cast<StructuralSurfaceMaterialStatus *>(gp->giveMaterialStatus());
                require(s != nullptr, "fixture must use a surface status");
                require(s->giveGVector().giveSize() == 27 && s->givedIVector().giveSize() == 27 &&
                        s->giveKVector().giveSize() == 9, "fixture must have committed bending state");
                StructuralSurfaceMaterialStatus fresh(gp);
                for (int i = 0; i < 9; ++i) {
                    deformed = std::max(deformed, std::abs(s->giveFVector()[i]-fresh.giveFVector()[i]));
                }
                points.push_back(gp);
                saved.push_back(committed(*s));
                dirtyTemporaryState(*s);
            }
        }
        require(points.size() == 64 && deformed > .01, "fixture must be deformed over all four spans");
        {
            FileDataStream stream("surface-state.bin", true);
            for (auto gp : points) {
                static_cast<StructuralSurfaceMaterialStatus *>(gp->giveMaterialStatus())->saveContext(stream, CM_State);
            }
        }
        {
            FileDataStream stream("surface-state.bin", false);
            for (std::size_t i = 0; i < points.size(); ++i) {
                StructuralSurfaceMaterialStatus restored(points[i]);
                restored.restoreContext(stream, CM_State);
                checkState(saved[i], restored);
                auto old = static_cast<StructuralSurfaceMaterialStatus *>(points[i]->giveMaterialStatus());
                old->copyStateVariables(restored);
            }
        }
        FloatMatrix firstRestoredTangent;
        // Deliberately no updateInternalState or force evaluation between restore and this tangent.
        elem->giveCharacteristicMatrix(firstRestoredTangent, TangentStiffnessMatrix, step);
        const double restartError = relativeDifference(tangent, firstRestoredTangent);
        require(restartError < 1.e-13, "first tangent after checkpoint differs from committed-state tangent");
        auto first = static_cast<StructuralSurfaceMaterialStatus *>(points[0]->giveMaterialStatus());
        checkLegacy(*first, points[0], "legacy-bending.bin");
        StructuralSurfaceMaterialStatus fresh(points[0]);
        checkLegacy(fresh, points[0], "legacy-empty.bin");

        std::vector<Dof *> dofs;
        std::vector<double> displacement;
        int prescribedDofs = 0;
        for (int node = 1; node <= 20; ++node) {
            for (int component = 1; component <= 3; ++component) {
                auto dof = elem->giveDofManager(node)->giveDofWithID(static_cast<DofIDItem>(component));
                dofs.push_back(dof);
                displacement.push_back(dof->giveUnknown(VM_Total, step));
                prescribedDofs += dof->hasBc(step) ? 1 : 0;
            }
        }
        require(prescribedDofs == 59, "fixture must include 59 prescribed and one free DOF");
        auto evaluate = [&](int column, double increment) {
            const double perturbed = displacement[column]+increment;
            dofs[column]->updateUnknownsDictionary(step, VM_Total, perturbed);
            require(dofs[column]->giveUnknown(VM_Total, step) == perturbed,
                    "finite difference perturbation did not reach the requested DOF");
            FloatArray result;
            elem->giveCharacteristicVector(result, InternalForcesVector, VM_Total, step);
            require(result.giveSize() == 60 && result.isFinite(), "invalid element residual");
            return result;
        };
        const double h = 2.e-5;
        FloatMatrix finiteDifference(60,60);
        double worstScaled = 0.;
        for (int column = 0; column < 60; ++column) {
            const auto pp = evaluate(column, 2*h), p = evaluate(column, h);
            const auto m = evaluate(column, -h), mm = evaluate(column, -2*h);
            dofs[column]->updateUnknownsDictionary(step, VM_Total, displacement[column]);
            for (int row = 0; row < 60; ++row) {
                const double value = (-pp[row]+8*p[row]-8*m[row]+mm[row])/(12*h);
                finiteDifference(row,column) = value;
                const double scale = std::max({1., std::abs(value), std::abs(tangent(row,column))});
                worstScaled = std::max(worstScaled, std::abs(value-tangent(row,column))/scale);
            }
        }
        const double fdError = relativeDifference(tangent, finiteDifference);
        require(fdError < 2.e-7 && worstScaled < 2.e-6,
                "assembled 60x60 tangent differs from finite differences of the element residual");
        elem->giveCharacteristicVector(force, InternalForcesVector, VM_Total, step);
        std::cout << "surface mechanics: 3600 tangent entries, relative FD error " << fdError
                  << ", max scaled error " << worstScaled << ", 64 fresh status restores, first tangent error "
                  << restartError << ", legacy bending/empty payloads preserved\n";
        model->terminateAnalysis();
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "surface mechanics failed: " << e.what() << '\n';
        return 1;
    }
}
