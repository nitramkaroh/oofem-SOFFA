/*
 *
 *                 #####    #####   ######  ######  ###   ###
 *               ##   ##  ##   ##  ##      ##      ## ### ##
 *              ##   ##  ##   ##  ####    ####    ##  #  ##
 *             ##   ##  ##   ##  ##      ##      ##     ##
 *            ##   ##  ##   ##  ##      ##      ##     ##
 *            #####    #####   ##      ######  ##     ##
 *
 *
 *             OOFEM : Object Oriented Finite Element Code
 *
 *               Copyright (C) 1993 - 2025   Borek Patzak
 *
 *
 *
 *       Czech Technical University, Faculty of Civil Engineering,
 *   Department of Structural Mechanics, 166 29 Prague, Czech Republic
 *
 *  This library is free software; you can redistribute it and/or
 *  modify it under the terms of the GNU Lesser General Public
 *  License as published by the Free Software Foundation; either
 *  version 2.1 of the License, or (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 *  Lesser General Public License for more details.
 *
 *  You should have received a copy of the GNU Lesser General Public
 *  License along with this library; if not, write to the Free Software
 *  Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
 */

#ifndef nlstructuralsurfaceelement_h
#define nlstructuralsurfaceelement_h

#include "sm/Elements/nlstructuralelement.h"

namespace oofem {
class TimeStep;
class Node;
class Material;
class GaussPoint;
class FloatMatrix;
class FloatArray;
class IntArray;

/**
 * Abstract base class of the Lagrange surface elements (geometrically nonlinear, nlgeo 1 only), which carry
 * a surface energy given by a SimpleSurfaceCrossSection with a surface material.
 *
 * Each element works in an orthonormal frame (e1, e2, e3) whose third axis e3 is the unit normal of the
 * reference surface; computeMaterialFrame gives it as a global-to-element rotation. The derived elements
 * rotate the nodal unknowns to their frame (computeGtoLRotationMatrix), and computeBHmatrixAt returns the
 * displacement gradient in this frame, so the deformation gradient is F = BH * u + I_s with
 * I_s = diag(1, 1, 0), and F e3 = 0. F and P are 9-component Voigt vectors (11, 22, 33, 23, 13, 12, 32, 31, 21)
 * and BH has 9 rows. The kinematic F and the work-conjugate P are stored in this frame, so the stored P
 * matches BH (internal forces and reactions computed from the status).
 *
 * The material receives F together with the unit reference normal N = e3 in the same frame (F N = 0). These elements
 * interpolate C0 only, so a material which needs the second gradient (bending stiffness) is rejected in
 * checkConsistency.
 */
class NLStructuralSurfaceElement : public NLStructuralElement
{
protected:
    /**
     * Frame of the surface material as a 3 x 3 global-to-element rotation: the rows are the axes e1, e2, e3
     * in global coordinates, e3 = the reference normal. It is the physical frame of computeLoadGToLRotationMtrx
     * (without nodal coordinate systems or master DOFs). The 2 x 2 rotation of a planar element (rows tangent
     * and in-plane normal) is extended to the material order: e1 = tangent, e2 = +z, e3 = in-plane normal = e1 x e2.
     */
    void computeMaterialFrame( FloatMatrix &answer );
public:

    NLStructuralSurfaceElement( int n, Domain *d );

    virtual ~NLStructuralSurfaceElement() {}

    /// Small-strain stress, reference normal e3 (not used: checkConsistency requires nlgeo 1).
    void computeStressVector( FloatArray &answer, const FloatArray &strain, GaussPoint *gp, TimeStep *tStep ) override;

    /**
     * First Piola-Kirchhoff stress P at gp, in the element frame (9 Voigt components), with the reference normal e3.
     * The components with the reference index 3 (Voigt 33, 23, 13) are zeroed, P I_s.
     * The kinematic F and this P are stored in the status (temporary values).
     */
    void computeFirstPKStressVector( FloatArray &answer, GaussPoint *gp, TimeStep *tStep ) override;

    /**
     * Tangent dP/dF (9 x 9, Voigt) at gp, in the element frame, at the kinematic F of the status (stored by
     * computeFirstPKStressVector). The rows and columns with the reference index 3 (Voigt 33, 23, 13) are zeroed.
     */
    void computeConstitutiveMatrix_dPdF_At( FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep ) override;

    /// F = BH * u + I_s at gp in the element frame (9 Voigt components); u = the unknowns in the element frame minus the initial displacements.
    void computeDeformationGradientVector( FloatArray &answer, GaussPoint *gp, TimeStep *tStep ) override;

    /// Interpolate every translational DOF of a node, independently of the dimension of the parameter space.
    void computeNmatrixAt( const FloatArray &lcoords, FloatMatrix &answer ) override;
    /// Global coordinates of lcoords, interpolated from the global nodal coordinates (up to 3 components).
    int computeGlobalCoordinates( Coordinates &answer, const FloatArray &lcoords ) override;
    /**
     * Besides the values of StructuralElement: IST_DisplacementVector (global displacement at gp, 3 components)
     * and IST_GlobalDeformationGradientTensor (F rotated to global coordinates: R^T F R with the rotation R
     * of computeMaterialFrame).
     */
    int giveIPValue( FloatArray &answer, GaussPoint *gp, InternalStateType type, TimeStep *tStep ) override;

    /**
     * Body forces (DeadWeight) use a rotation of their pointwise components. PointLoad is rejected: its spatial
     * localization is not implemented in the element frame. Use nodal loads instead.
     */
    void computeLoadVector( FloatArray &answer, BodyLoad *load, CharType type, ValueModeType mode, TimeStep *tStep ) override;
    /**
     * Edge loads are rejected: the StructuralElement implementation integrates in global coordinates with the
     * components of the in-plane interpolation, which fits neither the element frame nor the 3 dofs per node.
     */
    void computeBoundaryEdgeLoadVector( FloatArray &answer, BoundaryLoad *load, int boundary, CharType type, ValueModeType mode, TimeStep *tStep, bool global = true ) override;
    /// Surface loads are rejected for the same reason as edge loads.
    void computeBoundarySurfaceLoadVector( FloatArray &answer, BoundaryLoad *load, int boundary, CharType type, ValueModeType mode, TimeStep *tStep, bool global = true ) override;

    /// Requires a simplesurfacecs cross section and nlgeo 1, and rejects a material with bending stiffness (second gradient).
    int checkConsistency() override;

    /// Unit normal of the reference geometry in global coordinates, i.e. the axis e3 of the element frame (the
    /// in-plane normal of the planar elements). The material gets e3 in the element frame instead.
    virtual FloatArray giveNormal( GaussPoint *gp ) const = 0;

    /// No rotation by default; the derived elements return the rotation of their unknowns to the element frame.
    bool computeGtoLRotationMatrix( FloatMatrix &answer ) override
    {
        return false;
    };
    /// No frame by default; the derived elements return the global-to-element rotation of a point (2 x 2 or 3 x 3).
    int computeLoadGToLRotationMtrx( FloatMatrix &answer ) override
    {
        return 0;
    };
};
} // end namespace oofem
#endif // nlstructuralsurfaceelement_h
