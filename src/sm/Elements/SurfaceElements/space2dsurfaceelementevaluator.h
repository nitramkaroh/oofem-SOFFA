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

#ifndef space2dsurfaceelementevaluator_h
#define space2dsurfaceelementevaluator_h

#include "sm/Elements/structuralsurfaceelementevaluator.h"
#include "internalstatetype.h"

namespace oofem {

/**
 * Evaluator of a surface energy on a planar curve (interpolation with one parametric direction,
 * control points in the xy plane, dofs u, v), for the boundary of a plane strain body: integrated over the
 * length of the curve times the thickness (thick) of the cross section, as the plane strain patch.
 * F, P and grad F are in the global basis (x, y in the plane, z out of plane), F has 9 components
 * (11, 22, 33, 23, 13, 12, 32, 31, 21); F_33 = 1 comes from the surface identity.
 * The B-spline derivatives dN/dx are surface gradients, dN/dS times the unit tangent.
 * The reference normal N = (t_y, -t_x, 0) of the element enters through the surface identity I_s = I - N x N.
 * BH (9 x 2 nno, rows 11, 22, 12, 21 filled) and G (27 x 2 nno) are those of StructuralElementEvaluator. G holds
 * only the tangential part d^2 N / dS^2 (t x t) of the Hessian (BSpline2dLineInterpolation::evald2Ndx2). The part
 * with the normal in the slot j (from the derivative of the unit tangent along the curve) is left out: the surface
 * materials contract grad F in j and k only with tangential tensors, so it does not contribute.
 */
class Space2dStructuralSurfaceElementEvaluator : public StructuralSurfaceElementEvaluator
{
public:
    Space2dStructuralSurfaceElementEvaluator() :
        StructuralSurfaceElementEvaluator() {}

protected:
    /**
     * Interpolation matrix 2 x (2 nno), [N1 0 N2 0 ...; 0 N1 0 N2 ...], of the nno nonzero basis functions
     * of the knot span of gp.
     */
    void computeNMatrixAt( FloatMatrix &answer, GaussPoint *gp ) override;

    /// Length of the reference curve around gp (Jacobian times weight).
    double computeLengthAround( GaussPoint *gp );
    /// Area around gp: the length times the thickness of the cross section.
    double computeVolumeAround( GaussPoint *gp ) override;
    /// Dofs u, v of every control point.
    void giveDofManDofIDMask( int inode, IntArray &answer ) const
    {
        answer = { D_u, D_v };
    }
};

/**
 * Evaluator of a surface energy on the surface of revolution of a curve in the xy plane: x is the radius,
 * y the axis of rotation and z the hoop direction, measured per radian. As the plane version, with the
 * hoop stretch F_33 = 1 + u_R / R and the hoop terms of the second gradient. R is the reference radius
 * (x at the integration point), which must be positive, and u_R the radial displacement.
 */
class AxisymSurfaceElementEvaluator : public Space2dStructuralSurfaceElementEvaluator
{
public:
    AxisymSurfaceElementEvaluator() :
        Space2dStructuralSurfaceElementEvaluator() {}

protected:
    /// The displacement gradient of the plane curve (StructuralElementEvaluator) with row 3 (hoop, u / r) added.
    void computeBHmatrixAt( GaussPoint *gp, FloatMatrix &answer ) override;

    /**
     * Second gradient matrix 27 x (2 nno): grad F = G x is the covariant (tangential) Hessian of the position x
     * on the surface of revolution (coordinates xi and the hoop angle theta, evaluated at theta = 0): the
     * meridional part of the plane curve (StructuralElementEvaluator) with the hoop terms of the reference surface
     * added (addAxisymmetricHoopTerms). Index order as in StructuralElementEvaluator::computeGMatrixAt; as for the
     * plane curve, the normal part is left out.
     */
    virtual void computeGMatrixAt( GaussPoint *gp, FloatMatrix &answer ) override;

    /// Area per radian around gp, the length of the curve times the radius r (no thickness).
    double computeVolumeAround( GaussPoint *gp ) override;

};


} // end namespace oofem
#endif // space2dsurfaceelementevaluator_h
