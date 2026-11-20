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

#ifndef axisymelementevaluator_h
#define axisymelementevaluator_h

#include "sm/Elements/structuralelementevaluator.h"

namespace oofem {
/**
 * Axisymmetric evaluator (dofs u, v; x is the radius, y the axis, z the hoop direction), first
 * Piola-Kirchhoff formulation only (nlgeo 1), also with second gradient materials. The material is
 * evaluated in the full 3d mode with the hoop stretch F_33 = 1 + u / r; the volume is per radian
 * (r dr dz), the cross section thickness is not used.
 */
class AxisymStructuralElementEvaluator : public StructuralElementEvaluator
{
public:
    AxisymStructuralElementEvaluator() :
        StructuralElementEvaluator() {}

    /// Rejects every nlgeo but 1 (small strains are not implemented), then StructuralElementEvaluator::setupEvaluator.
    void setupEvaluator() override;

protected:
    /**
     * Assemble interpolation matrix at given IP.
     * In case of IGAElements, N is assumed to contain only nonzero interpolation functions.
     */
    void computeNMatrixAt( FloatMatrix &answer, GaussPoint *gp ) override;
    /// Displacement gradient matrix, 9 x (2 nno): the one of StructuralElementEvaluator with the hoop row 3 (u / r).
    void computeBHmatrixAt( GaussPoint *gp, FloatMatrix &answer ) override;
    double computeVolumeAround( GaussPoint *gp ) override;

    void giveDofManDofIDMask( int inode, IntArray &answer ) const
    {
        answer = { D_u, D_v };
    }
    /// dP/dF of the material in the full 3d mode, 9 x 9 (rows and columns as BH).
    void computeConstitutiveMatrix_dPdF_At( FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep ) override;

    // small strains (nlgeo 0) are not implemented; not reached, setupEvaluator rejects nlgeo 0
    void computeBMatrixAt( FloatMatrix &answer, GaussPoint *gp ) override
    {
        OOFEM_ERROR( "only nlgeo 1 is implemented for this element" );
    }
    void computeStressVector( FloatArray &answer, const FloatArray &strain, GaussPoint *gp, TimeStep *tStep ) override
    {
        OOFEM_ERROR( "only nlgeo 1 is implemented for this element" );
    }

    void computeConstitutiveMatrixAt( FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep ) override
    {
        OOFEM_ERROR( "only nlgeo 1 is implemented for this element" );
    }

    /// Second gradient matrix, 27 x (2 nno): the one of StructuralElementEvaluator with the hoop terms.
    void computeGMatrixAt( GaussPoint *gp, FloatMatrix &answer ) override;

}; // end of AxisymStructuralElementEvaluator definition
} // end namespace oofem
#endif // axisymelementevaluator_h
