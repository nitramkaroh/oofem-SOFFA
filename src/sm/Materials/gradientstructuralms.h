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

#ifndef gradientstructuralms_h
#define gradientstructuralms_h

#include "sm/Materials/structuralms.h"
#include "floatarray.h"

namespace oofem {
/**
 * Status of the bulk second gradient materials (gradientsimopistermat, gradientmooneyrivlin): the structural
 * status (F, P) plus grad F (27 components, as left by the last evaluation of the second order stress).
 * grad F is not stored in context files.
 */
class GradientStructuralMaterialStatus : public StructuralMaterialStatus
{
protected:
    /// Gradient of the deformation gradient, equilibrated value.
    FloatArray GVector;
    /// Gradient of the deformation gradient, temporary value of the current iteration.
    FloatArray tempGVector;

public:
    GradientStructuralMaterialStatus( GaussPoint *g );
    virtual ~GradientStructuralMaterialStatus();

    void initTempStatus() override;
    void updateYourself( TimeStep *tStep ) override;

    const FloatArray &giveTempGVector() const { return tempGVector; }
    void letTempGVectorBe( const FloatArray &vG ) { tempGVector = vG; }
    const FloatArray &giveGVector() const { return GVector; }

    const char *giveClassName() const override { return "GradientStructuralMaterialStatus"; }

    void copyStateVariables( const MaterialStatus &iStatus ) override;
};
} // end namespace oofem
#endif // gradientstructuralms_h
