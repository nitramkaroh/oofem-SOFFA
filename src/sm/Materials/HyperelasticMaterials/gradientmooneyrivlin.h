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

#ifndef gradientmooneyrivlin_h
#define gradientmooneyrivlin_h

#include "sm/Materials/HyperelasticMaterials/mooneyrivlincompressiblematerial.h"

#define _IFT_GradientMooneyRivlinCompressibleMaterial_Name "gradientmooneyrivlin"
#define _IFT_GradientMooneyRivlinCompressibleMaterial_omega "omega"

namespace oofem {

/**
 * Second gradient extension of MooneyRivlinCompressibleMaterial: the energy W(F) of the Mooney-Rivlin material
 * (keywords c1, c2, k) plus 0.5 omega nabla F : nabla F (nabla F_ijk = dF_ij/dX_k), so the second order stress is A = omega nabla F
 * (27 components) with the constant dA/dgradF = omega I and dA/dF = 0. Keyword omega (default 0).
 * Needs an IGA bulk element with C1 continuity inside the patch (bsplineplanestrainelement,
 * bsplineaxisymelement, nurbs3delement; degree >= 2, interior knot multiplicities <= degree - 1); the other
 * elements reject it.
 */
class GradientMooneyRivlinCompressibleMaterial : public MooneyRivlinCompressibleMaterial
{
protected:
    /// Stiffness omega of the gradient term 0.5 omega nabla F : nabla F (keyword omega)
    double omega;

public:
    GradientMooneyRivlinCompressibleMaterial( int n, Domain *d );
    virtual ~GradientMooneyRivlinCompressibleMaterial() {}

    void initializeFrom( const std::shared_ptr<InputRecord> &ir ) override;

    // P and dP/dF are those of the Mooney-Rivlin material
    FloatArrayF<9> giveFirstPKStressVector_3d( const FloatArrayF<9> &vF, GaussPoint *gp, TimeStep *tStep ) const override;
    FloatMatrixF<9, 9> give3dMaterialStiffnessMatrix_dPdF( MatResponseMode mode, GaussPoint *gp, TimeStep *tStep ) const override;

    // Higher-order stress and stiffnesses
    /// A = omega nabla F (27) for grad F vG (27); keeps grad F in the status.
    FloatArrayF<27> giveSecondOrderStressVector_3d( const FloatArrayF<9> &vF, const FloatArrayF<27> &vG, GaussPoint *gp, TimeStep *tStep ) const override;
    /// dA/dgradF = omega I (27 x 27).
    FloatMatrixF<27, 27> give3dMaterialStiffnessMatrix_dAddF( MatResponseMode mode, GaussPoint *gp, TimeStep *tStep ) const override;
    /// dA/dF = 0 (27 x 9).
    FloatMatrixF<27, 9> give3dMaterialStiffnessMatrix_dAdF( MatResponseMode mode, GaussPoint *gp, TimeStep *tStep ) const override;

    const char *giveInputRecordName() const override { return _IFT_GradientMooneyRivlinCompressibleMaterial_Name; }
    const char *giveClassName() const override { return "GradientMooneyRivlinCompressibleMaterial"; }

    std::unique_ptr<MaterialStatus> CreateStatus( GaussPoint *gp ) const override;

    bool supportsSecondGradient() const override { return true; }
};

} // end namespace oofem
#endif
