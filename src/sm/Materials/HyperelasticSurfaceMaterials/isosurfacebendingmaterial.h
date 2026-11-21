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
 *               Copyright (C) 1993 - 2020   Borek Patzak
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

#ifndef isosurfacebendingmaterial_h
#define isosurfacebendingmaterial_h

#include "sm/Materials/HyperelasticSurfaceMaterials/isosurfacemembranematerial.h"

///@name Input fields for IsotropicSurfaceBendingMaterial (membrane with bending)
//@{
#define _IFT_IsotropicSurfaceBendingMaterial_Name "surfacebendingmat"
#define _IFT_IsotropicSurfaceBendingMaterial_omega "omega"
#define _IFT_IsotropicSurfaceBendingMaterial_omegaLTF "omega_ltf"
#define _IFT_IsotropicSurfaceBendingMaterial_use_H0 "useh0"
#define _IFT_IsotropicSurfaceBendingMaterial_H0 "h0"
//@}

namespace oofem {
/**
 * Membrane material with bending stiffness. Energy per unit reference area
 * @f[
 * W(F, \nabla F) = W_{membrane}(F) + \frac{1}{2} \omega J (H - H_0)^2,
 * @f]
 * where H = tr b / 2 is the current mean curvature, b = -F^{+T} K F^{+}, K = -n . grad F, n the current normal.
 * Since b is minus the spatial gradient of n, H = -div n / 2: a sphere of radius R with the outward normal has
 * H = -1/R. n follows the reference normal of the element (Lagrange elements: e3 of the element frame; IGA curves:
 * (t_y, -t_x, 0); IGA surfaces: A1 x A2 normalized), so the signs of H and of h0 follow the orientation of the element.
 * The bending term needs the second gradient, so only IGA surface elements of degree >= 2 with C1 continuity
 * inside the patch accept this material.
 *
 * Parameters as the membrane, plus omega with omega_ltf (default 0) and useh0 (0, default: H0 = 0, 1: the mean
 * curvature of the reference geometry, 2: the value h0, which is then required and allowed only then).
 * P and the tangents take grad F and the gradient of the reference surface identity from the temporary status,
 * where the second order stress A leaves them, so A has to be evaluated first at the same F. The moment M and
 * d2e/dK2 are computed from these and the current omega at every call; nothing else is taken from the status.
 */
class IsotropicSurfaceBendingMaterial : public IsotropicSurfaceMembraneMaterial
{
protected:
    SurfaceMaterialParameter omega; ///< Bending modulus omega with its time function omega_ltf.
    int use_H0    = 0; ///< useh0: 0 H0 = 0, 1 the reference mean curvature, 2 the value h0.
    double H0_val = 0.; ///< h0, the spontaneous curvature for useh0 2.

public:
    IsotropicSurfaceBendingMaterial( int n, Domain *d );

    void initializeFrom( const std::shared_ptr<InputRecord> &ir ) override;
    /// Also checks omega_ltf.
    int checkConsistency() override;

    /// P of the membrane and the bending energy. Needs grad F of the second order stress evaluated at the same F (checked).
    FloatArrayF<9> giveFirstPKSurfaceStressVector_3d( const FloatArrayF<9> &vF, const FloatArray &normal, GaussPoint *gp, TimeStep *tStep ) const override;
    /// A = de/dgradF = -n x M (27); stores F, grad F, gradI and K in the temporary status for P and the tangents.
    FloatArrayF<27> giveSecondOrderSurfaceStressVector_3d( const FloatArrayF<9> &vF, const FloatArrayF<27> &vG, const FloatArrayF<27> &gradI, const FloatArray &normal, GaussPoint *gp, TimeStep *tStep ) const override;

    /// dP/dF of the membrane and the bending energy, including the dependence of K on F through n.
    FloatMatrixF<9, 9> give3dSurfaceMaterialStiffnessMatrix_dPdF( MatResponseMode mode, const FloatArray &normal, GaussPoint *gp, TimeStep *tStep ) const override;
    /// dA/dgradF (27 x 27): dA_ijk/dG_lmn = n_i n_l d2e/dK_jk dK_mn.
    FloatMatrixF<27, 27> give3dSurfaceMaterialStiffnessMatrix_dAddF( MatResponseMode mode, const FloatArray &normal, GaussPoint *gp, TimeStep *tStep ) const override;
    /// dA/dF (27 x 9), through n and M; its transpose is dP/dgradF.
    FloatMatrixF<27, 9> give3dSurfaceMaterialStiffnessMatrix_dAdF( MatResponseMode mode, const FloatArray &normal, GaussPoint *gp, TimeStep *tStep ) const override;

    const char *giveInputRecordName() const override { return _IFT_IsotropicSurfaceBendingMaterial_Name; }
    const char *giveClassName() const override { return "IsotropicSurfaceBendingMaterial"; }

    bool supportsSecondGradient() const override { return true; }

protected:
    /// Quantities of the bending energy e = omega J (H - H0)^2 / 2 at one point.
    struct BendingState {
        Tensor2_3d Finv, B, K, M; ///< pseudoinverse F^+, B = F^+ F^+T, K = -n . grad F, M = de/dK
        Tensor1_3d n = Tensor1_3d( FloatArrayF<3>{ 0., 0., 0. } ); ///< current normal
        double J = 0., H = 0., H0 = 0., omega = 0.;
    };

    /// Reference mean curvature H0 according to useh0; gradIt is the gradient of the reference surface identity.
    double giveH0( const Tensor1_3d &N, const Tensor3_3d &gradIt ) const;
    /// grad F and the gradient of the reference surface identity, which the second order stress left in the temporary status.
    static void giveSecondGradients( StructuralSurfaceMaterialStatus *status, FloatArrayF<27> &vG, FloatArrayF<27> &vdI );
    /**
     * Bending quantities at F and G = grad F: F^+, B = F^+ F^+T, n = cof(F) N / |cof(F) N|, K = -n . G,
     * H = tr b / 2 with b = -F^+T K F^+, H0 (useh0), the current omega and M = de/dK = -omega J (H - H0) B / 2.
     */
    BendingState computeBendingState( const Tensor2_3d &F, const Tensor2_3d &Is, const Tensor1_3d &N, const Tensor3_3d &G, const Tensor3_3d &gradIt, TimeStep *tStep ) const;
    /// First Piola-Kirchhoff stress of the bending energy.
    Tensor2_3d computeBendingStress( const Tensor2_3d &F, const Tensor2_3d &Is, const Tensor1_3d &N, StructuralSurfaceMaterialStatus *status, TimeStep *tStep ) const;
    /// dP/dF of the bending energy.
    Tensor4_3d computeBendingTangent( const Tensor2_3d &F, const Tensor2_3d &Is, const Tensor1_3d &N, StructuralSurfaceMaterialStatus *status, TimeStep *tStep ) const;
};
} // end namespace oofem
#endif
