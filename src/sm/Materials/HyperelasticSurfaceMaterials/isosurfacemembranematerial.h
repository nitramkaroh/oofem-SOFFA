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

#ifndef isosurfacemembranematerial_h
#define isosurfacemembranematerial_h

#include "sm/Materials/structuralmaterial.h"
#include "sm/Materials/structuralsurfacems.h"
#include "sm/Materials/HyperelasticSurfaceMaterials/hyperelasticsurfacematerial.h"
#include "sm/Materials/arclengthmaterialinterface.h"

///@name Input fields for IsotropicSurfaceMembraneMaterial (membrane)
//@{
#define _IFT_IsotropicSurfaceMembraneMaterial_Name "surfacemembranemat"
#define _IFT_IsotropicSurfaceMembraneMaterial_gamma "gamma"
#define _IFT_IsotropicSurfaceMembraneMaterial_gamma1 "gamma1" ///< Older name of gamma, still accepted.
#define _IFT_IsotropicSurfaceMembraneMaterial_alpha "alpha"
#define _IFT_IsotropicSurfaceMembraneMaterial_alpha1 "alpha1" ///< Older name of alpha, still accepted.
#define _IFT_IsotropicSurfaceMembraneMaterial_alpha_s "alphas"
#define _IFT_IsotropicSurfaceMembraneMaterial_lambda "lambda"
#define _IFT_IsotropicSurfaceMembraneMaterial_mu "mu"
#define _IFT_IsotropicSurfaceMembraneMaterial_gammaLTF "gamma_ltf"
#define _IFT_IsotropicSurfaceMembraneMaterial_alphaLTF "alpha_ltf"
#define _IFT_IsotropicSurfaceMembraneMaterial_alpha_sLTF "alphas_ltf"
#define _IFT_IsotropicSurfaceMembraneMaterial_lambdaLTF "lambda_ltf"
#define _IFT_IsotropicSurfaceMembraneMaterial_muLTF "mu_ltf"
#define _IFT_IsotropicSurfaceMembraneMaterial_ArcLengthParameter "arclengthpar"
#define _IFT_IsotropicSurfaceMembraneMaterial_checkTangent "checktangent"
//@}

namespace oofem {
/// A material parameter which follows its own time function; without it (ltf = 0) the value is constant.
struct SurfaceMaterialParameter {
    double value = 0.; ///< Input value p1 of the parameter.
    int ltf      = 0; ///< Number of its time function f (keyword <name>_ltf): p(t) = p1 f(t); 0: p = p1.
};

/**
 * Hyperelastic surface material without bending stiffness (membrane). Energy per unit reference area
 * @f[
 * W(F) = \gamma J + \alpha |F| + \frac{1}{2}\alpha_s (J - 1)^2 + \mu \left( \frac{1}{2}|F|^2 - 1 - \ln J \right) + \frac{\lambda}{2} (\ln J)^2,
 * @f]
 * where F is the surface deformation gradient and J = |cof F N| the area ratio. The terms gamma J and alpha |F|
 * form the surface-polyconvex model of Horak, Smejkal, Kruzik, Surface-polyconvex models for soft elastic solids,
 * J. Mech. Phys. Solids 204 (2025) 106250 (eq. 90): in the independent lifted variables (F, cof F), these terms
 * are positively one-homogeneous. J(t F) = t^2 J(F), so this is not one-homogeneity in F alone. The terms with
 * alphas, mu and lambda are not, so they are an extension outside that theory.
 *
 * Kinematic contract: F (9 components) and the unit reference normal N are given in the same orthonormal frame with
 * F N = 0, and the surface identity is I_s = I - N x N. The elements ensure this (IGA surfaces: global frame,
 * Lagrange surfaces: the frame of the element, with prestrain the normal of the original configuration).
 *
 * Parameters (keyword, time function), all optional with the default 0: gamma with gamma_ltf, alpha with alpha_ltf,
 * alphas with alphas_ltf, lambda with lambda_ltf, mu with mu_ltf. A parameter without its time function is constant,
 * with it the given value times the function; an initial value belongs to the time function. With arclengthpar 1,
 * gamma is the load parameter of the material arc-length method (matcalm); the time functions are not used then.
 * The older names surfacetensionmat (of the material), gamma1 and alpha1 are still accepted; a parameter must not be
 * given under both names.
 * checktangent tol > 0 compares the tangents with central finite differences at every evaluation of dP/dF and stops
 * when the relative difference exceeds tol; tol < 0 only prints the differences.
 */
class IsotropicSurfaceMembraneMaterial : public HyperElasticSurfaceMaterial, public ArcLengthMaterialInterface
{
protected:
    /// gamma, alpha, alphas, lambda and mu with their time functions (the coefficients of W above).
    SurfaceMaterialParameter gamma, alpha, alphaS, lambda, mu;

    /// Material parameter which is the load parameter of the material arc-length method, if any.
    enum CALM_parameter {
        calm_par_no,
        calm_par_gamma,
        calm_par_omega,
    };
    CALM_parameter arcLengthParameter = calm_par_no; ///< arclengthpar: 0 none, 1 gamma, 2 omega.

    /// checktangent: 0 no check, > 0 relative tolerance of the tangent check, < 0 only print the differences.
    double checkTangentTolerance = 0.;

public:
    IsotropicSurfaceMembraneMaterial( int n, Domain *d );

    void initializeFrom( InputRecord &ir ) override;

    FloatMatrixF<6, 6> give3dSurfaceMaterialStiffnessMatrix( MatResponseMode mode, const FloatArray &normal, GaussPoint *gp, TimeStep *tStep ) const override { OOFEM_ERROR( "not implemented, this material is designed for large strains only" ); }
    FloatArrayF<6> giveRealSurfaceStressVector_3d( const FloatArrayF<6> &strain, const FloatArray &normal, GaussPoint *gp, TimeStep *tStep ) const override { OOFEM_ERROR( "not implemented, this material is designed for large strains only" ); }

    FloatArrayF<9> giveFirstPKSurfaceStressVector_3d( const FloatArrayF<9> &vF, const FloatArray &normal, GaussPoint *gp, TimeStep *tStep ) const override;
    FloatMatrixF<9, 9> give3dSurfaceMaterialStiffnessMatrix_dPdF( MatResponseMode mode, const FloatArray &normal, GaussPoint *gp, TimeStep *tStep ) const override;

    MaterialStatus *CreateStatus( GaussPoint *gp ) const override;
    Interface *giveInterface( InterfaceType t ) override;

    const char *giveInputRecordName() const override { return _IFT_IsotropicSurfaceMembraneMaterial_Name; }
    const char *giveClassName() const override { return "IsotropicSurfaceMembraneMaterial"; }

protected:
    /// Surface identity I - N x N of the unit reference normal N.
    static Tensor2_3d giveSurfaceIdentity( const FloatArray &normal );
    /**
     * Value of a parameter at the time step: p1 f(t) with its time function, otherwise p1. When the arc-length
     * method drives the material, the time functions are not used: the driven parameter (role equal to arclengthpar)
     * is lambda p1 and the others p1; while the material load vector is assembled (returnAll false), the driven one
     * is p1 and the others 0.
     * @param role calm_par_gamma or calm_par_omega for the parameters which the arc-length method may drive,
     * calm_par_no for the others.
     */
    double giveParameter( const SurfaceMaterialParameter &p, CALM_parameter role, TimeStep *tStep ) const;
    /**
     * Reads the value (keyword name, must be finite) and the time function (keyword ltfName) of a parameter. The value
     * may be given under the older name alias instead, but not under both names.
     */
    static void readParameter( InputRecord &ir, SurfaceMaterialParameter &p, const char *name, const char *ltfName, const char *alias = nullptr );

    /// First Piola-Kirchhoff stress P = dW/dF of the membrane energy; Is = I - N x N.
    Tensor2_3d computeMembraneStress( const Tensor2_3d &F, const Tensor2_3d &Is, TimeStep *tStep ) const;
    /// dP/dF of the membrane energy (exact for variations with dF N = 0).
    Tensor4_3d computeMembraneTangent( const Tensor2_3d &F, const Tensor2_3d &Is, TimeStep *tStep ) const;
    /// Stores F, P and the surface Cauchy stress P F^T / J in the temporary status.
    void storeStress( GaussPoint *gp, const FloatArrayF<9> &vF, const Tensor2_3d &F, const Tensor2_3d &P ) const;

    /**
     * Compares dP/dF (given) and, for materials with bending, dA/dF, dA/dgradF and dP/dgradF = (dA/dF)^T with central
     * finite differences of P and A in the directions which keep F N = 0. The temporary status is restored.
     */
    void checkTangentsByFiniteDifferences( const FloatMatrixF<9, 9> &dPdF, const FloatArray &normal, GaussPoint *gp, TimeStep *tStep ) const;
};
} // end namespace oofem
#endif
