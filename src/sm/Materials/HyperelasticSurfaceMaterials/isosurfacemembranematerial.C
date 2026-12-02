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

#include "isosurfacemembranematerial.h"
#include "isosurfacebendingmaterial.h"
#include "floatmatrix.h"
#include "floatarray.h"
#include "classfactory.h"
#include "mathfem.h"
#include "domain.h"
#include "function.h"
#include "gausspoint.h"
#include "element.h"

#include <algorithm>
#include <cmath>

namespace oofem {
REGISTER_Material( IsotropicSurfaceMembraneMaterial );
REGISTER_Material_Alt( IsotropicSurfaceMembraneMaterial, surfacetensionmat ); // the older input name

IsotropicSurfaceMembraneMaterial::IsotropicSurfaceMembraneMaterial( int n, Domain *d ) :
    HyperElasticSurfaceMaterial( n, d ),
    ArcLengthMaterialInterface()
{}


void IsotropicSurfaceMembraneMaterial::readParameter( InputRecord &ir, SurfaceMaterialParameter &p, const char *name, const char *ltfName, const char *alias )
{
    // the older name of the parameter is still accepted, but not together with the current one
    const bool aliasGiven = alias && ir.hasField( alias );
    if ( aliasGiven && ir.hasField( name ) ) {
        throw ValueInputException( ir, alias, std::string( "is the older name of " ) + name + ", give only one of them" );
    }
    const char *keyword = aliasGiven ? alias : name;
    IR_GIVE_OPTIONAL_FIELD( ir, p.value, keyword );
    IR_GIVE_OPTIONAL_FIELD( ir, p.ltf, ltfName );
    if ( !std::isfinite( p.value ) ) {
        throw ValueInputException( ir, keyword, "must be finite" );
    }
}


void IsotropicSurfaceMembraneMaterial::initializeFrom( InputRecord &ir )
{
    HyperElasticSurfaceMaterial::initializeFrom( ir );

    if ( ir.hasField( "arclenghtpar" ) ) {
        throw ValueInputException( ir, "arclenghtpar", "removed; use arclengthpar" );
    }

    // Keywords of the earlier versions whose meaning changed: stop instead of silently computing something else.
    // There, gamma_ltf scaled all parameters; now every parameter has its own time function.
    for ( const char *removed : { "fixgamma", "fixomega", "fixalphas", "aniso_ltf" } ) {
        if ( ir.hasField( removed ) ) {
            throw ValueInputException( ir, removed, "removed; every parameter has its own time function <name>_ltf, without it the value is constant" );
        }
    }

    readParameter( ir, this->gamma, _IFT_IsotropicSurfaceMembraneMaterial_gamma, _IFT_IsotropicSurfaceMembraneMaterial_gammaLTF,
        _IFT_IsotropicSurfaceMembraneMaterial_gamma1 );
    readParameter( ir, this->alpha, _IFT_IsotropicSurfaceMembraneMaterial_alpha, _IFT_IsotropicSurfaceMembraneMaterial_alphaLTF,
        _IFT_IsotropicSurfaceMembraneMaterial_alpha1 );
    readParameter( ir, this->alphaS, _IFT_IsotropicSurfaceMembraneMaterial_alpha_s, _IFT_IsotropicSurfaceMembraneMaterial_alpha_sLTF );
    readParameter( ir, this->lambda, _IFT_IsotropicSurfaceMembraneMaterial_lambda, _IFT_IsotropicSurfaceMembraneMaterial_lambdaLTF );
    readParameter( ir, this->mu, _IFT_IsotropicSurfaceMembraneMaterial_mu, _IFT_IsotropicSurfaceMembraneMaterial_muLTF );

    // gaminit of the earlier versions was added to gamma with gamma_ltf; an initial value belongs to the time function
    // now. 0 is accepted, so the older inputs which give gaminit 0 run unchanged.
    double gaminit = 0.;
    IR_GIVE_OPTIONAL_FIELD( ir, gaminit, "gaminit" );
    if ( gaminit != 0. ) {
        throw ValueInputException( ir, "gaminit", "removed; gamma is its value times the time function gamma_ltf, put the initial value into that function" );
    }

    if ( !this->supportsSecondGradient() ) {
        // the bending modulus omega (older name omega1) belongs to surfacebendingmat
        for ( const char *keyword : { _IFT_IsotropicSurfaceBendingMaterial_omega, _IFT_IsotropicSurfaceBendingMaterial_omega1 } ) {
            double omega = 0.;
            IR_GIVE_OPTIONAL_FIELD( ir, omega, keyword );
            if ( omega != 0. ) {
                throw ValueInputException( ir, keyword, "this material has no bending stiffness, use surfacebendingmat" );
            }
        }
    }

    int par = calm_par_no;
    IR_GIVE_OPTIONAL_FIELD( ir, par, _IFT_IsotropicSurfaceMembraneMaterial_ArcLengthParameter );
    if ( par < calm_par_no || par > calm_par_omega || ( par == calm_par_omega && !this->supportsSecondGradient() ) ) {
        throw ValueInputException( ir, _IFT_IsotropicSurfaceMembraneMaterial_ArcLengthParameter,
            "must be 0 (none), 1 (gamma) or 2 (omega, only surfacebendingmat)" );
    }
    this->arcLengthParameter = (CALM_parameter)par;
    this->hasALP             = par != calm_par_no;

    IR_GIVE_OPTIONAL_FIELD( ir, this->checkTangentTolerance, _IFT_IsotropicSurfaceMembraneMaterial_checkTangent );
    if ( !std::isfinite( this->checkTangentTolerance ) ) {
        throw ValueInputException( ir, _IFT_IsotropicSurfaceMembraneMaterial_checkTangent, "must be finite" );
    }
}


Interface *IsotropicSurfaceMembraneMaterial::giveInterface( InterfaceType t )
{
    if ( t == ArcLengthMaterialInterfaceType ) {
        return static_cast<ArcLengthMaterialInterface *>( this );
    }
    return HyperElasticSurfaceMaterial::giveInterface( t );
}


MaterialStatus *IsotropicSurfaceMembraneMaterial::CreateStatus( GaussPoint *gp ) const
{
    return new StructuralSurfaceMaterialStatus( gp );
}


double IsotropicSurfaceMembraneMaterial::giveParameter( const SurfaceMaterialParameter &p, CALM_parameter role, TimeStep *tStep ) const
{
    if ( this->hasArcLengthParameter() ) {
        // The arc-length method assembles first the part of the internal forces which multiplies its load
        // parameter (returnAll false), then all of them; the time functions are not used.
        if ( role != calm_par_no && role == this->arcLengthParameter ) {
            return this->returnAll ? this->lambdaCALM * p.value : p.value;
        }
        return this->returnAll ? p.value : 0.;
    }
    if ( p.ltf ) {
        return p.value * this->domain->giveFunction( p.ltf )->evaluateAtTime( tStep->giveIntrinsicTime() );
    }
    return p.value;
}


Tensor2_3d IsotropicSurfaceMembraneMaterial::giveSurfaceIdentity( const FloatArray &normal )
{
    FloatArrayF<9> vI = { 1., 1., 1., 0., 0., 0., 0., 0., 0. };
    Tensor2_3d Identity3d( vI ), Is;
    FloatArrayF<3> vN( normal );
    Tensor1_3d N( vN );
    Is( i_3, j_3 ) = Identity3d( i_3, j_3 ) - N( i_3 ) * N( j_3 );
    return Is;
}


Tensor2_3d IsotropicSurfaceMembraneMaterial::computeMembraneStress( const Tensor2_3d &F, const Tensor2_3d &Is, TimeStep *tStep ) const
{
    double gamma_t  = this->giveParameter( this->gamma, calm_par_gamma, tStep );
    double alpha_t  = this->giveParameter( this->alpha, calm_par_no, tStep );
    double alphaS_t = this->giveParameter( this->alphaS, calm_par_no, tStep );
    double lambda_t = this->giveParameter( this->lambda, calm_par_no, tStep );
    double mu_t     = this->giveParameter( this->mu, calm_par_no, tStep );

    // P = dW/dF = gamma dJ/dF + alpha F / |F| + (lambda ln J - mu) / J dJ/dF + mu F + alphas (J - 1) dJ/dF
    Tensor2_3d dJdF, Pgamma, Palpha, Pnh, Palpha_s, P;
    dJdF( i_3, j_3 )   = this->compute_surface_cofactor( F, Is )( i_3, j_3 );
    Pgamma( i_3, j_3 ) = gamma_t * dJdF( i_3, j_3 );
    Palpha( i_3, j_3 ) = alpha_t * this->compute_surface_d_normF_dF( F )( i_3, j_3 );

    double J    = this->compute_surface_determinant( F );
    double logJ = log( J );
    // neo-Hookean part mu (|F|^2 / 2 - 1 - ln J) + lambda / 2 (ln J)^2
    Pnh( i_3, j_3 ) = dJdF( i_3, j_3 ) / J * ( lambda_t * logJ - mu_t ) + mu_t * F( i_3, j_3 );
    // area part alphas / 2 (J - 1)^2
    Palpha_s( i_3, j_3 ) = alphaS_t * ( J - 1. ) * dJdF( i_3, j_3 );

    P( i_3, j_3 ) = Pgamma( i_3, j_3 ) + Palpha( i_3, j_3 ) + Pnh( i_3, j_3 ) + Palpha_s( i_3, j_3 );
    return P;
}


Tensor4_3d IsotropicSurfaceMembraneMaterial::computeMembraneTangent( const Tensor2_3d &F, const Tensor2_3d &Is, TimeStep *tStep ) const
{
    double gamma_t  = this->giveParameter( this->gamma, calm_par_gamma, tStep );
    double alpha_t  = this->giveParameter( this->alpha, calm_par_no, tStep );
    double alphaS_t = this->giveParameter( this->alphaS, calm_par_no, tStep );
    double lambda_t = this->giveParameter( this->lambda, calm_par_no, tStep );
    double mu_t     = this->giveParameter( this->mu, calm_par_no, tStep );

    FloatArrayF<9> vI = { 1., 1., 1., 0., 0., 0., 0., 0., 0. };
    Tensor2_3d Identity3d( vI ), dJdF, IdentityUD( Is ); // IdentityUD: surface identity of the reference (undeformed) surface
    Tensor4_3d d2JdFdF, Anh, A_alpha_s, A;

    d2JdFdF( i_3, j_3, k_3, l_3 ) = this->compute_surface_dCof_dF( F, Is )( i_3, j_3, k_3, l_3 );
    double J                      = this->compute_surface_determinant( F );
    double logJ                   = log( J );
    dJdF( i_3, j_3 )              = this->compute_surface_cofactor( F, Is )( i_3, j_3 );

    // neo-Hookean part: lambda (ln J / J d2J/dF2 + (1 - ln J) / J^2 dJ/dF x dJ/dF)
    //                   + mu (delta_ik Is_jl - d2J/dF2 / J + dJ/dF x dJ/dF / J^2), d(mu F)/dF with the second index projected
    Anh( i_3, j_3, k_3, l_3 ) = lambda_t * ( logJ / J * d2JdFdF( i_3, j_3, k_3, l_3 ) + ( 1 - logJ ) / J / J * dJdF( i_3, j_3 ) * dJdF( k_3, l_3 ) ) +
        mu_t * ( Identity3d( i_3, k_3 ) * IdentityUD( j_3, l_3 ) - 1 / J * d2JdFdF( i_3, j_3, k_3, l_3 ) + 1 / J / J * dJdF( i_3, j_3 ) * dJdF( k_3, l_3 ) );

    // area part: alphas ((J - 1) d2J/dF2 + dJ/dF x dJ/dF)
    A_alpha_s( i_3, j_3, k_3, l_3 ) = alphaS_t * ( J - 1. ) * d2JdFdF( i_3, j_3, k_3, l_3 ) + alphaS_t * dJdF( i_3, j_3 ) * dJdF( k_3, l_3 );

    // + gamma d2J/dF2 + alpha d2|F|/dF2
    A( i_3, j_3, k_3, l_3 ) = gamma_t * d2JdFdF( i_3, j_3, k_3, l_3 ) + alpha_t * this->compute_surface_d2_normF_dF2( F, Is )( i_3, j_3, k_3, l_3 ) +
        Anh( i_3, j_3, k_3, l_3 ) + A_alpha_s( i_3, j_3, k_3, l_3 );
    return A;
}


void IsotropicSurfaceMembraneMaterial::storeStress( GaussPoint *gp, const FloatArrayF<9> &vF, const Tensor2_3d &F, const Tensor2_3d &P ) const
{
    auto status = static_cast<StructuralMaterialStatus *>( this->giveStatus( gp ) );
    Tensor2_3d sigma, Pc( P ); // surface Cauchy stress sigma = P F^T / J; to_voigt_form is not const
    sigma( i_3, j_3 ) = ( 1 / this->compute_surface_determinant( F ) ) * P( i_3, k_3 ) * F( j_3, k_3 );
    auto vP       = Pc.to_voigt_form();
    auto vSigma   = sigma.to_voigt_form();
    status->letTempFVectorBe( vF );
    status->letTempPVectorBe( vP );
    status->letTempCVectorBe( vSigma );
}


FloatArrayF<9>
IsotropicSurfaceMembraneMaterial::giveFirstPKSurfaceStressVector_3d( const FloatArrayF<9> &vF, const FloatArray &normal, GaussPoint *gp, TimeStep *tStep ) const
{
    Tensor2_3d F( vF );
    Tensor2_3d P = this->computeMembraneStress( F, giveSurfaceIdentity( normal ), tStep );
    this->storeStress( gp, vF, F, P );
    return P.to_voigt_form();
}


FloatMatrixF<9, 9>
IsotropicSurfaceMembraneMaterial::give3dSurfaceMaterialStiffnessMatrix_dPdF( MatResponseMode mode, const FloatArray &normal, GaussPoint *gp, TimeStep *tStep ) const
{
    auto status = static_cast<StructuralSurfaceMaterialStatus *>( this->giveStatus( gp ) );
    FloatArrayF<9> vF( status->giveTempFVector() );
    Tensor2_3d F( vF );
    auto answer = this->computeMembraneTangent( F, giveSurfaceIdentity( normal ), tStep ).to_voigt_form();
    if ( this->checkTangentTolerance != 0. ) {
        this->checkTangentsByFiniteDifferences( answer, normal, gp, tStep );
    }
    return answer;
}


void IsotropicSurfaceMembraneMaterial::checkTangentsByFiniteDifferences( const FloatMatrixF<9, 9> &dPdF, const FloatArray &normal, GaussPoint *gp, TimeStep *tStep ) const
{
    auto status = static_cast<StructuralSurfaceMaterialStatus *>( this->giveStatus( gp ) );
    // the perturbed evaluations overwrite the temporary status, which is restored at the end (s* = saved values)
    FloatArray sF = status->giveTempFVector(), sP = status->giveTempPVector(), sC = status->giveTempCVector();
    FloatArray sG = status->giveTempGVector(), sdI = status->giveTempdIVector(), sK = status->giveTempKVector();

    const bool bending = this->supportsSecondGradient();
    if ( bending && ( sG.giveSize() != 27 || sdI.giveSize() != 27 ) ) {
        OOFEM_ERROR( "the second order stress has to be evaluated before the tangent check" );
    }
    FloatArrayF<9> vF( sF );
    FloatArrayF<27> vG, vdI;
    FloatMatrixF<27, 27> dAdG;
    FloatMatrixF<27, 9> dAdF;
    if ( bending ) {
        vG   = FloatArrayF<27>( sG );
        vdI  = FloatArrayF<27>( sdI );
        dAdG = this->give3dSurfaceMaterialStiffnessMatrix_dAddF( TangentStiffness, normal, gp, tStep );
        dAdF = this->give3dSurfaceMaterialStiffnessMatrix_dAdF( TangentStiffness, normal, gp, tStep );
    }

    // P and A at (F, grad F); A first, since P of the bending material reads grad F from the status
    auto evaluate = [&]( const FloatArrayF<9> &F, const FloatArrayF<27> &G, FloatArrayF<9> &P, FloatArrayF<27> &A ) {
        if ( bending ) {
            A = this->giveSecondOrderSurfaceStressVector_3d( F, G, vdI, normal, gp, tStep );
        }
        P = this->giveFirstPKSurfaceStressVector_3d( F, normal, gp, tStep );
    };

    // tangent basis t1, t2 of the plane normal to N (seed: any vector not parallel to N); the perturbations keep F N = 0
    FloatArrayF<3> vN( normal );
    FloatArrayF<3> seed = std::fabs( vN[0] ) < 0.9 ? FloatArrayF<3>{ 1., 0., 0. } : FloatArrayF<3>{ 0., 1., 0. };
    FloatArrayF<3> t1 = cross( vN, seed );
    t1 = t1 / norm( t1 );
    FloatArrayF<3> t2 = cross( vN, t1 );
    FloatArrayF<3> t[2] = { t1, t2 };

    // central difference steps for F and grad F
    double hF = 1.e-6 * std::max( 1., norm( vF ) );
    double hG = 1.e-6 * std::max( 1., norm( vG ) );
    // maximal difference and magnitude for the blocks dP/dF, dA/dF, dA/dgradF, dP/dgradF
    double diff[4] = { 0., 0., 0., 0. }, size[4] = { 0., 0., 0., 0. };
    auto compare = [&]( int block, const FloatArrayF<9> &fd, const FloatArrayF<9> &an ) {
        for ( int i = 0; i < 9; i++ ) {
            if ( !std::isfinite( fd[i] ) || !std::isfinite( an[i] ) ) {
                OOFEM_ERROR( "tangent check, element %d gp %d: non-finite value in block %d component %d",
                    gp->giveElement()->giveNumber(), gp->giveNumber(), block, i + 1 );
            }
            diff[block] = std::max( diff[block], std::fabs( fd[i] - an[i] ) );
            size[block] = std::max( { size[block], std::fabs( fd[i] ), std::fabs( an[i] ) } );
        }
    };
    auto compare27 = [&]( int block, const FloatArrayF<27> &fd, const FloatArrayF<27> &an ) {
        for ( int i = 0; i < 27; i++ ) {
            if ( !std::isfinite( fd[i] ) || !std::isfinite( an[i] ) ) {
                OOFEM_ERROR( "tangent check, element %d gp %d: non-finite value in block %d component %d",
                    gp->giveElement()->giveNumber(), gp->giveNumber(), block, i + 1 );
            }
            diff[block] = std::max( diff[block], std::fabs( fd[i] - an[i] ) );
            size[block] = std::max( { size[block], std::fabs( fd[i] ), std::fabs( an[i] ) } );
        }
    };

    // perturbations dF = e_i x t_al: the columns of dP/dF and dA/dF in the tangent directions
    FloatArrayF<9> Pp, Pm;
    FloatArrayF<27> Ap, Am;
    for ( int i = 0; i < 3; i++ ) {
        for ( int al = 0; al < 2; al++ ) {
            Tensor2_3d dF;
            for ( int j = 0; j < 3; j++ ) {
                dF( i, j ) = t[al][j];
            }
            FloatArrayF<9> vdF = dF.to_voigt_form();
            evaluate( vF + hF * vdF, vG, Pp, Ap );
            evaluate( vF - hF * vdF, vG, Pm, Am );
            compare( 0, ( Pp - Pm ) / ( 2. * hF ), dot( dPdF, vdF ) );
            if ( bending ) {
                compare27( 1, ( Ap - Am ) / ( 2. * hF ), dot( dAdF, vdF ) );
            }
        }
    }
    if ( bending ) {
        // grad F is symmetric in the last two indices, and so are the perturbations dG = e_i x sym(t_al x t_be)
        for ( int i = 0; i < 3; i++ ) {
            for ( int al = 0; al < 2; al++ ) {
                for ( int be = al; be < 2; be++ ) {
                    Tensor3_3d dG;
                    for ( int j = 0; j < 3; j++ ) {
                        for ( int k = 0; k < 3; k++ ) {
                            dG( i, j, k ) = 0.5 * ( t[al][j] * t[be][k] + t[be][j] * t[al][k] );
                        }
                    }
                    FloatArrayF<27> vdG = dG.to_voigt_form_27();
                    evaluate( vF, vG + hG * vdG, Pp, Ap );
                    evaluate( vF, vG - hG * vdG, Pm, Am );
                    compare27( 2, ( Ap - Am ) / ( 2. * hG ), dot( dAdG, vdG ) );
                    compare( 3, ( Pp - Pm ) / ( 2. * hG ), Tdot( dAdF, vdG ) ); // dP/dgradF = (dA/dF)^T
                }
            }
        }
    }

    // restore the temporary status
    status->letTempFVectorBe( sF );
    status->letTempPVectorBe( sP );
    status->letTempCVectorBe( sC );
    status->letTempGVectorBe( sG );
    status->letTempdIVectorBe( sdI );
    status->letTempKVectorBe( sK );

    // relative error of each block; a block much smaller than the largest one is measured against 1e-8 of that one
    double ref = std::max( { size[0], size[1], size[2], size[3], 1.e-300 } );
    double err[4];
    for ( int b = 0; b < 4; b++ ) {
        err[b] = diff[b] / std::max( size[b], 1.e-8 * ref );
    }
    double worst = *std::max_element( err, err + 4 );
    if ( this->checkTangentTolerance < 0. ) {
        OOFEM_LOG_INFO( "tangent check, element %d gp %d: dP/dF %.2e dA/dF %.2e dA/dgradF %.2e dP/dgradF %.2e\n",
            gp->giveElement()->giveNumber(), gp->giveNumber(), err[0], err[1], err[2], err[3] );
    } else if ( worst > this->checkTangentTolerance ) {
        OOFEM_ERROR( "tangent check failed, element %d gp %d: relative differences dP/dF %.2e dA/dF %.2e dA/dgradF %.2e dP/dgradF %.2e (tolerance %.2e)",
            gp->giveElement()->giveNumber(), gp->giveNumber(), err[0], err[1], err[2], err[3], this->checkTangentTolerance );
    }
}


} // end namespace oofem
