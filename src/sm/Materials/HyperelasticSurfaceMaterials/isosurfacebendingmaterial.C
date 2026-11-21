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

#include "isosurfacebendingmaterial.h"
#include "floatmatrix.h"
#include "floatarray.h"
#include "classfactory.h"
#include "gausspoint.h"

#include <algorithm>
#include <cmath>

namespace oofem {
REGISTER_Material( IsotropicSurfaceBendingMaterial );

IsotropicSurfaceBendingMaterial::IsotropicSurfaceBendingMaterial( int n, Domain *d ) :
    IsotropicSurfaceMembraneMaterial( n, d )
{}


void IsotropicSurfaceBendingMaterial::initializeFrom( const std::shared_ptr<InputRecord> &ir )
{
    IsotropicSurfaceMembraneMaterial::initializeFrom( ir );
    readParameter( ir, this->omega, _IFT_IsotropicSurfaceBendingMaterial_omega, _IFT_IsotropicSurfaceBendingMaterial_omegaLTF );
    IR_GIVE_OPTIONAL_FIELD( ir, this->use_H0, _IFT_IsotropicSurfaceBendingMaterial_use_H0 );
    if ( this->use_H0 < 0 || this->use_H0 > 2 ) {
        throw ValueInputException( ir, _IFT_IsotropicSurfaceBendingMaterial_use_H0, "must be 0 (H0 = 0), 1 (reference curvature) or 2 (value h0)" );
    }
    const bool h0Given = ir->hasField( _IFT_IsotropicSurfaceBendingMaterial_H0 );
    if ( this->use_H0 == 2 && !h0Given ) {
        throw ValueInputException( ir, _IFT_IsotropicSurfaceBendingMaterial_use_H0, "useh0 2 needs the value h0" );
    }
    if ( this->use_H0 != 2 && h0Given ) {
        throw ValueInputException( ir, _IFT_IsotropicSurfaceBendingMaterial_H0, "is used only with useh0 2" );
    }
    IR_GIVE_OPTIONAL_FIELD( ir, this->H0_val, _IFT_IsotropicSurfaceBendingMaterial_H0 );
    if ( !std::isfinite( this->H0_val ) ) {
        throw ValueInputException( ir, _IFT_IsotropicSurfaceBendingMaterial_H0, "must be finite" );
    }
}


int IsotropicSurfaceBendingMaterial::checkConsistency()
{
    this->checkTimeFunction( this->omega, _IFT_IsotropicSurfaceBendingMaterial_omegaLTF );
    return IsotropicSurfaceMembraneMaterial::checkConsistency();
}


double IsotropicSurfaceBendingMaterial::giveH0( const Tensor1_3d &N, const Tensor3_3d &gradIt ) const
{
    if ( this->use_H0 == 1 ) {
        // the curvature of the reference state, where F = I_s: K0 = -N . grad I_s, b0 = -K0 and H0 = tr b0 / 2
        Tensor2_3d K0, b0;
        K0( j_3, k_3 ) = -N( i_3 ) * gradIt( i_3, j_3, k_3 ); // gradient of the reference normal
        b0( j_3, l_3 ) = -K0( j_3, l_3 );
        return 0.5 * b0( j_3, j_3 );
    } else if ( this->use_H0 == 2 ) {
        return this->H0_val;
    }
    return 0.;
}


void IsotropicSurfaceBendingMaterial::giveSecondGradients( StructuralSurfaceMaterialStatus *status, FloatArrayF<27> &vG, FloatArrayF<27> &vdI )
{
    if ( status->giveTempGVector().giveSize() != 27 || status->giveTempdIVector().giveSize() != 27 ) {
        OOFEM_ERROR( "grad F is missing in the status, the second order stress has to be evaluated first" );
    }
    vG  = FloatArrayF<27>( status->giveTempGVector() );
    vdI = FloatArrayF<27>( status->giveTempdIVector() );
}


IsotropicSurfaceBendingMaterial::BendingState
IsotropicSurfaceBendingMaterial::computeBendingState( const Tensor2_3d &F, const Tensor2_3d &Is, const Tensor1_3d &N, const Tensor3_3d &G, const Tensor3_3d &gradIt, TimeStep *tStep ) const
{
    BendingState s;
    s.omega = this->giveParameter( this->omega, tStep );
    s.J     = this->compute_surface_determinant( F );

    Tensor2_3d Finv = this->compute_surface_pseudoinverse( F, Is );
    Tensor1_3d n    = compute_surface_deformed_normal( F, N );
    s.Finv( i_3, j_3 ) = Finv( i_3, j_3 );
    s.n( i_3 )         = n( i_3 );
    s.B( j_3, m_3 )    = Finv( j_3, k_3 ) * Finv( m_3, k_3 ); // B = F^+ F^+T, the pseudoinverse of C

    // curvature, formulation with the bending strain (Dortdivanlioglu, Tomassetti)
    Tensor2_3d b;
    s.K( j_3, k_3 ) = -n( i_3 ) * G( i_3, j_3, k_3 ); // current curvature in the referential frame
    b( j_3, l_3 )   = -Finv( k_3, j_3 ) * s.K( k_3, m_3 ) * Finv( m_3, l_3 ); // b = -F^+T K F^+, spatial
    s.H             = 0.5 * b( j_3, j_3 ); // H = tr b / 2 = -K : B / 2
    s.H0            = this->giveH0( N, gradIt );

    // second order stress conjugate to K, M = de/dK = omega J (H - H0) dH/dK with dH/dK = -B / 2
    s.M( i_3, j_3 ) = -0.5 * s.omega * s.J * ( s.H - s.H0 ) * s.B( i_3, j_3 );
    return s;
}


Tensor2_3d IsotropicSurfaceBendingMaterial::computeBendingStress( const Tensor2_3d &F, const Tensor2_3d &Is, const Tensor1_3d &N, StructuralSurfaceMaterialStatus *status, TimeStep *tStep ) const
{
    FloatArrayF<27> vG, vdI;
    giveSecondGradients( status, vG, vdI );
    Tensor3_3d G( vG ), gradIt( vdI );
    BendingState s = this->computeBendingState( F, Is, N, G, gradIt, tStep );

    // e = J omega / 2 (H - H0)^2; through J and F^+ at fixed K:
    // dedF1 = e F^+T (dJ/dF = J F^+T), dedF2 = J omega (H - H0) dH/dF with dH/dF = F^+T K B
    Tensor2_3d dedF1, dedF2, dedFn, P;
    double e          = s.J * ( 0.5 * s.omega * ( s.H - s.H0 ) * ( s.H - s.H0 ) );
    dedF1( i_3, j_3 ) = e * s.Finv( j_3, i_3 );
    dedF2( i_3, l_3 ) = s.J * s.omega * ( s.H - s.H0 ) * s.Finv( j_3, i_3 ) * s.K( j_3, k_3 ) * s.B( k_3, l_3 );
    // through the dependence of the current normal in K on F: M : dK/dF with dK_ij/dF_pq = n_p F^+_qk G_kij
    // (dn_k/dF_pq = -n_p F^+_qk)
    dedFn( p_3, q_3 ) = s.n( p_3 ) * s.Finv( q_3, k_3 ) * G( k_3, i_3, j_3 ) * s.M( i_3, j_3 );

    P( i_3, j_3 ) = dedF1( i_3, j_3 ) + dedF2( i_3, j_3 ) + dedFn( i_3, j_3 );
    return P;
}


FloatArrayF<9>
IsotropicSurfaceBendingMaterial::giveFirstPKSurfaceStressVector_3d( const FloatArrayF<9> &vF, const FloatArray &normal, GaussPoint *gp, TimeStep *tStep ) const
{
    auto status = static_cast<StructuralSurfaceMaterialStatus *>( this->giveStatus( gp ) );
    // A leaves the gradients associated with F in the temporary status. Do not combine
    // those gradients with a different deformation gradient in the first-order stress.
    const auto &storedF = status->giveTempFVector();
    if ( storedF.giveSize() != 9 ) {
        OOFEM_ERROR( "the second order stress has to be evaluated first at the same F" );
    }
    double scale = 1., difference = 0.;
    for ( int i = 0; i < 9; ++i ) {
        if ( !std::isfinite( vF[i] ) || !std::isfinite( storedF[i] ) ) {
            OOFEM_ERROR( "non-finite F in the first-order bending stress" );
        }
        scale = std::max( { scale, std::fabs( vF[i] ), std::fabs( storedF[i] ) } );
        difference = std::max( difference, std::fabs( vF[i] - storedF[i] ) );
    }
    if ( difference > 1.e-12 * scale ) {
        OOFEM_ERROR( "the second order stress has to be evaluated first at the same F" );
    }
    Tensor2_3d F( vF ), Is = giveSurfaceIdentity( normal );
    FloatArrayF<3> vN( normal );
    Tensor1_3d N( vN );

    Tensor2_3d Pm = this->computeMembraneStress( F, Is, tStep );
    Tensor2_3d Pb = this->computeBendingStress( F, Is, N, status, tStep );
    Tensor2_3d P;
    P( i_3, j_3 ) = Pm( i_3, j_3 ) + Pb( i_3, j_3 );

    this->storeStress( gp, vF, F, P );
    return P.to_voigt_form();
}


FloatArrayF<27>
IsotropicSurfaceBendingMaterial::giveSecondOrderSurfaceStressVector_3d( const FloatArrayF<9> &vF, const FloatArrayF<27> &vG, const FloatArrayF<27> &gradI, const FloatArray &normal, GaussPoint *gp, TimeStep *tStep ) const
{
    Tensor2_3d Is = giveSurfaceIdentity( normal );
    FloatArrayF<3> vN( normal );
    Tensor1_3d N( vN );
    Tensor2_3d F( vF );
    Tensor3_3d A, G( vG ), gradIt( gradI );
    BendingState s = this->computeBendingState( F, Is, N, G, gradIt, tStep );

    // the third order stress conjugate to grad F: A = M : dK/dG with dK_lm/dG_ijk = -n_i delta_lj delta_mk
    // (K = -n . G at fixed F), so A_ijk = -n_i M_jk
    A( i_3, j_3, k_3 ) = -s.n( i_3 ) * s.M( j_3, k_3 );
    auto vA            = A.to_voigt_form_27();

    // P and the tangents take F, grad F and grad I from the temporary status; K is kept for output.
    auto status = static_cast<StructuralSurfaceMaterialStatus *>( this->giveStatus( gp ) );
    status->letTempFVectorBe( vF );
    status->letTempGVectorBe( vG );
    status->letTempdIVectorBe( gradI );
    status->letTempKVectorBe( s.K.to_voigt_form() );

    return vA;
}


Tensor4_3d IsotropicSurfaceBendingMaterial::computeBendingTangent( const Tensor2_3d &F, const Tensor2_3d &Is, const Tensor1_3d &N, StructuralSurfaceMaterialStatus *status, TimeStep *tStep ) const
{
    FloatArrayF<27> vG, vdI;
    giveSecondGradients( status, vG, vdI );
    Tensor3_3d G( vG ), gradIt( vdI );
    BendingState s = this->computeBendingState( F, Is, N, G, gradIt, tStep );
    Tensor2_3d &Finv = s.Finv, &B = s.B, &K = s.K, &Mk = s.M;
    Tensor1_3d &n_def = s.n;
    const double J = s.J, H = s.H, H0 = s.H0, omega_t = s.omega;

    // e(F, K(F)): dP/dF = d2e/dF2 + d2e/dFdK : T + T^T : (d2e/dKdF + d2e/dK2 : T) + M : dT/dF, with the partial
    // derivatives at fixed K or F, T = dK/dF (through the current normal) and M = de/dK.
    // The derivative of the pseudoinverse is used as dF^+_ja/dF_cd = -F^+_jc F^+_da + B_jd n_c n_a
    // (the N x N part does not act on variations with dF N = 0), and dn_i/dF_cd = -n_c F^+_di.
    Tensor4_3d d2e_dKdK; // d2e/dK2 = omega J B x B / 4
    d2e_dKdK( a_3, b_3, c_3, d_3 ) = 0.25 * J * omega_t * B( a_3, b_3 ) * B( c_3, d_3 );

    double e = J * ( 0.5 * omega_t * ( H - H0 ) * ( H - H0 ) );

    Tensor2_3d dHdF; // dH/dF = F^+T K B at fixed K
    dHdF( i_3, l_3 ) = Finv( j_3, i_3 ) * K( j_3, k_3 ) * B( k_3, l_3 );

    Tensor2_3d dedF1, dedF2, dedF; // de/dF at fixed K, see computeBendingStress
    dedF1( i_3, j_3 ) = e * Finv( j_3, i_3 );
    dedF2( i_3, l_3 ) = J * omega_t * ( H - H0 ) * dHdF( i_3, l_3 );
    dedF( i_3, j_3 )  = dedF1( i_3, j_3 ) + dedF2( i_3, j_3 );

    // d2e/dFdF at fixed K: derivative of e F^+T + J omega (H - H0) dH/dF; d2H/dF2 from dF^+ and dB = dF^+ F^+T + F^+ dF^+T
    Tensor4_3d d2H_dFdF, d2e_dFdF;
    d2H_dFdF( a_3, b_3, c_3, d_3 ) = ( -Finv( o_3, c_3 ) * Finv( d_3, a_3 ) + B( o_3, d_3 ) * n_def( a_3 ) * n_def( c_3 ) ) * K( o_3, p_3 ) * B( p_3, b_3 ) +
        Finv( o_3, a_3 ) * K( o_3, p_3 ) * ( -Finv( p_3, c_3 ) * B( b_3, d_3 ) - B( p_3, d_3 ) * Finv( b_3, c_3 ) );

    d2e_dFdF( a_3, b_3, c_3, d_3 ) = Finv( b_3, a_3 ) * dedF( c_3, d_3 ) +
        e * ( -Finv( b_3, c_3 ) * Finv( d_3, a_3 ) + B( b_3, d_3 ) * n_def( a_3 ) * n_def( c_3 ) ) +
        J * omega_t * dHdF( a_3, b_3 ) * dHdF( c_3, d_3 ) +
        J * omega_t * ( H - H0 ) * dHdF( a_3, b_3 ) * Finv( d_3, c_3 ) +
        J * omega_t * ( H - H0 ) * d2H_dFdF( a_3, b_3, c_3, d_3 );

    // mixed derivatives: d2e/dKdF = dM/dF at fixed K, M = -omega J (H - H0) B / 2
    Tensor4_3d d2e_dKdF, d2e_dFdK;
    d2e_dKdF( a_3, b_3, c_3, d_3 ) = -0.5 * J * omega_t * ( H - H0 ) * B( a_3, b_3 ) * Finv( d_3, c_3 ) +
        0.5 * J * omega_t * ( H - H0 ) * ( Finv( a_3, c_3 ) * B( b_3, d_3 ) + B( a_3, d_3 ) * Finv( b_3, c_3 ) ) -
        0.5 * J * omega_t * B( a_3, b_3 ) * dHdF( c_3, d_3 );
    d2e_dFdK( a_3, b_3, c_3, d_3 ) = d2e_dKdF( c_3, d_3, a_3, b_3 );

    // K depends on F through the current normal: dK/dF = T, T_ijpq = n_p F^+_qk G_kij
    Tensor4_3d T;
    T( i_3, j_3, p_3, q_3 ) = ( n_def( p_3 ) * Finv( q_3, k_3 ) ) * G( k_3, i_3, j_3 );
    // M : dT/dF, the derivative of T through n and F^+ contracted with M. Only n and F^+ in T_ijkl = n_k F^+_la G_aij
    // depend on F, so M is contracted with G first, g_a = G_ajk M_jk and q = F^+ g, and
    // M_ij dT_ijkl/dF_mn = (n . g) n_k B_ln n_m - n_k F^+_lm q_n - n_m F^+_nk q_l
    Tensor1_3d g( 0., 0., 0. ), q( 0., 0., 0. );
    g( a_3 )        = Mk( j_3, k_3 ) * G( a_3, j_3, k_3 );
    q( a_3 )        = Finv( a_3, b_3 ) * g( b_3 );
    const double ng = n_def( a_3 ) * g( a_3 );
    Tensor4_3d MdTdF;
    MdTdF( k_3, l_3, m_3, n_3 ) = ng * n_def( k_3 ) * B( l_3, n_3 ) * n_def( m_3 ) - n_def( k_3 ) * Finv( l_3, m_3 ) * q( n_3 ) -
        n_def( m_3 ) * Finv( n_3, k_3 ) * q( l_3 );

    Tensor4_3d A;
    A( k_3, l_3, m_3, n_3 ) = d2e_dFdF( k_3, l_3, m_3, n_3 ) + d2e_dFdK( k_3, l_3, o_3, p_3 ) * T( o_3, p_3, m_3, n_3 ) +
        ( d2e_dKdF( i_3, j_3, m_3, n_3 ) + d2e_dKdK( i_3, j_3, o_3, p_3 ) * T( o_3, p_3, m_3, n_3 ) ) * T( i_3, j_3, k_3, l_3 ) +
        MdTdF( k_3, l_3, m_3, n_3 );
    return A;
}


FloatMatrixF<9, 9>
IsotropicSurfaceBendingMaterial::give3dSurfaceMaterialStiffnessMatrix_dPdF( MatResponseMode mode, const FloatArray &normal, GaussPoint *gp, TimeStep *tStep ) const
{
    auto status = static_cast<StructuralSurfaceMaterialStatus *>( this->giveStatus( gp ) );
    FloatArrayF<9> vF( status->giveTempFVector() );
    Tensor2_3d F( vF ), Is = giveSurfaceIdentity( normal );
    FloatArrayF<3> vN( normal );
    Tensor1_3d N( vN );

    Tensor4_3d Am = this->computeMembraneTangent( F, Is, tStep );
    Tensor4_3d Ab = this->computeBendingTangent( F, Is, N, status, tStep );
    Tensor4_3d A;
    A( i_3, j_3, k_3, l_3 ) = Am( i_3, j_3, k_3, l_3 ) + Ab( i_3, j_3, k_3, l_3 );

    auto answer = A.to_voigt_form();
    if ( this->checkTangentTolerance != 0. ) {
        this->checkTangentsByFiniteDifferences( answer, normal, gp, tStep );
    }
    return answer;
}


FloatMatrixF<27, 27>
IsotropicSurfaceBendingMaterial::give3dSurfaceMaterialStiffnessMatrix_dAddF( MatResponseMode mode, const FloatArray &normal, GaussPoint *gp, TimeStep *tStep ) const
{
    auto status = static_cast<StructuralSurfaceMaterialStatus *>( this->giveStatus( gp ) );
    FloatArrayF<9> vF( status->giveTempFVector() );
    FloatArrayF<27> vG, vdI;
    giveSecondGradients( status, vG, vdI );
    Tensor2_3d F( vF ), Is = giveSurfaceIdentity( normal );
    FloatArrayF<3> vN( normal );
    Tensor1_3d N( vN );
    Tensor3_3d G( vG ), gradIt( vdI );
    BendingState s = this->computeBendingState( F, Is, N, G, gradIt, tStep );

    // A_ijk = -n_i M_jk, n does not depend on G and dK_pq/dG_lmn = -n_l delta_pm delta_qn, so
    // dA_ijk/dG_lmn = n_i n_l d2e/dK_jk dK_mn with d2e/dK2 = omega J B x B / 4. This is a dyad: H = -K : B / 2 is
    // linear in G at fixed F with dH/dG_ijk = h_ijk = n_i B_jk / 2, and dA/dG = omega J h x h.
    Tensor3_3d h;
    h( i_3, j_3, k_3 ) = 0.5 * s.n( i_3 ) * s.B( j_3, k_3 );
    auto vh            = h.to_voigt_form_27();
    return ( s.omega * s.J ) * dyad( vh, vh );
}


FloatMatrixF<27, 9>
IsotropicSurfaceBendingMaterial::give3dSurfaceMaterialStiffnessMatrix_dAdF( MatResponseMode mode, const FloatArray &normal, GaussPoint *gp, TimeStep *tStep ) const
{
    auto status = static_cast<StructuralSurfaceMaterialStatus *>( this->giveStatus( gp ) );
    FloatArrayF<9> vF( status->giveTempFVector() );
    FloatArrayF<27> vG, vdI;
    giveSecondGradients( status, vG, vdI );
    Tensor2_3d F( vF ), Is = giveSurfaceIdentity( normal );
    FloatArrayF<3> vN( normal );
    Tensor1_3d N( vN );
    Tensor3_3d G( vG ), gradIt( vdI );
    BendingState s = this->computeBendingState( F, Is, N, G, gradIt, tStep );
    Tensor2_3d &Finv = s.Finv, &B = s.B, &K = s.K, &Mk = s.M;
    Tensor1_3d &n_def = s.n;
    const double J = s.J, H = s.H, H0 = s.H0, omega_t = s.omega;

    // A_ijk = -n_i M_jk: dA_ijk/dF_ab = -dn_i/dF_ab M_jk - n_i dM_jk/dF_ab with dn_i/dF_ab = -n_a F^+_bi and the total
    // dM/dF = d2e/dKdF + d2e/dK2 : T (T = dK/dF, as in computeBendingTangent)
    Tensor4_3d d2e_dKdK; // d2e/dK2
    d2e_dKdK( a_3, b_3, c_3, d_3 ) = 0.25 * J * omega_t * B( a_3, b_3 ) * B( c_3, d_3 );

    Tensor2_3d dHdF;
    dHdF( i_3, l_3 ) = Finv( j_3, i_3 ) * K( j_3, k_3 ) * B( k_3, l_3 );

    Tensor4_3d T;
    T( i_3, j_3, p_3, q_3 ) = ( n_def( p_3 ) * Finv( q_3, k_3 ) ) * G( k_3, i_3, j_3 );

    Tensor4_3d d2e_dKdF;
    d2e_dKdF( a_3, b_3, c_3, d_3 ) = -0.5 * J * omega_t * ( H - H0 ) * B( a_3, b_3 ) * Finv( d_3, c_3 ) +
        0.5 * J * omega_t * ( H - H0 ) * ( Finv( a_3, c_3 ) * B( b_3, d_3 ) + B( a_3, d_3 ) * Finv( b_3, c_3 ) ) -
        0.5 * J * omega_t * B( a_3, b_3 ) * dHdF( c_3, d_3 );

    Tensor4_3d dMdF; // the total dM/dF
    dMdF( j_3, k_3, a_3, b_3 ) = d2e_dKdF( j_3, k_3, a_3, b_3 ) + d2e_dKdK( j_3, k_3, o_3, p_3 ) * T( o_3, p_3, a_3, b_3 );

    // dA_ijk/dF_ab = M_jk n_a F^+_bi - n_i dM_jk/dF_ab in the 27 x 9 matrix: row v27(i, j, k) = v9(i, j) + 9 k (the order of
    // Tensor3_3d and of grad F), column v9(a, b); i, j, k, a, b are zero-based, v9 holds one-based positions as at() expects
    const auto &v9 = StructuralMaterial::vIindex;
    FloatMatrixF<27, 9> answer;
    for ( int i = 0; i < 3; i++ ) {
        for ( int j = 0; j < 3; j++ ) {
            for ( int k = 0; k < 3; k++ ) {
                for ( int a = 0; a < 3; a++ ) {
                    for ( int b = 0; b < 3; b++ ) {
                        answer.at( v9[ i ][ j ] + 9 * k, v9[ a ][ b ] ) = Mk( j, k ) * n_def( a ) * Finv( b, i ) - dMdF( j, k, a, b ) * n_def( i );
                    }
                }
            }
        }
    }
    return answer;
}

} // end namespace oofem
