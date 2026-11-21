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

#include "sm/Elements/nlstructuralsurfaceelement.h"

#include "sm/Materials/structuralms.h"
#include "sm/Materials/structuralmaterial.h"
#include "sm/CrossSections/structuralcrosssection.h"
#include "feinterpol.h"
#include "domain.h"
#include "material.h"
#include "sm/CrossSections/simplesurfacecrosssection.h"
#include "integrationrule.h"
#include "intarray.h"
#include "floatarray.h"
#include "floatmatrix.h"
#include "dynamicinputrecord.h"
#include "gausspoint.h"
#include "engngm.h"
#include "mathfem.h"
#include "pointload.h"
#include "node.h"

#include <cmath>

namespace oofem {
NLStructuralSurfaceElement::NLStructuralSurfaceElement( int n, Domain *aDomain ) :
    NLStructuralElement( n, aDomain )
// Constructor. Creates an element with number n, belonging to aDomain.
{}

void NLStructuralSurfaceElement::computeNmatrixAt( const FloatArray &lcoords, FloatMatrix &answer )
{
    // ndofs x (ndofs nno): each shape function multiplies every translational DOF of its node (2 or 3 per node)
    FloatArray N;
    this->giveInterpolation()->evalN( N, lcoords, FEIElementGeometryWrapper( this ) );
    IntArray dofs;
    this->giveDofManDofIDMask( 1, dofs );
    answer.beNMatrixOf( N, dofs.giveSize() );
}

int NLStructuralSurfaceElement::computeGlobalCoordinates( Coordinates &answer, const FloatArray &lcoords )
{
    FloatArray N;
    this->giveInterpolation()->evalN( N, lcoords, FEIElementGeometryWrapper( this ) );
    answer = Coordinates();
    for ( int i = 0; i < N.giveSize(); ++i ) {
        const auto &coords = this->giveNode( i + 1 )->giveCoordinates();
        for ( int j = 0; j < 3; ++j ) {
            answer[j] += N[i] * coords[j];
        }
    }
    return 1;
}

void NLStructuralSurfaceElement::computeLoadVector( FloatArray &answer, BodyLoad *load, CharType type, ValueModeType mode, TimeStep *tStep )
{
    // Reject before the base wrapper tries its spatial localization, which is not implemented in the surface frame.
    if ( type == ExternalForcesVector && dynamic_cast<PointLoad *>( load ) ) {
        OOFEM_ERROR( "element %d (%s): PointLoad is not supported by surface elements; use nodal loads", this->giveNumber(), this->giveClassName() );
    }
    StructuralElement::computeLoadVector( answer, load, type, mode, tStep );
}

void NLStructuralSurfaceElement::computeBoundaryEdgeLoadVector( FloatArray &answer, BoundaryLoad *load, int boundary, CharType type, ValueModeType mode, TimeStep *tStep, bool global )
{
    answer.clear();
    if ( type == ExternalForcesVector ) {
        OOFEM_ERROR( "element %d (%s): edge loads are not supported by the Lagrange surface elements; use nodal loads or body loads", this->giveNumber(), this->giveClassName() );
    }
}

void NLStructuralSurfaceElement::computeBoundarySurfaceLoadVector( FloatArray &answer, BoundaryLoad *load, int boundary, CharType type, ValueModeType mode, TimeStep *tStep, bool global )
{
    answer.clear();
    if ( type == ExternalForcesVector ) {
        OOFEM_ERROR( "element %d (%s): surface loads are not supported by the Lagrange surface elements; use nodal loads or body loads", this->giveNumber(), this->giveClassName() );
    }
}

void NLStructuralSurfaceElement::computeMaterialFrame( FloatMatrix &answer )
{
    FloatMatrix R;
    if ( !this->computeLoadGToLRotationMtrx( R ) ) {
        OOFEM_ERROR( "element %d: the surface material frame is not available", this->giveNumber() );
    }
    if ( R.giveNumberOfRows() == 3 && R.giveNumberOfColumns() == 3 ) {
        answer = R;
    } else if ( R.giveNumberOfRows() == 2 && R.giveNumberOfColumns() == 2 ) {
        // The nodal frame is (tangent t, left normal n). The material axes are (tangent, out of plane, normal):
        // rows e1 = (t_x, t_y, 0), e2 = (0, 0, -1), e3 = (n_x, n_y, 0). Choosing the second axis opposite to
        // global z makes this a right-handed spatial frame (e1 x e2 = e3).
        answer.resize( 3, 3 );
        answer.at( 1, 1 ) = R.at( 1, 1 );
        answer.at( 1, 2 ) = R.at( 1, 2 );
        answer.at( 2, 3 ) = -1.;
        answer.at( 3, 1 ) = R.at( 2, 1 );
        answer.at( 3, 2 ) = R.at( 2, 2 );
    } else {
        OOFEM_ERROR( "element %d: invalid surface material frame dimensions", this->giveNumber() );
    }
}

int NLStructuralSurfaceElement::giveIPValue( FloatArray &answer, GaussPoint *gp, InternalStateType type, TimeStep *tStep )
{
    if ( type == IST_DisplacementVector ) {
        // u = N * u_global at gp: the unknowns come in the element frame, R^T rotates them back
        FloatArray u;
        FloatMatrix N, R;
        this->computeVectorOf( VM_Total, tStep, u );
        if ( this->computeGtoLRotationMatrix( R ) ) {
            u.rotatedWith( R, 't' );
        }
        this->computeNmatrixAt( gp->giveSubPatchCoordinates(), N );
        answer.beProductOf( N, u );
        answer.resizeWithValues( 3 ); // planar elements: (u, v, 0)
        return 1;
    } else if ( type == IST_GlobalDeformationGradientTensor ) {
        auto *status = static_cast<StructuralMaterialStatus *>( this->giveCrossSection()->giveMaterial( gp )->giveStatus( gp ) );
        // to global coordinates: F_global = R^T F R, R = global-to-element rotation (rows e1, e2, e3)
        FloatMatrix R, F, FR, globalF;
        this->computeMaterialFrame( R );
        F.beMatrixForm( status->giveFVector() );
        FR.beProductOf( F, R );
        globalF.beTProductOf( R, FR );
        answer.beVectorForm( globalF );
        return 1;
    }
    return NLStructuralElement::giveIPValue( answer, gp, type, tStep );
}

void NLStructuralSurfaceElement::computeFirstPKStressVector( FloatArray &answer, GaussPoint *gp, TimeStep *tStep )
{
    auto cs = dynamic_cast<SimpleSurfaceCrossSection *>( this->giveStructuralCrossSection() );
    FloatArray vF;
    this->computeDeformationGradientVector( vF, gp, tStep );

    // The material gets F with the reference normal e3 of the element frame.
    FloatArray normal = Vec3( 0., 0., 1. );
    answer = cs->giveFirstPKSurfaceStresses( vF, normal, gp, tStep );
    // P I_s: drop the components with the reference index 3 (Voigt 33, 23, 13), which BH does not use.
    answer.at( 3 ) = 0.;
    answer.at( 4 ) = 0.;
    answer.at( 5 ) = 0.;

    // Store the work-conjugate F and P in the frame of BH: the internal forces and reactions computed
    // from the status (cached stresses) use this P.
    auto mat = cs->giveMaterial( gp );
    StructuralMaterialStatus *status = static_cast<StructuralMaterialStatus *>( mat->giveStatus( gp ) );
    status->letTempFVectorBe( vF );
    status->letTempPVectorBe( answer );
}


void NLStructuralSurfaceElement::computeConstitutiveMatrix_dPdF_At( FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep )
{
    auto cs = dynamic_cast<SimpleSurfaceCrossSection *>( this->giveStructuralCrossSection() );
    // the material takes the kinematic F stored by computeFirstPKStressVector from the status
    FloatArray normal = Vec3( 0., 0., 1. );
    answer = cs->giveSurfaceStiffnessMatrix_dPdF_3d( rMode, normal, gp, tStep );
    // drop the rows and columns with the reference index 3 (Voigt 33, 23, 13)
    for ( int i = 1; i <= 9; ++i ) {
        for ( int k = 3; k <= 5; ++k ) {
            answer.at( k, i ) = 0.;
            answer.at( i, k ) = 0.;
        }
    }
}


void NLStructuralSurfaceElement ::computeStressVector( FloatArray &answer, const FloatArray &strain, GaussPoint *gp, TimeStep *tStep )
{
    // small-strain path (not reached: checkConsistency requires nlgeo 1)
    auto cs = dynamic_cast<SimpleSurfaceCrossSection *>( this->giveStructuralCrossSection() );
    FloatArray normal = Vec3( 0., 0., 1. ); // the reference normal in the frame of the element
    answer = cs->giveRealSurfaceStresses( strain, normal, gp, tStep );
}


int NLStructuralSurfaceElement::checkConsistency()
{
    auto *cs = dynamic_cast<SimpleSurfaceCrossSection *>( this->giveCrossSection() );
    if ( !cs ) {
        OOFEM_ERROR( "element %d (%s): a SimpleSurfaceCrossSection (simplesurfacecs) is required", this->giveNumber(), this->giveClassName() );
    }
    // the small strain path is not implemented by any surface material
    if ( this->nlGeometry != 1 ) {
        OOFEM_ERROR( "element %d (%s): only nlgeo 1 is implemented for surface elements", this->giveNumber(), this->giveClassName() );
    }
    // the stresses and tangents are those of the total Lagrangian formulation (first Piola-Kirchhoff stress)
    if ( this->domain->giveEngngModel()->giveFormulation() == AL ) {
        OOFEM_ERROR( "element %d (%s): only the total Lagrangian formulation is implemented for surface elements", this->giveNumber(), this->giveClassName() );
    }
    // C0 interpolation gives no second gradient, which a material with bending stiffness needs
    for ( auto &iRule : this->integrationRulesArray ) {
        for ( GaussPoint *gp : *iRule ) {
            auto *mat = cs->giveSurfaceMaterial( gp );
            if ( mat->supportsSecondGradient() ) {
                OOFEM_ERROR( "element %d (%s): material %d (%s) needs the second gradient (bending stiffness), which only C1 IGA surface elements provide (degree >= 2, interior knot multiplicities <= degree - 1)",
                    this->giveNumber(), this->giveClassName(), mat->giveNumber(), mat->giveClassName() );
            }
        }
    }
    return NLStructuralElement::checkConsistency();
}

void NLStructuralSurfaceElement::computeDeformationGradientVector( FloatArray &answer, GaussPoint *gp, TimeStep *tStep )
{
    // Computes the deformation gradient in the Voigt format at the Gauss point gp of
    // the receiver at time step tStep.
    // Order of components: 11, 22, 33, 23, 13, 12, 32, 31, 21 in the 3D.

    // Obtain the current displacement vector of the element and subtract initial displacements (if present).
    // The element's own dof mask is used, so planar (u, v) and spatial (u, v, w) surfaces share this code.
    FloatArray u;
    this->computeVectorOf( VM_Total, tStep, u ); // Element unknowns, rotated to the local frame when provided.
    if ( initialDisplacements ) {
        u.subtract( *initialDisplacements );
    }

    // Surface displacement gradient in the element's reference surface frame, H = BH u.
    FloatMatrix BH;
    this->computeBHmatrixAt( gp, BH );

    answer.beProductOf( BH, u );

    // Surface deformation gradient F = H + I_s, where I_s = diag(1, 1, 0).
    answer.at( 1 ) += 1.0;
    answer.at( 2 ) += 1.0;

}



} // end namespace oofem
