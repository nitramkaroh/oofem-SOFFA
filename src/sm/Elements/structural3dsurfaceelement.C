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
 *               Copyright (C) 1993 - 2013   Borek Patzak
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

#include "sm/Elements/structural3dsurfaceelement.h"
#include "feinterpol2d.h"
#include "gausspoint.h"
#include "sm/CrossSections/simplesurfacecrosssection.h"
#include "gaussintegrationrule.h"
#include "mathfem.h"
#include "node.h"

#include <algorithm>
#include <cmath>

namespace oofem {
Structural3DSurfaceElement::Structural3DSurfaceElement( int n, Domain *aDomain ) :
    NLStructuralSurfaceElement( n, aDomain )
{
    cellGeometryWrapper = NULL;
}


Structural3DSurfaceElement::~Structural3DSurfaceElement()
{
    if ( cellGeometryWrapper ) {
        delete cellGeometryWrapper;
    }
}


int Structural3DSurfaceElement::checkConsistency()
{
    int result = NLStructuralSurfaceElement::checkConsistency();

    // The derived elements take their frame from the corners 1, 2 and 3 (e1 along 1-2, e3 = e1 x (X3 - X1)) and
    // interpolate only the coordinates in that plane, so all reference nodes, also the midside nodes, must lie in it.
    const int nNodes = this->giveNumberOfDofManagers();
    for ( int n = 1; n <= nNodes; ++n ) {
        if ( this->giveNode( n )->giveCoordinates().giveSize() != 3 ) {
            OOFEM_ERROR( "element %d (%s): local node %d needs three coordinates", this->giveNumber(), this->giveClassName(), n );
        }
    }

    // the size of the element: the largest coordinate difference from corner 1
    const FloatArray &origin = this->giveNode( 1 )->giveCoordinates();
    FloatArray offset;
    double extent = 0.;
    for ( int n = 2; n <= nNodes; ++n ) {
        offset.beDifferenceOf( this->giveNode( n )->giveCoordinates(), origin );
        for ( int i = 0; i < 3; ++i ) {
            if ( !std::isfinite( offset[i] ) ) {
                OOFEM_ERROR( "element %d (%s): nonfinite reference coordinates at local node %d", this->giveNumber(), this->giveClassName(), n );
            }
            extent = std::max( extent, std::abs( offset[i] ) );
        }
    }
    if ( extent == 0. ) {
        OOFEM_ERROR( "element %d (%s): coincident reference nodes", this->giveNumber(), this->giveClassName() );
    }

    // unit normal of the plane of the corners 1, 2 and 3, from the edges scaled by the element size
    FloatArray e12, e13, normal;
    e12.beDifferenceOf( this->giveNode( 2 )->giveCoordinates(), origin );
    e13.beDifferenceOf( this->giveNode( 3 )->giveCoordinates(), origin );
    for ( int i = 0; i < 3; ++i ) {
        e12[i] /= extent;
        e13[i] /= extent;
    }
    const double length12 = std::hypot( e12[0], e12[1], e12[2] );
    const double length13 = std::hypot( e13[0], e13[1], e13[2] );
    if ( length12 == 0. || length13 == 0. ) {
        OOFEM_ERROR( "element %d (%s): coincident reference corners", this->giveNumber(), this->giveClassName() );
    }
    for ( int i = 0; i < 3; ++i ) {
        e12[i] /= length12;
        e13[i] /= length13;
    }
    normal.beVectorProductOf( e12, e13 );
    const double normalLength = normal.computeNorm();
    if ( normalLength <= 1.e-10 ) {
        OOFEM_ERROR( "element %d (%s): the first three reference corners are collinear", this->giveNumber(), this->giveClassName() );
    }
    normal.times( 1. / normalLength );

    // The distance of every further node from that plane, relative to the element size. The derived elements use the
    // nodes projected into the plane, so the tolerance is the accepted error of the geometry; 1e-4 lets through the
    // round-off of coordinates written with a limited number of digits (e.g. by a mesh generator).
    constexpr double relativePlanarityTolerance = 1.e-4;
    for ( int n = 4; n <= nNodes; ++n ) {
        offset.beDifferenceOf( this->giveNode( n )->giveCoordinates(), origin );
        for ( int i = 0; i < 3; ++i ) {
            offset[i] /= extent;
        }
        const double distance = std::abs( normal.dotProduct( offset ) );
        if ( distance > relativePlanarityTolerance ) {
            OOFEM_ERROR( "element %d (%s): reference nodes must be coplanar (local node %d lies %g of the element size "
                         "outside the reference plane, more than the tolerance %g)",
                this->giveNumber(), this->giveClassName(), n, distance, relativePlanarityTolerance );
        }
    }
    return result;
}




void Structural3DSurfaceElement ::computeBmatrixAt( GaussPoint *gp, FloatMatrix &answer, int li, int ui )
//
// Returns the [ 6 x (nno * 3) ] small-strain matrix {B} of the receiver in the element frame,
// evaluated at gp: rows 1, 2, 6 = (epsilon_x, epsilon_y, gamma_xy) for r = ( u1, v1, w1, u2, v2, w2, ... );
// the other three rows are zero.
{
    FloatMatrix dNdx;
    FEInterpolation *interp = this->giveInterpolation();
    interp->evaldNdx( dNdx, gp->giveNaturalCoordinates(), *this->giveCellGeometryWrapper() ); // nno x 2

    answer.resize( 6, dNdx.giveNumberOfRows() * 3 );
    answer.zero();

    for ( int i = 1; i <= dNdx.giveNumberOfRows(); i++ ) {
        answer.at( 1, 3 * i - 2 ) = dNdx.at( i, 1 );
        answer.at( 2, 3 * i - 1 ) = dNdx.at( i, 2 );
        answer.at( 6, 3 * i - 2 ) = dNdx.at( i, 2 );
        answer.at( 6, 3 * i - 1 ) = dNdx.at( i, 1 );
    }
}

void Structural3DSurfaceElement ::computeBHmatrixAt( GaussPoint *gp, FloatMatrix &answer )
//
// Returns the [ 9 x (nno * 3) ] displacement gradient matrix {BH} of the receiver, evaluated at gp, in the
// element frame (x, y in the plane, z = normal) for the rotated nodal unknowns (u, v, w). Voigt rows
// 11, 22, 33, 23, 13, 12, 32, 31, 21; the derivatives with respect to z (rows 3, 4, 5) are zero.
{
    FloatMatrix dNdx;
    FEInterpolation *interp = this->giveInterpolation();
    interp->evaldNdx( dNdx, gp->giveNaturalCoordinates(), *this->giveCellGeometryWrapper() ); // nno x 2
    answer.resize( 9, dNdx.giveNumberOfRows() * 3 ); // zero-filled

    for ( int i = 1; i <= dNdx.giveNumberOfRows(); i++ ) {
        answer.at( 1, 3 * i - 2 ) = dNdx.at( i, 1 ); // row 1 (11): du/dx
        answer.at( 2, 3 * i - 1 ) = dNdx.at( i, 2 ); // row 2 (22): dv/dy

        answer.at( 6, 3 * i - 2 ) = dNdx.at( i, 2 ); // row 6 (12): du/dy
        answer.at( 7, 3 * i - 0 ) = dNdx.at( i, 2 ); // row 7 (32): dw/dy
        answer.at( 8, 3 * i - 0 ) = dNdx.at( i, 1 ); // row 8 (31): dw/dx
        answer.at( 9, 3 * i - 1 ) = dNdx.at( i, 1 ); // row 9 (21): dv/dx
    }
}



MaterialMode
Structural3DSurfaceElement::giveMaterialMode()
{
    return _3dMat;
}


void Structural3DSurfaceElement::giveMaterialOrientationAt( FloatArray &x, FloatArray &y, const FloatArray &lcoords )
{

    if ( this->elemLocalCS.isNotEmpty() ) { // User specified orientation
        x = {
            elemLocalCS.at( 1, 1 ), elemLocalCS.at( 2, 1 )
        };
        y = {
            -x( 1 ), x( 0 )
        };
    } else {
        FloatMatrix jac;
        this->giveInterpolation()->giveJacobianMatrixAt( jac, lcoords, *this->giveCellGeometryWrapper() );
        x.beColumnOf( jac, 1 ); // Tangent {dx/dxi, dy/dxi} in the element frame.
        x.normalize();
        y = {
            -x( 1 ), x( 0 )
        };
    }
}


void Structural3DSurfaceElement::computeStressVector( FloatArray &answer, const FloatArray &e, GaussPoint *gp, TimeStep *tStep )
{
    // Reserved small-strain path; current surface elements require nlgeo 1.
    auto cs = dynamic_cast<SimpleSurfaceCrossSection *>( this->giveStructuralCrossSection() );
    FloatArray normal = { 0., 0., 1. };
    answer = cs->giveRealSurfaceStress_3d( e, normal, gp, tStep );
}

void Structural3DSurfaceElement::computeConstitutiveMatrixAt( FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep )
{ 
    auto cs  = dynamic_cast<SimpleSurfaceCrossSection *>( this->giveStructuralCrossSection() );
    FloatArray normal = { 0., 0., 1. }; // the reference normal in the frame of the element
    answer  = cs->giveSurfaceStiffnessMatrix_3d( rMode, normal, gp, tStep );
}


void Structural3DSurfaceElement::giveDofManDofIDMask( int inode, IntArray &answer ) const
{
    answer = {
        D_u, D_v, D_w
    };
}


void Structural3DSurfaceElement::computeGaussPoints()
// Sets up one Gauss integration rule with numberOfGaussPoints points (the element default, or nip).
{
    if ( integrationRulesArray.size() == 0 ) {
        integrationRulesArray.resize( 1 );
        integrationRulesArray[0] = std::make_unique<GaussIntegrationRule>( 1, this, 1, 6 );
        this->giveCrossSection()->setupIntegrationPoints( *integrationRulesArray[0], numberOfGaussPoints, this );
    }
}


double
Structural3DSurfaceElement::computeVolumeAround( GaussPoint *gp )
// Returns the area of the receiver attached to gp (no thickness).
{
    double determinant = fabs( this->giveInterpolation()->giveTransformationJacobian( gp->giveNaturalCoordinates(),*this->giveCellGeometryWrapper() ) );
    double weight = gp->giveWeight();

    return determinant * weight;
}

FEICellGeometry *
Structural3DSurfaceElement::giveCellGeometryWrapper()
{
    if ( !cellGeometryWrapper ) {
        cellGeometryWrapper = new FEIElementGeometryWrapper( this );
    }

    return cellGeometryWrapper;
}

} // end namespace oofem
