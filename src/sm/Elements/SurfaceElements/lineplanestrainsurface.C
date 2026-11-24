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

#include "sm/Elements/SurfaceElements/lineplanestrainsurface.h"
#include "fei1dlin.h"
#include "node.h"
#include "gausspoint.h"
#include "gaussintegrationrule.h"
#include "floatmatrix.h"
#include "floatarray.h"
#include "floatmatrixf.h"
#include "floatarrayf.h"
#include "intarray.h"
#include "domain.h"
#include "mathfem.h"
#include "crosssection.h"
#include "classfactory.h"
#include "sm/CrossSections/simplesurfacecrosssection.h"

namespace oofem {
REGISTER_Element( LinePlaneStrainSurface );

FEI1dLin LinePlaneStrainSurface ::interpolation( 1 );

LinePlaneStrainSurface ::LinePlaneStrainSurface( int n, Domain *aDomain ) :
    Structural2DSurfaceElement( n, aDomain )
{
    this->GtoLRotationMatrix = NULL;
    numberOfDofMans          = 2;
    numberOfGaussPoints      = 2;
}


FEInterpolation *LinePlaneStrainSurface ::giveInterpolation() const { return &interpolation; }





FloatArray LinePlaneStrainSurface::giveNormal( GaussPoint *gp ) const
{
    // e1 = (X2 - X1) / |X2 - X1| in the xy plane; the normal e1 x e_z = (e1_y, -e1_x, 0) points to its right,
    // as the normal of the IGA curves
    FloatArray e1, normal;
    e1 = Vec2( this->giveNode( 2 )->giveCoordinate( 1 ) - this->giveNode( 1 )->giveCoordinate( 1 ),
        this->giveNode( 2 )->giveCoordinate( 2 ) - this->giveNode( 1 )->giveCoordinate( 2 ) );

    e1.normalize();
    normal.resize( 3 );
    normal.at( 1 ) = e1.at( 2 );
    normal.at( 2 ) = -e1.at( 1 );

    return normal;
}


FEICellGeometry *
LinePlaneStrainSurface::giveCellGeometryWrapper()
{
    if ( cellGeometryWrapper ) {
        return cellGeometryWrapper;
    } else {
        this->computeLocalNodalCoordinates( lc );
        return ( cellGeometryWrapper = new FEIVertexListGeometryWrapper( lc, this->giveGeometryType() ) );
    }
}


void LinePlaneStrainSurface ::computeLocalNodalCoordinates( std::vector<Coordinates> &lxy )
// Returns the nodal coordinates rotated to the element frame, lxy[i] = R X_i (no translation).
{
    // test if previously computed
    if ( GtoLRotationMatrix == NULL ) {
        this->computeGtoLRotationMatrix();
    }


    lxy.resize( 2 );
    for ( int i = 0; i < 2; i++ ) {
        const auto &nc = this->giveNode( i + 1 )->giveCoordinates();
        FloatArray xy = Vec2( nc.at( 1 ), nc.at( 2 ) ); // ignore the third coordinate for the planar line
        FloatArray txy;
        txy.beProductOf( *GtoLRotationMatrix, xy );
        lxy[i] = Coordinates( { txy.at( 1 ), txy.at( 2 ), 0. } );
    }
}


const FloatMatrix *
LinePlaneStrainSurface ::computeGtoLRotationMatrix()
// Returns the rotation matrix of the receiver of the size [2,2], rows e1 = (N2 - N1) / |N2 - N1| and
// the in-plane normal e2 = (e1_y, -e1_x) (the third axis of the material frame, see computeMaterialFrame)
// coords(local) = T * coords(global)
{
    if ( GtoLRotationMatrix == NULL ) {
        FloatArray e1, e2;

        // e1 = (X2 - X1) / |X2 - X1|, the unit tangent (x, y components)
        e1 = Vec2( this->giveNode( 2 )->giveCoordinate( 1 ) - this->giveNode( 1 )->giveCoordinate( 1 ),
        this->giveNode( 2 )->giveCoordinate( 2 ) - this->giveNode( 1 )->giveCoordinate( 2 ) );
        e1.normalize();

        // e2 = e1 rotated by -90 degrees, the in-plane normal to the right of N1 -> N2 (as for the IGA curves)
        e2.resize( 2 );
        e2.at( 1 ) = e1.at( 2 );
        e2.at( 2 ) = -e1.at( 1 );

        //
        GtoLRotationMatrix = new FloatMatrix( 2, 2 );

        for ( int i = 1; i <= 2; i++ ) {
            GtoLRotationMatrix->at( 1, i ) = e1.at( i );
            GtoLRotationMatrix->at( 2, i ) = e2.at( i );
        }
    }

    return GtoLRotationMatrix;
}


bool LinePlaneStrainSurface ::computeGtoLRotationMatrix( FloatMatrix &answer )
// Returns the rotation matrix of the receiver of the size [4,4]
// r(local) = T * r(global), for each node {u_t, u_n} = R * {u, v}: T = diag(R, R)
{
    // test if previously computed
    if ( GtoLRotationMatrix == NULL ) {
        this->computeGtoLRotationMatrix();
    }


    answer.resize( 4, 4 );
    answer.zero();

    for ( int i = 1; i <= 2; i++ ) {
        answer.at( 1, i ) = answer.at( 3, i + 2 ) = GtoLRotationMatrix->at( 1, i );
        answer.at( 2, i ) = answer.at( 4, i + 2 ) = GtoLRotationMatrix->at( 2, i );
    }


    return 1;
}
int LinePlaneStrainSurface::computeLoadGToLRotationMtrx( FloatMatrix &answer )
// Rotate pointwise load components before multiplication by N^T, not a whole element vector.
{
    answer = *this->computeGtoLRotationMatrix();
    return 1;
}


int LinePlaneStrainSurface::checkConsistency()
{
    int result = Structural2DSurfaceElement::checkConsistency();
    // the surface measure is the length times the thickness of the cross section (computeVolumeAround)
    if ( !this->giveCrossSection()->hasProperty( CS_Thickness ) ) {
        OOFEM_ERROR( "element %d (%s): cross section %d needs the thickness (thick), a plane surface is integrated over its length times the thickness",
            this->giveNumber(), this->giveClassName(), this->giveCrossSection()->giveNumber() );
    }
    return result;
}


void LinePlaneStrainSurface::computeBmatrixAt( GaussPoint *gp, FloatMatrix &answer, int li, int ui )
// The small-strain formulation is not implemented; this element requires nlgeo 1.
{
    OOFEM_ERROR( "THIS FUNCTION IS NOT IMPLEMENTED " );
}


void LinePlaneStrainSurface::computeBHmatrixAt( GaussPoint *gp, FloatMatrix &answer )
// Returns the [ 9 x (nno*2) ] displacement gradient matrix {BH} of the receiver, evaluated at gp,
// in the frame of the surface material (1 = tangent, 2 = out-of-plane, 3 = in-plane normal)
// for the local nodal unknowns (u_t, u_n). Voigt rows: 1 (11) = du_t/ds, 8 (31) = du_n/ds;
// the out-of-plane stretch is 1 (plane strain) and comes from the surface identity only.
// dN/ds are the derivatives along the segment: the interpolation works with the nodal coordinates in the
// element frame, whose first axis is the tangent.
{
    FloatMatrix dNdx;
    FEInterpolation1d *interp = static_cast<FEInterpolation1d *>( this->giveInterpolation() );

    interp->evaldNdx( dNdx, gp->giveNaturalCoordinates(), *this->giveCellGeometryWrapper() );

    int nno = dNdx.giveNumberOfRows();
    answer.resize( 9, nno * 2 );
    answer.zero();

    for ( int i = 1; i <= nno; i++ ) {
        answer.at( 1, 2 * i - 1 ) = dNdx.at( i, 1 ); // du_t/ds
        answer.at( 8, 2 * i )     = dNdx.at( i, 1 ); // du_n/ds
    }
}


void LinePlaneStrainSurface::computeStressVector( FloatArray &answer, const FloatArray &e, GaussPoint *gp, TimeStep *tStep )
{
    // small-strain formulation is not implemented (see computeBmatrixAt)
    OOFEM_ERROR( "not implemented " );
}

void LinePlaneStrainSurface::computeConstitutiveMatrixAt( FloatMatrix &answer,
    MatResponseMode rMode, GaussPoint *gp,
    TimeStep *tStep )
{
    // small-strain formulation is not implemented (see computeBmatrixAt)
    OOFEM_ERROR( "not implemented " );
}

} // end namespace oofem
