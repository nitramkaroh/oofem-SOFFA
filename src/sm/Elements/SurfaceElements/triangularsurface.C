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

#include "sm/Elements/SurfaceElements/triangularsurface.h"
#include "fei2dtrlin.h"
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
#include "parametermanager.h"
#include "paramkey.h"

#include <algorithm>
#include <cmath>

namespace oofem {
REGISTER_Element( TriangularSurface );

FEI2dTrLin TriangularSurface ::interpolation( 1, 2 );
ParamKey TriangularSurface::IPK_TriangularSurface_anisodir( _IFT_TriangularSurface_anisodir );

TriangularSurface ::TriangularSurface( int n, Domain *aDomain ) :
    Structural3DSurfaceElement( n, aDomain )
{
    this->GtoLRotationMatrix = NULL;
    numberOfDofMans          = 3;
    numberOfGaussPoints      = 1;
}


FEInterpolation *TriangularSurface ::giveInterpolation() const { return &interpolation; }


void TriangularSurface ::initializeFrom( const std::shared_ptr<InputRecord> &ir, int priority )
{
    ParameterManager &ppm = this->domain->elementPPM;
    Structural3DSurfaceElement ::initializeFrom( ir, priority );

    // anisodir: the fibre direction for the anisotropic surface material (global coordinates, finite and
    // nonzero), stored as given; the material takes its part in the element plane and normalizes it
    FloatArray adir;
    bool given = false;
    PM_UPDATE_PARAMETER_AND_REPORT( adir, ppm, ir, this->number, IPK_TriangularSurface_anisodir, priority, given );
    if ( given ) {
        if ( adir.giveSize() != 3 ) {
            throw ValueInputException( ir, _IFT_TriangularSurface_anisodir, "must have 3 components" );
        }
        double scale = 0.;
        for ( double component : adir ) {
            if ( !std::isfinite( component ) ) {
                throw ValueInputException( ir, _IFT_TriangularSurface_anisodir, "must be a finite nonzero vector" );
            }
            scale = std::max( scale, std::fabs( component ) );
        }
        if ( scale == 0. ) {
            throw ValueInputException( ir, _IFT_TriangularSurface_anisodir, "must be a finite nonzero vector" );
        }
        this->anisoDir      = FloatArrayF<3>( adir );
        this->anisoDirGiven = 1;
    }
}


FloatArray TriangularSurface::giveNormal( GaussPoint *gp ) const
{
    // the same e3 as in computeGtoLRotationMatrix: e1 = (X2 - X1) / |X2 - X1|, e3 = e1 x x31 normalized
    FloatArray e1, e2, e3, x31;
    e1.beDifferenceOf( this->giveNode( 2 )->giveCoordinates(), this->giveNode( 1 )->giveCoordinates() );
    x31.beDifferenceOf( this->giveNode( 3 )->giveCoordinates(), this->giveNode( 1 )->giveCoordinates() );

    e1.normalize();

    e3.beVectorProductOf( e1, x31 );
    e3.normalize();

    return e3;
}


FEICellGeometry *
TriangularSurface::giveCellGeometryWrapper()
{
    if ( cellGeometryWrapper ) {
        return cellGeometryWrapper;
    } else {
        this->computeLocalNodalCoordinates( lc );
        return ( cellGeometryWrapper = new FEIVertexListGeometryWrapper( lc, this->giveGeometryType() ) );
    }
}


void TriangularSurface ::computeLocalNodalCoordinates( std::vector<Coordinates> &lxy )
// Returns the nodal coordinates rotated to the element frame, lxy[i] = R X_i (no translation).
{
    // test if previously computed
    if ( GtoLRotationMatrix == NULL ) {
        this->computeGtoLRotationMatrix();
    }


    lxy.resize( 3 );
    for ( int i = 0; i < 3; i++ ) {
        const auto &nc = this->giveNode( i + 1 )->giveCoordinates();
        lxy[i] = ( *GtoLRotationMatrix ) * nc;
    }
}


const FloatMatrix *
TriangularSurface ::computeGtoLRotationMatrix()
// Returns the rotation matrix of the receiver of the size [3,3]
// coords(local) = T * coords(global)
//
// local coordinate (described by vector triplet e1',e2',e3') is defined as follows:
//
// e1'    : [N2-N1]    Ni - means i - th node (normalized)
// x31    : [N3-N1]
// e3'    : e1' x x31 (normalized; the normal, right-hand rule with the node order)
// e2'    : e3' x e1'
{
    if ( GtoLRotationMatrix == NULL ) {
        FloatArray e1, e2, e3, x31;

        // compute e1' = [N2-N1]  and  x31 = [N3-N1]
        e1.beDifferenceOf( this->giveNode( 2 )->giveCoordinates(), this->giveNode( 1 )->giveCoordinates() );
        x31.beDifferenceOf( this->giveNode( 3 )->giveCoordinates(), this->giveNode( 1 )->giveCoordinates() );

        // let us normalize e1'
        e1.normalize();

        // compute e3' : vector product of e1' x x31
        e3.beVectorProductOf( e1, x31 );
        // let us normalize
        e3.normalize();

        // now from e3' x e1' compute e2'
        e2.beVectorProductOf( e3, e1 );

        //
        GtoLRotationMatrix = new FloatMatrix( 3, 3 );

        for ( int i = 1; i <= 3; i++ ) {
            GtoLRotationMatrix->at( 1, i ) = e1.at( i );
            GtoLRotationMatrix->at( 2, i ) = e2.at( i );
            GtoLRotationMatrix->at( 3, i ) = e3.at( i );
        }
    }
    return GtoLRotationMatrix;
}


bool TriangularSurface ::computeGtoLRotationMatrix( FloatMatrix &answer )
// Returns the rotation matrix of the receiver of the size [9,9]
// r(local) = T * r(global), for each node {u,v,w}(local) = R * {u,v,w}(global): T = diag(R, R, R)
{
    // test if previously computed
    if ( GtoLRotationMatrix == NULL ) {
        this->computeGtoLRotationMatrix();
    }

    answer.resize( 9, 9 );
    answer.zero();

    for ( int i = 1; i <= 3; i++ ) {
        answer.at( 1, i ) = answer.at( 4, i + 3 ) = answer.at( 7, i + 6 )  = GtoLRotationMatrix->at( 1, i );
        answer.at( 2, i ) = answer.at( 5, i + 3 ) = answer.at( 8, i + 6 )  = GtoLRotationMatrix->at( 2, i );
        answer.at( 3, i ) = answer.at( 6, i + 3 ) = answer.at( 9, i + 6 )  = GtoLRotationMatrix->at( 3, i );
    }


    return 1;
}
int TriangularSurface::computeLoadGToLRotationMtrx( FloatMatrix &answer )
// Rotate pointwise load components before multiplication by N^T, not a whole element vector.
{
    answer = *this->computeGtoLRotationMatrix();
    return 1;
}



int TriangularSurface::giveIPValue( FloatArray &answer, GaussPoint *gp, InternalStateType type, TimeStep *tStep )
{
    if ( type == IST_AnisotropyDirection ) {
        if ( this->anisoDirGiven ) {
            answer = FloatArray( this->anisoDir );
            return 1;
        } else {
            return 0;
        }
    }
    else
    {
        return Structural3DSurfaceElement::giveIPValue( answer, gp, type, tStep );
    }
}

} // end namespace oofem
