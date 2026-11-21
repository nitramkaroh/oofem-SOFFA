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

#include "sm/Elements/structural2dsurfaceelement.h"
#include "feinterpol1d.h"
#include "gausspoint.h"
#include "sm/CrossSections/simplesurfacecrosssection.h"
#include "gaussintegrationrule.h"
#include "mathfem.h"
#include "node.h"
#include "floatarrayf.h"

#include <algorithm>
#include <cmath>

namespace oofem {
Structural2DSurfaceElement::Structural2DSurfaceElement(int n, Domain *aDomain) :
    NLStructuralSurfaceElement(n, aDomain)
{
    cellGeometryWrapper = NULL;
}

Structural2DSurfaceElement::~Structural2DSurfaceElement()
{
    if ( cellGeometryWrapper ) {
        delete cellGeometryWrapper;
    }
}





void
Structural2DSurfaceElement::postInitialize()
{
    // Element must be created before giveNumberOfNodes can be called
    StructuralElement::postInitialize();
    this->numberOfDofMans = this->giveNumberOfNodes();
}


int
Structural2DSurfaceElement::giveNumberOfNodes() const
{
    return this->giveInterpolation()->giveNumberOfNodes( this->giveGeometryType() );
}


FEICellGeometry *
Structural2DSurfaceElement::giveCellGeometryWrapper()
{
    if ( !cellGeometryWrapper ) {
        cellGeometryWrapper = new FEIElementGeometryWrapper(this);
    }

    return cellGeometryWrapper;
}


int
Structural2DSurfaceElement::computeNumberOfDofs()
{
    IntArray dofIdMask;
    this->giveDofManDofIDMask(-1, dofIdMask); // ok for standard elements
    return this->giveInterpolation()->giveNumberOfNodes( this->giveGeometryType() ) * dofIdMask.giveSize();
}


void
Structural2DSurfaceElement::giveDofManDofIDMask(int inode, IntArray &answer) const
{
    answer = {
        D_u, D_v
    };
}


double
Structural2DSurfaceElement::computeVolumeAround(GaussPoint *gp)
{
    // Surface measure of the gp: |dX/dxi| * weight * thickness, the length along the parametric coordinate xi
    // times the thickness of the cross section, as for the plane strain elements (Structural2DElement).
    // AxisymSurfaceElement measures per radian and overrides this without the thickness.

    double weight = gp->giveWeight();
    const FloatArray &lCoords = gp->giveNaturalCoordinates(); // local/natural coords of the gp (parent domain)
    double detJ = fabs(this->giveInterpolation()->giveTransformationJacobian(lCoords, * this->giveCellGeometryWrapper() ) );
    double thickness = this->giveCrossSection()->give(CS_Thickness, gp);
    return detJ * weight * thickness; // dV
}


int
Structural2DSurfaceElement::checkConsistency()
{
    // the element frame is built from the nodes (the tangent from node 1 to node 2)
    const int nNodes = this->giveNumberOfDofManagers();
    const auto &origin = this->giveNode(1)->giveCoordinates();
    double extent = 0.;
    for ( int n = 1; n <= nNodes; ++n ) {
        const FloatArrayF< 3 > offset = this->giveNode(n)->giveCoordinates() - origin;
        for ( int i = 0; i < 2; ++i ) { // the x, y plane of the element
            if ( !std::isfinite(offset [ i ]) ) {
                OOFEM_ERROR("element %d (%s): nonfinite reference coordinates at local node %d", this->giveNumber(), this->giveClassName(), n);
            }
            extent = std::max(extent, std::abs(offset [ i ]) );
        }
    }
    if ( extent == 0. ) {
        OOFEM_ERROR("element %d (%s): coincident reference nodes", this->giveNumber(), this->giveClassName() );
    }
    return NLStructuralSurfaceElement::checkConsistency();
}


void
Structural2DSurfaceElement::computeGaussPoints()
{
    // Sets up the integration rule array which contains all the Gauss points
    // Default: create one integration rule
    if ( integrationRulesArray.size() == 0 ) {
        integrationRulesArray.resize(1);
        integrationRulesArray [ 0 ] = std::make_unique< GaussIntegrationRule >(1, this, 1, 3);
        this->giveCrossSection()->setupIntegrationPoints(* integrationRulesArray [ 0 ], this->numberOfGaussPoints, this);
    }
}




// Axisymmetry

AxisymSurfaceElement::AxisymSurfaceElement(int n, Domain *aDomain) :
    Structural2DSurfaceElement(n, aDomain)
    // Constructor. Creates an element with number n, belonging to aDomain.
{
}


double
AxisymSurfaceElement::computeVolumeAround(GaussPoint *gp)
// Returns the portion of the receiver which is attached to gp.
{
    // Reference surface measure per radian: R * |X_,xi| * weight.
    // The interpolation supplies only the line Jacobian; R is interpolated from the global nodal radii
    // (the x coordinates), R = sum_i N_i x_i.
    FloatArray N;
    FloatArray lcoords = gp->giveNaturalCoordinates();
    FEInterpolation1d* interpolation = static_cast<FEInterpolation1d *>( this->giveInterpolation() );

    interpolation->evalN( N, lcoords, *this->giveCellGeometryWrapper() );


    double r = 0., x;
    for ( int i = 1; i <= this->giveNumberOfDofManagers(); i++ ) {
        x = this->giveNode( i )->giveCoordinate( 1 );
        r += x * N.at( i );
    }

    if ( !std::isfinite( r ) || !( r > 0. ) ) {
        OOFEM_ERROR( "element %d: the axisymmetric reference radius must be finite and positive at integration points", this->giveNumber() );
    }

    double determinant = fabs( r * interpolation->giveTransformationJacobian( lcoords, *this->giveCellGeometryWrapper() ) );


    double weight = gp->giveWeight();
    return determinant * weight;
}


int
AxisymSurfaceElement::checkConsistency()
{
    // the radius is the x coordinate: a node on the axis is allowed (the integration points then have R > 0),
    // a node with a negative radius is not
    for ( int n = 1; n <= this->giveNumberOfDofManagers(); ++n ) {
        if ( this->giveNode(n)->giveCoordinate(1) < 0. ) {
            OOFEM_ERROR("element %d (%s): local node %d has a negative radius (x coordinate)", this->giveNumber(), this->giveClassName(), n);
        }
    }
    return Structural2DSurfaceElement::checkConsistency();
}


void
AxisymSurfaceElement::computeBmatrixAt(GaussPoint *gp, FloatMatrix &answer, int li, int ui)
{
    OOFEM_ERROR( "small-strain formulation is not implemented, use nlgeo 1" );
}


void
AxisymSurfaceElement::computeBHmatrixAt(GaussPoint *gp, FloatMatrix &answer)
// Returns the [ 9 x (nno*2) ] displacement gradient matrix {BH} of the receiver, evaluated at gp,
// in the frame of the surface material (1 = tangent, 2 = circumferential, 3 = in-plane normal)
// for the local nodal unknowns (u_t, u_n). Voigt rows: 1 (11) = du_t/ds, 8 (31) = du_n/ds,
// 2 (22) = u_R/R, where the circumferential stretch r/R = 1 + u_R/R holds for large deformations.
// dN/ds are the derivatives along the segment: the interpolation works with the nodal coordinates in the
// element frame, whose first axis is the tangent.
{
    FloatArray N;
    FloatMatrix dNdx, Q;
    FEInterpolation1d *interp = static_cast< FEInterpolation1d * >( this->giveInterpolation() );

    interp->evalN(N, gp->giveNaturalCoordinates(), * this->giveCellGeometryWrapper() );
    interp->evaldNdx(dNdx, gp->giveNaturalCoordinates(), * this->giveCellGeometryWrapper() );

    // u_local = Q u_global, so the global radial displacement of node i is
    // u_R = Q(2i-1, 2i-1) u_t + Q(2i, 2i-1) u_n, whatever the orientation of the element is
    // (the first column of the 2 x 2 block of node i: the x components of the tangent and of the normal)
    if ( !this->computeGtoLRotationMatrix(Q) ) {
        OOFEM_ERROR( "the unknowns are expected in the element local frame" );
    }

    // reference radius, interpolated from the global radial coordinates of the nodes
    double r = 0.;
    for ( int i = 1; i <= this->giveNumberOfDofManagers(); i++ ) {
        r += this->giveNode(i)->giveCoordinate(1) * N.at(i);
    }

    if ( !std::isfinite( r ) || !( r > 0. ) ) {
        OOFEM_ERROR( "element %d: the axisymmetric reference radius must be finite and positive at integration points", this->giveNumber() );
    }

    int nno = dNdx.giveNumberOfRows();
    answer.resize(9, nno * 2);
    answer.zero();

    for ( int i = 1; i <= nno; i++ ) {
        answer.at( 1, 2 * i - 1 ) = dNdx.at( i, 1 ); // du_t/ds
        answer.at( 8, 2 * i )     = dNdx.at( i, 1 ); // du_n/ds
        answer.at( 2, 2 * i - 1 ) = Q.at( 2 * i - 1, 2 * i - 1 ) * N.at( i ) / r; // u_R/R
        answer.at( 2, 2 * i )     = Q.at( 2 * i, 2 * i - 1 ) * N.at( i ) / r;
    }
}


void
AxisymSurfaceElement::computeGaussPoints()
{
    // Sets up the integration rule array which contains all the Gauss points
    if ( integrationRulesArray.size() == 0 ) {
        integrationRulesArray.resize(1);
        integrationRulesArray [ 0 ] = std::make_unique< GaussIntegrationRule >(1, this, 1, 6);
        this->giveCrossSection()->setupIntegrationPoints(* integrationRulesArray [ 0 ], this->numberOfGaussPoints, this);
    }
}

void
AxisymSurfaceElement::computeStressVector(FloatArray &answer, const FloatArray &e, GaussPoint *gp, TimeStep *tStep)
{
    // small-strain formulation is not implemented (see computeBmatrixAt)
    OOFEM_ERROR( "not implemented " );
}

void
AxisymSurfaceElement::computeConstitutiveMatrixAt(FloatMatrix &answer,
                                           MatResponseMode rMode, GaussPoint *gp,
                                           TimeStep *tStep)
{
    // small-strain formulation is not implemented (see computeBmatrixAt)
    OOFEM_ERROR( "not implemented " );
}

} // end namespace oofem
