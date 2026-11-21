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

#include "sm/Elements/SurfaceElements/space2dsurfaceelementevaluator.h"
#include "sm/CrossSections/simplesurfacecrosssection.h"
#include "floatarray.h"
#include "floatmatrix.h"
#include "domain.h"
#include "node.h"
#include "element.h"
#include "gausspoint.h"
#include "gaussintegrationrule.h"
#include "matresponsemode.h"
#include "crosssection.h"
#include "mathfem.h"
#include "iga/iga.h"
#include "sm/Materials/structuralsurfacems.h"
#include "tensor/tensor1.h"
#include "tensor/tensor2.h"
#include "tensor/tensor3.h"

namespace oofem {
void Space2dStructuralSurfaceElementEvaluator ::computeNMatrixAt( FloatMatrix &answer, GaussPoint *gp )
{
    FloatArray N;
    FEInterpolation *interp = gp->giveElement()->giveInterpolation();
    interp->evalN( N, gp->giveNaturalCoordinates(), FEIIGAElementGeometryWrapper( gp->giveElement(), gp->giveIntegrationRule()->giveKnotSpan() ) );
    answer.beNMatrixOf( N, 2 );
}


double Space2dStructuralSurfaceElementEvaluator ::computeLengthAround( GaussPoint *gp )
{
    // dL = |X_,xi| dxi; the Gauss weight already contains the length of the knot span in xi
    double determinant, weight, length;
    determinant = fabs( this->giveElement()->giveInterpolation()->giveTransformationJacobian( gp->giveNaturalCoordinates(),
        FEIIGAElementGeometryWrapper( this->giveElement(),
            gp->giveIntegrationRule()->giveKnotSpan() ) ) );
    weight      = gp->giveWeight();
    length      = determinant * weight;

    return length;
}


double Space2dStructuralSurfaceElementEvaluator ::computeVolumeAround( GaussPoint *gp )
{
    // the length times the thickness of the cross section, as for the plane strain patch
    // (PlaneStrainStructuralElementEvaluator::computeVolumeAround)
    return this->computeLengthAround( gp ) * this->giveElement()->giveCrossSection()->give( CS_Thickness, gp );
}


/////////////////////
// Axisymmetric formulation

void AxisymSurfaceElementEvaluator::computeBHmatrixAt( GaussPoint *gp, FloatMatrix &answer )
{
    // [ 9 x (nno*2) ] displacement gradient matrix: the one of the plane curve with the hoop part, F_33 = 1 + u_R / R
    // (the hoop circumference grows from 2 pi R to 2 pi (R + u_R), R the reference radius at gp)
    Space2dStructuralSurfaceElementEvaluator::computeBHmatrixAt( gp, answer );

    FloatArray N; // nonzero basis functions of the span
    gp->giveElement()->giveInterpolation()->evalN( N, gp->giveNaturalCoordinates(),
        FEIIGAElementGeometryWrapper( gp->giveElement(), gp->giveIntegrationRule()->giveKnotSpan() ) );
    addAxisymmetricHoopStretch( answer, N, this->computeRadiusAt( gp ) );
}

void AxisymSurfaceElementEvaluator::computeGMatrixAt( GaussPoint *gp, FloatMatrix &answer )
{
    // the meridional components as for the plane curve (StructuralElementEvaluator), plus the hoop terms of the
    // surface of revolution with the surface gradient d = grad_s N and the gradient grad_s R = t_R t of the
    // reference radius
    Space2dStructuralSurfaceElementEvaluator::computeGMatrixAt( gp, answer );
    FEInterpolation *interp = gp->giveElement()->giveInterpolation();
    auto knotSpan           = gp->giveIntegrationRule()->giveKnotSpan();
    FEIIGAElementGeometryWrapper cellgeo( gp->giveElement(), knotSpan );
    FloatMatrix dNdx;
    FloatArray N;
    interp->evaldNdx( dNdx, gp->giveNaturalCoordinates(), cellgeo );
    interp->evalN( N, gp->giveNaturalCoordinates(), cellgeo );
    // grad_s R = sum_A R_A grad_s N_A over the control points of the span (the rows of dNdx)
    IntArray mask;
    interp->giveKnotSpanBasisFuncMask( *knotSpan, mask );
    FloatArray gradR( 2 );
    gradR.zero();
    for ( int a = 0; a < mask.giveSize(); a++ ) {
        const double RA = cellgeo.giveVertexCoordinates( mask[a] )[0];
        gradR[0] += RA * dNdx( a, 0 );
        gradR[1] += RA * dNdx( a, 1 );
    }
    addAxisymmetricHoopTerms( answer, N, dNdx, gradR, this->computeRadiusAt( gp ) );
}


double AxisymSurfaceElementEvaluator ::computeVolumeAround( GaussPoint *gp )
{
    // area per radian: the length of the reference curve times the reference radius R, without the thickness
    return this->computeLengthAround( gp ) * this->computeRadiusAt( gp );
}


} // end namespace oofem
