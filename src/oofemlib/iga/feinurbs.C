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

#include "feinurbs.h"
#include "floatarray.h"
#include "floatmatrix.h"
#include "iga.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace oofem {

void
NURBSInterpolation :: initializeFrom(InputRecord &ir)
{
    BSplineInterpolation :: initializeFrom(ir);

    IR_GIVE_FIELD(ir, weights, _IFT_NURBSInterpolation_weights);

    int numberOfWeights = 1;
    for ( int i = 0; i < nsd; i++ ) {
        numberOfWeights *= numberOfControlPoints [ i ];
    }
    if ( weights.giveSize() != numberOfWeights ) {
        throw ValueInputException(ir, _IFT_NURBSInterpolation_weights, "the number of weights must equal the number of control points");
    }
    // the rational basis functions are divided by sum(N*w)
    for ( double w : weights ) {
        if ( !std::isfinite(w) || w <= 0. ) {
            throw ValueInputException(ir, _IFT_NURBSInterpolation_weights, "weights must be finite and positive");
        }
    }
}


void NURBSInterpolation::evalBasis( int nder, const FloatArray &lcoords, const FEICellGeometry &cellgeo, FloatMatrix &answer, IntArray &cps ) const
{
    BSplineInterpolation::evalBasis( nder, lcoords, cellgeo, answer, cps );
    evalRationalBasis( answer, cps, this->weights, nsd, nder );
}


///////////////////////
// NURBS3dSurfaceInterpolation

void NURBS3dSurfaceInterpolation::initializeFrom( InputRecord &ir )
{
    BSpline3dSurfaceInterpolation::initializeFrom( ir );

    IR_GIVE_FIELD( ir, weights, _IFT_NURBSInterpolation_weights );
    if ( weights.giveSize() != numberOfControlPoints[0] * numberOfControlPoints[1] ) {
        throw ValueInputException( ir, _IFT_NURBSInterpolation_weights, "the number of weights must equal the number of control points" );
    }
    // the rational basis functions are divided by sum(N*w)
    double wmax = 0.;
    for ( double w : weights ) {
        if ( !std::isfinite( w ) || w <= 0. ) {
            throw ValueInputException( ir, _IFT_NURBSInterpolation_weights, "weights must be finite and positive" );
        }
        wmax = std::max( wmax, w );
    }
    // Only the ratios of the weights matter. Divided by the largest one they lie in (0, 1], so the weighted sums of the
    // B-spline derivatives in evalBasis stay in their range (a common factor like 1e307 would overflow them). A division,
    // since 1/wmax may itself overflow; exact when the largest weight is 1. A ratio below the normal range of double
    // would lose its precision or vanish.
    for ( double &w : weights ) {
        w /= wmax;
        if ( !( w >= std::numeric_limits< double >::min() ) ) {
            throw ValueInputException( ir, _IFT_NURBSInterpolation_weights,
                "the ratio of the smallest to the largest weight is below the range of double" );
        }
    }
}


void NURBS3dSurfaceInterpolation::evalBasis( int nder, const FloatArray &lcoords, const FEICellGeometry &cellgeo, FloatMatrix &answer,
    IntArray &cps ) const
{
    BSpline3dSurfaceInterpolation::evalBasis( nder, lcoords, cellgeo, answer, cps );
    evalRationalBasis( answer, cps, this->weights, nsd, nder );
}


} // end namespace oofem
