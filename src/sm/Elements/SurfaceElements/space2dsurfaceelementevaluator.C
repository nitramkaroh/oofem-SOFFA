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
#include "iga/feibspline.h"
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


void Space2dStructuralSurfaceElementEvaluator::computeBHmatrixAt( GaussPoint *gp, FloatMatrix &answer )
{
    // Returns the [ 9 x (nno*2) ] displacement gradient matrix {BH} of the receiver,
    // evaluated at gp (dNdx is already the surface gradient in x, y).

    FloatMatrix dNdx;
    FEInterpolation *interp = gp->giveElement()->giveInterpolation();
    interp->evaldNdx( dNdx, gp->giveNaturalCoordinates(),
        FEIIGAElementGeometryWrapper( gp->giveElement(), gp->giveIntegrationRule()->giveKnotSpan() ) );

    // one row of dNdx per nonzero basis function of the span; columns u, v of each control point
    int nno = dNdx.giveNumberOfRows();
    answer.resize( 9, nno * 2 );
    answer.zero();

    for ( int i = 1; i <= nno; i++ ) {
        answer.at( 1, 2 * i - 1 ) = dNdx.at( i, 1 ); // du/dx -1
        answer.at( 2, 2 * i - 0 ) = dNdx.at( i, 2 ); // dv/dy -2
        answer.at( 6, 2 * i - 1 ) = dNdx.at( i, 2 ); // du/dy -6
        answer.at( 9, 2 * i - 0 ) = dNdx.at( i, 1 ); // dv/dx -9
    }
}

void Space2dStructuralSurfaceElementEvaluator::computeGMatrixAt( GaussPoint *gp, FloatMatrix &answer )
{
    // tangential Hessian d^2 N / dS^2 t x t (xx, yy, xy) of the basis functions along the curve
    // (BSpline2dLineInterpolation::evald2Ndx2), placed into the 27 rows of grad F; nothing depends on z
    FloatMatrix d2Ndx2;
    gp->giveElement()->giveInterpolation()->evald2Ndx2( d2Ndx2, gp->giveNaturalCoordinates(),
        FEIIGAElementGeometryWrapper( gp->giveElement(), gp->giveIntegrationRule()->giveKnotSpan() ) );
    assembleSecondGradientMatrix( answer, d2Ndx2 );
}


double Space2dStructuralSurfaceElementEvaluator ::computeVolumeAround( GaussPoint *gp )
{
    // dL = |X_,xi| dxi; the Gauss weight already contains the length of the knot span in xi
    double determinant, weight, volume;
    determinant = fabs( this->giveElement()->giveInterpolation()->giveTransformationJacobian( gp->giveNaturalCoordinates(),
        FEIIGAElementGeometryWrapper( this->giveElement(),
            gp->giveIntegrationRule()->giveKnotSpan() ) ) );
    weight      = gp->giveWeight();
    volume      = determinant * weight;

    return volume;
}


bool Space2dStructuralSurfaceElementEvaluator::giveCurvatureExportValue( FloatArray &answer, InternalStateType type, GaussPoint *gp, int RuleIndex, TimeStep *tStep )
{
    if ( type != IST_CurvatureTensor ) {
        return false;
    }
    // only the bending (second gradient) materials have a curvature, and only then G is available
    if ( !this->hasSecondGradient ) {
        OOFEM_ERROR( "element %d: the curvature is computed only by the bending surface materials (surfacetensionmat2)",
            this->giveElement()->giveNumber() );
    }
    // F and grad F at the export point, in the knot span of its export rule
    FloatArray vF, vG;
    this->computeDeformationGradientVector( vF, gp, tStep );
    this->computeGradientOfDeformationGradientVector( vG, gp, tStep );
    FloatArrayF<3> vN( static_cast<IGAElement *>( this->giveElement() )->giveNormal( gp ) );
    FloatArrayF<9> vF9( vF );
    FloatArrayF<27> vG27( vG );

    // the current normal and curvature as in the bending material (surfacetensionmat2):
    // n = cof(F) N / |cof(F) N|, K_jk = -n_i (grad F)_ijk
    Tensor2_3d F( vF9 ), K;
    Tensor2_3d cofF = F.compute_cofactor();
    Tensor3_3d G( vG27 );
    Tensor1_3d N( vN ), n;
    n( i_3 ) = cofF( i_3, j_3 ) * N( j_3 );
    n.normalize();
    K( j_3, k_3 ) = -n( i_3 ) * G( i_3, j_3, k_3 );

    // VTK tensors are written row by row
    answer = { K( 0, 0 ), K( 0, 1 ), K( 0, 2 ), K( 1, 0 ), K( 1, 1 ), K( 1, 2 ), K( 2, 0 ), K( 2, 1 ), K( 2, 2 ) };
    return true;
}


/////////////////////
// Axisymmetric formulation

void AxisymSurfaceElementEvaluator::computeBHmatrixAt( GaussPoint *gp, FloatMatrix &answer )
{
    // [ 9 x (nno*2) ] displacement gradient matrix: the plane one with the hoop part, F_33 = 1 + u / r
    // (the hoop circumference grows from 2 pi r to 2 pi (r + u), r the reference radius at gp)
    Space2dStructuralSurfaceElementEvaluator::computeBHmatrixAt( gp, answer );

    FloatArray N; // nonzero basis functions of the span
    gp->giveElement()->giveInterpolation()->evalN( N, gp->giveNaturalCoordinates(),
        FEIIGAElementGeometryWrapper( gp->giveElement(), gp->giveIntegrationRule()->giveKnotSpan() ) );
    double r = this->computeRadiusAt( gp );

    for ( int i = 0; i < N.giveSize(); i++ ) {
        answer.at( 3, 2 * i + 1 ) = N.at( i + 1 ) / r; // u / r
    }
}

void AxisymSurfaceElementEvaluator::computeGMatrixAt( GaussPoint *gp, FloatMatrix &answer )
{
    // the meridional components as for the plane curve, plus the hoop terms of the surface of revolution with
    // the surface gradient d = grad_s N and the gradient grad_s R = t_R t of the reference radius
    FEInterpolation *interp = gp->giveElement()->giveInterpolation();
    auto knotSpan           = gp->giveIntegrationRule()->giveKnotSpan();
    FEIIGAElementGeometryWrapper cellgeo( gp->giveElement(), knotSpan );
    FloatMatrix d2Ndx2, dNdx;
    FloatArray N;
    interp->evald2Ndx2( d2Ndx2, gp->giveNaturalCoordinates(), cellgeo );
    interp->evaldNdx( dNdx, gp->giveNaturalCoordinates(), cellgeo );
    interp->evalN( N, gp->giveNaturalCoordinates(), cellgeo );
    assembleSecondGradientMatrix( answer, d2Ndx2 );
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
    // area per radian: the length of the reference curve times the reference radius R
    return Space2dStructuralSurfaceElementEvaluator::computeVolumeAround( gp ) * this->computeRadiusAt( gp );
}


} // end namespace oofem
