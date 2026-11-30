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


#include "igaclampboundarycondition.h"
#include "domain.h"
#include "floatmatrix.h"
#include "unknownnumberingscheme.h"
#include "sparsemtrx.h"
#include "classfactory.h"
#include "iga/feibspline.h"
#include "iga/iga.h"

#include <cmath>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace oofem {
REGISTER_BoundaryCondition( IGAClampBoundaryCondition );


IGAClampBoundaryCondition ::IGAClampBoundaryCondition( int n, Domain *d ) :
    ActiveBoundaryCondition( n, d )
{
}


void IGAClampBoundaryCondition ::initializeFrom( InputRecord &ir )
{
    ActiveBoundaryCondition ::initializeFrom( ir );
    IR_GIVE_FIELD( ir, this->elementNumber, _IFT_IGAClampBoundaryCondition_ElementNumber );
    double lp;
    IR_GIVE_FIELD( ir, lp, _IFT_IGAClampBoundaryCondition_LocalPosition );
    this->localPosition.resize( 1 );
    this->localPosition.at(1) = lp;

    int ks;
    IR_GIVE_FIELD( ir, ks, _IFT_IGAClampBoundaryCondition_BcKnotSpan );
    this->BcKnotSpan.resize( 1 );
    this->BcKnotSpan.at( 1 ) = ks;

    IR_GIVE_OPTIONAL_FIELD( ir, this->penalty, _IFT_IGAClampBoundaryCondition_p );
    if ( !( this->penalty > 0. ) || !std::isfinite( this->penalty ) ) {
        throw ValueInputException( ir, _IFT_IGAClampBoundaryCondition_p, "must be positive and finite" );
    }
}


void IGAClampBoundaryCondition ::checkClampLocation( Domain *d, int elementNumber, double localPosition, int knotSpan )
{
    auto element = d->giveGlobalElement( elementNumber );
    if ( !element ) {
        OOFEM_ERROR( "numel %d does not match an element label", elementNumber );
    }
    auto elem   = dynamic_cast<IGAElement *>( element );
    auto interp = elem ? dynamic_cast<BSpline2dLineInterpolation *>( elem->giveInterpolation() ) : nullptr;
    if ( !interp ) {
        OOFEM_ERROR( "numel %d must reference a planar IGA curve element", elementNumber );
    }

    const auto &knots = interp->giveKnotVector()[0];
    const int degree  = interp->giveInterpolationOrder();
    const int ncp     = interp->giveNumberOfControlPoints( 1 );
    if ( degree < 1 ) {
        OOFEM_ERROR( "numel %d must be at least of degree 1 to be clamped", elementNumber );
    }
    if ( knotSpan < degree || knotSpan >= ncp ) {
        OOFEM_ERROR( "bcknotspan %d is outside the zero-based knot-index range [%d, %d]", knotSpan, degree, ncp - 1 );
    }
    if ( !( knots[knotSpan] < knots[knotSpan + 1] ) ) {
        OOFEM_ERROR( "bcknotspan %d must identify a nonzero knot interval", knotSpan );
    }
    // Include both ends so an internal knot can be approached from either selected span (NaN fails both comparisons).
    if ( !std::isfinite( localPosition ) || localPosition < knots[knotSpan] || localPosition > knots[knotSpan + 1] ) {
        OOFEM_ERROR( "locpos %g is outside bcknotspan %d [%g, %g]", localPosition, knotSpan, knots[knotSpan], knots[knotSpan + 1] );
    }
}


Element *IGAClampBoundaryCondition ::giveClampElement( Domain *d, int elementNumber )
{
    return d->giveElement( d->giveElementPlaceInArray( elementNumber ) );
}


void IGAClampBoundaryCondition ::postInitialize()
{
    ActiveBoundaryCondition ::postInitialize();
    checkClampLocation( this->giveDomain(), this->elementNumber, this->localPosition.at( 1 ), this->BcKnotSpan.at( 1 ) );
}


void IGAClampBoundaryCondition ::computeClampVector( FloatArray &answer, IntArray &spanNodes, Element *elem,
    const FloatArray &localPosition, const IntArray &knotSpan )
{
    auto interp = static_cast<const BSpline2dLineInterpolation *>( elem->giveInterpolation() ); // checked in checkClampLocation
    FEIIGAElementGeometryWrapper gw( elem, &knotSpan );
    interp->giveKnotSpanBasisFuncMask( knotSpan, spanNodes );

    // Row 2 of ders holds the first derivatives with respect to xi, one column per span basis function.
    FloatArray normal;
    FloatMatrix ders;
    interp->evalCurveNormal( normal, localPosition, gw );
    interp->evalDerivatives( 1, ders, localPosition, gw );

    answer.resize( 2 * ders.giveNumberOfColumns() );
    for ( int i = 1; i <= ders.giveNumberOfColumns(); i++ ) {
        answer.at( 2 * i - 1 ) = ders.at( 2, i ) * normal.at( 1 );
        answer.at( 2 * i ) = ders.at( 2, i ) * normal.at( 2 );
    }
}


void IGAClampBoundaryCondition ::transformClampVector( FloatArray &c, Element *elem, const IntArray &spanNodes )
{
    FloatMatrix masterToGlobal;
    if ( elem->computeDofTransformationMatrix( masterToGlobal, spanNodes, false ) ) {
        c.rotatedWith( masterToGlobal, 't' );
    }
}


void IGAClampBoundaryCondition ::assemble( SparseMtrx &answer, TimeStep *tStep,
    CharType type, const UnknownNumberingScheme &r_s, const UnknownNumberingScheme &c_s,
    double scale,
    void *lock )
{
    // the clamp term is linear in the unknowns, so all stiffness types get the same matrix
    if ( type != TangentStiffnessMatrix && type != SecantStiffnessMatrix && type != ElasticStiffnessMatrix ) {
        return;
    }
    if ( !this->isImposed( tStep ) ) {
        return;
    }

    auto el = giveClampElement( this->giveDomain(), this->elementNumber );
    FloatArray c;
    IntArray spanNodes, loc_r, loc_c;
    computeClampVector( c, spanNodes, el, this->localPosition, this->BcKnotSpan );
    transformClampVector( c, el, spanNodes );
    el->giveBoundaryLocationArray( loc_r, spanNodes, r_s );
    el->giveBoundaryLocationArray( loc_c, spanNodes, c_s );

    // Penalty matrix in master equations.
    FloatMatrix ccT;
    ccT.beDyadicProductOf( c, c );
    ccT.times( this->penalty * scale );

#ifdef _OPENMP
    if ( lock ) {
        omp_set_lock( static_cast<omp_lock_t *>( lock ) );
    }
#endif
    answer.assemble( loc_r, loc_c, ccT );
#ifdef _OPENMP
    if ( lock ) {
        omp_unset_lock( static_cast<omp_lock_t *>( lock ) );
    }
#endif
}


void IGAClampBoundaryCondition ::assembleVector( FloatArray &answer, TimeStep *tStep,
    CharType type, ValueModeType mode,
    const UnknownNumberingScheme &s,
    FloatArray *eNorms,
    void *lock )
{
    if ( type != InternalForcesVector || !this->isImposed( tStep ) ) {
        return;
    }

    auto el = giveClampElement( this->giveDomain(), this->elementNumber );
    FloatArray c, u;
    IntArray spanNodes, loc;
    computeClampVector( c, spanNodes, el, this->localPosition, this->BcKnotSpan );
    el->computeBoundaryVectorOf( spanNodes, { D_u, D_v }, VM_Total, tStep, u );
    double residual = c.dotProduct( u );
    transformClampVector( c, el, spanNodes );
    el->giveBoundaryLocationArray( loc, spanNodes, s );

    FloatArray f = residual * c;
    f.times( this->penalty );

#ifdef _OPENMP
    if ( lock ) {
        omp_set_lock( static_cast<omp_lock_t *>( lock ) );
    }
#endif
    answer.assemble( f, loc );
#ifdef _OPENMP
    if ( lock ) {
        omp_unset_lock( static_cast<omp_lock_t *>( lock ) );
    }
#endif
}

} // namespace oofem
