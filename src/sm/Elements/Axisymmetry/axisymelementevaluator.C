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

#include "sm/Elements/Axisymmetry/axisymelementevaluator.h"
#include "sm/CrossSections/structuralcrosssection.h"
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

namespace oofem {
///////
////Axisymetric element
void AxisymStructuralElementEvaluator ::computeNMatrixAt( FloatMatrix &answer, GaussPoint *gp )
{
    FloatArray N;
    FEInterpolation *interp = gp->giveElement()->giveInterpolation();
    interp->evalN( N, gp->giveNaturalCoordinates(), FEIIGAElementGeometryWrapper( gp->giveElement(), gp->giveIntegrationRule()->giveKnotSpan() ) );
    answer.beNMatrixOf( N, 2 );
}

void AxisymStructuralElementEvaluator::computeBHmatrixAt( GaussPoint *gp, FloatMatrix &answer )
{
    // the 9 x (2 nno) displacement gradient of the base in the full 3d order 11, 22, 33, 23, 13, 12, 32, 31, 21 with
    // 1 = r, 2 = y, 3 = theta (the rows 23, 13, 32, 31 stay zero in the axisymmetric deformation), plus the hoop
    // stretch F_33 = 1 + u / r
    StructuralElementEvaluator::computeBHmatrixAt( gp, answer );
    FloatArray N;
    gp->giveElement()->giveInterpolation()->evalN( N, gp->giveNaturalCoordinates(),
        FEIIGAElementGeometryWrapper( gp->giveElement(), gp->giveIntegrationRule()->giveKnotSpan() ) );
    addAxisymmetricHoopStretch( answer, N, this->computeRadiusAt( gp ) );
}


double AxisymStructuralElementEvaluator ::computeVolumeAround( GaussPoint *gp )
{
    // Volume per radian, R dR dZ, as in AxisymElement and the axisymmetric surface elements:
    // the cross section thickness has no meaning here and is not used
    double determinant, weight, volume;
    FEInterpolation *interp = gp->giveElement()->giveInterpolation();
    determinant = fabs( interp->giveTransformationJacobian( gp->giveNaturalCoordinates(),
        FEIIGAElementGeometryWrapper( this->giveElement(),gp->giveIntegrationRule()->giveKnotSpan() ) ) );
    weight      = gp->giveWeight();
    double r    = this->computeRadiusAt( gp );
    volume      = determinant * weight * r;

    return volume;
}



void AxisymStructuralElementEvaluator::computeConstitutiveMatrix_dPdF_At( FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep )
{
    answer = static_cast<StructuralCrossSection *>( this->giveElement()->giveCrossSection() )->giveStiffnessMatrix_dPdF_3d( rMode, gp, tStep );
}


////////////////
// second order stuff

void AxisymStructuralElementEvaluator::computeGMatrixAt( GaussPoint *gp, FloatMatrix &answer )
{
    // the components in the cross section from the base (directions R, Z, as for plane strain), plus the hoop terms
    // of the turning base vectors e_R, e_theta; in the bulk the gradient of the reference radius is e_R
    StructuralElementEvaluator::computeGMatrixAt( gp, answer );
    FEInterpolation *interp = gp->giveElement()->giveInterpolation();
    FEIIGAElementGeometryWrapper cellgeo( gp->giveElement(), gp->giveIntegrationRule()->giveKnotSpan() );
    FloatMatrix dNdx;
    FloatArray N;
    interp->evaldNdx( dNdx, gp->giveNaturalCoordinates(), cellgeo );
    interp->evalN( N, gp->giveNaturalCoordinates(), cellgeo );
    addAxisymmetricHoopTerms( answer, N, dNdx, Vec2( 1., 0. ), this->computeRadiusAt( gp ) );
}


void AxisymStructuralElementEvaluator::setupEvaluator()
{
    if ( this->nlGeometry != 1 ) {
        OOFEM_ERROR( "Element %d (%s): only nlgeo 1 is implemented for the axisymmetric element", this->giveElement()->giveNumber(), this->giveElement()->giveClassName() );
    }
    StructuralElementEvaluator::setupEvaluator();
}


} // end namespace oofem
