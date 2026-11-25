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

#include "sm/Elements/3D/space3delementevaluator.h"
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
#include "iga/feibspline.h"

namespace oofem {
/* 3D Space Elements */
void Space3dStructuralElementEvaluator::computeNMatrixAt(FloatMatrix &answer, GaussPoint *gp)
{
    FloatArray N;
    Element *element = this->giveElement();
    FEInterpolation *interp = element->giveInterpolation();

    interp->evalN(N, gp->giveNaturalCoordinates(), FEIIGAElementGeometryWrapper(element, gp->giveIntegrationRule()->giveKnotSpan() ) );

    answer.beNMatrixOf(N, 3);
}

void Space3dStructuralElementEvaluator::computeBMatrixAt(FloatMatrix &answer, GaussPoint *gp)
{
    FloatMatrix d;
    Element *element = this->giveElement();
    FEInterpolation *interp = element->giveInterpolation();
    // this uses FEInterpolation::nodes2coords - quite inefficient in this case (large num of dofmans)
    interp->evaldNdx(d, gp->giveNaturalCoordinates(), FEIIGAElementGeometryWrapper(element, gp->giveIntegrationRule()->giveKnotSpan() ) );


    answer.resize(6, d.giveNumberOfRows() * 3);
    answer.zero();

    for ( int i = 1; i <= d.giveNumberOfRows(); i++ ) {
        answer.at(1, i * 3 - 2) = d.at(i, 1);
        answer.at(2, i * 3 - 1) = d.at(i, 2);
        answer.at(3, i * 3 - 0) = d.at(i, 3);

        answer.at(4, 3 * i - 1) = d.at(i, 3);
        answer.at(4, 3 * i - 0) = d.at(i, 2);

        answer.at(5, 3 * i - 2) = d.at(i, 3);
        answer.at(5, 3 * i - 0) = d.at(i, 1);

        answer.at(6, 3 * i - 2) = d.at(i, 2);
        answer.at(6, 3 * i - 1) = d.at(i, 1);
    }
}

void Space3dStructuralElementEvaluator::computeBHmatrixAt( GaussPoint *gp, FloatMatrix &answer )
// Returns the [ 9 x (nno * 3) ] displacement gradient matrix {BH} of the receiver,
// evaluated at gp.
// BH matrix  -  9 rows : du/dx, dv/dy, dw/dz, dv/dz, du/dz, du/dy, dw/dy, dw/dx, dv/dx
{
    Element *element        = this->giveElement();
    FEInterpolation *interp = element->giveInterpolation();
    FloatMatrix dNdx;
    interp->evaldNdx( dNdx, gp->giveNaturalCoordinates(), FEIIGAElementGeometryWrapper( element, gp->giveIntegrationRule()->giveKnotSpan() ) );

    answer.resize( 9, dNdx.giveNumberOfRows() * 3 );
    answer.zero();

    for ( int i = 1; i <= dNdx.giveNumberOfRows(); i++ ) {
        answer.at( 1, 3 * i - 2 ) = dNdx.at( i, 1 ); // du/dx
        answer.at( 2, 3 * i - 1 ) = dNdx.at( i, 2 ); // dv/dy
        answer.at( 3, 3 * i - 0 ) = dNdx.at( i, 3 ); // dw/dz
        answer.at( 4, 3 * i - 1 ) = dNdx.at( i, 3 ); // dv/dz
        answer.at( 7, 3 * i - 0 ) = dNdx.at( i, 2 ); // dw/dy
        answer.at( 5, 3 * i - 2 ) = dNdx.at( i, 3 ); // du/dz
        answer.at( 8, 3 * i - 0 ) = dNdx.at( i, 1 ); // dw/dx
        answer.at( 6, 3 * i - 2 ) = dNdx.at( i, 2 ); // du/dy
        answer.at( 9, 3 * i - 1 ) = dNdx.at( i, 1 ); // dv/dx
    }
}

void Space3dStructuralElementEvaluator::computeGMatrixAt(GaussPoint *gp, FloatMatrix &answer)
{
    auto interp = dynamic_cast< const BSplineInterpolation * >( gp->giveElement()->giveInterpolation() );
    if ( !interp ) {
        OOFEM_ERROR("element %d: the second gradient needs a B-spline or NURBS interpolation", gp->giveElement()->giveGlobalNumber() );
    }
    auto knotSpan = gp->giveIntegrationRule()->giveKnotSpan();
    FEIIGAElementGeometryWrapper cellgeo(gp->giveElement(), knotSpan);
    FloatMatrix ders; // nno x 10: N, N_,u, N_,v, N_,w, N_,uu, N_,vv, N_,ww, N_,vw, N_,uw, N_,uv
    interp->evalSecondDerivatives(ders, gp->giveNaturalCoordinates(), cellgeo);
    IntArray mask;
    interp->giveKnotSpanBasisFuncMask(* knotSpan, mask);
    const int nno = ders.giveNumberOfRows();
    // parametric directions (b, c) of the second derivative columns 4..9
    const int pb[6] = { 0, 1, 2, 1, 0, 0 }, pc[6] = { 0, 1, 2, 2, 2, 1 };

    // reference map from the control points of the knot span: J_mb = X_m,b and X_m,bc
    FloatMatrix J(3, 3), Jinv, Xbc(3, 6);
    J.zero();
    Xbc.zero();
    for ( int a = 0; a < nno; a++ ) {
        const auto &X = cellgeo.giveVertexCoordinates( mask.at(a + 1) );
        for ( int m = 0; m < 3; m++ ) {
            for ( int b = 0; b < 3; b++ ) {
                J(m, b) += X[m] * ders(a, 1 + b);
            }
            for ( int c = 0; c < 6; c++ ) {
                Xbc(m, c) += X[m] * ders(a, 4 + c);
            }
        }
    }
    Jinv.beInverseOf(J);

    // position of F_ij in the component order 11, 22, 33, 23, 13, 12, 32, 31, 21
    const int v[3][3] = { { 0, 5, 4 }, { 8, 1, 3 }, { 7, 6, 2 } };
    answer.resize(27, 3 * nno);
    answer.zero();
    for ( int a = 0; a < nno; a++ ) {
        // N_,m = N_,b (J^-1)_bm
        double dNdX[3];
        for ( int m = 0; m < 3; m++ ) {
            dNdX[m] = 0.;
            for ( int b = 0; b < 3; b++ ) {
                dNdX[m] += ders(a, 1 + b) * Jinv(b, m);
            }
        }
        // parametric Hessian without the curvature of the map, N_,bc - N_,m X_m,bc
        double Hp[3][3];
        for ( int c = 0; c < 6; c++ ) {
            double h = ders(a, 4 + c);
            for ( int m = 0; m < 3; m++ ) {
                h -= dNdX[m] * Xbc(m, c);
            }
            Hp[pb[c]][pc[c]] = Hp[pc[c]][pb[c]] = h;
        }
        // N_,jk = (J^-1)_bj Hp_bc (J^-1)_ck; grad F_ijk = x_i N_,jk: row 9 k + v(i, j), column 3 a + i
        for ( int j = 0; j < 3; j++ ) {
            for ( int k = 0; k < 3; k++ ) {
                double s = 0.;
                for ( int b = 0; b < 3; b++ ) {
                    for ( int c = 0; c < 3; c++ ) {
                        s += Jinv(b, j) * Hp[b][c] * Jinv(c, k);
                    }
                }
                for ( int i = 0; i < 3; i++ ) {
                    answer(9 * k + v[i][j], 3 * a + i) = s;
                }
            }
        }
    }
}

double Space3dStructuralElementEvaluator::computeVolumeAround(GaussPoint *gp)
{
    double determinant = fabs(this->giveElement()->giveInterpolation()
                              ->giveTransformationJacobian(gp->giveNaturalCoordinates(),
                                                           FEIIGAElementGeometryWrapper(this->giveElement(),
                                                                                        gp->giveIntegrationRule()->giveKnotSpan() ) ) );
    return determinant * gp->giveWeight();
}


void Space3dStructuralElementEvaluator::computeStressVector(FloatArray &answer, const FloatArray &strain, GaussPoint *gp, TimeStep *tStep)
{
    answer = static_cast< StructuralCrossSection * >( this->giveElement()->giveCrossSection() )->giveRealStress_3d(strain, gp, tStep);
}


void Space3dStructuralElementEvaluator::computeConstitutiveMatrixAt(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep)
{
    answer = static_cast< StructuralCrossSection * >( this->giveElement()->giveCrossSection() )->giveStiffnessMatrix_3d(rMode, gp, tStep);
}


void Space3dStructuralElementEvaluator :: computeConstitutiveMatrix_dPdF_At(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep)
{
answer = static_cast< StructuralCrossSection * >( this->giveElement()->giveCrossSection() )->giveStiffnessMatrix_dPdF_3d(rMode, gp, tStep);
}

} // end namespace oofem
