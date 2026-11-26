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

#include "floatarray.h"
#include "floatmatrix.h"
#include "iga.h"
#include "feibspline.h"
#include "mathfem.h"

#include <algorithm>
#include <cmath>
#include <vector>

namespace oofem {

void
BSplineInterpolation :: initializeFrom(InputRecord &ir)
{
    IntArray degree_tmp;

    InputFieldType IFT_knotVector [ 3 ] = {
        _IFT_BSplineInterpolation_knotVectorU,
        _IFT_BSplineInterpolation_knotVectorV,
        _IFT_BSplineInterpolation_knotVectorW
    };

    InputFieldType IFT_knotMultiplicity [ 3 ] = {
        _IFT_BSplineInterpolation_knotMultiplicityU,
        _IFT_BSplineInterpolation_knotMultiplicityV,
        _IFT_BSplineInterpolation_knotMultiplicityW
    };

    IR_GIVE_FIELD(ir, degree_tmp, _IFT_BSplineInterpolation_degree);
    if ( degree_tmp.giveSize() != nsd ) {
        throw ValueInputException(ir, _IFT_BSplineInterpolation_degree, "degree size mismatch");
    }

    for ( int i = 0; i < nsd; i++ ) {
        degree [ i ] = degree_tmp.at(i + 1);
    }

    // interpolation order = the lowest degree over the parametric directions
    int minDegree = degree[0];
    for ( int i = 1; i < nsd; i++ ) {
        if ( degree[i] < minDegree ) {
            minDegree = degree[i];
        };
    }
    this->order = minDegree;

    for ( int n = 0; n < nsd; n++ ) {
        IR_GIVE_FIELD(ir, knotValues [ n ], IFT_knotVector [ n ]);
        int size = knotValues [ n ].giveSize();
        if ( size < 2 ) {
            throw ValueInputException(ir, IFT_knotVector [ n ], "invalid size of knot vector");
        }

        for ( int i = 1; i <= size; i++ ) {
            if ( !std::isfinite( knotValues [ n ].at(i) ) ) {
                throw ValueInputException(ir, IFT_knotVector [ n ], "knot values must be finite");
            }
        }

        // check for monotonicity of knot vector without multiplicity
        double knotVal = knotValues [ n ].at(1);
        for ( int i = 1; i < size; i++ ) {
            if ( knotValues [ n ].at(i + 1) <= knotVal ) {
                throw ValueInputException(ir, IFT_knotVector [ n ], "knot vector is not monotonic");
            }

            knotVal = knotValues [ n ].at(i + 1);
        }

        // divide the knot values by the length of the knot vector (they are not shifted: the parametric
        // interval is <0;1> only when the first knot is 0, otherwise <u0/L; u0/L + 1>)
        double span = knotVal - knotValues [ n ].at(1);
        for ( int i = 1; i <= size; i++ ) {
            knotValues [ n ].at(i) /= span;
        }

        IR_GIVE_OPTIONAL_FIELD(ir, knotMultiplicity [ n ], IFT_knotMultiplicity [ n ]);
        if ( knotMultiplicity [ n ].giveSize() == 0 ) {
            // default multiplicity
            knotMultiplicity [ n ].resize(size);
            // skip the first and last one
            for ( int i = 1; i < size - 1; i++ ) {
                knotMultiplicity [ n ].at(i + 1) = 1;
            }
        } else {
            if ( knotMultiplicity [ n ].giveSize() != size ) {
                throw ValueInputException(ir, IFT_knotMultiplicity [ n ], "knot multiplicity size mismatch");
            }

            // check for multiplicity range (skip the first and last one)
            for ( int i = 1; i < size - 1; i++ ) {
                if ( knotMultiplicity [ n ].at(i + 1) < 1 || knotMultiplicity [ n ].at(i + 1) > degree [ n ] ) {
                    throw ValueInputException(ir, IFT_knotMultiplicity [ n ], "knot multiplicity out of range");
                }
            }

            // check for multiplicity of the first and last one
            if ( knotMultiplicity [ n ].at(1) != degree [ n ] + 1 ) {
                OOFEM_LOG_RELEVANT("Multiplicity of the first knot in knot vector %s changed to %d\n", IFT_knotVector [ n ], degree [ n ] + 1);
            }

            if ( knotMultiplicity [ n ].at(size) != degree [ n ] + 1 ) {
                OOFEM_LOG_RELEVANT("Multiplicity of the last knot in knot vector %s changed to %d\n", IFT_knotVector [ n ], degree [ n ] + 1);
            }
        }

        // multiplicity of the 1st and last knot set to degree + 1
        knotMultiplicity [ n ].at(1) = knotMultiplicity [ n ].at(size) = degree [ n ] + 1;

        // sum the size of knot vector with multiplicity values
        int sum = 0;
        for ( int i = 0; i < size; i++ ) {
            sum += knotMultiplicity [ n ][i];
        }

        knotVector [ n ].resize( sum );

        // fill knot vector including multiplicity values
        int pos = 0;
        for ( int i = 0; i < size; i++ ) {
            for ( int j = 0; j < knotMultiplicity [ n ].at(i + 1); j++ ) {
                knotVector [ n ] [ pos++ ] = knotValues [ n ].at(i + 1);
            }
        }

        numberOfKnotSpans [ n ] = size - 1;
        numberOfControlPoints [ n ] = sum - degree [ n ] - 1;
    }
}




namespace {
/**
 * Jacobian J_am = X_m,a = sum_A N_A,a X_A,m of a patch filling its space (nsd parameters and coordinates) from the first
 * derivative columns of BSplineInterpolation::evalBasis: rows the parameters, columns the coordinates, as
 * FEInterpolation::giveJacobianMatrixAt.
 */
void evalPatchJacobian( FloatMatrix &jacobian, int nsd, const FloatMatrix &basis, const IntArray &cps, const FEICellGeometry &cellgeo )
{
    jacobian.resize( nsd, nsd );
    jacobian.zero();
    for ( int A = 0; A < cps.giveSize(); A++ ) {
        const auto &X = cellgeo.giveVertexCoordinates( cps[A] );
        if ( X.giveSize() < nsd ) {
            OOFEM_ERROR( "control point %d has %d coordinates, the patch needs %d", cps[A], X.giveSize(), nsd );
        }
        for ( int a = 0; a < nsd; a++ ) {
            for ( int m = 0; m < nsd; m++ ) {
                jacobian( a, m ) += basis( A, 1 + a ) * X[m];
            }
        }
    }
}
} // end anonymous namespace


IntArray BSplineInterpolation::giveSpans( const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    const FEIIGAElementGeometryWrapper &gw = static_cast<const FEIIGAElementGeometryWrapper &>( cellgeo );
    if ( gw.knotSpan ) {
        return *gw.knotSpan;
    }
    IntArray span( nsd );
    for ( int i = 0; i < nsd; i++ ) {
        span[i] = this->findSpan( numberOfControlPoints[i] - 1, degree[i], lcoords[i], knotVector[i] );
    }
    return span;
}


void BSplineInterpolation::evalBasis( int nder, const FloatArray &lcoords, const FEICellGeometry &cellgeo, FloatMatrix &answer,
    IntArray &cps ) const
{
    if ( nder < 0 || nder > 2 ) {
        OOFEM_ERROR( "parametric derivatives of order %d are not available (0, 1 or 2)", nder );
    }
    if ( nsd < 1 || nsd > 3 ) {
        OOFEM_ERROR( "not implemented for nsd = %d", nsd );
    }
    IntArray span = this->giveSpans( lcoords, cellgeo );
    this->giveKnotSpanBasisFuncMask( span, cps );

    // derivatives of the 1D functions of each direction: ders[i](r, k) is the r-th derivative of the function k of the
    // knot span; dersBasisFuns gives them up to the degree, the higher ones vanish on the span
    std::array<FloatMatrix, 3> ders;
    std::array<int, 3> p = { 0, 0, 0 };
    for ( int i = 0; i < nsd; i++ ) {
        p[i] = degree[i];
        this->dersBasisFuns( std::min( nder, degree[i] ), lcoords[i], span[i], degree[i], knotVector[i], ders[i] );
    }
    auto der = [&ders]( int i, int r, int k ) { return r < ders[i].giveNumberOfRows() ? ders[i]( r, k ) : 0.; };

    // derivative orders in (u, v, w) of the columns N | N_,a | N_,ab, the pairs (a, b) in the Voigt order
    static const int order1[3][3]  = { { 0, 0, 0 }, { 1, 0, 0 }, { 2, 0, 0 } };
    static const int order2[6][3]  = { { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 2, 0, 0 }, { 0, 2, 0 }, { 1, 1, 0 } };
    static const int order3[10][3] = { { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 }, { 2, 0, 0 }, { 0, 2, 0 }, { 0, 0, 2 },
        { 0, 1, 1 }, { 1, 0, 1 }, { 1, 1, 0 } };
    const int( *orders )[3] = nsd == 1 ? order1 : nsd == 2 ? order2 : order3;
    const int nsecond      = nsd * ( nsd + 1 ) / 2, ncol = 1 + nsd + nsecond;
    const int nused        = nder == 0 ? 1 : nder == 1 ? 1 + nsd : ncol; // the columns up to the order nder

    // tensor products N_k(u) N_l(v) N_m(w), u index fastest (the order of giveKnotSpanBasisFuncMask)
    answer.resize( cps.giveSize(), nused );
    int row = 0;
    for ( int m = 0; m <= p[2]; m++ ) {
        for ( int l = 0; l <= p[1]; l++ ) {
            for ( int k = 0; k <= p[0]; k++ ) {
                for ( int c = 0; c < nused; c++ ) {
                    double value = der( 0, orders[c][0], k );
                    if ( nsd >= 2 ) {
                        value *= der( 1, orders[c][1], l );
                    }
                    if ( nsd >= 3 ) {
                        value *= der( 2, orders[c][2], m );
                    }
                    answer( row, c ) = value;
                }
                row++;
            }
        }
    }
}


void BSplineInterpolation::evalRationalBasis( FloatMatrix &basis, const IntArray &cps, const FloatArray &weights, int nsd, int nder )
{
    // W = sum w N and its derivatives (W > 0: positive weights, B-splines >= 0 summing to 1), and the rational
    // functions R = w N / W with their derivatives from R W = w N
    const int nrow = basis.giveNumberOfRows(), ncol = basis.giveNumberOfColumns(), nsecond = nsd * ( nsd + 1 ) / 2;
    double W[10] = { 0., 0., 0., 0., 0., 0., 0., 0., 0., 0. };
    for ( int a = 0; a < nrow; a++ ) {
        double w = weights.at( cps[a] );
        for ( int c = 0; c < ncol; c++ ) {
            W[c] += w * basis( a, c );
        }
    }
    // the parametric directions (i, j) of the second derivative columns 1 + nsd + c
    static const int pa1[1] = { 0 }, pb1[1] = { 0 };
    static const int pa2[3] = { 0, 1, 0 }, pb2[3] = { 0, 1, 1 };
    static const int pa3[6] = { 0, 1, 2, 1, 0, 0 }, pb3[6] = { 0, 1, 2, 2, 2, 1 };
    const int *pa = nsd == 1 ? pa1 : nsd == 2 ? pa2 : pa3, *pb = nsd == 1 ? pb1 : nsd == 2 ? pb2 : pb3;
    for ( int a = 0; a < nrow; a++ ) {
        double w     = weights.at( cps[a] );
        double R     = w * basis( a, 0 ) / W[0];
        double Ra[3] = { 0., 0., 0. };
        if ( nder >= 1 ) {
            for ( int i = 0; i < nsd; i++ ) {
                Ra[i] = ( w * basis( a, 1 + i ) - R * W[1 + i] ) / W[0];
            }
        }
        if ( nder >= 2 ) {
            for ( int c = 0; c < nsecond; c++ ) {
                int col = 1 + nsd + c, i = pa[c], j = pb[c];
                basis( a, col ) = ( w * basis( a, col ) - Ra[i] * W[1 + j] - Ra[j] * W[1 + i] - R * W[col] ) / W[0];
            }
        }
        basis( a, 0 ) = R;
        for ( int i = 0; nder >= 1 && i < nsd; i++ ) {
            basis( a, 1 + i ) = Ra[i];
        }
    }
}


void BSplineInterpolation::evalPosition( FloatArray &answer, int ncoords, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    FloatMatrix basis;
    IntArray cps;
    this->evalBasis( 0, lcoords, cellgeo, basis, cps );
    answer.resize( ncoords );
    answer.zero();
    for ( int a = 0; a < cps.giveSize(); a++ ) {
        const auto &X = cellgeo.giveVertexCoordinates( cps[a] );
        if ( X.giveSize() < ncoords ) {
            OOFEM_ERROR( "control point %d has %d coordinates, %d are needed", cps[a], X.giveSize(), ncoords );
        }
        for ( int m = 0; m < ncoords; m++ ) {
            answer[m] += basis( a, 0 ) * X[m];
        }
    }
}


void BSplineInterpolation::evalN( FloatArray &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    FloatMatrix basis;
    IntArray cps;
    this->evalBasis( 0, lcoords, cellgeo, basis, cps );
    answer.resize( basis.giveNumberOfRows() );
    for ( int a = 0; a < basis.giveNumberOfRows(); a++ ) {
        answer[a] = basis( a, 0 );
    }
}


double BSplineInterpolation::evaldNdx( FloatMatrix &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    FloatMatrix basis, jacobian, inverse;
    IntArray cps;
    this->evalBasis( 1, lcoords, cellgeo, basis, cps );
    evalPatchJacobian( jacobian, nsd, basis, cps, cellgeo );
    double det = jacobian.giveDeterminant();
    if ( !std::isfinite( det ) || fabs( det ) < 1.0e-10 ) {
        OOFEM_ERROR( "evaldNdx - zero or non-finite Jacobian %g", det );
    }
    inverse.beInverseOf( jacobian );

    // N_,a = J_am N_,m with J_am = X_m,a, hence grad N = J^-1 (N_,a)
    answer.resize( basis.giveNumberOfRows(), nsd );
    for ( int A = 0; A < basis.giveNumberOfRows(); A++ ) {
        for ( int m = 0; m < nsd; m++ ) {
            double s = 0.;
            for ( int a = 0; a < nsd; a++ ) {
                s += inverse( m, a ) * basis( A, 1 + a );
            }
            answer( A, m ) = s;
        }
    }
    return det;
}


void BSplineInterpolation::local2global( FloatArray &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    this->evalPosition( answer, nsd, lcoords, cellgeo );
}


void BSplineInterpolation::giveJacobianMatrixAt( FloatMatrix &jacobian, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    FloatMatrix basis;
    IntArray cps;
    this->evalBasis( 1, lcoords, cellgeo, basis, cps );
    evalPatchJacobian( jacobian, nsd, basis, cps, cellgeo );
}


int BSplineInterpolation :: giveKnotSpanBasisFuncMask(const IntArray &knotSpan, IntArray &mask) const
{
    int c = 1;
    int size = giveNumberOfKnotSpanBasisFunctions(knotSpan);
    mask.resize(size);

    if ( nsd == 1 ) {
        for ( int i = 0; i <= degree [ 0 ]; i++ ) {
            int iindx = ( i + knotSpan[0] - degree [ 0 ] );
            mask.at(c++) = iindx + 1;
        }
    } else if ( nsd == 2 ) {
        for ( int j = 0; j <= degree [ 1 ]; j++ ) {
            int jindx = ( j + knotSpan[1] - degree [ 1 ] );
            for ( int i = 0; i <= degree [ 0 ]; i++ ) {
                int iindx = ( i + knotSpan[0] - degree [ 0 ] );
                mask.at(c++) = jindx * numberOfControlPoints [ 0 ] + iindx + 1;
            }
        }
    } else if ( nsd == 3 ) {
        for ( int k = 0; k <= degree [ 2 ]; k++ ) {
            int kindx = ( k + knotSpan[2] - degree [ 2 ] );
            for ( int j = 0; j <= degree [ 1 ]; j++ ) {
                int jindx = ( j + knotSpan[1] - degree [ 1 ] );
                for ( int i = 0; i <= degree [ 0 ]; i++ ) {
                    int iindx = ( i + knotSpan[0] - degree [ 0 ] );
                    mask.at(c++) = kindx * numberOfControlPoints [ 0 ] * numberOfControlPoints [ 1 ] + jindx * numberOfControlPoints [ 0 ] + iindx + 1;
                }
            }
        }
    } else {
        OOFEM_ERROR("not implemented for nsd = %d", nsd);
    }
    return 1;
}


// for pure Bspline the number of nonzero basis functions is the same for each knot span
int BSplineInterpolation :: giveNumberOfKnotSpanBasisFunctions(const IntArray &knotSpan) const
{
    int answer = 1;
    // degree+1 nonzero basis functions in each direction, their tensor product on the knot span
    for ( int i = 0; i < nsd; i++ ) {
        answer *= ( degree [ i ] + 1 );
    }

    return answer;
}


// generally it is redundant to pass p and U as these data are part of BSplineInterpolation
// and can be retrieved for given spatial dimension;
// however in such a case this function could not be used for calculation on local knot vector of TSpline;
// it is also redundant to pass the span which can be calculated
// but we want to profit from knowing the span a priori

void BSplineInterpolation :: basisFuns(FloatArray &N, int span, double u, int p, const FloatArray &U) const
{
    //
    // Based on Algorithm A2.2 (p. 70)
    //
    FloatArray right(p + 1);
    FloatArray left(p + 1);

    N.resize(p + 1);
    N[0] = 1.0;
    for ( int j = 1; j <= p; j++ ) {
        left[j] = u - U [ span + 1 - j ];
        right[j] = U [ span + j ] - u;
        double saved = 0.0;
        for ( int r = 0; r < j; r++ ) {
            double temp = N[r] / ( right(r + 1) + left(j - r) );
            N[r] = saved + right(r + 1) * temp;
            saved = left(j - r) * temp;
        }

        N[j] = saved;
    }
}


// generally it is redundant to pass p and U as these data are part of BSplineInterpolation
// and can be retrieved for given spatial dimension;
// however in such a case this function could not be used for calculation on local knot vector of TSpline;
// it is also redundant to pass the span which can be calculated
// but we want to profit from knowing the span a priori

void BSplineInterpolation :: dersBasisFuns(int n, double u, int span, int p, const FloatArray &U, FloatMatrix &ders) const
{
    //
    // Based on Algorithm A2.3 (p. 72)
    //
    // The work arrays left, right (p+1), a (2 x (p+1)) and ndu ((p+1) x (p+1)) are on the stack up to the degree 7,
    // otherwise on the heap, zero initialized: the function runs several times at every integration point.
    constexpr int stackDegree = 7;
    double stackWork[ ( stackDegree + 1 ) * ( stackDegree + 5 ) ] = {};
    std :: vector< double > heapWork;
    double *work = stackWork;
    if ( p > stackDegree ) {
        heapWork.assign( ( p + 1 ) * ( p + 5 ), 0. );
        work = heapWork.data();
    }
    double *left = work, *right = work + ( p + 1 ), *aWork = work + 2 * ( p + 1 ), *nduWork = work + 4 * ( p + 1 );
    auto ndu = [nduWork, p]( int i, int j ) -> double & { return nduWork[i * ( p + 1 ) + j]; };
    auto a   = [aWork, p]( int i, int j ) -> double & { return aWork[i * ( p + 1 ) + j]; };

    ders.resize(n + 1, p + 1);

    ndu(0, 0) = 1.0;
    for ( int j = 1; j <= p; j++ ) {
        left[j] = u - U [ span + 1 - j ];
        right[j] = U [ span + j ] - u;
        double saved = 0.0;

        for ( int r = 0; r < j; r++ ) {
            // Lower triangle
            ndu(j, r) = right[r + 1] + left[j - r];
            double temp = ndu(r, j - 1) / ndu(j, r);
            // Upper triangle
            ndu(r, j) = saved + right[r + 1] * temp;
            saved = left[j - r] * temp;
        }

        ndu(j, j) = saved;
    }

    for ( int j = 0; j <= p; j++ ) {
        ders(0, j) = ndu(j, p);
    }
    if ( n == 0 ) {
        return; // only the functions (evalBasis for evalN and local2global)
    }

    // Compute the derivatives
    for ( int r = 0; r <= p; r++ ) {
        int s1, s2;
        s1 = 0;
        s2 = 1;       // alternate rows in array a
        a(0, 0) = 1.0;
        // Compute the kth derivative
        for ( int k = 1; k <= n; k++ ) {
            double d;
            int rk, pk, j1, j2;
            d = 0.0;
            rk = r - k;
            pk = p - k;

            if ( r >= k ) {
                a(s2, 0) = a(s1, 0) / ndu(pk + 1, rk);
                d = a(s2, 0) * ndu(rk, pk);
            }

            if ( rk >= -1 ) {
                j1 = 1;
            } else {
                j1 = -rk;
            }

            if ( r - 1 <= pk ) {
                j2 = k - 1;
            } else {
                j2 = p - r;
            }

            for ( int j = j1; j <= j2; j++ ) {
                a(s2, j) = ( a(s1, j) - a(s1, j - 1) ) / ndu(pk + 1, rk + j);
                d += a(s2, j) * ndu(rk + j, pk);
            }

            if ( r <= pk ) {
                a(s2, k) = -a(s1, k - 1) / ndu(pk + 1, r);
                d += a(s2, k) * ndu(r, pk);
            }

            ders(k, r) = d;
            std :: swap(s1, s2); // Switch rows
        }
    }

    // Multiply through by the correct factors
    int r = p;
    for ( int k = 1; k <= n; k++ ) {
        for ( int j = 0; j <= p; j++ ) {
            ders(k, j) *= r;
        }

        r *= p - k;
    }
}



// generally it is redundant to pass n, p and U as these data are part of BSplineInterpolation
// and can be retrieved for given spatial dimension;
// however in such a case this function could not be used for span localization in local knot vector of TSpline

int BSplineInterpolation :: findSpan(int n, int p, double u, const FloatArray &U) const
{
    // Reject parameters outside the knot domain (and NaN) to prevent the bisection from stalling.
    double uStart = U [ p ];
    double uEnd   = U [ n + 1 ];
    if ( !( u >= uStart && u <= uEnd ) ) {
        OOFEM_ERROR("Parameter %g lies outside the knot vector <%g, %g>", u, uStart, uEnd);
    }

    if ( u == uEnd ) {
        return n;
    }

    int low  = p;
    int high = n + 1;
    int mid = ( low + high ) / 2;

    while ( u < U [ mid ] || u >= U [ mid + 1 ] ) {
        if ( u < U [ mid ] ) {
            high = mid;
        } else {
            low = mid;
        }

        mid = ( low + high ) / 2;
    }

    return mid;
}


void BSplineInterpolation::evald2Ndx2( FloatMatrix &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    if ( nsd != 2 && nsd != 3 ) {
        OOFEM_ERROR( "second derivatives with respect to the coordinates are implemented for nsd = 2 and 3, not %d", nsd );
    }
    // parametric derivatives N, N_,a, N_,ab of the knot span (rational for NURBS) and their control points
    FloatMatrix ders;
    IntArray cps;
    this->evalBasis( 2, lcoords, cellgeo, ders, cps );

    // pairs (a, b) of the parametric second derivative columns 1 + nsd, ... and the same Voigt order of the
    // answer: nsd = 2 uu, vv, uv (xx, yy, xy), nsd = 3 uu, vv, ww, vw, uw, uv (xx, yy, zz, yz, xz, xy)
    static const int pa2[3] = { 0, 1, 0 }, pb2[3] = { 0, 1, 1 };
    static const int pa3[6] = { 0, 1, 2, 1, 0, 0 }, pb3[6] = { 0, 1, 2, 2, 2, 1 };
    const int *pa = nsd == 2 ? pa2 : pa3, *pb = nsd == 2 ? pb2 : pb3;
    const int nsecond = nsd == 2 ? 3 : 6;
    const int nno     = ders.giveNumberOfRows();

    // reference map from the control points of the knot span: J_mb = X_m,b and X_m,bc
    FloatMatrix J( nsd, nsd ), Jinv, Xbc( nsd, nsecond );
    J.zero();
    Xbc.zero();
    for ( int a = 0; a < nno; a++ ) {
        const auto &X = cellgeo.giveVertexCoordinates( cps[a] );
        for ( int m = 0; m < nsd; m++ ) {
            for ( int b = 0; b < nsd; b++ ) {
                J( m, b ) += X[m] * ders( a, 1 + b );
            }
            for ( int c = 0; c < nsecond; c++ ) {
                Xbc( m, c ) += X[m] * ders( a, 1 + nsd + c );
            }
        }
    }
    if ( !Jinv.beInverseOf( J ) ) {
        OOFEM_ERROR( "degenerate parametrization: det J = %g (coinciding control points?)", J.giveDeterminant() );
    }

    answer.resize( nno, nsecond );
    for ( int a = 0; a < nno; a++ ) {
        // N_,m = N_,b (J^-1)_bm
        double dNdX[3] = { 0., 0., 0. };
        for ( int m = 0; m < nsd; m++ ) {
            for ( int b = 0; b < nsd; b++ ) {
                dNdX[m] += ders( a, 1 + b ) * Jinv( b, m );
            }
        }
        // parametric Hessian without the curvature of the map, C_bc = N_,bc - N_,m X_m,bc
        double C[3][3];
        for ( int c = 0; c < nsecond; c++ ) {
            double h = ders( a, 1 + nsd + c );
            for ( int m = 0; m < nsd; m++ ) {
                h -= dNdX[m] * Xbc( m, c );
            }
            C[pa[c]][pb[c]] = C[pb[c]][pa[c]] = h;
        }
        // N_,jk = (J^-1)_bj C_bc (J^-1)_ck
        for ( int col = 0; col < nsecond; col++ ) {
            const int j = pa[col], k = pb[col];
            double s    = 0.;
            for ( int b = 0; b < nsd; b++ ) {
                for ( int c = 0; c < nsd; c++ ) {
                    s += Jinv( b, j ) * C[b][c] * Jinv( c, k );
                }
            }
            answer( a, col ) = s;
        }
    }
}


int BSplineInterpolation::giveMinimalContinuity( int dim ) const
{
    // the first and the last knot are the ends of the patch, the others are interior
    const IntArray &mult = this->knotMultiplicity[dim - 1];
    int maxInterior      = 0;
    for ( int i = 2; i < mult.giveSize(); i++ ) {
        maxInterior = std::max( maxInterior, mult.at( i ) );
    }
    return this->degree[dim - 1] - maxInterior;
}

///////////////////////
// BSpline2dLineInterpolation

void BSpline2dLineInterpolation::initializeFrom( InputRecord &ir )
{
    BSplineInterpolation::initializeFrom( ir );
    if ( this->degree[0] < 1 ) {
        throw ValueInputException( ir, _IFT_BSplineInterpolation_degree, "a curve needs degree >= 1" );
    }
}


void BSpline2dLineInterpolation::evalTangent( int nder, const FloatArray &lcoords, const FEICellGeometry &cellgeo, FloatMatrix &basis,
    std::array<double, 2> &a, std::array<double, 2> &b ) const
{
    IntArray cps;
    this->evalBasis( nder, lcoords, cellgeo, basis, cps );

    // X_,xi and X_,xixi summed over the p+1 control points of the span
    a = { 0., 0. };
    b = { 0., 0. };
    for ( int k = 0; k < cps.giveSize(); k++ ) {
        const auto &vertexCoords = cellgeo.giveVertexCoordinates( cps[k] );
        a[0] += basis( k, 1 ) * vertexCoords[0];
        a[1] += basis( k, 1 ) * vertexCoords[1];
        if ( nder >= 2 ) {
            b[0] += basis( k, 2 ) * vertexCoords[0];
            b[1] += basis( k, 2 ) * vertexCoords[1];
        }
    }

    // |X_,xi|^2 and its inverse enter the formulas: a normal double keeps both finite and positive
    double g = a[0] * a[0] + a[1] * a[1];
    if ( !std::isnormal( g ) ) {
        OOFEM_ERROR( "degenerate curve at xi = %g (knot span %d): |X,xi|^2 = %g (coinciding control points?)", lcoords[0],
            this->giveSpans( lcoords, cellgeo )[0], g );
    }
}


void BSpline2dLineInterpolation::evalDerivatives( int maxOrder, FloatMatrix &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    if ( maxOrder < 0 ) {
        OOFEM_ERROR( "negative derivative order %d", maxOrder );
    }
    this->dersBasisFuns( maxOrder, lcoords[0], this->giveSpans( lcoords, cellgeo )[0], degree[0], knotVector[0], answer );
}


double BSpline2dLineInterpolation::evaldNdx( FloatMatrix &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    FloatMatrix basis;
    std::array<double, 2> a, b;
    this->evalTangent( 1, lcoords, cellgeo, basis, a, b );

    // inverse (contravariant) metric coefficient g^11 = 1 / |X_,xi|^2
    double gInv = 1. / ( a[0] * a[0] + a[1] * a[1] );

    // surface gradient dN_k/dX = N_k' g^11 X_,xi
    answer.resize( basis.giveNumberOfRows(), 2 );
    for ( int k = 0; k < basis.giveNumberOfRows(); k++ ) {
        for ( int l = 0; l < 2; l++ ) {
            answer( k, l ) = a[l] * basis( k, 1 ) * gInv;
        }
    }

    return 1. / sqrt( gInv ); // |X_,xi|
}


void BSpline2dLineInterpolation::evald2Ndx2( FloatMatrix &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    FloatMatrix basis;
    std::array<double, 2> a, b;
    this->evalTangent( 2, lcoords, cellgeo, basis, a, b );

    // (x_,xi^2, y_,xi^2, x_,xi y_,xi), i.e. |X_,xi|^2 t x t in the order xx, yy, xy
    double dXprod[3] = { a[0] * a[0], a[1] * a[1], a[1] * a[0] };

    // inverse (contravariant) metric coefficient g^11 = 1 / |X_,xi|^2
    double gInv = 1. / ( a[0] * a[0] + a[1] * a[1] );

    // Christoffel symbol Gamma^1_11 = g^11 X_,xi . X_,xixi; d2N/ds2 = ( N'' - Gamma N' ) g^11 along the arc length s
    double Gamma = gInv * ( a[0] * b[0] + a[1] * b[1] );

    // d2N_k/dX2 = d2N_k/ds2 t x t (xx, yy, xy) with t x t = g^11 X_,xi x X_,xi, hence g^11 twice
    answer.resize( basis.giveNumberOfRows(), 3 );
    for ( int k = 0; k < basis.giveNumberOfRows(); k++ ) {
        for ( int l = 0; l < 3; l++ ) {
            answer( k, l ) = dXprod[l] * ( basis( k, 2 ) - basis( k, 1 ) * Gamma ) * gInv * gInv;
        }
    }
}


void BSpline2dLineInterpolation::giveJacobianMatrixAt( FloatMatrix &jacobian, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    FloatMatrix basis;
    std::array<double, 2> a, b;
    this->evalTangent( 1, lcoords, cellgeo, basis, a, b );

    jacobian.resize( 1, 1 );
    jacobian.at( 1, 1 ) = sqrt( a[0] * a[0] + a[1] * a[1] );
}


double BSpline2dLineInterpolation::evalCurveNormal( FloatArray &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    FloatMatrix basis;
    std::array<double, 2> a, b;
    this->evalTangent( 1, lcoords, cellgeo, basis, a, b );

    // the tangent rotated clockwise in the xy plane
    answer = FloatArray{ a[1], -a[0] };
    return answer.normalize(); // |X_,xi|
}


double BSpline2dLineInterpolation::boundaryEvalNormal( FloatArray &answer, int boundary, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    double J = this->evalCurveNormal( answer, lcoords, cellgeo );
    answer.resizeWithValues( 3 ); // zero third component: the curve lies in the xy plane
    return J;
}


void BSpline2dLineInterpolation::local2global( FloatArray &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    this->evalPosition( answer, 2, lcoords, cellgeo );
}

///////////////////////
// BSpline3dSurfaceInterpolation

const FloatArray &BSpline3dSurfaceInterpolation::giveControlPointCoordinates( const FEICellGeometry &cellgeo, int i )
{
    const auto &coords = cellgeo.giveVertexCoordinates( i );
    if ( coords.giveSize() < 3 ) {
        OOFEM_ERROR( "control point %d has %d coordinates, a surface in space needs three", i, coords.giveSize() );
    }
    return coords;
}


void BSpline3dSurfaceInterpolation::initializeFrom( InputRecord &ir )
{
    BSplineInterpolation::initializeFrom( ir );
    if ( this->degree[0] < 1 || this->degree[1] < 1 ) {
        throw ValueInputException( ir, _IFT_BSplineInterpolation_degree, "a surface needs degree >= 1 in both directions" );
    }
}


double BSpline3dSurfaceInterpolation::evalTangents( int nder, const FloatArray &lcoords, const FEICellGeometry &cellgeo, FloatMatrix &basis,
    IntArray &cps, std::array<double, 3> &a1, std::array<double, 3> &a2, std::array<std::array<double, 3>, 3> *b ) const
{
    this->evalBasis( nder, lcoords, cellgeo, basis, cps );

    // X_,xi and X_,eta (and for nder = 2 X_,xixi, X_,etaeta, X_,xieta) summed over the control points of the span
    a1 = { 0., 0., 0. };
    a2 = { 0., 0., 0. };
    if ( b ) {
        *b = { { { 0., 0., 0. }, { 0., 0., 0. }, { 0., 0., 0. } } };
    }
    for ( int cnt = 0; cnt < cps.giveSize(); cnt++ ) {
        const auto &X = giveControlPointCoordinates( cellgeo, cps[cnt] );
        for ( int i = 0; i < 3; i++ ) {
            a1[i] += basis( cnt, 1 ) * X[i];
            a2[i] += basis( cnt, 2 ) * X[i];
        }
        if ( b && nder >= 2 ) {
            for ( int i = 0; i < 3; i++ ) {
                ( *b )[0][i] += basis( cnt, 3 ) * X[i];
                ( *b )[1][i] += basis( cnt, 4 ) * X[i];
                ( *b )[2][i] += basis( cnt, 5 ) * X[i];
            }
        }
    }

    // Compute the area directly: squaring the cross product would reject representable areas
    // through overflow or underflow, depending on the units of the control point coordinates.
    double n0 = a1[1] * a2[2] - a1[2] * a2[1];
    double n1 = a1[2] * a2[0] - a1[0] * a2[2];
    double n2 = a1[0] * a2[1] - a1[1] * a2[0];
    double J = std::hypot( n0, n1, n2 );
    if ( !std::isfinite( J ) || !( J > 0. ) ) {
        auto span = this->giveSpans( lcoords, cellgeo );
        OOFEM_ERROR( "degenerate surface at (xi, eta) = (%g, %g) (knot spans %d, %d): |X,xi x X,eta| = %g (coinciding control points, "
            "or for NURBS an extreme ratio of the weights?)", lcoords[0], lcoords[1], span[0], span[1], J );
    }
    return J;
}


void BSpline3dSurfaceInterpolation::reciprocalTangents( const std::array<double, 3> &a1, const std::array<double, 3> &a2, double J,
    const FloatArray &lcoords, std::array<double, 3> &d1, std::array<double, 3> &d2 )
{
    // Reciprocal tangents A^1 = (A_2 x N) / J, A^2 = (N x A_1) / J, N = (A_1 x A_2) / J.
    // These are the same dual basis as the inverse metric gives, without subtracting nearly equal
    // metric terms on skew patches or squaring the tangent lengths and area.
    std::array<double, 3> normal = { ( a1[1] * a2[2] - a1[2] * a2[1] ) / J,
        ( a1[2] * a2[0] - a1[0] * a2[2] ) / J, ( a1[0] * a2[1] - a1[1] * a2[0] ) / J };
    for ( int i = 0; i < 3; i++ ) {
        int j = ( i + 1 ) % 3, k = ( i + 2 ) % 3; // cyclic: (u x v)_i = u_j v_k - u_k v_j
        d1[i] = ( a2[j] * normal[k] - a2[k] * normal[j] ) / J;
        d2[i] = ( normal[j] * a1[k] - normal[k] * a1[j] ) / J;
        if ( !std::isfinite( d1[i] ) || !std::isfinite( d2[i] ) ) {
            OOFEM_ERROR( "non-finite reciprocal tangents of a B-spline surface at (xi, eta) = (%g, %g)", lcoords[0], lcoords[1] );
        }
    }
}


double BSpline3dSurfaceInterpolation::evaldNdx( FloatMatrix &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    FloatMatrix basis;
    IntArray cps;
    std::array<double, 3> a1, a2, d1, d2;
    double J = this->evalTangents( 1, lcoords, cellgeo, basis, cps, a1, a2 );
    reciprocalTangents( a1, a2, J, lcoords, d1, d2 );

    // surface gradient N_,xi A^1 + N_,eta A^2 of the nonzero basis functions, u index fastest
    answer.resize( basis.giveNumberOfRows(), 3 );
    for ( int cnt = 0; cnt < basis.giveNumberOfRows(); cnt++ ) {
        for ( int i = 0; i < 3; i++ ) {
            answer( cnt, i ) = basis( cnt, 1 ) * d1[i] + basis( cnt, 2 ) * d2[i];
        }
    }

    return J;
}


void BSpline3dSurfaceInterpolation::evald2Ndx2( FloatMatrix &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    if ( degree[0] < 2 || degree[1] < 2 ) {
        // dersBasisFuns gives derivatives only up to the degree
        OOFEM_ERROR( "second derivatives of a B-spline surface need degree >= 2 in both directions (degrees %d, %d)", degree[0], degree[1] );
    }
    FloatMatrix basis;
    IntArray cps;
    std::array<double, 3> a1, a2, d1, d2;
    std::array<std::array<double, 3>, 3> b; // X_,xixi, X_,etaeta, X_,xieta
    double J = this->evalTangents( 2, lcoords, cellgeo, basis, cps, a1, a2, &b );
    reciprocalTangents( a1, a2, J, lcoords, d1, d2 );

    // (N_,ab - X_,ab . grad_s N) A^a x A^b of the nonzero basis functions, u index fastest,
    // columns xx, yy, zz, yz, xz, xy: column c is the component (rows[c], cols[c]) of the symmetric 3 x 3 tensor
    static const int rows[6] = { 0, 1, 2, 1, 0, 0 }, cols[6] = { 0, 1, 2, 2, 2, 1 };
    answer.resize( basis.giveNumberOfRows(), 6 );
    for ( int cnt = 0; cnt < basis.giveNumberOfRows(); cnt++ ) {
        std::array<double, 3> gradN;
        for ( int i = 0; i < 3; i++ ) {
            gradN[i] = basis( cnt, 1 ) * d1[i] + basis( cnt, 2 ) * d2[i];
        }
        auto dot = [&gradN]( const std::array<double, 3> &x ) { return x[0] * gradN[0] + x[1] * gradN[1] + x[2] * gradN[2]; };
        // covariant components c_ab = N_,ab - X_,ab . grad_s N (X_,ab . grad_s N = Gamma^c_ab N_,c), c21 = c12
        double c11 = basis( cnt, 3 ) - dot( b[0] );
        double c22 = basis( cnt, 4 ) - dot( b[1] );
        double c12 = basis( cnt, 5 ) - dot( b[2] );
        for ( int c = 0; c < 6; c++ ) {
            int i = rows[c], j = cols[c];
            answer( cnt, c ) = c11 * d1[i] * d1[j] + c22 * d2[i] * d2[j] + c12 * ( d1[i] * d2[j] + d2[i] * d1[j] );
        }
    }
}


double BSpline3dSurfaceInterpolation::evalSurfaceNormal( FloatArray &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    FloatMatrix basis;
    IntArray cps;
    std::array<double, 3> a1, a2;
    double J = this->evalTangents( 1, lcoords, cellgeo, basis, cps, a1, a2 );

    answer = FloatArray{ ( a1[1] * a2[2] - a1[2] * a2[1] ) / J, ( a1[2] * a2[0] - a1[0] * a2[2] ) / J, ( a1[0] * a2[1] - a1[1] * a2[0] ) / J };
    return J;
}


void BSpline3dSurfaceInterpolation::local2global( FloatArray &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    this->evalPosition( answer, 3, lcoords, cellgeo );
}


double BSpline3dSurfaceInterpolation::giveTransformationJacobian( const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    FloatMatrix basis;
    IntArray cps;
    std::array<double, 3> a1, a2;
    return this->evalTangents( 1, lcoords, cellgeo, basis, cps, a1, a2 );
}


void BSpline3dSurfaceInterpolation::giveJacobianMatrixAt( FloatMatrix &jacobianMatrix, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    OOFEM_ERROR( "not defined for a surface in space (its tangents form a 3 x 2 matrix), use giveTransformationJacobian or evaldNdx" );
}

} // end namespace oofem
