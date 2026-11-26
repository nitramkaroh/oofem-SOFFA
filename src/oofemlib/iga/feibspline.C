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




void BSplineInterpolation ::evalN( FloatArray &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    const FEIIGAElementGeometryWrapper &gw = static_cast<const FEIIGAElementGeometryWrapper &>( cellgeo );
    IntArray span( nsd );
    int c = 1;
    std ::vector<FloatArray> N( nsd );

    if ( gw.knotSpan ) {
        span = *gw.knotSpan;
    } else {
        for ( int i = 0; i < nsd; i++ ) {
            span[i] = this->findSpan( numberOfControlPoints[i] - 1, degree[i], lcoords[i], knotVector[i] );
        }
    }
    
    for ( int i = 0; i < nsd; i++ ) {
        this->basisFuns( N[i], span[i], lcoords[i], degree[i], knotVector[i] );
    }

    answer.resize( giveNumberOfKnotSpanBasisFunctions( span ) );

    if ( nsd == 1 ) {
        for ( int k = 0; k <= degree[0]; k++ ) {
            answer.at( c++ ) = N[0][k];
        }
    } else if ( nsd == 2 ) {
        for ( int l = 0; l <= degree[1]; l++ ) {
            for ( int k = 0; k <= degree[0]; k++ ) {
                answer.at( c++ ) = N[0][k] * N[1][l];
            }
        }
    } else if ( nsd == 3 ) {
        for ( int m = 0; m <= degree[2]; m++ ) {
            for ( int l = 0; l <= degree[1]; l++ ) {
                for ( int k = 0; k <= degree[0]; k++ ) {
                    answer.at( c++ ) = N[0][k] * N[1][l] * N[2][m];
                }
            }
        }
    } else {
        OOFEM_ERROR( "evalN not implemented for nsd = %d", nsd );
    }
}

double BSplineInterpolation :: evaldNdx(FloatMatrix &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo) const
{
    const FEIIGAElementGeometryWrapper &gw = static_cast< const FEIIGAElementGeometryWrapper& >(cellgeo);
    FloatMatrix jacobian(nsd, nsd);
    IntArray span(nsd);
    double Jacob = 0.;
    std :: vector< FloatMatrix > ders(nsd);

    if ( gw.knotSpan ) {
        span = * gw.knotSpan;
    } else {
        for ( int i = 0; i < nsd; i++ ) {
            span[i] = this->findSpan(numberOfControlPoints [ i ] - 1, degree [ i ], lcoords[i], knotVector [ i ]);
        }
    }

    for ( int i = 0; i < nsd; i++ ) {
        this->dersBasisFuns(1, lcoords[i], span[i], degree [ i ], knotVector [ i ], ders [ i ]);
    }

    int count = giveNumberOfKnotSpanBasisFunctions(span);
    answer.resize(count, nsd);
    jacobian.zero();

    if ( nsd == 1 ) {
        int uind = span[0] - degree [ 0 ];
        int ind = uind + 1;
        for ( int k = 0; k <= degree [ 0 ]; k++ ) {
            const auto &vertexCoords = cellgeo.giveVertexCoordinates(ind + k);
            jacobian(0, 0) += ders [ 0 ](1, k) * vertexCoords[0];       // dx/du=sum(dNu/du*x)
        }

        Jacob = jacobian.giveDeterminant();

        if ( fabs(Jacob) < 1.0e-10 ) {
            OOFEM_ERROR("evaldNdx - zero Jacobian");
        }

        int cnt = 0;
        for ( int k = 0; k <= degree [ 0 ]; k++ ) {
            answer(cnt, 0) = ders [ 0 ](1, k) / Jacob;         // dN/dx=dN/du / dx/du
            cnt++;
        }
    } else if ( nsd == 2 ) {
        FloatArray tmp1(nsd), tmp2(nsd);

        int uind = span[0] - degree [ 0 ];
        int vind = span[1] - degree [ 1 ];
        int ind = vind * numberOfControlPoints [ 0 ] + uind + 1;
        for ( int l = 0; l <= degree [ 1 ]; l++ ) {
            tmp1.zero();
            tmp2.zero();
            for ( int k = 0; k <= degree [ 0 ]; k++ ) {
                const auto &vertexCoords = cellgeo.giveVertexCoordinates(ind + k);

                tmp1[0] += ders [ 0 ](1, k) * vertexCoords[0];            // sum(dNu/du*x)
                tmp1[1] += ders [ 0 ](1, k) * vertexCoords[1]; // sum(dNu/du*y)

                tmp2[0] += ders [ 0 ](0, k) * vertexCoords[0]; // sum(Nu*x)
                tmp2[1] += ders [ 0 ](0, k) * vertexCoords[1]; // sum(Nu*y)
            }

            ind += numberOfControlPoints [ 0 ];

            jacobian(0, 0) += ders [ 1 ](0, l) * tmp1[0]; // dx/du=sum(Nv*sum(dNu/du*x))
            jacobian(0, 1) += ders [ 1 ](0, l) * tmp1[1]; // dy/du=sum(Nv*sum(dNu/du*y))

            jacobian(1, 0) += ders [ 1 ](1, l) * tmp2[0]; // dx/dv=sum(dNv/dv*sum(Nu*x))
            jacobian(1, 1) += ders [ 1 ](1, l) * tmp2[1]; // dy/dv=sum(dNv/dv*sum(Nu*y))
        }

        Jacob = jacobian.giveDeterminant();

        if ( fabs(Jacob) < 1.0e-10 ) {
            OOFEM_ERROR("evaldNdx - zero Jacobian");
        }

        int cnt = 0;
        for ( int l = 0; l <= degree [ 1 ]; l++ ) {
            for ( int k = 0; k <= degree [ 0 ]; k++ ) {
                tmp1[0] = ders [ 0 ](1, k) * ders [ 1 ](0, l); // dN/du=dNu/du*Nv
                tmp1[1] = ders [ 0 ](0, k) * ders [ 1 ](1, l); // dN/dv=Nu*dNv/dv
                answer(cnt, 0) = ( +jacobian(1, 1) * tmp1[0] - jacobian(0, 1) * tmp1[1] ) / Jacob; // dN/dx
                answer(cnt, 1) = ( -jacobian(1, 0) * tmp1[0] + jacobian(0, 0) * tmp1[1] ) / Jacob; // dN/dy
                cnt++;
            }
        }
    } else if ( nsd == 3 ) {
        FloatArray tmp1(nsd), tmp2(nsd);
        FloatArray temp1(nsd), temp2(nsd), temp3(nsd);

        int uind = span[0] - degree [ 0 ];
        int vind = span[1] - degree [ 1 ];
        int tind = span[2] - degree [ 2 ];
        int ind = tind * numberOfControlPoints [ 0 ] * numberOfControlPoints [ 1 ] + vind * numberOfControlPoints [ 0 ] + uind + 1;
        for ( int m = 0; m <= degree [ 2 ]; m++ ) {
            temp1.zero();
            temp2.zero();
            temp3.zero();
            int indx = ind;
            for ( int l = 0; l <= degree [ 1 ]; l++ ) {
                tmp1.zero();
                tmp2.zero();
                for ( int k = 0; k <= degree [ 0 ]; k++ ) {
                    const auto &vertexCoords = cellgeo.giveVertexCoordinates(ind + k);

                    tmp1[0] += ders [ 0 ](1, k) * vertexCoords[0];                // sum(dNu/du*x)
                    tmp1[1] += ders [ 0 ](1, k) * vertexCoords[1];                // sum(dNu/du*y)
                    tmp1[2] += ders [ 0 ](1, k) * vertexCoords[2];                // sum(dNu/du*z)

                    tmp2[0] += ders [ 0 ](0, k) * vertexCoords[0];                // sum(Nu*x)
                    tmp2[1] += ders [ 0 ](0, k) * vertexCoords[1];                // sum(Nu*y)
                    tmp2[2] += ders [ 0 ](0, k) * vertexCoords[2];                // sum(Nu*z)
                }

                ind += numberOfControlPoints [ 0 ];

                temp1[0] += ders [ 1 ](0, l) * tmp1[0];            // sum(Nv*sum(dNu/du*x))
                temp1[1] += ders [ 1 ](0, l) * tmp1[1];            // sum(Nv*sum(dNu/du*y))
                temp1[2] += ders [ 1 ](0, l) * tmp1[2];            // sum(Nv*sum(dNu/du*z))

                temp2[0] += ders [ 1 ](1, l) * tmp2[0];            // sum(dNv/dv*sum(Nu*x))
                temp2[1] += ders [ 1 ](1, l) * tmp2[1];            // sum(dNv/dv*sum(Nu*y))
                temp2[2] += ders [ 1 ](1, l) * tmp2[2];            // sum(dNv/dv*sum(Nu*z))

                temp3[0] += ders [ 1 ](0, l) * tmp2[0];            // sum(Nv*sum(Nu*x))
                temp3[1] += ders [ 1 ](0, l) * tmp2[1];            // sum(Nv*sum(Nu*y))
                temp3[2] += ders [ 1 ](0, l) * tmp2[2];            // sum(Nv*sum(Nu*z))
            }

            ind = indx + numberOfControlPoints [ 0 ] * numberOfControlPoints [ 1 ];

            jacobian(0, 0) += ders [ 2 ](0, m) * temp1[0]; // dx/du=sum(Nt*sum(Nv*sum(dNu/du*x)))
            jacobian(0, 1) += ders [ 2 ](0, m) * temp1[1]; // dy/du=sum(Nt*sum(Nv*sum(dNu/du*y)))
            jacobian(0, 2) += ders [ 2 ](0, m) * temp1[2]; // dz/du=sum(Nt*sum(Nv*sum(dNu/du*z)))

            jacobian(1, 0) += ders [ 2 ](0, m) * temp2[0]; // dx/dv=sum(Nt*sum(dNv/dv*sum(Nu*x)))
            jacobian(1, 1) += ders [ 2 ](0, m) * temp2[1]; // dy/dv=sum(Nt*sum(dNv/dv*sum(Nu*y)))
            jacobian(1, 2) += ders [ 2 ](0, m) * temp2[2]; // dz/dv=sum(Nt*sum(dNv/dv*sum(Nu*z)))

            jacobian(2, 0) += ders [ 2 ](1, m) * temp3[0]; // dx/dt=sum(dNt/dt*sum(Nv*sum(Nu*x)))
            jacobian(2, 1) += ders [ 2 ](1, m) * temp3[1]; // dy/dt=sum(dNt/dt*sum(Nv*sum(Nu*y)))
            jacobian(2, 2) += ders [ 2 ](1, m) * temp3[2]; // dz/dt=sum(dNt/dt*sum(Nv*sum(Nu*z)))
        }

        Jacob = jacobian.giveDeterminant();

        if ( fabs(Jacob) < 1.0e-10 ) {
            OOFEM_ERROR("evaldNdx - zero Jacobian");
        }

        int cnt = 0;
        for ( int m = 0; m <= degree [ 2 ]; m++ ) {
            for ( int l = 0; l <= degree [ 1 ]; l++ ) {
                for ( int k = 0; k <= degree [ 0 ]; k++ ) {
                    tmp1[0] = ders [ 0 ](1, k) * ders [ 1 ](0, l) * ders [ 2 ](0, m);       // dN/du=dNu/du*Nv*Nt
                    tmp1[1] = ders [ 0 ](0, k) * ders [ 1 ](1, l) * ders [ 2 ](0, m);       // dN/dv=Nu*dNv/dv*Nt
                    tmp1[2] = ders [ 0 ](0, k) * ders [ 1 ](0, l) * ders [ 2 ](1, m);       // dN/dt=Nu*Nv*dNt/dt
                    answer(cnt, 0) = ( ( jacobian(1, 1) * jacobian(2, 2) - jacobian(1, 2) * jacobian(2, 1) ) * tmp1[0] +
                                      ( jacobian(0, 2) * jacobian(2, 1) - jacobian(0, 1) * jacobian(2, 2) ) * tmp1[1] +
                                      ( jacobian(0, 1) * jacobian(1, 2) - jacobian(0, 2) * jacobian(1, 1) ) * tmp1[2] ) / Jacob;  // dN/dx
                    answer(cnt, 1) = ( ( jacobian(1, 2) * jacobian(2, 0) - jacobian(1, 0) * jacobian(2, 2) ) * tmp1[0] +
                                      ( jacobian(0, 0) * jacobian(2, 2) - jacobian(0, 2) * jacobian(2, 0) ) * tmp1[1] +
                                      ( jacobian(0, 2) * jacobian(1, 0) - jacobian(0, 0) * jacobian(1, 2) ) * tmp1[2] ) / Jacob;  // dN/dy
                    answer(cnt, 2) = ( ( jacobian(1, 0) * jacobian(2, 1) - jacobian(1, 1) * jacobian(2, 0) ) * tmp1[0] +
                                      ( jacobian(0, 1) * jacobian(2, 0) - jacobian(0, 0) * jacobian(2, 1) ) * tmp1[1] +
                                      ( jacobian(0, 0) * jacobian(1, 1) - jacobian(0, 1) * jacobian(1, 0) ) * tmp1[2] ) / Jacob;  // dN/dz
                    cnt++;
                }
            }
        }
    } else {
        OOFEM_ERROR("evaldNdx not implemented for nsd = %d", nsd);
    }

    return Jacob;
}


void BSplineInterpolation :: local2global(FloatArray &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo) const
{
    /* Based on SurfacePoint A3.5 implementation*/
    const FEIIGAElementGeometryWrapper &gw = static_cast< const FEIIGAElementGeometryWrapper& >(cellgeo);
    IntArray span(nsd);
    std :: vector< FloatArray > N(nsd);


    if ( gw.knotSpan ) {
        span = * gw.knotSpan;
    } else {
        for ( int i = 0; i < nsd; i++ ) {
            span[i] = this->findSpan(numberOfControlPoints [ i ] - 1, degree [ i ], lcoords[i], knotVector [ i ]);
        }
    }

    for ( int i = 0; i < nsd; i++ ) {
        this->basisFuns(N [ i ], span[i], lcoords[i], degree [ i ], knotVector [ i ]);
    }

    answer.resize(nsd);
    answer.zero();

    if ( nsd == 1 ) {
        int uind = span[0] - degree [ 0 ];
        int ind = uind + 1;
        for ( int k = 0; k <= degree [ 0 ]; k++ ) {
            const auto &vertexCoords = cellgeo.giveVertexCoordinates(ind + k);
            answer[0] += N [ 0 ][k] * vertexCoords[0];
        }
    } else if ( nsd == 2 ) {
        FloatArray tmp(nsd);

        int uind = span[0] - degree [ 0 ];
        int vind = span[1] - degree [ 1 ];
        int ind = vind * numberOfControlPoints [ 0 ] + uind + 1;
        for ( int l = 0; l <= degree [ 1 ]; l++ ) {
            tmp.zero();
            for ( int k = 0; k <= degree [ 0 ]; k++ ) {
                const auto &vertexCoords = cellgeo.giveVertexCoordinates(ind + k);

                tmp[0] += N [ 0 ][k] * vertexCoords[0];
                tmp[1] += N [ 0 ][k] * vertexCoords[1];
            }

            ind += numberOfControlPoints [ 0 ];

            answer[0] += N [ 1 ][l] * tmp[0];
            answer[1] += N [ 1 ][l] * tmp[1];
        }
    } else if ( nsd == 3 ) {
        FloatArray tmp(nsd), temp(nsd);

        int uind = span[0] - degree [ 0 ];
        int vind = span[1] - degree [ 1 ];
        int tind = span[2] - degree [ 2 ];
        int ind = tind * numberOfControlPoints [ 0 ] * numberOfControlPoints [ 1 ] + vind * numberOfControlPoints [ 0 ] + uind + 1;
        for ( int m = 0; m <= degree [ 2 ]; m++ ) {
            temp.zero();
            int indx = ind;
            for ( int l = 0; l <= degree [ 1 ]; l++ ) {
                tmp.zero();
                for ( int k = 0; k <= degree [ 0 ]; k++ ) {
                    const auto &vertexCoords = cellgeo.giveVertexCoordinates(ind + k);
                    tmp.add(N [ 0 ][k], vertexCoords);
                }

                ind += numberOfControlPoints [ 0 ];

                temp.add(N [ 1 ][l], tmp);
            }

            ind = indx + numberOfControlPoints [ 0 ] * numberOfControlPoints [ 1 ];

            answer.add(N [ 2 ][m], temp);
        }
    } else {
        OOFEM_ERROR("local2global not implemented for nsd = %d", nsd);
    }
}


void BSplineInterpolation :: giveJacobianMatrixAt(FloatMatrix &jacobian, const FloatArray &lcoords, const FEICellGeometry &cellgeo) const
{
    const FEIIGAElementGeometryWrapper &gw = static_cast< const FEIIGAElementGeometryWrapper& >(cellgeo);
    IntArray span(nsd);
    std :: vector< FloatMatrix > ders(nsd);
    jacobian.resize(nsd, nsd);

    if ( gw.knotSpan ) {
        span = * gw.knotSpan;
    } else {
        for ( int i = 0; i < nsd; i++ ) {
            span[i] = this->findSpan(numberOfControlPoints [ i ] - 1, degree [ i ], lcoords[i], knotVector [ i ]);
        }
    }

    for ( int i = 0; i < nsd; i++ ) {
        this->dersBasisFuns(1, lcoords[i], span[i], degree [ i ], knotVector [ i ], ders [ i ]);
    }

    jacobian.zero();

    if ( nsd == 1 ) {
        int uind = span[0] - degree [ 0 ];
        int ind = uind + 1;
        for ( int k = 0; k <= degree [ 0 ]; k++ ) {
            const auto &vertexCoords = cellgeo.giveVertexCoordinates(ind + k);
            jacobian(0, 0) += ders [ 0 ](1, k) * vertexCoords[0];       // dx/du=sum(dNu/du*x)
        }
    } else if ( nsd == 2 ) {
        FloatArray tmp1(nsd), tmp2(nsd);

        int uind = span[0] - degree [ 0 ];
        int vind = span[1] - degree [ 1 ];
        int ind = vind * numberOfControlPoints [ 0 ] + uind + 1;
        for ( int l = 0; l <= degree [ 1 ]; l++ ) {
            tmp1.zero();
            tmp2.zero();
            for ( int k = 0; k <= degree [ 0 ]; k++ ) {
                const auto &vertexCoords = cellgeo.giveVertexCoordinates(ind + k);

                tmp1[0] += ders [ 0 ](1, k) * vertexCoords[0]; // sum(dNu/du*x)
                tmp1[1] += ders [ 0 ](1, k) * vertexCoords[1]; // sum(dNu/du*y)

                tmp2[0] += ders [ 0 ](0, k) * vertexCoords[0]; // sum(Nu*x)
                tmp2[1] += ders [ 0 ](0, k) * vertexCoords[1]; // sum(Nu*y)
            }

            ind += numberOfControlPoints [ 0 ];

            jacobian(0, 0) += ders [ 1 ](0, l) * tmp1[0]; // dx/du=sum(Nv*sum(dNu/du*x))
            jacobian(0, 1) += ders [ 1 ](0, l) * tmp1[1]; // dy/du=sum(Nv*sum(dNu/du*y))

            jacobian(1, 0) += ders [ 1 ](1, l) * tmp2[0]; // dx/dv=sum(dNv/dv*sum(Nu*x))
            jacobian(1, 1) += ders [ 1 ](1, l) * tmp2[1]; // dy/dv=sum(dNv/dv*sum(Nu*y))
        }
    } else if ( nsd == 3 ) {
        FloatArray tmp1(nsd), tmp2(nsd);
        FloatArray temp1(nsd), temp2(nsd), temp3(nsd);

        int uind = span[0] - degree [ 0 ];
        int vind = span[1] - degree [ 1 ];
        int tind = span[2] - degree [ 2 ];
        int ind = tind * numberOfControlPoints [ 0 ] * numberOfControlPoints [ 1 ] + vind * numberOfControlPoints [ 0 ] + uind + 1;
        for ( int m = 0; m <= degree [ 2 ]; m++ ) {
            temp1.zero();
            temp2.zero();
            temp3.zero();
            int indx = ind;
            for ( int l = 0; l <= degree [ 1 ]; l++ ) {
                tmp1.zero();
                tmp2.zero();
                for ( int k = 0; k <= degree [ 0 ]; k++ ) {
                    const auto &vertexCoords = cellgeo.giveVertexCoordinates(ind + k);

                    tmp1.add(ders [ 0 ](1, k), vertexCoords); // sum(dNu/du*x)
                    tmp2.add(ders [ 0 ](0, k), vertexCoords); // sum(Nu*x)
                }

                ind += numberOfControlPoints [ 0 ];

                temp1.add(ders [ 1 ](0, l), tmp1); // sum(Nv*sum(dNu/du*x)
                temp2.add(ders [ 1 ](1, l), tmp2); // sum(dNv/dv*sum(Nu*x)
                temp3.add(ders [ 1 ](0, l), tmp2); // sum(Nv*sum(Nu*x)
            }

            ind = indx + numberOfControlPoints [ 0 ] * numberOfControlPoints [ 1 ];

            jacobian(0, 0) += ders [ 2 ](0, m) * temp1[0]; // dx/du=sum(Nt*sum(Nv*sum(dNu/du*x)))
            jacobian(0, 1) += ders [ 2 ](0, m) * temp1[1]; // dy/du=sum(Nt*sum(Nv*sum(dNu/du*y)))
            jacobian(0, 2) += ders [ 2 ](0, m) * temp1[2]; // dz/du=sum(Nt*sum(Nv*sum(dNu/du*z)))

            jacobian(1, 0) += ders [ 2 ](0, m) * temp2[0]; // dx/dv=sum(Nt*sum(dNv/dv*sum(Nu*x)))
            jacobian(1, 1) += ders [ 2 ](0, m) * temp2[1]; // dy/dv=sum(Nt*sum(dNv/dv*sum(Nu*y)))
            jacobian(1, 2) += ders [ 2 ](0, m) * temp2[2]; // dz/dv=sum(Nt*sum(dNv/dv*sum(Nu*z)))

            jacobian(2, 0) += ders [ 2 ](1, m) * temp3[0]; // dx/dt=sum(dNt/dt*sum(Nv*sum(Nu*x)))
            jacobian(2, 1) += ders [ 2 ](1, m) * temp3[1]; // dy/dt=sum(dNt/dt*sum(Nv*sum(Nu*y)))
            jacobian(2, 2) += ders [ 2 ](1, m) * temp3[2]; // dz/dt=sum(dNt/dt*sum(Nv*sum(Nu*z)))
        }
    } else {
        OOFEM_ERROR("giveTransformationJacobian not implemented for nsd = %d", nsd);
    }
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
    FloatArray left(p + 1);
    FloatArray right(p + 1);
    FloatMatrix ndu(p + 1, p + 1);

    ders.resize(n + 1, p + 1);

    ndu(0, 0) = 1.0;
    for ( int j = 1; j <= p; j++ ) {
        left[j] = u - U [ span + 1 - j ];
        right[j] = U [ span + j ] - u;
        double saved = 0.0;

        for ( int r = 0; r < j; r++ ) {
            // Lower triangle
            ndu(j, r) = right(r + 1) + left(j - r);
            double temp = ndu(r, j - 1) / ndu(j, r);
            // Upper triangle
            ndu(r, j) = saved + right(r + 1) * temp;
            saved = left(j - r) * temp;
        }

        ndu(j, j) = saved;
    }

    for ( int j = 0; j <= p; j++ ) {
        ders(0, j) = ndu(j, p);
    }

    // Compute the derivatives
    FloatMatrix a(2, p + 1);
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

void BSplineInterpolation::evalSecondDerivatives( FloatMatrix &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    if ( nsd != 2 && nsd != 3 ) {
        OOFEM_ERROR( "evalSecondDerivatives not implemented for nsd = %d", nsd );
    }

    const FEIIGAElementGeometryWrapper &gw = static_cast<const FEIIGAElementGeometryWrapper &>( cellgeo );
    IntArray span( nsd );
    std ::vector<FloatMatrix> ders( nsd ); // vector of derivatives of basis functions in each parametric direction

    if ( gw.knotSpan ) {
        span = *gw.knotSpan;
    } else {
        for ( int i = 0; i < nsd; i++ ) {
            span[i] = this->findSpan( numberOfControlPoints[i] - 1, degree[i], lcoords[i], knotVector[i] );
        }
    }

    int count = giveNumberOfKnotSpanBasisFunctions( span ); // for number of rows in answer matrix
    
    // compute second derivatives of basis functions in each parametric direction
    for ( int i = 0; i < nsd; i++ ) {
        this->dersBasisFuns( 2, lcoords[i], span[i], degree[i], knotVector[i], ders[i] );
    }

    if ( nsd == 3 ) {
        // N(u, v, w) = N_k(u) N_l(v) N_m(w); rows with the u index fastest, then v, then w (the knot span mask)
        answer.resize( count, 10 ); // N, N_,u, N_,v, N_,w, N_,uu, N_,vv, N_,ww, N_,vw, N_,uw, N_,uv
        int row = 0;
        for ( int m = 0; m <= degree[2]; m++ ) {
            for ( int l = 0; l <= degree[1]; l++ ) {
                for ( int k = 0; k <= degree[0]; k++ ) {
                    const double u0 = ders[0]( 0, k ), u1 = ders[0]( 1, k ), u2 = ders[0]( 2, k );
                    const double v0 = ders[1]( 0, l ), v1 = ders[1]( 1, l ), v2 = ders[1]( 2, l );
                    const double w0 = ders[2]( 0, m ), w1 = ders[2]( 1, m ), w2 = ders[2]( 2, m );
                    answer( row, 0 ) = u0 * v0 * w0;
                    answer( row, 1 ) = u1 * v0 * w0;
                    answer( row, 2 ) = u0 * v1 * w0;
                    answer( row, 3 ) = u0 * v0 * w1;
                    answer( row, 4 ) = u2 * v0 * w0;
                    answer( row, 5 ) = u0 * v2 * w0;
                    answer( row, 6 ) = u0 * v0 * w2;
                    answer( row, 7 ) = u0 * v1 * w1;
                    answer( row, 8 ) = u1 * v0 * w1;
                    answer( row, 9 ) = u1 * v1 * w0;
                    row++;
                }
            }
        }
        return;
    }

    answer.resize( count, 6 ); // 6 columns for all derivatives, 1 - N, 2 - dN/du, 3 - dN/dv, 4 - d2N/du2, 5 - d2N/dv2,6 - d2N/dudv

    // tensor product N(u, v) = N_k(u) N_l(v): every derivative is a product of the 1D ones (row r of ders[i]
    // holds the r-th derivatives), rows of answer with the u index fastest
    int cnt = 0;
    for ( int l = 0; l <= degree[1]; l++ ) {
        for ( int k = 0; k <= degree[0]; k++ ) {
            // N
            answer( cnt, 0 ) = ders[0]( 0, k ) * ders[1]( 0, l ); // N
            // 1st derivatives
            answer( cnt, 1 ) = ders[0]( 1, k ) * ders[1]( 0, l ); // dN/du
            answer( cnt, 2 ) = ders[0]( 0, k ) * ders[1]( 1, l ); // dN/dv
            // 2nd derivatives
            answer( cnt, 3 ) = ders[0]( 2, k ) * ders[1]( 0, l ); // d2N/duu = d2Nu/duu*Nv
            answer( cnt, 4 ) = ders[0]( 0, k ) * ders[1]( 2, l ); // d2N/dvv = Nu*d2Nv/dvv
            answer( cnt, 5 ) = ders[0]( 1, k ) * ders[1]( 1, l ); // d2N/duv = dNu/du*dNv/dv
            cnt++;
        }
    }
}


void BSplineInterpolation::evald2Ndx2( FloatMatrix &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    if ( nsd != 2 && nsd != 3 ) {
        OOFEM_ERROR( "second derivatives with respect to the coordinates are implemented for nsd = 2 and 3, not %d", nsd );
    }
    // parametric derivatives N, N_,a, N_,ab of the knot span (rational for NURBS), rows in the mask order
    FloatMatrix ders;
    this->evalSecondDerivatives( ders, lcoords, cellgeo );

    const FEIIGAElementGeometryWrapper &gw = static_cast<const FEIIGAElementGeometryWrapper &>( cellgeo );
    IntArray span( nsd ), mask;
    if ( gw.knotSpan ) {
        span = *gw.knotSpan;
    } else {
        for ( int i = 0; i < nsd; i++ ) {
            span[i] = this->findSpan( numberOfControlPoints[i] - 1, degree[i], lcoords[i], knotVector[i] );
        }
    }
    this->giveKnotSpanBasisFuncMask( span, mask );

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
        const auto &X = cellgeo.giveVertexCoordinates( mask.at( a + 1 ) );
        for ( int m = 0; m < nsd; m++ ) {
            for ( int b = 0; b < nsd; b++ ) {
                J( m, b ) += X[m] * ders( a, 1 + b );
            }
            for ( int c = 0; c < nsecond; c++ ) {
                Xbc( m, c ) += X[m] * ders( a, 1 + nsd + c );
            }
        }
    }
    Jinv.beInverseOf( J );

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


int BSpline2dLineInterpolation::giveSpan( const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    const FEIIGAElementGeometryWrapper &gw = static_cast<const FEIIGAElementGeometryWrapper &>( cellgeo );
    if ( gw.knotSpan ) {
        return gw.knotSpan->at( 1 );
    }
    return this->findSpan( numberOfControlPoints[0] - 1, degree[0], lcoords[0], knotVector[0] );
}


void BSpline2dLineInterpolation::evalTangent( int nder, const FloatArray &lcoords, const FEICellGeometry &cellgeo, FloatMatrix &ders,
    std::array<double, 2> &a, std::array<double, 2> &b ) const
{
    int span = this->giveSpan( lcoords, cellgeo );
    this->dersBasisFuns( nder, lcoords[0], span, degree[0], knotVector[0], ders );

    // X_,xi and X_,xixi summed over the p+1 control points of the span
    a = { 0., 0. };
    b = { 0., 0. };
    int ind = span - degree[0] + 1; // one based number of the first control point of the span (functions span-p .. span)
    for ( int k = 0; k <= degree[0]; k++ ) {
        const auto &vertexCoords = cellgeo.giveVertexCoordinates( ind + k );
        a[0] += ders( 1, k ) * vertexCoords[0];
        a[1] += ders( 1, k ) * vertexCoords[1];
        if ( nder >= 2 ) {
            b[0] += ders( 2, k ) * vertexCoords[0];
            b[1] += ders( 2, k ) * vertexCoords[1];
        }
    }

    // |X_,xi|^2 and its inverse enter the formulas: a normal double keeps both finite and positive
    double g = a[0] * a[0] + a[1] * a[1];
    if ( !std::isnormal( g ) ) {
        OOFEM_ERROR( "degenerate curve at xi = %g (knot span %d): |X,xi|^2 = %g (coinciding control points?)", lcoords[0], span, g );
    }
}


void BSpline2dLineInterpolation::evalDerivatives( int maxOrder, FloatMatrix &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    if ( maxOrder < 0 ) {
        OOFEM_ERROR( "negative derivative order %d", maxOrder );
    }
    this->dersBasisFuns( maxOrder, lcoords[0], this->giveSpan( lcoords, cellgeo ), degree[0], knotVector[0], answer );
}


double BSpline2dLineInterpolation::evaldNdx( FloatMatrix &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    FloatMatrix ders;
    std::array<double, 2> a, b;
    this->evalTangent( 1, lcoords, cellgeo, ders, a, b );

    // inverse (contravariant) metric coefficient g^11 = 1 / |X_,xi|^2
    double gInv = 1. / ( a[0] * a[0] + a[1] * a[1] );

    // surface gradient dN_k/dX = N_k' g^11 X_,xi
    answer.resize( degree[0] + 1, 2 );
    for ( int k = 0; k <= degree[0]; k++ ) {
        for ( int l = 0; l < 2; l++ ) {
            answer( k, l ) = a[l] * ders( 1, k ) * gInv;
        }
    }

    return 1. / sqrt( gInv ); // |X_,xi|
}


void BSpline2dLineInterpolation::evald2Ndx2( FloatMatrix &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    FloatMatrix ders;
    std::array<double, 2> a, b;
    this->evalTangent( 2, lcoords, cellgeo, ders, a, b );

    // (x_,xi^2, y_,xi^2, x_,xi y_,xi), i.e. |X_,xi|^2 t x t in the order xx, yy, xy
    double dXprod[3] = { a[0] * a[0], a[1] * a[1], a[1] * a[0] };

    // inverse (contravariant) metric coefficient g^11 = 1 / |X_,xi|^2
    double gInv = 1. / ( a[0] * a[0] + a[1] * a[1] );

    // Christoffel symbol Gamma^1_11 = g^11 X_,xi . X_,xixi; d2N/ds2 = ( N'' - Gamma N' ) g^11 along the arc length s
    double Gamma = gInv * ( a[0] * b[0] + a[1] * b[1] );

    // d2N_k/dX2 = d2N_k/ds2 t x t (xx, yy, xy) with t x t = g^11 X_,xi x X_,xi, hence g^11 twice
    answer.resize( degree[0] + 1, 3 );
    for ( int k = 0; k <= degree[0]; k++ ) {
        for ( int l = 0; l < 3; l++ ) {
            answer( k, l ) = dXprod[l] * ( ders( 2, k ) - ders( 1, k ) * Gamma ) * gInv * gInv;
        }
    }
}


void BSpline2dLineInterpolation::giveJacobianMatrixAt( FloatMatrix &jacobian, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    FloatMatrix ders;
    std::array<double, 2> a, b;
    this->evalTangent( 1, lcoords, cellgeo, ders, a, b );

    jacobian.resize( 1, 1 );
    jacobian.at( 1, 1 ) = sqrt( a[0] * a[0] + a[1] * a[1] );
}


double BSpline2dLineInterpolation::evalCurveNormal( FloatArray &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    FloatMatrix ders;
    std::array<double, 2> a, b;
    this->evalTangent( 1, lcoords, cellgeo, ders, a, b );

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
    int span = this->giveSpan( lcoords, cellgeo );
    FloatArray N;
    this->basisFuns( N, span, lcoords[0], degree[0], knotVector[0] );

    answer.resize( 2 );
    answer.zero();
    int ind = span - degree[0] + 1;
    for ( int k = 0; k <= degree[0]; k++ ) {
        const auto &vertexCoords = cellgeo.giveVertexCoordinates( ind + k );
        answer[0] += N[k] * vertexCoords[0];
        answer[1] += N[k] * vertexCoords[1];
    }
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


std::array<int, 2> BSpline3dSurfaceInterpolation::giveSpans( const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    const FEIIGAElementGeometryWrapper &gw = static_cast<const FEIIGAElementGeometryWrapper &>( cellgeo );
    if ( gw.knotSpan ) {
        return { gw.knotSpan->at( 1 ), gw.knotSpan->at( 2 ) };
    }
    return { this->findSpan( numberOfControlPoints[0] - 1, degree[0], lcoords[0], knotVector[0] ),
        this->findSpan( numberOfControlPoints[1] - 1, degree[1], lcoords[1], knotVector[1] ) };
}


void BSpline3dSurfaceInterpolation::evalBasis( int nder, const FloatArray &lcoords, const FEICellGeometry &cellgeo, FloatMatrix &answer,
    IntArray &cps ) const
{
    auto span = this->giveSpans( lcoords, cellgeo );
    FloatMatrix dersU, dersV;
    this->dersBasisFuns( nder, lcoords[0], span[0], degree[0], knotVector[0], dersU );
    this->dersBasisFuns( nder, lcoords[1], span[1], degree[1], knotVector[1], dersV );

    // tensor products N_k(xi) N_l(eta), u index fastest; row r of dersU, dersV holds the r-th derivatives
    int count = ( degree[0] + 1 ) * ( degree[1] + 1 );
    answer.resize( count, 6 );
    answer.zero();
    cps.resize( count );
    // one based number of the first control point of the span: row span[1] - q, column span[0] - p of the
    // control net; ind moves to the next row after each l
    int ind = ( span[1] - degree[1] ) * numberOfControlPoints[0] + span[0] - degree[0] + 1;
    int cnt = 0;
    for ( int l = 0; l <= degree[1]; l++ ) {
        for ( int k = 0; k <= degree[0]; k++ ) {
            cps[cnt]          = ind + k;
            answer( cnt, 0 ) = dersU( 0, k ) * dersV( 0, l );
            if ( nder >= 1 ) {
                answer( cnt, 1 ) = dersU( 1, k ) * dersV( 0, l );
                answer( cnt, 2 ) = dersU( 0, k ) * dersV( 1, l );
            }
            if ( nder >= 2 ) {
                answer( cnt, 3 ) = dersU( 2, k ) * dersV( 0, l );
                answer( cnt, 4 ) = dersU( 0, k ) * dersV( 2, l );
                answer( cnt, 5 ) = dersU( 1, k ) * dersV( 1, l );
            }
            cnt++;
        }
        ind += numberOfControlPoints[0];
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
    auto span = this->giveSpans( lcoords, cellgeo );
    FloatArray Nu, Nv;
    this->basisFuns( Nu, span[0], lcoords[0], degree[0], knotVector[0] );
    this->basisFuns( Nv, span[1], lcoords[1], degree[1], knotVector[1] );

    answer.resize( 3 );
    answer.zero();
    int ind = ( span[1] - degree[1] ) * numberOfControlPoints[0] + span[0] - degree[0] + 1;
    for ( int l = 0; l <= degree[1]; l++ ) {
        for ( int k = 0; k <= degree[0]; k++ ) {
            const auto &X = giveControlPointCoordinates( cellgeo, ind + k );
            for ( int i = 0; i < 3; i++ ) {
                answer[i] += Nu[k] * Nv[l] * X[i];
            }
        }
        ind += numberOfControlPoints[0];
    }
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
