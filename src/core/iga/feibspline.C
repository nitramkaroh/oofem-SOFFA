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

#include "floatarray.h"
#include "floatmatrix.h"
#include "iga.h"
#include "feibspline.h"
#include "mathfem.h"
#include "parametermanager.h"
#include "paramkey.h"

#include <algorithm>
#include <cmath>

namespace oofem {

ParamKey BSplineInterpolation::IPK_BSplineInterpolation_degree("degree");
ParamKey BSplineInterpolation::IPK_BSplineInterpolation_knotVectorU("knotvectoru");
ParamKey BSplineInterpolation::IPK_BSplineInterpolation_knotVectorV("knotvectorv");
ParamKey BSplineInterpolation::IPK_BSplineInterpolation_knotVectorW("knotvectorw");
ParamKey BSplineInterpolation::IPK_BSplineInterpolation_knotMultiplicityU("knotmultiplicityu");
ParamKey BSplineInterpolation::IPK_BSplineInterpolation_knotMultiplicityV("knotmultiplicityv");
ParamKey BSplineInterpolation::IPK_BSplineInterpolation_knotMultiplicityW("knotmultiplicityw");



void
BSplineInterpolation :: initializeFrom(const std::shared_ptr<InputRecord> &ir, ParameterManager&pm, int elnum, int priority)
{
    bool flag;
    IntArray degree_tmp;
    PM_UPDATE_PARAMETER_AND_REPORT(degree_tmp, pm, ir, elnum, IPK_BSplineInterpolation_degree, priority, flag);
    if (flag) {
        if ( degree_tmp.giveSize() != nsd ) {
            throw ValueInputException(ir, _IFT_BSplineInterpolation_degree, "degree size mismatch");
        }

        for ( int i = 0; i < nsd; i++ ) {
            degree [ i ] = degree_tmp.at(i + 1);
        }
    }
    PM_UPDATE_PARAMETER(knotValues [ 0 ], pm, ir, elnum, IPK_BSplineInterpolation_knotVectorU, priority);
    PM_UPDATE_PARAMETER(knotMultiplicity [ 0 ], pm, ir, elnum, IPK_BSplineInterpolation_knotMultiplicityU, priority);

    if (nsd>1) {
        PM_UPDATE_PARAMETER(knotValues [ 1 ], pm, ir, elnum, IPK_BSplineInterpolation_knotVectorV, priority);
        PM_UPDATE_PARAMETER(knotMultiplicity [ 1 ], pm, ir, elnum, IPK_BSplineInterpolation_knotMultiplicityV, priority);
    }

    if (nsd >2) {
        PM_UPDATE_PARAMETER(knotValues [ 2 ], pm, ir, elnum, IPK_BSplineInterpolation_knotVectorW, priority);
        PM_UPDATE_PARAMETER(knotMultiplicity [ 2 ], pm, ir, elnum, IPK_BSplineInterpolation_knotMultiplicityW, priority);
    }

}

void
BSplineInterpolation::postInitialize(ParameterManager&pm, int elnum)
{
    ParamKey* IPK_knotVector [ 3 ] = {
        &IPK_BSplineInterpolation_knotVectorU,
        &IPK_BSplineInterpolation_knotVectorV,
        &IPK_BSplineInterpolation_knotVectorW
    };

    ParamKey* IPK_knotMultiplicity [ 3 ] = {
        &IPK_BSplineInterpolation_knotMultiplicityU,
        &IPK_BSplineInterpolation_knotMultiplicityV,
        &IPK_BSplineInterpolation_knotMultiplicityW
    };

    // interpolation order = the lowest degree over the parametric directions
    this->order = *std::min_element( degree.begin(), degree.begin() + nsd );

    for ( int n = 0; n < nsd; n++ ) {
        //IR_GIVE_FIELD(ir, knotValues [ n ], IFT_knotVector [ n ]);
        int size = knotValues [ n ].giveSize();
        if ( size < 2 ) {
            throw ComponentInputException(IPK_knotVector[n]->getName(), ComponentInputException::ComponentType::ctElement, elnum, "invalid size of knot vector");
        }

        // check for monotonicity of knot vector without multiplicity
        double knotVal = knotValues [ n ].at(1);
        for ( int i = 1; i < size; i++ ) {
            if ( knotValues [ n ].at(i + 1) <= knotVal ) {
                throw ComponentInputException(IPK_knotVector [ n ]->getName(), ComponentInputException::ComponentType::ctElement, elnum, "knot vector is not monotonic");
            }

            knotVal = knotValues [ n ].at(i + 1);
        }

        // transform knot vector to interval <0;1>
        double span = knotVal - knotValues [ n ].at(1);
        for ( int i = 1; i <= size; i++ ) {
            knotValues [ n ].at(i) /= span;
        }

        //IR_GIVE_OPTIONAL_FIELD(ir, knotMultiplicity [ n ], IFT_knotMultiplicity [ n ]);
        if ( knotMultiplicity [ n ].giveSize() == 0 ) {
            // default multiplicity
            knotMultiplicity [ n ].resize(size);
            // skip the first and last one
            for ( int i = 1; i < size - 1; i++ ) {
                knotMultiplicity [ n ].at(i + 1) = 1;
            }
        } else {
            if ( knotMultiplicity [ n ].giveSize() != size ) {
                throw ComponentInputException(IPK_knotMultiplicity [ n ]->getName(), ComponentInputException::ComponentType::ctElement, elnum, "knot multiplicity size mismatch");
            }

            // check for multiplicity range (skip the first and last one)
            for ( int i = 1; i < size - 1; i++ ) {
                if ( knotMultiplicity [ n ].at(i + 1) < 1 || knotMultiplicity [ n ].at(i + 1) > degree [ n ] ) {
                    throw ComponentInputException(IPK_knotMultiplicity [ n ]->getName(), ComponentInputException::ComponentType::ctElement, elnum, "knot multiplicity out of range");
                }
            }

            // check for multiplicity of the first and last one
            if ( knotMultiplicity [ n ].at(1) != degree [ n ] + 1 ) {
                OOFEM_LOG_RELEVANT("Multiplicity of the first knot in knot vector %s changed to %d\n", IPK_knotVector [ n ]->getNameCStr(), degree [ n ] + 1);
            }

            if ( knotMultiplicity [ n ].at(size) != degree [ n ] + 1 ) {
                OOFEM_LOG_RELEVANT("Multiplicity of the last knot in knot vector %s changed to %d\n", IPK_knotVector [ n ]->getNameCStr(), degree [ n ] + 1);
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
void BSplineInterpolation :: evalN(FloatArray &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo) const
{
    const FEIIGAElementGeometryWrapper &gw = static_cast< const FEIIGAElementGeometryWrapper& >(cellgeo);
    IntArray span(nsd);
    int c = 1;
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

    answer.resize(giveNumberOfKnotSpanBasisFunctions(span));

    if ( nsd == 1 ) {
        for ( int k = 0; k <= degree [ 0 ]; k++ ) {
            answer.at(c++) = N [ 0 ][k];
        }
    } else if ( nsd == 2 ) {
        for ( int l = 0; l <= degree [ 1 ]; l++ ) {
            for ( int k = 0; k <= degree [ 0 ]; k++ ) {
                answer.at(c++) = N [ 0 ][k] * N [ 1 ][l];
            }
        }
    } else if ( nsd == 3 ) {
        for ( int m = 0; m <= degree [ 2 ]; m++ ) {
            for ( int l = 0; l <= degree [ 1 ]; l++ ) {
                for ( int k = 0; k <= degree [ 0 ]; k++ ) {
                    answer.at(c++) = N [ 0 ][k] * N [ 1 ][l] * N [ 2 ][m];
                }
            }
        }
    } else {
        OOFEM_ERROR("evalN not implemented for nsd = %d", nsd);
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


void BSplineInterpolation :: local2global(Coordinates &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo) const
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

    //answer.resize(3);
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
    // there are always degree+1 nonzero basis functions on each knot span
    ///@todo This loop seems meaningless. It just returns degree[nsd-1]+1 in the end ?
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
    // the bisection below never ends for u outside the knot vector and returns an arbitrary span for NaN
    if ( !( u >= U [ p ] && u <= U [ n + 1 ] ) ) {
        OOFEM_ERROR("Parameter %g lies outside the knot vector <%g, %g>", u, U [ p ], U [ n + 1 ]);
    }

    if ( u == U [ n + 1 ] ) {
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


namespace {
// The basis matrix of evalBasis has one row per nonzero function of the knot span and the columns
//     0                                    N
//     1 ... nsd                            N_,a   for the parameters a = 0 ... nsd - 1
//     1 + nsd ... nsd + nsd (nsd + 1) / 2  N_,ab  for the pairs (a, b) of the parameters in the Voigt order (voigtPairs)
// The functions below are the only place of this layout: evalBasis writes the columns with them, and the functions that
// read the basis (evalRationalBasis, evalGeometry, evald2Ndx2) find the columns with them.
inline int columnOfFirstDerivative( int a )
{
    return 1 + a;
}

inline int columnOfSecondDerivative( int nsd, int pair )
{
    return 1 + nsd + pair;
}

/// A pair (a, b) of the indices of a component of a symmetric second order quantity.
struct IndexPair {
    int a, b;
};

/// Number of independent components of a symmetric dim x dim quantity.
inline int numberOfVoigtPairs( int dim )
{
    return dim * ( dim + 1 ) / 2;
}

/**
 * The index pairs of a symmetric dim x dim quantity in the Voigt order, the diagonal first:
 *     dim = 1: (0,0)
 *     dim = 2: (0,0) (1,1) (0,1)
 *     dim = 3: (0,0) (1,1) (2,2) (1,2) (0,2) (0,1)
 * Both the parameter pairs of the second derivative columns of evalBasis and the coordinate pairs of the columns of
 * evald2Ndx2 (xx, yy, xy or xx, yy, zz, yz, xz, xy) follow it.
 */
inline const IndexPair *voigtPairs( int dim )
{
    static const IndexPair pairs1[1] = { { 0, 0 } };
    static const IndexPair pairs2[3] = { { 0, 0 }, { 1, 1 }, { 0, 1 } };
    static const IndexPair pairs3[6] = { { 0, 0 }, { 1, 1 }, { 2, 2 }, { 1, 2 }, { 0, 2 }, { 0, 1 } };
    return dim == 1 ? pairs1 : dim == 2 ? pairs2 : pairs3;
}

/// Number of columns of the basis matrix up to the derivative order nder (0, 1 or 2): N | N_,a | N_,ab.
inline int numberOfColumns( int nsd, int nder )
{
    return nder == 0 ? 1 : nder == 1 ? 1 + nsd : 1 + nsd + numberOfVoigtPairs( nsd );
}

/**
 * How often each column of the basis matrix differentiates along each parameter: orders[c][a] for the column c and the
 * parameter a. The column of N has no derivative, the column of N_,a one along a and the column of N_,ab of the Voigt
 * pair (a, b) one along a and one along b (two along a for a = b), e.g. for nsd = 3 the column of N_,vw has (0, 1, 1).
 * evalBasis forms each column as the product of the 1D derivatives of these orders.
 */
inline std::array<std::array<int, 3>, 10> derivativeOrdersOfColumns( int nsd )
{
    std::array<std::array<int, 3>, 10> orders{}; // zero: the column of N
    for ( int a = 0; a < nsd; a++ ) {
        orders[columnOfFirstDerivative( a )][a] = 1;
    }
    const IndexPair *paramPairs = voigtPairs( nsd );
    for ( int p = 0; p < numberOfVoigtPairs( nsd ); p++ ) {
        auto &order = orders[columnOfSecondDerivative( nsd, p )];
        order[paramPairs[p].a]++;
        order[paramPairs[p].b]++;
    }
    return orders;
}

/**
 * Gradient of the function in row k of the basis with respect to the nCoords coordinates (the chain rule):
 *     grad N = N_,a A^a,   i.e.   (grad N)_i = sum over the parameters a of N_,a (A^a)_i,
 * with the dual basis A^a of evalGeometry (A^a . A_b = delta_ab). For a patch filling its space A^a = grad xi_a and
 * this is the full gradient; for a curve or a surface in space it is the tangential (surface) gradient.
 */
inline void gradientOfFunction( const FloatMatrix &basis, int k, int nParams, int nCoords,
    const std::array<std::array<double, 3>, 3> &dual, double gradN[3] )
{
    for ( int i = 0; i < nCoords; i++ ) {
        double sum = 0.;
        for ( int a = 0; a < nParams; a++ ) {
            sum += basis( k, columnOfFirstDerivative( a ) ) * dual[a][i];
        }
        gradN[i] = sum;
    }
}

/// Cross product u x v of two vectors in space.
inline std::array<double, 3> crossProduct( const std::array<double, 3> &u, const std::array<double, 3> &v )
{
    return { u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0] };
}
} // namespace


IntArray BSplineInterpolation::giveSpans( const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    const auto *gw = dynamic_cast<const FEIIGAElementGeometryWrapper *>( &cellgeo );
    if ( !gw ) {
        OOFEM_ERROR( "the B-spline and NURBS interpolations need the geometry of an IGA element (FEIIGAElementGeometryWrapper)" );
    }
    if ( gw->knotSpan ) {
        return *gw->knotSpan;
    }
    IntArray span( nsd );
    for ( int a = 0; a < nsd; a++ ) {
        span[a] = this->findSpan( numberOfControlPoints[a] - 1, degree[a], lcoords[a], knotVector[a] );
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

    // derivatives of the 1D functions of each direction: ders[a](r, f) is the r-th derivative of the function f of the
    // knot span in the direction a; dersBasisFuns gives them up to the degree, the higher ones vanish on the span
    std::array<FloatMatrix, 3> ders;
    std::array<int, 3> lastFunction = { 0, 0, 0 }; // the degree in the directions of the patch, 0 in the others (one pass)
    for ( int a = 0; a < nsd; a++ ) {
        lastFunction[a] = degree[a];
        this->dersBasisFuns( std::min( nder, degree[a] ), lcoords[a], span[a], degree[a], knotVector[a], ders[a] );
    }
    auto der = [&ders]( int a, int r, int f ) { return r < ders[a].giveNumberOfRows() ? ders[a]( r, f ) : 0.; };

    // the columns up to the order nder; the column c is the product of the 1D derivatives of the orders orders[c][a]
    const int ncol    = numberOfColumns( nsd, nder );
    const auto orders = derivativeOrdersOfColumns( nsd );

    // the function k of the knot span is the tensor product N_ku(u) N_kv(v) N_kw(w) of the 1D functions, u fastest
    // (the order of giveKnotSpanBasisFuncMask)
    answer.resize( cps.giveSize(), ncol );
    int k = 0;
    for ( int kw = 0; kw <= lastFunction[2]; kw++ ) {
        for ( int kv = 0; kv <= lastFunction[1]; kv++ ) {
            for ( int ku = 0; ku <= lastFunction[0]; ku++ ) {
                for ( int c = 0; c < ncol; c++ ) {
                    double value = der( 0, orders[c][0], ku );
                    if ( nsd >= 2 ) {
                        value *= der( 1, orders[c][1], kv );
                    }
                    if ( nsd >= 3 ) {
                        value *= der( 2, orders[c][2], kw );
                    }
                    answer( k, c ) = value;
                }
                k++;
            }
        }
    }
}


void BSplineInterpolation::evalRationalBasis( FloatMatrix &basis, const IntArray &cps, const FloatArray &weights, int nsd, int nder )
{
    // W = sum w N and its derivatives (W > 0: positive weights, B-splines >= 0 summing to 1), and the rational
    // functions R = w N / W with their derivatives from R W = w N. k is the function (row), a and b are parameters.
    const int nFunctions = basis.giveNumberOfRows(), ncol = basis.giveNumberOfColumns(), nParamPairs = numberOfVoigtPairs( nsd );
    double W[10] = { 0., 0., 0., 0., 0., 0., 0., 0., 0., 0. }; // W, W_,a, W_,ab in the columns of the basis
    for ( int k = 0; k < nFunctions; k++ ) {
        double w = weights.at( cps[k] );
        for ( int c = 0; c < ncol; c++ ) {
            W[c] += w * basis( k, c );
        }
    }
    const IndexPair *paramPairs = voigtPairs( nsd );
    for ( int k = 0; k < nFunctions; k++ ) {
        double w     = weights.at( cps[k] );
        double R     = w * basis( k, 0 ) / W[0];
        double Ra[3] = { 0., 0., 0. }; // R_,a
        if ( nder >= 1 ) {
            for ( int a = 0; a < nsd; a++ ) {
                const int ca = columnOfFirstDerivative( a );
                Ra[a] = ( w * basis( k, ca ) - R * W[ca] ) / W[0];
            }
        }
        if ( nder >= 2 ) {
            for ( int p = 0; p < nParamPairs; p++ ) {
                const int a = paramPairs[p].a, b = paramPairs[p].b;
                const int ca = columnOfFirstDerivative( a ), cb = columnOfFirstDerivative( b ), cab = columnOfSecondDerivative( nsd, p );
                basis( k, cab ) = ( w * basis( k, cab ) - Ra[a] * W[cb] - Ra[b] * W[ca] - R * W[cab] ) / W[0];
            }
        }
        basis( k, 0 ) = R;
        for ( int a = 0; nder >= 1 && a < nsd; a++ ) {
            basis( k, columnOfFirstDerivative( a ) ) = Ra[a];
        }
    }
}


void BSplineInterpolation::evalGeometry( int nder, bool dual, const FloatMatrix &basis, const IntArray &cps, const FloatArray &lcoords,
    const FEICellGeometry &cellgeo, PointGeometry &g ) const
{
    // local copies of the members nsd and ncoords, used as loop bounds
    const int nParams = nsd, nCoords = ncoords, nParamPairs = numberOfVoigtPairs( nParams );
    for ( auto &v : g.tangent ) {
        v = { 0., 0., 0. };
    }
    for ( auto &v : g.second ) {
        v = { 0., 0., 0. };
    }
    for ( auto &v : g.dual ) {
        v = { 0., 0., 0. };
    }
    g.measure = 0.;

    // The tangents A_a = X_,a = sum_k N_k,a X_k and for nder = 2 the second derivatives X_,ab = sum_k N_k,ab X_k, summed
    // over the functions k of the knot span with the coordinates X_k of their control points (component i).
    for ( int k = 0; k < cps.giveSize(); k++ ) {
        const auto &X = cellgeo.giveVertexCoordinates( cps[k] );
        for ( int a = 0; a < nParams; a++ ) {
            for ( int i = 0; i < nCoords; i++ ) {
                g.tangent[a][i] += basis( k, columnOfFirstDerivative( a ) ) * X[i];
            }
        }
        for ( int p = 0; nder >= 2 && p < nParamPairs; p++ ) {
            for ( int i = 0; i < nCoords; i++ ) {
                g.second[p][i] += basis( k, columnOfSecondDerivative( nParams, p ) ) * X[i];
            }
        }
    }

    if ( ncoords == nsd ) {
        // patch filling its space: J_ai = X_i,a (the parameters in the rows, as giveJacobianMatrixAt), and A^a is column
        // a of J^-1, i.e. sum_i J_bi (J^-1)_ia = delta_ba = A_b . A^a
        FloatMatrix jacobian( nsd, nsd );
        for ( int a = 0; a < nsd; a++ ) {
            for ( int i = 0; i < nsd; i++ ) {
                jacobian( a, i ) = g.tangent[a][i];
            }
        }
        g.measure = jacobian.giveDeterminant();
        if ( dual ) {
            if ( !std::isfinite( g.measure ) || g.measure == 0. ) {
                OOFEM_ERROR( "zero or non-finite Jacobian %g of the patch (coinciding control points?)", g.measure );
            }
            // Test linear dependence of the tangents independently of the coordinate and knot scales.
            // If S is the diagonal matrix of row scales, (S^-1 J)^-1 = J^-1 S.
            std::array<double, 3> rowScale{};
            for ( int a = 0; a < nsd; a++ ) {
                for ( int i = 0; i < nsd; i++ ) {
                    rowScale[a] = std::max( rowScale[a], std::abs( jacobian( a, i ) ) );
                }
                for ( int i = 0; i < nsd; i++ ) {
                    jacobian( a, i ) /= rowScale[a];
                }
            }
            FloatMatrix inverse;
            if ( std::abs( jacobian.giveDeterminant() ) < 1.e-10 || !inverse.beInverseOf( jacobian ) ) {
                OOFEM_ERROR( "nearly linearly dependent tangents of the patch (det J = %g)", g.measure );
            }
            for ( int a = 0; a < nsd; a++ ) {
                for ( int i = 0; i < nsd; i++ ) {
                    g.dual[a][i] = inverse( i, a ) / rowScale[a];
                    if ( !std::isfinite( g.dual[a][i] ) ) {
                        OOFEM_ERROR( "non-finite reciprocal tangents of the patch (det J = %g)", g.measure );
                    }
                }
            }
        }
    } else if ( nsd == 1 && ncoords == 2 ) {
        // curve in the xy plane: |X_,xi|^2 and its inverse enter the formulas, a normal double keeps both finite and positive
        const auto &a = g.tangent[0];
        double gg     = a[0] * a[0] + a[1] * a[1];
        if ( !std::isnormal( gg ) ) {
            OOFEM_ERROR( "degenerate curve at xi = %g (knot span %d): |X,xi|^2 = %g (coinciding control points?)", lcoords[0],
                this->giveSpans( lcoords, cellgeo )[0], gg );
        }
        g.measure = sqrt( gg );
        if ( dual ) {
            // A^1 = g^11 X_,xi with the inverse (contravariant) metric coefficient g^11 = 1 / |X_,xi|^2
            double gInv = 1. / gg;
            g.dual[0]   = { a[0] * gInv, a[1] * gInv, 0. };
        }
    } else if ( nsd == 2 && ncoords == 3 ) {
        // surface in space: the area directly, squaring the cross product would reject representable areas through
        // overflow or underflow, depending on the units of the control point coordinates
        const auto &a1   = g.tangent[0], &a2 = g.tangent[1];
        const auto a1xa2 = crossProduct( a1, a2 );
        double J         = std::hypot( a1xa2[0], a1xa2[1], a1xa2[2] );
        if ( !std::isfinite( J ) || !( J > 0. ) ) {
            auto span = this->giveSpans( lcoords, cellgeo );
            OOFEM_ERROR( "degenerate surface at (xi, eta) = (%g, %g) (knot spans %d, %d): |X,xi x X,eta| = %g (coinciding control points, "
                "or for NURBS an extreme ratio of the weights?)", lcoords[0], lcoords[1], span[0], span[1], J );
        }
        g.measure = J;
        if ( dual ) {
            reciprocalTangents( a1, a2, J, lcoords, g.dual[0], g.dual[1] );
        }
    } else {
        OOFEM_ERROR( "no geometry for %d parameters and %d coordinates", nsd, ncoords );
    }
}


void BSplineInterpolation::reciprocalTangents( const std::array<double, 3> &a1, const std::array<double, 3> &a2, double J,
    const FloatArray &lcoords, std::array<double, 3> &d1, std::array<double, 3> &d2 )
{
    // Reciprocal tangents A^1 = (A_2 x N) / J, A^2 = (N x A_1) / J, N = (A_1 x A_2) / J.
    // These are the same dual basis as the inverse metric gives, without subtracting nearly equal
    // metric terms on skew patches or squaring the tangent lengths and area.
    std::array<double, 3> normal = crossProduct( a1, a2 );
    for ( double &component : normal ) {
        component /= J;
    }
    const auto a2xN = crossProduct( a2, normal ), Nxa1 = crossProduct( normal, a1 );
    for ( int i = 0; i < 3; i++ ) {
        d1[i] = a2xN[i] / J;
        d2[i] = Nxa1[i] / J;
        if ( !std::isfinite( d1[i] ) || !std::isfinite( d2[i] ) ) {
            OOFEM_ERROR( "non-finite reciprocal tangents of a B-spline surface at (xi, eta) = (%g, %g)", lcoords[0], lcoords[1] );
        }
    }
}


void BSplineInterpolation::evald2Ndx2( FloatMatrix &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    if ( ncoords != 2 && ncoords != 3 ) {
        OOFEM_ERROR( "second derivatives with respect to the coordinates are implemented for 2 and 3 coordinates, not %d", ncoords );
    }
    // the parametric derivatives N_,a and N_,ab of the functions of the knot span (rational for NURBS) and the geometry
    // of the map at the point: the second derivatives X_,ab and the dual basis A^a
    FloatMatrix basis;
    IntArray cps;
    PointGeometry g;
    this->evalBasis( 2, lcoords, cellgeo, basis, cps );
    this->evalGeometry( 2, true, basis, cps, lcoords, cellgeo, g );

    // Derivation (a, b are parameters, i, j coordinates, a repeated parameter is summed over):
    // differentiating N_,a = grad N . A_a (the chain rule with the tangent A_a = X_,a) once more along b gives
    //     N_,ab = A_a . H A_b + grad N . X_,ab
    // with the Hessian H of N, so its components in the tangent basis are
    //     C_ab = A_a . H A_b = N_,ab - X_,ab . grad N
    // and, with the dual basis (A^a . A_b = delta_ab),
    //     H = C_ab A^a x A^b.
    // C is symmetric, so the sum runs over the Voigt pairs (a, b) of the parameters, a mixed pair standing for both
    // (a, b) and (b, a):
    //     H = sum over the pairs of C_ab T_ab,   T_aa = A^a x A^a,   T_ab = A^a x A^b + A^b x A^a (a != b).
    // The answer holds H_ij for the Voigt pairs (i, j) of the coordinates, without an engineering factor 2. For a curve
    // (or a surface) in space H is the tangential (covariant) Hessian, see the header.
    const int nParams = nsd, nCoords = ncoords; // local copies of the members, see evalGeometry
    const int nParamPairs = numberOfVoigtPairs( nParams ), nCoordPairs = numberOfVoigtPairs( nCoords );
    const IndexPair *paramPairs = voigtPairs( nParams ), *coordPairs = voigtPairs( nCoords );

    // T[p][q] = (T_ab)_ij for the parameter pair p = (a, b) and the coordinate pair q = (i, j); it depends only on the
    // point, so it is computed once for all functions
    double T[6][6];
    for ( int p = 0; p < nParamPairs; p++ ) {
        const auto &dualA = g.dual[paramPairs[p].a], &dualB = g.dual[paramPairs[p].b];
        const bool mixed  = paramPairs[p].a != paramPairs[p].b;
        for ( int q = 0; q < nCoordPairs; q++ ) {
            const int i = coordPairs[q].a, j = coordPairs[q].b;
            T[p][q]     = mixed ? dualA[i] * dualB[j] + dualB[i] * dualA[j] : dualA[i] * dualA[j];
        }
    }

    // row k of the answer: the Hessian of the function N_k
    const int nFunctions = basis.giveNumberOfRows();
    answer.resize( nFunctions, nCoordPairs );
    for ( int k = 0; k < nFunctions; k++ ) {
        double gradN[3];
        gradientOfFunction( basis, k, nParams, nCoords, g.dual, gradN );

        // C_ab = N_,ab - X_,ab . grad N for the parameter pairs p = (a, b)
        double C[6];
        for ( int p = 0; p < nParamPairs; p++ ) {
            double secondDotGrad = 0.; // X_,ab . grad N
            for ( int i = 0; i < nCoords; i++ ) {
                secondDotGrad += g.second[p][i] * gradN[i];
            }
            C[p] = basis( k, columnOfSecondDerivative( nParams, p ) ) - secondDotGrad;
        }

        // H_ij = sum over the parameter pairs of C_ab (T_ab)_ij
        for ( int q = 0; q < nCoordPairs; q++ ) {
            double sum = 0.;
            for ( int p = 0; p < nParamPairs; p++ ) {
                sum += C[p] * T[p][q];
            }
            answer( k, q ) = sum;
        }
    }
}


void BSplineInterpolation::evalNFromBasis( FloatArray &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    FloatMatrix basis;
    IntArray cps;
    this->evalBasis( 0, lcoords, cellgeo, basis, cps );
    answer.resize( basis.giveNumberOfRows() );
    for ( int k = 0; k < basis.giveNumberOfRows(); k++ ) {
        answer[k] = basis( k, 0 );
    }
}


double BSplineInterpolation::evaldNdxFromBasis( FloatMatrix &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    // the parametric derivatives N_,a of the functions of the knot span (rational for NURBS) and the dual basis A^a
    FloatMatrix basis;
    IntArray cps;
    PointGeometry g;
    this->evalBasis( 1, lcoords, cellgeo, basis, cps );
    this->evalGeometry( 1, true, basis, cps, lcoords, cellgeo, g );

    // row k of the answer: grad N_k = N_k,a A^a (gradientOfFunction)
    const int nFunctions = basis.giveNumberOfRows(), nCoords = ncoords; // local copy of the member, see evalGeometry
    answer.resize( nFunctions, nCoords );
    for ( int k = 0; k < nFunctions; k++ ) {
        double gradN[3];
        gradientOfFunction( basis, k, nsd, nCoords, g.dual, gradN );
        for ( int i = 0; i < nCoords; i++ ) {
            answer( k, i ) = gradN[i];
        }
    }
    return g.measure;
}


void BSplineInterpolation::local2globalFromBasis( Coordinates &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    FloatMatrix basis;
    IntArray cps;
    this->evalBasis( 0, lcoords, cellgeo, basis, cps );

    // X = sum_k N_k X_k over the functions k of the knot span; the coordinates beyond ncoords stay zero
    const int nCoords = ncoords; // local copy of the member, see evalGeometry
    answer = Coordinates();
    for ( int k = 0; k < cps.giveSize(); k++ ) {
        const auto &X = cellgeo.giveVertexCoordinates( cps[k] );
        for ( int i = 0; i < nCoords; i++ ) {
            answer[i] += basis( k, 0 ) * X[i];
        }
    }
}


double BSplineInterpolation::giveTransformationJacobianFromBasis( const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    FloatMatrix basis;
    IntArray cps;
    PointGeometry g;
    this->evalBasis( 1, lcoords, cellgeo, basis, cps );
    this->evalGeometry( 1, false, basis, cps, lcoords, cellgeo, g );
    return g.measure;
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

void BSpline2dLineInterpolation::postInitialize( ParameterManager &pm, int elnum )
{
    BSplineInterpolation::postInitialize( pm, elnum );
    if ( this->degree[0] < 1 ) {
        throw ComponentInputException( IPK_BSplineInterpolation_degree.getName(), ComponentInputException::ComponentType::ctElement, elnum, "a curve needs degree >= 1" );
    }
}


void BSpline2dLineInterpolation::giveJacobianMatrixAt( FloatMatrix &jacobian, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    jacobian.resize( 1, 1 );
    jacobian.at( 1, 1 ) = this->giveTransformationJacobian( lcoords, cellgeo ); // |X_,xi|
}


double BSpline2dLineInterpolation::evalCurveNormal( FloatArray &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    FloatMatrix basis;
    IntArray cps;
    PointGeometry g;
    this->evalBasis( 1, lcoords, cellgeo, basis, cps );
    this->evalGeometry( 1, false, basis, cps, lcoords, cellgeo, g );

    // the tangent rotated clockwise in the xy plane
    answer = Vec2( g.tangent[0][1], -g.tangent[0][0] );
    return answer.normalize_giveNorm(); // |X_,xi|
}


///////////////////////
// BSpline3dSurfaceInterpolation

void BSpline3dSurfaceInterpolation::postInitialize( ParameterManager &pm, int elnum )
{
    BSplineInterpolation::postInitialize( pm, elnum );
    if ( this->degree[0] < 1 || this->degree[1] < 1 ) {
        throw ComponentInputException( IPK_BSplineInterpolation_degree.getName(), ComponentInputException::ComponentType::ctElement, elnum, "a surface needs degree >= 1 in both directions" );
    }
}


void BSpline3dSurfaceInterpolation::evald2Ndx2( FloatMatrix &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    if ( degree[0] < 2 || degree[1] < 2 ) {
        // degree 1 has no second derivatives inside a span, so the bending energy of the kinks would be lost
        OOFEM_ERROR( "second derivatives of a B-spline surface need degree >= 2 in both directions (degrees %d, %d)", degree[0], degree[1] );
    }
    BSplineInterpolation::evald2Ndx2( answer, lcoords, cellgeo );
}


double BSpline3dSurfaceInterpolation::evalSurfaceNormal( FloatArray &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    FloatMatrix basis;
    IntArray cps;
    PointGeometry g;
    this->evalBasis( 1, lcoords, cellgeo, basis, cps );
    this->evalGeometry( 1, false, basis, cps, lcoords, cellgeo, g );

    // (A_1 x A_2) / J with the area J = |A_1 x A_2|, the measure of evalGeometry
    const auto a1xa2 = crossProduct( g.tangent[0], g.tangent[1] );
    double J         = g.measure;
    answer = Vec3( a1xa2[0] / J, a1xa2[1] / J, a1xa2[2] / J );
    return J;
}


void BSpline3dSurfaceInterpolation::giveJacobianMatrixAt( FloatMatrix &jacobianMatrix, const FloatArray &lcoords, const FEICellGeometry &cellgeo ) const
{
    OOFEM_ERROR( "not defined for a surface in space (its tangents form a 3 x 2 matrix), use giveTransformationJacobian or evaldNdx" );
}
} // end namespace oofem
