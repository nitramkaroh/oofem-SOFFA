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

#include "inputrecord.h"
#include "floatarray.h"
#include "floatmatrix.h"
#include "mathfem.h"
#include "iga.h"
#include "gausspoint.h"
#include "feitspline.h"
#include "parametermanager.h"
#include "paramkey.h"
#include "dofmanager.h"
#include "unknowntype.h"
#include "cltypes.h"


#ifdef __OOFEG
 #include "oofeggraphiccontext.h"
 #include "oofegutils.h"
 #include "sm/Elements/structuralelementevaluator.h"
#endif

namespace oofem {

ParamKey IGAElement::IPK_IGAElement_numberOfExportPoints(_IFT_IGAElement_numberOfExportPoints);
#ifdef __MPI_PARALLEL_MODE
ParamKey IGAElement::IPK_IGAElement_knotSpanParallelMode(_IFT_IGAElement_KnotSpanParallelMode);
#endif


int IGAIntegrationElement :: SetUpDummyPointsOnLine(int nPoints, MaterialMode mode)
{
    this->gaussPoints.resize( nPoints );
    for ( int i = 1; i <= nPoints; i++ ) {
        this->gaussPoints [ i - 1 ] = new GaussPoint(this, i, Vec1(0.), 0., mode);
    }

    this->intdomain = _Line;
    return this->giveNumberOfIntegrationPoints();
}


int IGAIntegrationElement :: SetUpDummyPointsOnSquare(int nPoints, MaterialMode mode)
{
    int nPoints_xi1 = ( int ) floor( sqrt( double ( nPoints ) ) );
    int nPoints_xi2 = nPoints_xi1;
    this->gaussPoints.resize( nPoints_xi1 * nPoints_xi2 );
    int count = 0;
    for ( int i = 1; i <= nPoints_xi1; i++ ) {
        for ( int j = 1; j <= nPoints_xi2; j++ ) {
            this->gaussPoints [ count ] = new GaussPoint(this, count + 1, Vec2(0., 0.), 0., mode);
            count++;
        }
    }

    this->intdomain = _Square;
    return this->giveNumberOfIntegrationPoints();
}


int IGAIntegrationElement :: SetUpDummyPointsOnCube(int nPoints, MaterialMode mode)
{
    // the largest n with n^3 <= nPoints, in integers (a rounded cube root could give n - 1 for nPoints = n^3)
    int nPoints_xi = 1;
    while ( ( nPoints_xi + 1 ) * ( nPoints_xi + 1 ) * ( nPoints_xi + 1 ) <= nPoints ) {
        nPoints_xi++;
    }
    const int numberOfPoints = nPoints_xi * nPoints_xi * nPoints_xi;
    this->gaussPoints.resize( numberOfPoints );
    for ( int i = 0; i < numberOfPoints; i++ ) {
        this->gaussPoints [ i ] = new GaussPoint(this, i + 1, Vec3(0., 0., 0.), 0., mode);
    }

    this->intdomain = _Cube;
    return this->giveNumberOfIntegrationPoints();
}


void IGAElement :: initializeFrom(const std::shared_ptr<InputRecord> &ir, int priority)
{
    ParameterManager &ppm = domain->elementPPM;
    Element :: initializeFrom(ir, priority); // read nodes , material, cross section
    this->giveInterpolation()->initializeFrom(ir, ppm, this->number, priority); // read geometry
    PM_UPDATE_PARAMETER(numExportPoints, ppm, ir, this->number, IPK_IGAElement_numberOfExportPoints, priority);
#ifdef __MPI_PARALLEL_MODE
    PM_UPDATE_PARAMETER(knotSpanParallelMode, ppm, ir, this->number, IPK_IGAElement_knotSpanParallelMode, priority);
#endif
}

void
IGAElement::initializeFinish ()
{
    int indx = 0;
    ParameterManager &ppm = domain->elementPPM;

#ifdef __MPI_PARALLEL_MODE
    int numberOfKnotSpans = 0;
#endif
    Element::initializeFinish();
    // set number of dofmanagers
    this->numberOfDofMans = dofManArray.giveSize();
    this->giveInterpolation()->postInitialize(ppm, this->number);


    // generate individual IntegrationElements; one for each nonzero knot span
    int nsd = this->giveNsd(this->giveGeometryType());
    if ( nsd == 1 ) {
        int numberOfKnotSpansU = this->giveInterpolation()->giveNumberOfKnotSpans(1);
#ifdef __MPI_PARALLEL_MODE
        numberOfKnotSpans = numberOfKnotSpansU;
#endif
        const IntArray *knotMultiplicityU = this->giveInterpolation()->giveKnotMultiplicity(1);
        const FloatArray *knotValuesU = this->giveInterpolation()->giveKnotValues(1);

        FloatArray newgpcoords(1);
        IntArray knotSpan(1);

        integrationRulesArray.resize( numberOfKnotSpansU );

        // knot span of the rule: zero based index of the last copy of the distinct knot ui in the knot vector
        knotSpan.at(1) = -1;
        for ( int ui = 1; ui <= numberOfKnotSpansU; ui++ ) {
            double du = knotValuesU->at(ui + 1) - knotValuesU->at(ui);
            knotSpan.at(1) += knotMultiplicityU->at(ui);

            integrationRulesArray [ indx ] = std::make_unique<IGAIntegrationElement>(indx, this, knotSpan);
            integrationRulesArray [ indx ]->SetUpPointsOnLine(numberOfGaussPoints, this->giveMaterialMode());

            // remap the Gauss points on <-1, 1> onto the knot span and update the integration weight
            for ( auto &gp: *integrationRulesArray [ indx ] ) {
                const FloatArray &gpcoords = gp->giveNaturalCoordinates();

                newgpcoords.at(1) = knotValuesU->at(ui) + du * ( gpcoords.at(1) / 2.0 + 0.5 );
                gp->setNaturalCoordinates(newgpcoords);
                gp->setWeight(gp->giveWeight() / 2.0 * du);
            }

            indx++;
        }

        // VTK export points: one IGAIntegrationElement per nonzero knot span (the same spans as the integration
        // rules) with numexp equidistant points including the span ends
        if ( numExportPoints < 2 ) {
            throw ComponentInputException(IPK_IGAElement_numberOfExportPoints.getName(), ComponentInputException::ComponentType::ctElement, this->number, "at least 2 export points per knot span are required");
        }
        ExportIntegrationRulesArray.resize( numberOfKnotSpansU );
        indx = 0;
        knotSpan.at(1) = -1;
        for ( int ui = 1; ui <= numberOfKnotSpansU; ui++ ) {
            double du = knotValuesU->at(ui + 1) - knotValuesU->at(ui);
            knotSpan.at(1) += knotMultiplicityU->at(ui);

            ExportIntegrationRulesArray [ indx ] = std::make_unique<IGAIntegrationElement>(indx, this, knotSpan);
            ExportIntegrationRulesArray [ indx ]->SetUpDummyPointsOnLine(numExportPoints, this->giveMaterialMode());

            int count = 0;
            for ( auto &gp: *ExportIntegrationRulesArray [ indx ] ) {
                newgpcoords.at(1) = knotValuesU->at(ui) + du / ( numExportPoints - 1 ) * count;
                gp->setNaturalCoordinates(newgpcoords);
                count++;
            }

            indx++;
        }
    } else if ( nsd == 2 ) {
        int numberOfKnotSpansU = this->giveInterpolation()->giveNumberOfKnotSpans(1);
        int numberOfKnotSpansV = this->giveInterpolation()->giveNumberOfKnotSpans(2);
#ifdef __MPI_PARALLEL_MODE
        numberOfKnotSpans = numberOfKnotSpansU * numberOfKnotSpansV;
#endif
        const IntArray *knotMultiplicityU = this->giveInterpolation()->giveKnotMultiplicity(1);
        const IntArray *knotMultiplicityV = this->giveInterpolation()->giveKnotMultiplicity(2);
        const FloatArray *knotValuesU = this->giveInterpolation()->giveKnotValues(1);
        const FloatArray *knotValuesV = this->giveInterpolation()->giveKnotValues(2);

        FloatArray newgpcoords(2);
        IntArray knotSpan(2);

        int numberOfIntegrationRules = numberOfKnotSpansU * numberOfKnotSpansV;
        integrationRulesArray.resize( numberOfIntegrationRules );

        knotSpan.at(2) = -1;
        for ( int vi = 1; vi <= numberOfKnotSpansV; vi++ ) {
            double dv = knotValuesV->at(vi + 1) - knotValuesV->at(vi);
            knotSpan.at(2) += knotMultiplicityV->at(vi);

            knotSpan.at(1) = -1;
            for ( int ui = 1; ui <= numberOfKnotSpansU; ui++ ) {
                double du = knotValuesU->at(ui + 1) - knotValuesU->at(ui);
                knotSpan.at(1) += knotMultiplicityU->at(ui);

                integrationRulesArray [ indx ] = std::make_unique<IGAIntegrationElement>(indx, this, knotSpan);
                integrationRulesArray [ indx ]->SetUpPointsOnSquare(numberOfGaussPoints, this->giveMaterialMode()); // rectangle

                // remap local subelement gp coordinates into knot span coordinates and update integration weight
                for ( auto &gp: *integrationRulesArray [ indx ] ) {
                    const FloatArray &gpcoords = gp->giveNaturalCoordinates();

                    newgpcoords.at(1) = knotValuesU->at(ui) + du * ( gpcoords.at(1) / 2.0 + 0.5 );
                    newgpcoords.at(2) = knotValuesV->at(vi) + dv * ( gpcoords.at(2) / 2.0 + 0.5 );
                    gp->setNaturalCoordinates(newgpcoords);
                    gp->setWeight(gp->giveWeight() / 4.0 * du * dv);
                }

                indx++;
            }
        }

        // VTK export points: one IGAIntegrationElement per nonzero knot span with numexp equidistant points
        // per parametric direction (including the span ends), u index running fastest
        if ( numExportPoints < 2 ) {
            throw ComponentInputException(IPK_IGAElement_numberOfExportPoints.getName(), ComponentInputException::ComponentType::ctElement, this->number, "at least 2 export points per knot span are required");
        }
        ExportIntegrationRulesArray.resize( numberOfIntegrationRules );
        indx = 0;
        knotSpan.at(2) = -1;
        for ( int vi = 1; vi <= numberOfKnotSpansV; vi++ ) {
            double dv = knotValuesV->at(vi + 1) - knotValuesV->at(vi);
            knotSpan.at(2) += knotMultiplicityV->at(vi);

            knotSpan.at(1) = -1;
            for ( int ui = 1; ui <= numberOfKnotSpansU; ui++ ) {
                double du = knotValuesU->at(ui + 1) - knotValuesU->at(ui);
                knotSpan.at(1) += knotMultiplicityU->at(ui);

                ExportIntegrationRulesArray [ indx ] = std::make_unique<IGAIntegrationElement>(indx, this, knotSpan);
                ExportIntegrationRulesArray [ indx ]->SetUpDummyPointsOnSquare(numExportPoints * numExportPoints, this->giveMaterialMode());

                int count = 0;
                for ( auto &gp: *ExportIntegrationRulesArray [ indx ] ) {
                    newgpcoords.at(1) = knotValuesU->at(ui) + du / ( numExportPoints - 1 ) * ( count % numExportPoints );
                    newgpcoords.at(2) = knotValuesV->at(vi) + dv / ( numExportPoints - 1 ) * ( count / numExportPoints );
                    gp->setNaturalCoordinates(newgpcoords);
                    count++;
                }

                indx++;
            }
        }
    } else if ( nsd == 3 ) {
        int numberOfKnotSpansU = this->giveInterpolation()->giveNumberOfKnotSpans(1);
        int numberOfKnotSpansV = this->giveInterpolation()->giveNumberOfKnotSpans(2);
        int numberOfKnotSpansW = this->giveInterpolation()->giveNumberOfKnotSpans(3);
#ifdef __MPI_PARALLEL_MODE
        numberOfKnotSpans = numberOfKnotSpansU * numberOfKnotSpansV * numberOfKnotSpansW;
#endif
        const IntArray *knotMultiplicityU = this->giveInterpolation()->giveKnotMultiplicity(1);
        const IntArray *knotMultiplicityV = this->giveInterpolation()->giveKnotMultiplicity(2);
        const IntArray *knotMultiplicityW = this->giveInterpolation()->giveKnotMultiplicity(3);
        const FloatArray *knotValuesU = this->giveInterpolation()->giveKnotValues(1);
        const FloatArray *knotValuesV = this->giveInterpolation()->giveKnotValues(2);
        const FloatArray *knotValuesW = this->giveInterpolation()->giveKnotValues(3);

        FloatArray newgpcoords(3);
        IntArray knotSpan(3);

        int numberOfIntegrationRules = numberOfKnotSpansU * numberOfKnotSpansV * numberOfKnotSpansW;
        integrationRulesArray.resize( numberOfIntegrationRules );

        knotSpan.at(3) = -1;
        for ( int wi = 1; wi <= numberOfKnotSpansW; wi++ ) {
            double dw = knotValuesW->at(wi + 1) - knotValuesW->at(wi);
            knotSpan.at(3) += knotMultiplicityW->at(wi);

            knotSpan.at(2) = -1;
            for ( int vi = 1; vi <= numberOfKnotSpansV; vi++ ) {
                double dv = knotValuesV->at(vi + 1) - knotValuesV->at(vi);
                knotSpan.at(2) += knotMultiplicityV->at(vi);

                knotSpan.at(1) = -1;
                for ( int ui = 1; ui <= numberOfKnotSpansU; ui++ ) {
                    double du = knotValuesU->at(ui + 1) - knotValuesU->at(ui);
                    knotSpan.at(1) += knotMultiplicityU->at(ui);

                    integrationRulesArray [ indx ] = std::make_unique<IGAIntegrationElement>(indx, this, knotSpan);
                    integrationRulesArray [ indx ]->SetUpPointsOnCube(numberOfGaussPoints, _3dMat);

                    // remap local subelement gp coordinates into knot span coordinates and update integration weight
                    for ( auto &gp: *integrationRulesArray [ indx ] ) {
                        const FloatArray &gpcoords = gp->giveNaturalCoordinates();

                        newgpcoords.at(1) = knotValuesU->at(ui) + du * ( gpcoords.at(1) / 2.0 + 0.5 );
                        newgpcoords.at(2) = knotValuesV->at(vi) + dv * ( gpcoords.at(2) / 2.0 + 0.5 );
                        newgpcoords.at(3) = knotValuesW->at(wi) + dw * ( gpcoords.at(3) / 2.0 + 0.5 );
                        gp->setNaturalCoordinates(newgpcoords);
                        gp->setWeight(gp->giveWeight() / 8.0 * du * dv * dw);
                    }

                    indx++;
                }
            }
        }

        // VTK export points: numexp^3 equidistant points (including the span ends) in the same knot spans in the
        // same order (u fastest, w slowest) as the integration rules, u index running fastest, then v, then w
        if ( numExportPoints < 2 ) {
            throw ComponentInputException(IPK_IGAElement_numberOfExportPoints.getName(), ComponentInputException::ComponentType::ctElement, this->number, "at least 2 export points per knot span are required");
        }
        const int n = numExportPoints;
        ExportIntegrationRulesArray.resize( numberOfIntegrationRules );
        indx = 0;
        knotSpan.at(3) = -1;
        for ( int wi = 1; wi <= numberOfKnotSpansW; wi++ ) {
            double dw = knotValuesW->at(wi + 1) - knotValuesW->at(wi);
            knotSpan.at(3) += knotMultiplicityW->at(wi);

            knotSpan.at(2) = -1;
            for ( int vi = 1; vi <= numberOfKnotSpansV; vi++ ) {
                double dv = knotValuesV->at(vi + 1) - knotValuesV->at(vi);
                knotSpan.at(2) += knotMultiplicityV->at(vi);

                knotSpan.at(1) = -1;
                for ( int ui = 1; ui <= numberOfKnotSpansU; ui++ ) {
                    double du = knotValuesU->at(ui + 1) - knotValuesU->at(ui);
                    knotSpan.at(1) += knotMultiplicityU->at(ui);

                    ExportIntegrationRulesArray [ indx ] = std::make_unique<IGAIntegrationElement>(indx, this, knotSpan);
                    ExportIntegrationRulesArray [ indx ]->SetUpDummyPointsOnCube(n * n * n, _3dMat);

                    int count = 0;
                    for ( auto &gp: *ExportIntegrationRulesArray [ indx ] ) {
                        newgpcoords.at(1) = knotValuesU->at(ui) + du / ( n - 1 ) * ( count % n );
                        newgpcoords.at(2) = knotValuesV->at(vi) + dv / ( n - 1 ) * ( ( count / n ) % n );
                        newgpcoords.at(3) = knotValuesW->at(wi) + dw / ( n - 1 ) * ( count / ( n * n ) );
                        gp->setNaturalCoordinates(newgpcoords);
                        count++;
                    }

                    indx++;
                }
            }
        }
    } else {
        throw ComponentInputException(ComponentInputException::ComponentType::ctElement, this->number, "Unsupported number of spatial dimensions");
    }
    
#ifdef __MPI_PARALLEL_MODE
    if (ppm.checkIfSet(this->number, IPK_IGAElement_knotSpanParallelMode.getIndex()) == false) {
        this->knotSpanParallelMode.resize(numberOfKnotSpans);
        // set Element_local as default
        for ( int i = 1; i <= numberOfKnotSpans; i++ ) {
            knotSpanParallelMode.at(i) = Element_local;
        }
    }
#endif
}

#ifdef __MPI_PARALLEL_MODE
elementParallelMode
IGAElement :: giveKnotSpanParallelMode(int knotSpanIndex) const
{
    elementParallelMode emode = this->giveParallelMode();
    if ( emode == Element_remote ) {
        return Element_remote;
    } else if ( emode == Element_local ) {
        return ( elementParallelMode ) this->knotSpanParallelMode.at(knotSpanIndex + 1);
    } else {
        OOFEM_ERROR("Cannot determine elementParallelMode");
    }

    return Element_local; //to make compiler happy
}

#endif // __MPI_PARALLEL_MODE


int IGAElement :: computeGlobalCoordinates(Coordinates &answer, const FloatArray &lcoords)
{
    // lcoords are patch parameters; without a given knot span the interpolation finds it
    this->giveInterpolation()->local2global(answer, lcoords, FEIIGAElementGeometryWrapper(this));
    return 1;
}


Interface *IGAElement :: giveInterface(InterfaceType it)
{
    if ( it == VTKXMLExportModuleElementInterfaceType ) {
        return static_cast< VTKXMLExportModuleElementInterface * >( this );
    }
    return Element :: giveInterface(it);
}


namespace {
/**
 * Orientation and validity of the VTK hexahedron through the points vertex[0..7] of piece (VTK order: the base
 * 0-1-2-3 and above it 4-5-6-7), from the Jacobian J of its trilinear map of the unit cube.
 * @param leftHanded set to true if the volume of the cell (the integral of J, exact with 2 x 2 x 2 Gauss
 * points) is negative; the cell has to be written top face first then.
 * @return false if, in the orientation given by the volume, J is not positive at the 8 Gauss points and the
 * centre or negative at a corner (zero is accepted at the corners: a collapsed edge of a degenerate patch).
 * J is only sampled, so true does not prove that it is positive everywhere.
 */
bool checkVTKHexahedron(ExportRegion &piece, const IntArray &vertex, bool &leftHanded)
{
    // local coordinates of the vertices in the unit cube
    static const double corner[8][3] = { { 0., 0., 0. }, { 1., 0., 0. }, { 1., 1., 0. }, { 0., 1., 0. },
        { 0., 0., 1. }, { 1., 0., 1. }, { 1., 1., 1. }, { 0., 1., 1. } };
    auto jacobian = [&piece, &vertex](const double t[3]) {
        double J[3][3] = {}; // J[i][d] = d x_i / d t_d
        for ( int a = 0; a < 8; a++ ) {
            const FloatArray &x = piece.giveNodeCoords(vertex [ a ]);
            double f[3], df[3];
            for ( int d = 0; d < 3; d++ ) {
                f[d] = corner[a][d] > 0. ? t[d] : 1. - t[d];
                df[d] = corner[a][d] > 0. ? 1. : -1.;
            }
            const double dN[3] = { df[0] * f[1] * f[2], f[0] * df[1] * f[2], f[0] * f[1] * df[2] };
            for ( int i = 0; i < 3 && i < x.giveSize(); i++ ) {
                for ( int d = 0; d < 3; d++ ) {
                    J[i][d] += dN[d] * x [ i ];
                }
            }
        }
        return J[0][0] * ( J[1][1] * J[2][2] - J[1][2] * J[2][1] ) - J[0][1] * ( J[1][0] * J[2][2] - J[1][2] * J[2][0] ) +
               J[0][2] * ( J[1][0] * J[2][1] - J[1][1] * J[2][0] );
    };

    const double g[2] = { 0.5 - 0.5 / std::sqrt(3.), 0.5 + 0.5 / std::sqrt(3.) };
    double gaussJ[8], volume = 0.;
    for ( int a = 0; a < 8; a++ ) {
        const double t[3] = { g[a % 2], g[( a / 2 ) % 2], g[a / 4] };
        gaussJ[a] = jacobian(t);
        volume += gaussJ[a] / 8.;
    }
    leftHanded = volume < 0.;
    const double sign = leftHanded ? -1. : 1.;
    const double tol = 1e-10 * std::fabs(volume); // a vanishing J (a cell pinched to a line) is not valid

    const double centre[3] = { 0.5, 0.5, 0.5 };
    bool valid = sign * jacobian(centre) > tol;
    for ( int a = 0; a < 8; a++ ) {
        valid = valid && sign * gaussJ[a] > tol && sign * jacobian(corner[a]) >= -tol;
    }
    return valid;
}
} // end anonymous namespace


void IGAElement :: giveCompositeExportData(std::vector< ExportRegion > &vtkPieces, IntArray &primaryVarsToExport, IntArray &internalVarsToExport, IntArray cellVarsToExport, TimeStep *tStep)
{
    if ( this->ExportIntegrationRulesArray.empty() ) {
        OOFEM_ERROR("element %d (%s) has no VTK export points (only curves and patches with two or three parametric directions have them)",
                    this->giveNumber(), this->giveClassName() );
    }
    for ( int type : primaryVarsToExport ) {
        if ( type != DisplacementVector ) {
            OOFEM_ERROR("element %d (%s): the VTK export supports only the primary variable DisplacementVector, not %s",
                        this->giveNumber(), this->giveClassName(), __UnknownTypeToString( ( UnknownType ) type ) );
        }
    }

    // a curve (one parametric direction) has n points and n - 1 lines per span, a patch with two parametric
    // directions n x n points and (n - 1)^2 quads, a patch with three n x n x n points and (n - 1)^3 hexahedra
    const int nsd = this->giveNsd(this->giveGeometryType());
    const int n = this->numExportPoints;
    const int numSpans = ( int ) this->ExportIntegrationRulesArray.size();
    const int pointsPerSpan = nsd == 1 ? n : nsd == 2 ? n * n : n * n * n;
    const int cellsPerSpan = nsd == 1 ? n - 1 : nsd == 2 ? ( n - 1 ) * ( n - 1 ) : ( n - 1 ) * ( n - 1 ) * ( n - 1 );
    const int numPoints = pointsPerSpan * numSpans;
    const int numCells = cellsPerSpan * numSpans;

    vtkPieces.resize(1);
    ExportRegion &piece = vtkPieces [ 0 ];
    piece.setNumberOfNodes(numPoints);
    piece.setNumberOfCells(numCells);
    piece.setNumberOfPrimaryVarsToExport(primaryVarsToExport, numPoints);
    piece.setNumberOfInternalVarsToExport(internalVarsToExport, numPoints);
    // the export cells have no values of their own; the writer pads the empty cell variables with zeros
    piece.setNumberOfCellVarsToExport(cellVarsToExport, numCells);

    // points: position and displacements interpolated from the control points of the knot span, in the
    // directions of the dofs of the element (u, v in the xy plane; u, v, w for a surface in space and a patch
    // with three parametric directions); set before the cells, which orient the hexahedra by them
    IntArray dofMask;
    this->giveDofManDofIDMask(1, dofMask);
    const int ncomp = dofMask.giveSize(); // D_u, D_v, D_w are 1, 2, 3
    if ( ncomp > 3 ) {
        OOFEM_ERROR("element %d (%s): the VTK export expects at most the dofs u, v, w in every node", this->giveNumber(), this->giveClassName() );
    }
    const bool exportDisplacement = primaryVarsToExport.giveSize() > 0;
    FEInterpolation *interp = this->giveInterpolation();
    int point = 1;
    for ( int s = 0; s < numSpans; s++ ) {
        IGAIntegrationElement *rule = this->ExportIntegrationRulesArray [ s ].get();
        IntArray mask;
        interp->giveKnotSpanBasisFuncMask(* rule->giveKnotSpan(), mask);
        for ( GaussPoint *gp : * rule ) {
            FloatArray N, X(ncomp), u(3), nodeU;
            interp->evalN(N, gp->giveNaturalCoordinates(), FEIIGAElementGeometryWrapper(this, rule->giveKnotSpan() ) );
            for ( int k = 1; k <= mask.giveSize(); k++ ) {
                const auto &coords = this->giveNode(mask.at(k) )->giveCoordinates();
                for ( int i = 1; i <= ncomp; i++ ) {
                    X.at(i) += N.at(k) * coords.at(i);
                }
                if ( exportDisplacement ) {
                    this->giveDofManager(mask.at(k) )->giveUnknownVector(nodeU, dofMask, VM_Total, tStep);
                    for ( int i = 1; i <= ncomp; i++ ) {
                        u.at(i) += N.at(k) * nodeU.at(i);
                    }
                }
            }
            piece.setNodeCoords(point, X);
            if ( exportDisplacement ) {
                piece.setPrimaryVarInNode(DisplacementVector, point, u);
            }
            for ( int type : internalVarsToExport ) {
                FloatArray value;
                if ( !this->giveExportPointValue(value, ( InternalStateType ) type, gp, s, tStep) ) {
                    // not exported by the element: zeros, as the export does for other elements without the variable
                    value.resize( giveInternalStateTypeSize( giveInternalStateValueType( ( InternalStateType ) type ) ) );
                }
                piece.setInternalVarInNode( ( InternalStateType ) type, point, value );
            }
            point++;
        }
    }

    // cells: VTK_LINE (3) between the neighbouring points of a span, VTK_QUAD (9) of the n x n grid of points of
    // a span, VTK_HEXAHEDRON (12) of the n x n x n grid
    int cell = 1, offset = 0, invalidCells = 0;
    for ( int s = 0; s < numSpans; s++ ) {
        // one based number of the first point of span s: every span has its own points, so the points on the
        // boundary between two spans appear twice
        const int first = s * pointsPerSpan + 1;
        if ( nsd == 1 ) {
            for ( int i = 0; i < n - 1; i++ ) {
                const int p = first + i;
                IntArray nodes = { p, p + 1 };
                offset += 2;
                piece.setConnectivity(cell, nodes);
                piece.setOffset(cell, offset);
                piece.setCellType(cell, 3);
                cell++;
            }
        } else if ( nsd == 2 ) {
            for ( int j = 0; j < n - 1; j++ ) {
                for ( int i = 0; i < n - 1; i++ ) {
                    // grid cell (i, j), counterclockwise in the parameter plane (u index fastest)
                    const int p = first + j * n + i;
                    IntArray nodes = { p, p + 1, p + n + 1, p + n };
                    offset += 4;
                    piece.setConnectivity(cell, nodes);
                    piece.setOffset(cell, offset);
                    piece.setCellType(cell, 9);
                    cell++;
                }
            }
        } else {
            // A VTK hexahedron has the base 0-1-2-3 counterclockwise seen from the opposite face 4-5-6-7, i.e. a
            // positive volume when the edges 0-1, 0-3 and 0-4 form a right-handed triple. The grid cells have
            // these edges along u, v and w; a cell with a negative volume of its own (a left-handed
            // parametrization) is given top face (higher w) first. The sign of the Jacobian of the patch is not
            // enough: too few export points on a strongly curved or twisted patch can give a tangled cell.
            for ( int k = 0; k < n - 1; k++ ) {
                for ( int j = 0; j < n - 1; j++ ) {
                    for ( int i = 0; i < n - 1; i++ ) {
                        // grid cell (i, j, k): p its vertex with the lowest u, v and w, q the vertex above p in w
                        const int p = first + k * n * n + j * n + i;
                        const int q = p + n * n;
                        IntArray nodes = { p, p + 1, p + n + 1, p + n, q, q + 1, q + n + 1, q + n };
                        bool leftHanded = false;
                        if ( !checkVTKHexahedron(piece, nodes, leftHanded) ) {
                            invalidCells++;
                        }
                        if ( leftHanded ) {
                            nodes = IntArray{ q, q + 1, q + n + 1, q + n, p, p + 1, p + n + 1, p + n };
                        }
                        offset += 8;
                        piece.setConnectivity(cell, nodes);
                        piece.setOffset(cell, offset);
                        piece.setCellType(cell, 12);
                        cell++;
                    }
                }
            }
        }
    }
    if ( invalidCells > 0 && !this->exportCellWarningGiven ) {
        // the exported (reference) geometry does not change, so one warning per element is enough
        OOFEM_WARNING("element %d (%s): %d of the %d VTK hexahedra do not follow the geometry (their Jacobian, "
                      "sampled at the corners, Gauss points and centre, changes sign or vanishes inside); increase numexp",
                      this->giveNumber(), this->giveClassName(), invalidCells, numCells);
        this->exportCellWarningGiven = true;
    }
}


// integration elements are setup in the same way as for IGAElement for now HUHU

void IGATSplineElement :: initializeFrom(const std::shared_ptr<InputRecord> &ir, int priority)
{
    ParameterManager &pm = domain->elementPPM;
    TSplineInterpolation *interpol = static_cast< TSplineInterpolation * >( this->giveInterpolation() );
    Element :: initializeFrom(ir, priority); // read nodes , material, cross section

    // the interpolation reads the local knot vectors of all control points (= nodes), so it needs their number
    interpol->setNumberOfControlPoints( this->dofManArray.giveSize() );
    interpol->initializeFrom(ir, pm, this->number, priority); // read geometry
}

void
IGATSplineElement::initializeFinish()
{
    ParameterManager &pm = domain->elementPPM;
    IGAElement::initializeFinish();
    int indx = 0;
    TSplineInterpolation *interpol = static_cast< TSplineInterpolation * >( this->giveInterpolation() );
    // set number of dofmanagers
    this->numberOfDofMans = dofManArray.giveSize();
    // set number of control points before initialization HUHU HAHA
    interpol->setNumberOfControlPoints(this->numberOfDofMans);
    interpol->postInitialize(pm, this->number);

   // generate individual IntegrationElements; one for each nonzero knot span
    int nsd = giveNsd(this->giveGeometryType());
    if ( nsd == 2 ) {
        int numberOfKnotSpansU = this->giveInterpolation()->giveNumberOfKnotSpans(1);
        int numberOfKnotSpansV = this->giveInterpolation()->giveNumberOfKnotSpans(2);
        const IntArray *knotMultiplicityU = this->giveInterpolation()->giveKnotMultiplicity(1);
        const IntArray *knotMultiplicityV = this->giveInterpolation()->giveKnotMultiplicity(2);
        const FloatArray *knotValuesU = this->giveInterpolation()->giveKnotValues(1);
        const FloatArray *knotValuesV = this->giveInterpolation()->giveKnotValues(2);

        FloatArray newgpcoords(2);
        IntArray knotSpan(2);

        int numberOfIntegrationRules = numberOfKnotSpansU * numberOfKnotSpansV;
        integrationRulesArray.resize( numberOfIntegrationRules );

        knotSpan.at(2) = -1;
        for ( int vi = 1; vi <= numberOfKnotSpansV; vi++ ) {
            double dv = knotValuesV->at(vi + 1) - knotValuesV->at(vi);
            knotSpan.at(2) += knotMultiplicityV->at(vi);

            knotSpan.at(1) = -1;
            for ( int ui = 1; ui <= numberOfKnotSpansU; ui++ ) {
                double du = knotValuesU->at(ui + 1) - knotValuesU->at(ui);
                knotSpan.at(1) += knotMultiplicityU->at(ui);

                integrationRulesArray [ indx ] = std::make_unique<IGAIntegrationElement>(indx, this, knotSpan);
                integrationRulesArray [ indx ]->SetUpPointsOnSquare(numberOfGaussPoints, _PlaneStress); // HUHU _PlaneStress, rectangle

                // remap local subelement gp coordinates into knot span coordinates and update integration weight
                for ( auto &gp: *integrationRulesArray [ indx ] ) {
                    const auto &gpcoords = gp->giveNaturalCoordinates();

                    newgpcoords.at(1) = knotValuesU->at(ui) + du * ( gpcoords.at(1) / 2.0 + 0.5 );
                    newgpcoords.at(2) = knotValuesV->at(vi) + dv * ( gpcoords.at(2) / 2.0 + 0.5 );
                    gp->setNaturalCoordinates(newgpcoords);
                    gp->setWeight(gp->giveWeight() / 4.0 * du * dv);
                }

                indx++;
            }
        }
    } else {
        throw ComponentInputException(ComponentInputException::ComponentType::ctElement, this->number, "Domain: unsupported number of spatial dimensions");
    }
}

#ifdef __OOFEG

 #define DRAW_MESH

// if DRAW_MESH is defined only boundary of integration elements are drawn;
// currently mesh is not properly drawn for tsplines
// because integration elements (does not matter whether single span or multi span)
// are generaly finer than T-mesh;

void IGAElement :: drawRawGeometry(oofegGraphicContext &gc, TimeStep *tStep)
{
    WCRec p [ 8 ];
    FEInterpolation *interp = this->giveInterpolation();
    int nseg;

 #ifdef DRAW_MESH
    WCRec pp [ 2 ];
 #endif

    if ( !gc.testElementGraphicActivity(this) ) {
        return;
    }

    EASValsSetLineWidth(OOFEG_RAW_GEOMETRY_WIDTH);
    EASValsSetColor( gc.getElementColor() );
    EASValsSetEdgeColor( gc.getElementEdgeColor() );
    EASValsSetEdgeFlag(true);
    EASValsSetLayer(OOFEG_RAW_GEOMETRY_LAYER);
    EASValsSetLineStyle(SOLID_STYLE);
    EASValsSetFillStyle(FILL_SOLID);
    //EASValsSetLineWidth(0);

 #ifdef DRAW_MESH
    nseg = 8;
 #else
    nseq = 4;
 #endif

    const FloatArray *knotVector = interp->giveKnotVector();
    int nsd = this->giveNsd(this->giveGeometryType());

    if ( nsd == 1 ) {
        FloatArray c [ 2 ], cg [ 2 ];

        for ( int j = 0; j < 2; j++ ) {
            c [ j ].resize(1);
            cg [ j ].resize(1);
        }

        // loop over individual integration rules (i.e., knot spans)
        for ( auto &iRule: integrationRulesArray ) {
            const IntArray *span = iRule->giveKnotSpan();
            // divide span locally to get finer geometry rep.
            double du = ( knotVector [ 0 ] [ span->at(1) + 1 ] - knotVector [ 0 ] [ span->at(1) ] ) / nseg;
            for ( int i = 1; i <= nseg; i++ ) {
                c [ 0 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * ( i - 1 );
                c [ 1 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * i;

                for ( int k = 0; k < 2; k++ ) {
                    interp->local2global( cg [ k ], c [ k ], FEIIGAElementGeometryWrapper( this, iRule->giveKnotSpan() ) );
                    p [ k ].x = ( FPNum ) cg [ k ].at(1);
                    p [ k ].y = 0.;
                    p [ k ].z = 0.;
                }

                auto go = CreateLine3D(p);
                EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                EGAttachObject(go, ( EObjectP ) this);
                EMAddGraphicsToModel(ESIModel(), go);
            }
        }                 // end loop over knot spans (irules)
    } else if ( nsd == 2 ) {
        FloatArray c [ 4 ], cg [ 4 ];

        for ( int j = 0; j < 4; j++ ) {
            c [ j ].resize(2);
            cg [ j ].resize(2);
        }

        // loop over individual integration rules (i.e., knot spans)
        for ( auto &iRule: integrationRulesArray ) {
            const IntArray *span = iRule->giveKnotSpan();
            // divide span locally to get finer geometry rep.
            double du = ( knotVector [ 0 ] [ span->at(1) + 1 ] - knotVector [ 0 ] [ span->at(1) ] ) / nseg;
            double dv = ( knotVector [ 1 ] [ span->at(2) + 1 ] - knotVector [ 1 ] [ span->at(2) ] ) / nseg;
            for ( int i = 1; i <= nseg; i++ ) {
                for ( int j = 1; j <= nseg; j++ ) {
                    c [ 0 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * ( i - 1 );
                    c [ 0 ].at(2) = knotVector [ 1 ] [ span->at(2) ] + dv * ( j - 1 );
                    c [ 1 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * i;
                    c [ 1 ].at(2) = knotVector [ 1 ] [ span->at(2) ] + dv * ( j - 1 );
                    c [ 2 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * i;
                    c [ 2 ].at(2) = knotVector [ 1 ] [ span->at(2) ] + dv * j;
                    c [ 3 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * ( i - 1 );
                    c [ 3 ].at(2) = knotVector [ 1 ] [ span->at(2) ] + dv * j;

                    for ( int k = 0; k < 4; k++ ) {
                        interp->local2global( cg [ k ], c [ k ], FEIIGAElementGeometryWrapper( this, iRule->giveKnotSpan() ) );
                        p [ k ].x = ( FPNum ) cg [ k ].at(1);
                        p [ k ].y = ( FPNum ) cg [ k ].at(2);
                        p [ k ].z = 0.;
                    }

 #ifdef DRAW_MESH
                    if ( i == 1 ) {
                        pp [ 0 ].x = p [ 0 ].x;
                        pp [ 0 ].y = p [ 0 ].y;
                        pp [ 0 ].z = p [ 0 ].z;

                        pp [ 1 ].x = p [ 3 ].x;
                        pp [ 1 ].y = p [ 3 ].y;
                        pp [ 1 ].z = p [ 3 ].z;

                        auto go = CreateLine3D(pp);
                        EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                        EGAttachObject(go, ( EObjectP ) this);
                        EMAddGraphicsToModel(ESIModel(), go);
                    }

                    if ( j == 1 ) {
                        pp [ 0 ].x = p [ 0 ].x;
                        pp [ 0 ].y = p [ 0 ].y;
                        pp [ 0 ].z = p [ 0 ].z;

                        pp [ 1 ].x = p [ 1 ].x;
                        pp [ 1 ].y = p [ 1 ].y;
                        pp [ 1 ].z = p [ 1 ].z;

                        auto go = CreateLine3D(pp);
                        EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                        EGAttachObject(go, ( EObjectP ) this);
                        EMAddGraphicsToModel(ESIModel(), go);
                    }

                    if ( i == nseg ) {
                        pp [ 0 ].x = p [ 1 ].x;
                        pp [ 0 ].y = p [ 1 ].y;
                        pp [ 0 ].z = p [ 1 ].z;

                        pp [ 1 ].x = p [ 2 ].x;
                        pp [ 1 ].y = p [ 2 ].y;
                        pp [ 1 ].z = p [ 2 ].z;

                        auto go = CreateLine3D(pp);
                        EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                        EGAttachObject(go, ( EObjectP ) this);
                        EMAddGraphicsToModel(ESIModel(), go);
                    }

                    if ( j == nseg ) {
                        pp [ 0 ].x = p [ 2 ].x;
                        pp [ 0 ].y = p [ 2 ].y;
                        pp [ 0 ].z = p [ 2 ].z;

                        pp [ 1 ].x = p [ 3 ].x;
                        pp [ 1 ].y = p [ 3 ].y;
                        pp [ 1 ].z = p [ 3 ].z;

                        auto go = CreateLine3D(pp);
                        EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                        EGAttachObject(go, ( EObjectP ) this);
                        EMAddGraphicsToModel(ESIModel(), go);
                    }

 #else
                    auto go = CreateQuad3D(p);
                    EGWithMaskChangeAttributes(WIDTH_MASK | FILL_MASK | COLOR_MASK | EDGE_COLOR_MASK | EDGE_FLAG_MASK | LAYER_MASK, go);
                    EGAttachObject(go, ( EObjectP ) this);
                    EMAddGraphicsToModel(ESIModel(), go);
 #endif
                }
            }
        }                 // end loop over knot spans (irules)
    } else if ( nsd == 3 ) {
        FloatArray c [ 8 ], cg [ 8 ];

        for ( int j = 0; j < 8; j++ ) {
            c [ j ].resize(3);
            cg [ j ].resize(3);
        }

        // loop over individual integration rules (i.e., knot spans)
        for ( auto &iRule: integrationRulesArray ) {
            const IntArray *span = iRule->giveKnotSpan();
            // divide span locally to get finer geometry rep.
            double du = ( knotVector [ 0 ] [ span->at(1) + 1 ] - knotVector [ 0 ] [ span->at(1) ] ) / nseg;
            double dv = ( knotVector [ 1 ] [ span->at(2) + 1 ] - knotVector [ 1 ] [ span->at(2) ] ) / nseg;
            double dt = ( knotVector [ 2 ] [ span->at(3) + 1 ] - knotVector [ 2 ] [ span->at(3) ] ) / nseg;
            for ( int i = 1; i <= nseg; i++ ) {
                for ( int j = 1; j <= nseg; j++ ) {
                    for ( int k = 1; k <= nseg; k++ ) {
                        c [ 0 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * ( i - 1 );
                        c [ 0 ].at(2) = knotVector [ 1 ] [ span->at(2) ] + dv * ( j - 1 );
                        c [ 0 ].at(3) = knotVector [ 2 ] [ span->at(3) ] + dt * ( k - 1 );
                        c [ 1 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * i;
                        c [ 1 ].at(2) = knotVector [ 1 ] [ span->at(2) ] + dv * ( j - 1 );
                        c [ 1 ].at(3) = knotVector [ 2 ] [ span->at(3) ] + dt * ( k - 1 );
                        c [ 2 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * i;
                        c [ 2 ].at(2) = knotVector [ 1 ] [ span->at(2) ] + dv * j;
                        c [ 2 ].at(3) = knotVector [ 2 ] [ span->at(3) ] + dt * ( k - 1 );
                        c [ 3 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * ( i - 1 );
                        c [ 3 ].at(2) = knotVector [ 1 ] [ span->at(2) ] + dv * j;
                        c [ 3 ].at(3) = knotVector [ 2 ] [ span->at(3) ] + dt * ( k - 1 );
                        c [ 4 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * ( i - 1 );
                        c [ 4 ].at(2) = knotVector [ 1 ] [ span->at(2) ] + dv * ( j - 1 );
                        c [ 4 ].at(3) = knotVector [ 2 ] [ span->at(3) ] + dt * k;
                        c [ 5 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * i;
                        c [ 5 ].at(2) = knotVector [ 1 ] [ span->at(2) ] + dv * ( j - 1 );
                        c [ 5 ].at(3) = knotVector [ 2 ] [ span->at(3) ] + dt * k;
                        c [ 6 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * i;
                        c [ 6 ].at(2) = knotVector [ 1 ] [ span->at(2) ] + dv * j;
                        c [ 6 ].at(3) = knotVector [ 2 ] [ span->at(3) ] + dt * k;
                        c [ 7 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * ( i - 1 );
                        c [ 7 ].at(2) = knotVector [ 1 ] [ span->at(2) ] + dv * j;
                        c [ 7 ].at(3) = knotVector [ 2 ] [ span->at(3) ] + dt * k;

                        for ( int m = 0; m < 8; m++ ) {
                            interp->local2global( cg [ m ], c [ m ], FEIIGAElementGeometryWrapper( this, iRule->giveKnotSpan() ) );
                            p [ m ].x = ( FPNum ) cg [ m ].at(1);
                            p [ m ].y = ( FPNum ) cg [ m ].at(2);
                            p [ m ].z = ( FPNum ) cg [ m ].at(3);
                        }

 #ifdef DRAW_MESH
                        if ( i == 1 && j == 1 ) {
                            pp [ 0 ].x = p [ 0 ].x;
                            pp [ 0 ].y = p [ 0 ].y;
                            pp [ 0 ].z = p [ 0 ].z;

                            pp [ 1 ].x = p [ 4 ].x;
                            pp [ 1 ].y = p [ 4 ].y;
                            pp [ 1 ].z = p [ 4 ].z;

  #ifdef DRAW_VISIBLE_CONTOUR
   #ifdef SPHERE_WITH_HOLE
                            double xx = 0.0, yy = 0.0, zz = 0.0, rr, r;
                            for ( int ii = 0; ii < 2; ii++ ) {
                                xx += pp [ ii ].x;
                                yy += pp [ ii ].y;
                                zz += pp [ ii ].z;
                            }
                            xx /= 2.0;
                            yy /= 2.0;
                            zz /= 2.0;
                            rr = xx * xx + yy * yy;
                            r = rr + zz * zz;

                            if ( zz < 2.0001 /* || xx < 0.0001 */ || yy < 0.0001 || rr < 1.001 * 1.001 || r < 25.0 || r > 5.98 * 5.98 ) {
                                if ( zz < 2.0001 || rr < 1.001 * 1.001 || yy < 0.0001 ) {
                                    auto go = CreateLine3D(pp);
                                    EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                                    EGAttachObject(go, ( EObjectP ) this);
                                    EMAddGraphicsToModel(ESIModel(), go);
                                }
                            }
   #endif
  #else
                            auto go = CreateLine3D(pp);
                            EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                            EGAttachObject(go, ( EObjectP ) this);
                            EMAddGraphicsToModel(ESIModel(), go);
  #endif
                        }

                        if ( i == 1 && j == nseg ) {
                            pp [ 0 ].x = p [ 3 ].x;
                            pp [ 0 ].y = p [ 3 ].y;
                            pp [ 0 ].z = p [ 3 ].z;

                            pp [ 1 ].x = p [ 7 ].x;
                            pp [ 1 ].y = p [ 7 ].y;
                            pp [ 1 ].z = p [ 7 ].z;

  #ifdef DRAW_VISIBLE_CONTOUR
   #ifdef SPHERE_WITH_HOLE
                            double xx = 0.0, yy = 0.0, zz = 0.0, rr, r;
                            for ( int ii = 0; ii < 2; ii++ ) {
                                xx += pp [ ii ].x;
                                yy += pp [ ii ].y;
                                zz += pp [ ii ].z;
                            }
                            xx /= 2.0;
                            yy /= 2.0;
                            zz /= 2.0;
                            rr = xx * xx + yy * yy;
                            r = rr + zz * zz;

                            if ( zz < 2.0001 /* || xx < 0.0001 */ || yy < 0.0001 || rr < 1.001 * 1.001 || r < 25.0 || r > 5.98 * 5.98 ) {
                                if ( zz < 2.0001 || rr < 1.001 * 1.001 || yy < 0.0001 ) {
                                    auto go = CreateLine3D(pp);
                                    EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                                    EGAttachObject(go, ( EObjectP ) this);
                                    EMAddGraphicsToModel(ESIModel(), go);
                                }
                            }
   #endif
  #else
                            auto go = CreateLine3D(pp);
                            EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                            EGAttachObject(go, ( EObjectP ) this);
                            EMAddGraphicsToModel(ESIModel(), go);
  #endif
                        }

                        if ( i == nseg && j == 1 ) {
                            pp [ 0 ].x = p [ 1 ].x;
                            pp [ 0 ].y = p [ 1 ].y;
                            pp [ 0 ].z = p [ 1 ].z;

                            pp [ 1 ].x = p [ 5 ].x;
                            pp [ 1 ].y = p [ 5 ].y;
                            pp [ 1 ].z = p [ 5 ].z;

  #ifdef DRAW_VISIBLE_CONTOUR
   #ifdef SPHERE_WITH_HOLE
                            double xx = 0.0, yy = 0.0, zz = 0.0, rr, r;
                            for ( int ii = 0; ii < 2; ii++ ) {
                                xx += pp [ ii ].x;
                                yy += pp [ ii ].y;
                                zz += pp [ ii ].z;
                            }
                            xx /= 2.0;
                            yy /= 2.0;
                            zz /= 2.0;
                            rr = xx * xx + yy * yy;
                            r = rr + zz * zz;

                            if ( zz < 2.0001 /* || xx < 0.0001 */ || yy < 0.0001 || rr < 1.001 * 1.001 || r < 25.0 || r > 5.98 * 5.98 ) {
                                if ( zz < 2.0001 || rr < 1.001 * 1.001 || yy < 0.0001 ) {
                                    auto go = CreateLine3D(pp);
                                    EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                                    EGAttachObject(go, ( EObjectP ) this);
                                    EMAddGraphicsToModel(ESIModel(), go);
                                }
                            }
   #endif
  #else
                            auto go = CreateLine3D(pp);
                            EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                            EGAttachObject(go, ( EObjectP ) this);
                            EMAddGraphicsToModel(ESIModel(), go);
  #endif
                        }

                        if ( i == nseg && j == nseg ) {
                            pp [ 0 ].x = p [ 2 ].x;
                            pp [ 0 ].y = p [ 2 ].y;
                            pp [ 0 ].z = p [ 2 ].z;

                            pp [ 1 ].x = p [ 6 ].x;
                            pp [ 1 ].y = p [ 6 ].y;
                            pp [ 1 ].z = p [ 6 ].z;

  #ifdef DRAW_VISIBLE_CONTOUR
   #ifdef SPHERE_WITH_HOLE
                            double xx = 0.0, yy = 0.0, zz = 0.0, rr, r;
                            for ( int ii = 0; ii < 2; ii++ ) {
                                xx += pp [ ii ].x;
                                yy += pp [ ii ].y;
                                zz += pp [ ii ].z;
                            }
                            xx /= 2.0;
                            yy /= 2.0;
                            zz /= 2.0;
                            rr = xx * xx + yy * yy;
                            r = rr + zz * zz;

                            if ( zz < 2.0001 /* || xx < 0.0001 */ || yy < 0.0001 || rr < 1.001 * 1.001 || r < 25.0 || r > 5.98 * 5.98 ) {
                                if ( zz < 2.0001 || rr < 1.001 * 1.001 || yy < 0.0001 ) {
                                    auto go = CreateLine3D(pp);
                                    EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                                    EGAttachObject(go, ( EObjectP ) this);
                                    EMAddGraphicsToModel(ESIModel(), go);
                                }
                            }
   #endif
  #else
                            auto go = CreateLine3D(pp);
                            EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                            EGAttachObject(go, ( EObjectP ) this);
                            EMAddGraphicsToModel(ESIModel(), go);
  #endif
                        }

                        if ( j == 1 && k == 1 ) {
                            pp [ 0 ].x = p [ 0 ].x;
                            pp [ 0 ].y = p [ 0 ].y;
                            pp [ 0 ].z = p [ 0 ].z;

                            pp [ 1 ].x = p [ 1 ].x;
                            pp [ 1 ].y = p [ 1 ].y;
                            pp [ 1 ].z = p [ 1 ].z;

  #ifdef DRAW_VISIBLE_CONTOUR
   #ifdef SPHERE_WITH_HOLE
                            double xx = 0.0, yy = 0.0, zz = 0.0, rr, r;
                            for ( int ii = 0; ii < 2; ii++ ) {
                                xx += pp [ ii ].x;
                                yy += pp [ ii ].y;
                                zz += pp [ ii ].z;
                            }
                            xx /= 2.0;
                            yy /= 2.0;
                            zz /= 2.0;
                            rr = xx * xx + yy * yy;
                            r = rr + zz * zz;

                            if ( zz < 2.0001 /* || xx < 0.0001 */ || yy < 0.0001 || rr < 1.001 * 1.001 || r < 25.0 || r > 5.98 * 5.98 ) {
                                auto go = CreateLine3D(pp);
                                EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                                EGAttachObject(go, ( EObjectP ) this);
                                EMAddGraphicsToModel(ESIModel(), go);
                            }
   #endif
  #else
                            auto go = CreateLine3D(pp);
                            EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                            EGAttachObject(go, ( EObjectP ) this);
                            EMAddGraphicsToModel(ESIModel(), go);
  #endif
                        }

                        if ( j == 1 && k == nseg ) {
                            pp [ 0 ].x = p [ 4 ].x;
                            pp [ 0 ].y = p [ 4 ].y;
                            pp [ 0 ].z = p [ 4 ].z;

                            pp [ 1 ].x = p [ 5 ].x;
                            pp [ 1 ].y = p [ 5 ].y;
                            pp [ 1 ].z = p [ 5 ].z;

  #ifdef DRAW_VISIBLE_CONTOUR
   #ifdef SPHERE_WITH_HOLE
                            double xx = 0.0, yy = 0.0, zz = 0.0, rr, r;
                            for ( int ii = 0; ii < 2; ii++ ) {
                                xx += pp [ ii ].x;
                                yy += pp [ ii ].y;
                                zz += pp [ ii ].z;
                            }
                            xx /= 2.0;
                            yy /= 2.0;
                            zz /= 2.0;
                            rr = xx * xx + yy * yy;
                            r = rr + zz * zz;

                            if ( zz < 2.0001 /* || xx < 0.0001 */ || yy < 0.0001 || rr < 1.001 * 1.001 || r < 25.0 || r > 5.98 * 5.98 ) {
                                if ( yy < 1.5 || zz < 2.0001 ) {
                                    auto go = CreateLine3D(pp);
                                    EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                                    EGAttachObject(go, ( EObjectP ) this);
                                    EMAddGraphicsToModel(ESIModel(), go);
                                }
                            }
   #endif
  #else
                            auto go = CreateLine3D(pp);
                            EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                            EGAttachObject(go, ( EObjectP ) this);
                            EMAddGraphicsToModel(ESIModel(), go);
  #endif
                        }

                        if ( j == nseg && k == 1 ) {
                            pp [ 0 ].x = p [ 3 ].x;
                            pp [ 0 ].y = p [ 3 ].y;
                            pp [ 0 ].z = p [ 3 ].z;

                            pp [ 1 ].x = p [ 2 ].x;
                            pp [ 1 ].y = p [ 2 ].y;
                            pp [ 1 ].z = p [ 2 ].z;

  #ifdef DRAW_VISIBLE_CONTOUR
   #ifdef SPHERE_WITH_HOLE
                            double xx = 0.0, yy = 0.0, zz = 0.0, rr, r;
                            for ( int ii = 0; ii < 2; ii++ ) {
                                xx += pp [ ii ].x;
                                yy += pp [ ii ].y;
                                zz += pp [ ii ].z;
                            }
                            xx /= 2.0;
                            yy /= 2.0;
                            zz /= 2.0;
                            rr = xx * xx + yy * yy;
                            r = rr + zz * zz;

                            if ( zz < 2.0001 /* || xx < 0.0001 */ || yy < 0.0001 || rr < 1.001 * 1.001 || r < 25.0 || r > 5.98 * 5.98 ) {
                                auto go = CreateLine3D(pp);
                                EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                                EGAttachObject(go, ( EObjectP ) this);
                                EMAddGraphicsToModel(ESIModel(), go);
                            }
   #endif
  #else
                            auto go = CreateLine3D(pp);
                            EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                            EGAttachObject(go, ( EObjectP ) this);
                            EMAddGraphicsToModel(ESIModel(), go);
  #endif
                        }

                        if ( j == nseg && k == nseg ) {
                            pp [ 0 ].x = p [ 7 ].x;
                            pp [ 0 ].y = p [ 7 ].y;
                            pp [ 0 ].z = p [ 7 ].z;

                            pp [ 1 ].x = p [ 6 ].x;
                            pp [ 1 ].y = p [ 6 ].y;
                            pp [ 1 ].z = p [ 6 ].z;

  #ifdef DRAW_VISIBLE_CONTOUR
   #ifdef SPHERE_WITH_HOLE
                            double xx = 0.0, yy = 0.0, zz = 0.0, rr, r;
                            for ( int ii = 0; ii < 2; ii++ ) {
                                xx += pp [ ii ].x;
                                yy += pp [ ii ].y;
                                zz += pp [ ii ].z;
                            }
                            xx /= 2.0;
                            yy /= 2.0;
                            zz /= 2.0;
                            rr = xx * xx + yy * yy;
                            r = rr + zz * zz;

                            if ( zz < 2.0001 /* || xx < 0.0001 */ || yy < 0.0001 || rr < 1.001 * 1.001 || r < 25.0 || r > 5.98 * 5.98 ) {
                                if ( yy < 1.5 || zz < 2.0001 ) {
                                    auto go = CreateLine3D(pp);
                                    EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                                    EGAttachObject(go, ( EObjectP ) this);
                                    EMAddGraphicsToModel(ESIModel(), go);
                                }
                            }
   #endif
  #else
                            auto go = CreateLine3D(pp);
                            EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                            EGAttachObject(go, ( EObjectP ) this);
                            EMAddGraphicsToModel(ESIModel(), go);
  #endif
                        }

                        if ( k == 1 && i == 1 ) {
                            pp [ 0 ].x = p [ 0 ].x;
                            pp [ 0 ].y = p [ 0 ].y;
                            pp [ 0 ].z = p [ 0 ].z;

                            pp [ 1 ].x = p [ 3 ].x;
                            pp [ 1 ].y = p [ 3 ].y;
                            pp [ 1 ].z = p [ 3 ].z;

  #ifdef DRAW_VISIBLE_CONTOUR
   #ifdef SPHERE_WITH_HOLE
                            double xx = 0.0, yy = 0.0, zz = 0.0, rr, r;
                            for ( int ii = 0; ii < 2; ii++ ) {
                                xx += pp [ ii ].x;
                                yy += pp [ ii ].y;
                                zz += pp [ ii ].z;
                            }
                            xx /= 2.0;
                            yy /= 2.0;
                            zz /= 2.0;
                            rr = xx * xx + yy * yy;
                            r = rr + zz * zz;

                            if ( zz < 2.0001 /* || xx < 0.0001 */ || yy < 0.0001 || rr < 1.001 * 1.001 || r < 25.0 || r > 5.98 * 5.98 ) {
                                auto go = CreateLine3D(pp);
                                EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                                EGAttachObject(go, ( EObjectP ) this);
                                EMAddGraphicsToModel(ESIModel(), go);
                            }
   #endif
  #else
                            auto go = CreateLine3D(pp);
                            EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                            EGAttachObject(go, ( EObjectP ) this);
                            EMAddGraphicsToModel(ESIModel(), go);
  #endif
                        }

                        if ( k == 1 && i == nseg ) {
                            pp [ 0 ].x = p [ 1 ].x;
                            pp [ 0 ].y = p [ 1 ].y;
                            pp [ 0 ].z = p [ 1 ].z;

                            pp [ 1 ].x = p [ 2 ].x;
                            pp [ 1 ].y = p [ 2 ].y;
                            pp [ 1 ].z = p [ 2 ].z;

  #ifdef DRAW_VISIBLE_CONTOUR
   #ifdef SPHERE_WITH_HOLE
                            double xx = 0.0, yy = 0.0, zz = 0.0, rr, r;
                            for ( int ii = 0; ii < 2; ii++ ) {
                                xx += pp [ ii ].x;
                                yy += pp [ ii ].y;
                                zz += pp [ ii ].z;
                            }
                            xx /= 2.0;
                            yy /= 2.0;
                            zz /= 2.0;
                            rr = xx * xx + yy * yy;
                            r = rr + zz * zz;

                            if ( zz < 2.0001 /* || xx < 0.0001 */ || yy < 0.0001 || rr < 1.001 * 1.001 || r < 25.0 || r > 5.98 * 5.98 ) {
                                auto go = CreateLine3D(pp);
                                EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                                EGAttachObject(go, ( EObjectP ) this);
                                EMAddGraphicsToModel(ESIModel(), go);
                            }
   #endif
  #else
                            auto go = CreateLine3D(pp);
                            EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                            EGAttachObject(go, ( EObjectP ) this);
                            EMAddGraphicsToModel(ESIModel(), go);
  #endif
                        }

                        if ( k == nseg && i == 1 ) {
                            pp [ 0 ].x = p [ 4 ].x;
                            pp [ 0 ].y = p [ 4 ].y;
                            pp [ 0 ].z = p [ 4 ].z;

                            pp [ 1 ].x = p [ 7 ].x;
                            pp [ 1 ].y = p [ 7 ].y;
                            pp [ 1 ].z = p [ 7 ].z;

  #ifdef DRAW_VISIBLE_CONTOUR
   #ifdef SPHERE_WITH_HOLE
                            double xx = 0.0, yy = 0.0, zz = 0.0, rr, r;
                            for ( int ii = 0; ii < 2; ii++ ) {
                                xx += pp [ ii ].x;
                                yy += pp [ ii ].y;
                                zz += pp [ ii ].z;
                            }
                            xx /= 2.0;
                            yy /= 2.0;
                            zz /= 2.0;
                            rr = xx * xx + yy * yy;
                            r = rr + zz * zz;

                            if ( zz < 2.0001 /* || xx < 0.0001 */ || yy < 0.0001 || rr < 1.001 * 1.001 || r < 25.0 || r > 5.98 * 5.98 ) {
                                if ( yy < 0.0001 ) {
                                    auto go = CreateLine3D(pp);
                                    EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                                    EGAttachObject(go, ( EObjectP ) this);
                                    EMAddGraphicsToModel(ESIModel(), go);
                                }
                            }
   #endif
  #else
                            auto go = CreateLine3D(pp);
                            EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                            EGAttachObject(go, ( EObjectP ) this);
                            EMAddGraphicsToModel(ESIModel(), go);
  #endif
                        }

                        if ( k == nseg && i == nseg ) {
                            pp [ 0 ].x = p [ 5 ].x;
                            pp [ 0 ].y = p [ 5 ].y;
                            pp [ 0 ].z = p [ 5 ].z;

                            pp [ 1 ].x = p [ 6 ].x;
                            pp [ 1 ].y = p [ 6 ].y;
                            pp [ 1 ].z = p [ 6 ].z;

  #ifdef DRAW_VISIBLE_CONTOUR
   #ifdef SPHERE_WITH_HOLE
                            double xx = 0.0, yy = 0.0, zz = 0.0, rr, r;
                            for ( int ii = 0; ii < 2; ii++ ) {
                                xx += pp [ ii ].x;
                                yy += pp [ ii ].y;
                                zz += pp [ ii ].z;
                            }
                            xx /= 2.0;
                            yy /= 2.0;
                            zz /= 2.0;
                            rr = xx * xx + yy * yy;
                            r = rr + zz * zz;

                            if ( zz < 2.0001 /* || xx < 0.0001 */ || yy < 0.0001 || rr < 1.001 * 1.001 || r < 25.0 || r > 5.98 * 5.98 ) {
                                if ( yy < 2.0001 ) {
                                    auto go = CreateLine3D(pp);
                                    EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                                    EGAttachObject(go, ( EObjectP ) this);
                                    EMAddGraphicsToModel(ESIModel(), go);
                                }
                            }
   #endif
  #else
                            auto go = CreateLine3D(pp);
                            EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                            EGAttachObject(go, ( EObjectP ) this);
                            EMAddGraphicsToModel(ESIModel(), go);
  #endif
                        }

 #else
                        auto go = CreateHexahedron(p);
                        EGWithMaskChangeAttributes(WIDTH_MASK | FILL_MASK | COLOR_MASK | EDGE_COLOR_MASK | EDGE_FLAG_MASK | LAYER_MASK, go);
                        EGAttachObject(go, ( EObjectP ) this);
                        EMAddGraphicsToModel(ESIModel(), go);
 #endif
                    }
                }
            }
        }                 // end loop over knot spans (irules)
    } else {
        OOFEM_ERROR("not implemented for nsd = %d", nsd);
    }
}


void drawIGAPatchDeformedGeometry(Element *elem, StructuralElementEvaluator *se, oofegGraphicContext &gc, TimeStep *tStep, UnknownType)
{
    WCRec p [ 8 ];
    int nseg;
    FloatArray u;
    FloatMatrix N;
    FloatArray ur, d;
    IntArray lc;
    FEInterpolation *interp = elem->giveInterpolation();
    double defScale = gc.getDefScale();

    if ( !gc.testElementGraphicActivity(elem) ) {
        return;
    }

    EASValsSetLineWidth(OOFEG_DEFORMED_GEOMETRY_WIDTH);
    EASValsSetColor( gc.getDeformedElementColor() );
    EASValsSetEdgeColor( gc.getElementEdgeColor() );
    EASValsSetEdgeFlag(true);
    EASValsSetLayer(OOFEG_DEFORMED_GEOMETRY_LAYER);
    EASValsSetLineStyle(SOLID_STYLE);
    EASValsSetFillStyle(FILL_SOLID);
    EASValsSetLineWidth(0);

 #ifdef DRAW_MESH
    //nseg = 8;
    nseg = 4;
 #else
    nseg = 4;
 #endif

    const FloatArray *knotVector = interp->giveKnotVector();
    int nsd = interp->giveNsd(this->giveGeometryType());

    se->computeVectorOf(VM_Total, tStep, u);

    if ( nsd == 1 ) {
        FloatArray c [ 2 ], cg [ 2 ];


        for ( int j = 0; j < 2; j++ ) {
            c [ j ].resize(1);
            cg [ j ].resize(1);
        }

        // loop over individual integration rules (i.e., knot spans)
        for ( int ir = 0; ir < elem->giveNumberOfIntegrationRules(); ir++ ) {
            IntegrationRule *iRule = elem->giveIntegrationRule(ir);
            const IntArray *span = iRule->giveKnotSpan();
            // divide span locally to get finer geometry rep.
            double du = ( knotVector [ 0 ] [ span->at(1) + 1 ] - knotVector [ 0 ] [ span->at(1) ] ) / nseg;
            for ( int i = 1; i <= nseg; i++ ) {
                c [ 0 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * ( i - 1 );
                c [ 1 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * i;

                for ( int k = 0; k < 2; k++ ) {
                    // create a dummy ip's
                    GaussPoint gp(iRule, 999, c [ k ], 1.0, _PlaneStress);

                    // compute displacements at gp
                    se->computeNMatrixAt(N, & gp);

                    // get local code numbers corresponding to ir
                    se->giveIntegrationElementLocalCodeNumbers(lc, elem, gp.giveIntegrationRule());
                    ur.resize( N.giveNumberOfColumns() );
                    for ( int n = 1; n <= lc.giveSize(); n++ ) {
                        ur.at(n) = u.at( lc.at(n) );
                    }

                    // interpolate displacements
                    d.beProductOf(N, ur);

                    interp->local2global( cg [ k ], c [ k ], FEIIGAElementGeometryWrapper( elem, iRule->giveKnotSpan() ) );
                    p [ k ].x = ( FPNum ) ( cg [ k ].at(1) + d.at(1) * defScale );
                    p [ k ].y = 0.;
                    p [ k ].z = 0.;
                }

                auto go = CreateLine3D(p);
                EGWithMaskChangeAttributes(WIDTH_MASK | STYLE_MASK | COLOR_MASK | LAYER_MASK, go);
                EGAttachObject(go, ( EObjectP ) elem);
                EMAddGraphicsToModel(ESIModel(), go);
            }
        }                 // end loop over knot spans (irules)
    } else if ( nsd == 2 ) {
        FloatArray c [ 4 ], cg [ 4 ];

        for ( int j = 0; j < 4; j++ ) {
            c [ j ].resize(2);
            cg [ j ].resize(2);
        }

        // loop over individual integration rules (i.e., knot spans)
        for ( int ir = 0; ir < elem->giveNumberOfIntegrationRules(); ir++ ) {
            IntegrationRule *iRule = elem->giveIntegrationRule(ir);
            const IntArray *span = iRule->giveKnotSpan();
            // divide span locally to get finer geometry rep.
            double du = ( knotVector [ 0 ] [ span->at(1) + 1 ] - knotVector [ 0 ] [ span->at(1) ] ) / nseg;
            double dv = ( knotVector [ 1 ] [ span->at(2) + 1 ] - knotVector [ 1 ] [ span->at(2) ] ) / nseg;
            for ( int i = 1; i <= nseg; i++ ) {
                for ( int j = 1; j <= nseg; j++ ) {
                    c [ 0 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * ( i - 1 );
                    c [ 0 ].at(2) = knotVector [ 1 ] [ span->at(2) ] + dv * ( j - 1 );
                    c [ 1 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * i;
                    c [ 1 ].at(2) = knotVector [ 1 ] [ span->at(2) ] + dv * ( j - 1 );
                    c [ 2 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * i;
                    c [ 2 ].at(2) = knotVector [ 1 ] [ span->at(2) ] + dv * j;
                    c [ 3 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * ( i - 1 );
                    c [ 3 ].at(2) = knotVector [ 1 ] [ span->at(2) ] + dv * j;

                    for ( int k = 0; k < 4; k++ ) {
                        // create a dummy ip's
                        GaussPoint gp(iRule, 999, c [ k ], 1.0, _PlaneStress);

                        // compute displacements at gp
                        se->computeNMatrixAt(N, & gp);

                        // get local code numbers corresponding to ir
                        se->giveIntegrationElementLocalCodeNumbers(lc, elem, gp.giveIntegrationRule());
                        ur.resize( N.giveNumberOfColumns() );
                        for ( int n = 1; n <= lc.giveSize(); n++ ) {
                            ur.at(n) = u.at( lc.at(n) );
                        }

                        // interpolate displacements
                        d.beProductOf(N, ur);

                        interp->local2global( cg [ k ], c [ k ], FEIIGAElementGeometryWrapper( elem, iRule->giveKnotSpan() ) );
                        p [ k ].x = ( FPNum ) ( cg [ k ].at(1) + d.at(1) * defScale );
                        p [ k ].y = ( FPNum ) ( cg [ k ].at(2) + d.at(2) * defScale );
                        p [ k ].z = 0.;
                    }

                    auto go = CreateQuad3D(p);
                    EGWithMaskChangeAttributes(WIDTH_MASK | FILL_MASK | COLOR_MASK | EDGE_COLOR_MASK | EDGE_FLAG_MASK | LAYER_MASK, go);
                    EGAttachObject(go, ( EObjectP ) elem);
                    EMAddGraphicsToModel(ESIModel(), go);
                }
            }
        }                 // end loop over knot spans (irules)
    } else if ( nsd == 3 ) {
        FloatArray c [ 8 ], cg [ 8 ];

        for ( int j = 0; j < 8; j++ ) {
            c [ j ].resize(3);
            cg [ j ].resize(3);
        }

        // loop over individual integration rules (i.e., knot spans)
        for ( int ir = 0; ir < elem->giveNumberOfIntegrationRules(); ir++ ) {
            IntegrationRule *iRule = elem->giveIntegrationRule(ir);
            const IntArray *span = iRule->giveKnotSpan();
            // divide span locally to get finer geometry rep.
            double du = ( knotVector [ 0 ] [ span->at(1) + 1 ] - knotVector [ 0 ] [ span->at(1) ] ) / nseg;
            double dv = ( knotVector [ 1 ] [ span->at(2) + 1 ] - knotVector [ 1 ] [ span->at(2) ] ) / nseg;
            double dt = ( knotVector [ 2 ] [ span->at(3) + 1 ] - knotVector [ 2 ] [ span->at(3) ] ) / nseg;
            for ( int i = 1; i <= nseg; i++ ) {
                for ( int j = 1; j <= nseg; j++ ) {
                    for ( int k = 1; k <= nseg; k++ ) {
                        c [ 0 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * ( i - 1 );
                        c [ 0 ].at(2) = knotVector [ 1 ] [ span->at(2) ] + dv * ( j - 1 );
                        c [ 0 ].at(3) = knotVector [ 2 ] [ span->at(3) ] + dt * ( k - 1 );
                        c [ 1 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * i;
                        c [ 1 ].at(2) = knotVector [ 1 ] [ span->at(2) ] + dv * ( j - 1 );
                        c [ 1 ].at(3) = knotVector [ 2 ] [ span->at(3) ] + dt * ( k - 1 );
                        c [ 2 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * i;
                        c [ 2 ].at(2) = knotVector [ 1 ] [ span->at(2) ] + dv * j;
                        c [ 2 ].at(3) = knotVector [ 2 ] [ span->at(3) ] + dt * ( k - 1 );
                        c [ 3 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * ( i - 1 );
                        c [ 3 ].at(2) = knotVector [ 1 ] [ span->at(2) ] + dv * j;
                        c [ 3 ].at(3) = knotVector [ 2 ] [ span->at(3) ] + dt * ( k - 1 );
                        c [ 4 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * ( i - 1 );
                        c [ 4 ].at(2) = knotVector [ 1 ] [ span->at(2) ] + dv * ( j - 1 );
                        c [ 4 ].at(3) = knotVector [ 2 ] [ span->at(3) ] + dt * k;
                        c [ 5 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * i;
                        c [ 5 ].at(2) = knotVector [ 1 ] [ span->at(2) ] + dv * ( j - 1 );
                        c [ 5 ].at(3) = knotVector [ 2 ] [ span->at(3) ] + dt * k;
                        c [ 6 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * i;
                        c [ 6 ].at(2) = knotVector [ 1 ] [ span->at(2) ] + dv * j;
                        c [ 6 ].at(3) = knotVector [ 2 ] [ span->at(3) ] + dt * k;
                        c [ 7 ].at(1) = knotVector [ 0 ] [ span->at(1) ] + du * ( i - 1 );
                        c [ 7 ].at(2) = knotVector [ 1 ] [ span->at(2) ] + dv * j;
                        c [ 7 ].at(3) = knotVector [ 2 ] [ span->at(3) ] + dt * k;

                        for ( int m = 0; m < 8; m++ ) {
                            // create a dummy ip's
                            GaussPoint gp(iRule, 999, c [ m ], 1.0, _3dMat);

                            // compute displacements at gp
                            se->computeNMatrixAt(N, & gp);

                            // get local code numbers corresponding to ir
                            se->giveIntegrationElementLocalCodeNumbers(lc, elem, gp.giveIntegrationRule());
                            ur.resize( N.giveNumberOfColumns() );
                            for ( int n = 1; n <= lc.giveSize(); n++ ) {
                                ur.at(n) = u.at( lc.at(n) );
                            }

                            // interpolate displacements
                            d.beProductOf(N, ur);

                            interp->local2global( cg [ m ], c [ m ], FEIIGAElementGeometryWrapper( elem, iRule->giveKnotSpan() ) );
                            p [ m ].x = ( FPNum ) ( cg [ m ].at(1) + d.at(1) * defScale );
                            p [ m ].y = ( FPNum ) ( cg [ m ].at(2) + d.at(2) * defScale );
                            p [ m ].z = ( FPNum ) ( cg [ m ].at(3) + d.at(3) * defScale );
                        }

                        auto go = CreateHexahedron(p);
                        EGWithMaskChangeAttributes(WIDTH_MASK | FILL_MASK | COLOR_MASK | EDGE_COLOR_MASK | EDGE_FLAG_MASK | LAYER_MASK, go);
                        EGAttachObject(go, ( EObjectP ) elem);
                        EMAddGraphicsToModel(ESIModel(), go);
                    }
                }
            }
        }                 // end loop over knot spans (irules)
    } else {
        OOFEM_ERROR("not implemented for nsd = %d", nsd);
    }
}




#endif
} // end namespace oofem
