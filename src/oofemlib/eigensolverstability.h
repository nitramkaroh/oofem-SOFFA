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

#ifndef eigensolverstability_h
#define eigensolverstability_h

#include "eigensolver.h"
#include "bifurcationinterface.h"

#define _IFT_EigenSolverStability_Name "eigenstability"

namespace oofem {
/**
 * Solves with sparse LU and supports stability checks of symmetric tangents.
 */
class OOFEM_EXPORT EigenSolverStability : public EigenSolver, public BifurcationInterface
{
public:
    /**
     * Constructor.
     * @param d Domain which solver belongs to.
     * @param m Engineering model which solver belongs to.
     */
    EigenSolverStability( Domain *d, EngngModel *m );

    ConvergedReason solve( SparseMtrx &A, FloatArray &b, FloatArray &x ) override;

    bool checkPD( SparseMtrx &A ) override;
    bool CholeskyUpdate( SparseMtrx &A, FloatArray &b, FloatArray &x ) override;
    const char *giveClassName() const override { return "EigenSolverStability"; }
    LinSystSolverType giveLinSystSolverType() const override { return ST_EigenStability; }

    /// Eigenpair of the eigenvalue closest to zero, for continuation near a critical point.
    int computeEigenValuesVectors( SparseMtrx &Ag, FloatArray &evaluesFA, FloatMatrix &evectorsFM ) override;
    /// Smallest algebraic eigenvalue, for detecting negative directions.
    int computeEigenValues( SparseMtrx &Ag, FloatArray &evaluesFA ) override;
    bool canCholeskyBifurcation() override { return true; }
    bool canComputeEigenVectors() override { return true; }
};
} // end namespace oofem
#endif // eigensolverstability_h
