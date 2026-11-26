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

#include "eigensolver.h"
#include "eigenmtrx.h"

#include "classfactory.h"
#include "error.h"
#include "floatarray.h"
#include "inputrecord.h"

#include <Eigen/SparseCholesky>
#include <Eigen/SparseLU>
#include <Eigen/SparseQR>

#include <cmath>
#include <type_traits>

namespace oofem {
REGISTER_SparseLinSolver( EigenSolver, ST_Eigen );

namespace {
using SparseMatrix = Eigen::SparseMatrix<double>;
using SparseQR = Eigen::SparseQR<SparseMatrix, Eigen::COLAMDOrdering<int>>;

template <typename Factorization>
const char *solveWithFactorization( const SparseMatrix &matrix, const Eigen::Map<const Eigen::VectorXd> &rhs,
                                    Eigen::VectorXd &solution )
{
    Factorization factorization( matrix );
    if ( factorization.info() != Eigen::Success ) {
        return "factorization failed";
    }
    if constexpr ( std::is_same_v<Factorization, SparseQR> ) {
        if ( factorization.rank() != matrix.cols() ) {
            return "rank-deficient matrix";
        }
    }

    solution = factorization.solve( rhs );
    if ( factorization.info() != Eigen::Success || !solution.allFinite() ) {
        return "solve failed or returned non-finite values";
    }
    return nullptr;
}

bool hasSmallResidual( const SparseMatrix &matrix, const Eigen::Map<const Eigen::VectorXd> &rhs,
                       const Eigen::VectorXd &solution )
{
    // Use the full assembled operator, including the triangle ignored by LLT and LDLT.
    // Scale each row separately so a large equation cannot hide an error in a smaller one.
    const Eigen::VectorXd residual = matrix * solution - rhs;
    const Eigen::VectorXd actionScale = matrix.cwiseAbs() * solution.cwiseAbs();
    if ( !residual.allFinite() || !actionScale.allFinite() ) {
        return false;
    }
    constexpr double tolerance = 1.e-10;
    for ( Eigen::Index i = 0; i < residual.size(); ++i ) {
        const double allowedResidual = tolerance * actionScale[i] + tolerance * std::abs( rhs[i] );
        if ( std::abs( residual[i] ) > allowedResidual ) {
            return false;
        }
    }
    return true;
}
} // namespace

EigenSolver ::EigenSolver( Domain *d, EngngModel *m ) :
    SparseLinearSystemNM( d, m )
{}

EigenSolver ::~EigenSolver() = default;

void EigenSolver ::initializeFrom( InputRecord &ir )
{
    IR_GIVE_OPTIONAL_FIELD( ir, method, _IFT_EigenSolver_eigenmethod );
}

ConvergedReason EigenSolver ::solve( SparseMtrx &A, FloatArray &b, FloatArray &x )
{
    const auto *eigenMatrix = dynamic_cast<const EigenMtrx *>( &A );
    if ( !eigenMatrix ) {
        OOFEM_ERROR( "EigenSolver requires an EigenMtrx, got %s", A.giveClassName() );
    }

    const SparseMatrix &matrix = eigenMatrix->giveMatrix();
    const int neqs = b.giveSize();
    if ( matrix.rows() != neqs || matrix.cols() != neqs ) {
        OOFEM_ERROR( "EigenSolver requires a square matrix matching the right-hand side size (%d)", neqs );
    }
    if ( neqs == 0 ) {
        x.clear();
        return CR_CONVERGED;
    }

    const Eigen::Map<const Eigen::VectorXd> rhs( b.givePointer(), neqs );
    const Eigen::Map<const Eigen::VectorXd> entries( matrix.valuePtr(), matrix.nonZeros() );
    if ( !rhs.allFinite() || !entries.allFinite() ) {
        OOFEM_WARNING( "EigenSolver (%s): non-finite matrix or right-hand side", method.c_str() );
        return CR_FAILED;
    }

    Eigen::VectorXd solution;
    const char *failure = nullptr;
    if ( method == "llt" ) {
        failure = solveWithFactorization<Eigen::SimplicialLLT<SparseMatrix>>( matrix, rhs, solution );
    } else if ( method == "ldlt" ) {
        failure = solveWithFactorization<Eigen::SimplicialLDLT<SparseMatrix>>( matrix, rhs, solution );
    } else if ( method == "lu" ) {
        failure = solveWithFactorization<Eigen::SparseLU<SparseMatrix>>( matrix, rhs, solution );
    } else if ( method == "qr" ) {
        failure = solveWithFactorization<SparseQR>( matrix, rhs, solution );
    } else {
        OOFEM_ERROR( "unknown eigenmethod '%s', use one of: llt, ldlt, lu, qr", method.c_str() );
    }

    if ( failure ) {
        OOFEM_WARNING( "EigenSolver (%s): %s", method.c_str(), failure );
        return CR_FAILED;
    }
    if ( !hasSmallResidual( matrix, rhs, solution ) ) {
        OOFEM_WARNING( "EigenSolver (%s): the solution does not satisfy the assembled system", method.c_str() );
        return CR_FAILED;
    }

    x = FloatArray( solution.begin(), solution.end() );
    return CR_CONVERGED;
}

} // end namespace oofem
