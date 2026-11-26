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

#include "eigensolverstability.h"
#include "classfactory.h"
#include "eigenmtrx.h"
#include "error.h"

#include <Eigen/Eigenvalues>
#include <include/Spectra/SymEigsSolver.h>
#include <include/Spectra/SymEigsShiftSolver.h>
#include <include/Spectra/MatOp/SparseSymMatProd.h>
#include <include/Spectra/MatOp/SparseSymShiftSolve.h>

#include <algorithm>
#include <cmath>
#include <exception>
#include <stdexcept>
#include <utility>

namespace oofem {
REGISTER_SparseLinSolver( EigenSolverStability, ST_EigenStability );

namespace {
using SparseMatrix = Eigen::SparseMatrix<double>;

EigenMtrx &requireEigenMatrix( SparseMtrx &matrix )
{
    auto *eigenMatrix = dynamic_cast<EigenMtrx *>( &matrix );
    if ( !eigenMatrix ) {
        OOFEM_ERROR( "Eigen stability requires an EigenMtrx, got %s", matrix.giveClassName() );
    }
    return *eigenMatrix;
}

// Eigen's self-adjoint routines read only the lower triangle. Check the assembled
// tangent first so they cannot silently replace an unsymmetric operator.
bool symmetricMatrixScale( const SparseMatrix &matrix, double &scale )
{
    scale = 0.;
    if ( matrix.rows() != matrix.cols() ) {
        return false;
    }
    for ( Eigen::Index outer = 0; outer < matrix.outerSize(); ++outer ) {
        for ( SparseMatrix::InnerIterator entry( matrix, outer ); entry; ++entry ) {
            if ( !std::isfinite( entry.value() ) ) {
                return false;
            }
            scale = std::max( scale, std::abs( entry.value() ) );
        }
    }
    const double tolerance = 1e-12 * scale;
    for ( Eigen::Index outer = 0; outer < matrix.outerSize(); ++outer ) {
        for ( SparseMatrix::InnerIterator entry( matrix, outer ); entry; ++entry ) {
            if ( std::abs( entry.value() - matrix.coeff( entry.col(), entry.row() ) ) > tolerance ) {
                return false;
            }
        }
    }
    return true;
}

template<class MakeSolver>
bool findSpectraPair( int size, int ncv, Spectra::SortRule selection, MakeSolver makeSolver,
                     double &value, Eigen::VectorXd &mode )
{
    ncv = std::min( ncv, size );
    for ( int trial = 0; trial < 5; ++trial ) {
        auto eigensolver = makeSolver( ncv );
        eigensolver.init();
        if ( eigensolver.compute( selection ) == 1 && eigensolver.info() == Spectra::CompInfo::Successful ) {
            value = eigensolver.eigenvalues()[0];
            mode = eigensolver.eigenvectors( 1 ).col( 0 );
            return true;
        }
        if ( ncv == size ) {
            break; // Spectra starts from the same vector on each retry.
        }
        ncv += std::min( ncv, size - ncv );
    }
    return false;
}

bool findEigenpair( const SparseMatrix &matrix, bool nearestZero, double scale,
                    double &value, Eigen::VectorXd &mode )
{
    const int size = static_cast<int>( matrix.rows() );
    if ( scale == 0. ) {
        value = 0.;
        mode = Eigen::VectorXd::Unit( size, 0 );
        return true;
    }
    if ( size <= 32 ) {
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver;
        solver.compute( Eigen::MatrixXd( matrix ) );
        if ( solver.info() != Eigen::Success ) {
            return false;
        }
        Eigen::Index index = 0; // Eigen returns algebraically sorted eigenvalues.
        if ( nearestZero ) {
            solver.eigenvalues().cwiseAbs().minCoeff( &index );
        }
        value = solver.eigenvalues()[index];
        mode = solver.eigenvectors().col( index );
        return true;
    }
    if ( nearestZero ) {
        try {
            using ShiftSolve = Spectra::SparseSymShiftSolve<double>;
            ShiftSolve op( matrix );
            // For shift zero, nu = 1/lambda. Largest |nu| selects the mode
            // closest to zero in the original spectrum, on either side.
            if ( findSpectraPair( size, 200, Spectra::SortRule::LargestMagn,
                                 [&op]( int ncv ) { return Spectra::SymEigsShiftSolver<ShiftSolve>( op, 1, ncv, 0. ); },
                                 value, mode ) ) {
                return true;
            }
        } catch ( const std::invalid_argument & ) {
            // A singular tangent has no inverse at shift zero. Try the
            // original symmetric operator, which also contains the nullspace.
        }
    }
    using MatProd = Spectra::SparseSymMatProd<double>;
    MatProd op( matrix );
    return findSpectraPair( size, nearestZero ? 200 : 30,
                           nearestZero ? Spectra::SortRule::SmallestMagn : Spectra::SortRule::SmallestAlge,
                           [&op]( int ncv ) { return Spectra::SymEigsSolver<MatProd>( op, 1, ncv ); },
                           value, mode );
}

int computeEigenpair( SparseMtrx &matrix, FloatArray &values, FloatMatrix *vectors )
{
    values.clear();
    if ( vectors ) {
        vectors->clear();
    }
    const SparseMatrix &tangent = requireEigenMatrix( matrix ).giveMatrix();
    double scale = 0.;
    if ( !symmetricMatrixScale( tangent, scale ) ) {
        OOFEM_WARNING( "Eigen stability requires a finite symmetric tangent" );
        return 0;
    }
    if ( tangent.rows() == 0 ) {
        return 0;
    }
    try {
        double value = 0.;
        Eigen::VectorXd mode;
        if ( findEigenpair( tangent, vectors != nullptr, scale, value, mode )
             && std::isfinite( value ) && mode.allFinite() && mode.norm() > 0. ) {
            const Eigen::VectorXd residual = tangent * mode - value * mode;
            if ( residual.allFinite() && residual.lpNorm<Eigen::Infinity>() <= 1e-8 * scale ) {
                values = { value };
                if ( vectors ) {
                    vectors->resize( static_cast<int>( mode.size() ), 1 );
                    for ( Eigen::Index row = 0; row < mode.size(); ++row ) {
                        (*vectors)( row, 0 ) = mode[row];
                    }
                }
                return 1;
            }
        }
        OOFEM_WARNING( "Eigen stability could not find an eigenpair with a small residual" );
    } catch ( const std::exception &error ) {
        OOFEM_WARNING( "Eigen stability eigenpair computation failed: %s", error.what() );
    }
    return 0;
}
} // namespace

EigenSolverStability::EigenSolverStability( Domain *d, EngngModel *m ) :
    EigenSolver( d, m )
{}

ConvergedReason EigenSolverStability::solve( SparseMtrx &A, FloatArray &b, FloatArray &x )
{
    // The tangent may be indefinite even when checking a converged trajectory.
    this->setMethod( "lu" );
    FloatArray solution;
    const ConvergedReason result = EigenSolver::solve( A, b, solution );
    if ( result != CR_CONVERGED ) {
        return result;
    }
    if ( !this->performBifurcation( A, b, solution ) ) {
        return CR_FAILED;
    }
    x = std::move( solution );
    return CR_CONVERGED;
}

bool EigenSolverStability::checkPD( SparseMtrx &A )
{
    auto &matrix = requireEigenMatrix( A );
    const int size = matrix.giveNumberOfRows();
    double scale = 0.;
    if ( !symmetricMatrixScale( matrix.giveMatrix(), scale ) ) {
        OOFEM_WARNING( "Eigen stability requires a finite symmetric tangent" );
        this->storePDStatus( false, 0, 0., size, false );
        return false;
    }
    double minPivot = 0.;
    int numNegative = 0;
    const bool complete = size == 0 || matrix.giveLDLTFactorization().giveInertia( minPivot, numNegative );
    if ( !complete ) {
        OOFEM_WARNING( "LDL^T broke down for the stability tangent (size %d); its inertia is incomplete", size );
    }
    const bool isPD = complete && numNegative == 0;
    this->storePDStatus( isPD, numNegative, minPivot, size, complete );
    return isPD;
}

int EigenSolverStability::computeEigenValues( SparseMtrx &matrix, FloatArray &values )
{
    return computeEigenpair( matrix, values, nullptr );
}

int EigenSolverStability::computeEigenValuesVectors( SparseMtrx &matrix, FloatArray &values, FloatMatrix &vectors )
{
    return computeEigenpair( matrix, values, &vectors );
}

bool EigenSolverStability::CholeskyUpdate( SparseMtrx &A, FloatArray &b, FloatArray &x )
{
    auto &matrix = requireEigenMatrix( A );
    if ( matrix.giveNumberOfRows() == 0 ) {
        x.clear();
        return true;
    }
    double scale = 0.;
    if ( b.giveSize() != matrix.giveNumberOfRows() || !symmetricMatrixScale( matrix.giveMatrix(), scale ) ) {
        OOFEM_WARNING( "Cholesky update requires a finite symmetric tangent and matching right-hand side" );
        return false;
    }
    auto &factorization = matrix.giveLDLTFactorization();
    double minPivot = 0.;
    int numNegative = 0;
    if ( !factorization.giveInertia( minPivot, numNegative ) ) {
        OOFEM_WARNING( "Cholesky update failed because the LDL^T factorization is incomplete" );
        return false;
    }

    // Solve with |D| without altering the cached factorization or its inertia.
    const Eigen::Map<const Eigen::VectorXd> rhs( b.givePointer(), b.giveSize() );
    const Eigen::VectorXd solution = factorization.solveWithAbsolutePivots( rhs );
    if ( !solution.allFinite() ) {
        OOFEM_WARNING( "Cholesky update produced a non-finite solution" );
        return false;
    }
    x = FloatArray( solution.begin(), solution.end() );
    return true;
}
} // end namespace oofem
