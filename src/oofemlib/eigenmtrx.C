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


#include "eigenmtrx.h"
#include "classfactory.h"
#include "engngm.h"
#include "floatarray.h"
#include "floatmatrix.h"

#include <algorithm>
#include <fstream>
#include <iostream>
#include <utility>

namespace oofem {
REGISTER_SparseMtrx( EigenMtrx, SMT_EigenMtrx );

EigenMtrx::EigenMtrx( int n ) :
    SparseMtrx( n, n ),
    EigMat( n, n )
{}

EigenMtrx::EigenMtrx( Eigen::SparseMatrix<double> matrix ) :
    SparseMtrx( (int)matrix.rows(), (int)matrix.cols() ),
    EigMat( std::move( matrix ) )
{
    EigMat.makeCompressed();
    this->version = 1;
}

EigenMtrx::EigenMtrx( const EigenMtrx &other ) :
    SparseMtrx( other.giveNumberOfRows(), other.giveNumberOfColumns() ),
    EigMat( other.giveMatrix() )
{
    this->version = other.version;
}

std::unique_ptr<SparseMtrx> EigenMtrx::clone() const
{
    return std::make_unique<EigenMtrx>( *this );
}

int EigenMtrx::buildInternalStructure( EngngModel *eModel, int di, const UnknownNumberingScheme &s )
{
    int neq = eModel->giveNumberOfDomainEquations( di, s );
    EigMat.resize( neq, neq );
    this->nRows = this->nColumns = neq;
    this->triplets.clear();
    this->mutableEntryExposed = false;
    this->version++;
    return 1;
}

int EigenMtrx::assemble( const IntArray &loc, const FloatMatrix &mat )
{
    return this->assemble( loc, loc, mat );
}

int EigenMtrx::assemble( const IntArray &rloc, const IntArray &cloc, const FloatMatrix &mat )
{
    const int rows = mat.giveNumberOfRows(), cols = mat.giveNumberOfColumns();
    if ( rloc.giveSize() != rows || cloc.giveSize() != cols ) {
        OOFEM_ERROR( "location arrays do not match the %d x %d element matrix", rows, cols );
    }
    // Validate the equation numbers before appending any contributions.
    for ( int row : rloc ) {
        if ( row < 0 || row > this->nRows ) {
            OOFEM_ERROR( "assembly row %d out of range (0 to %d)", row, this->nRows );
        }
    }
    for ( int col : cloc ) {
        if ( col < 0 || col > this->nColumns ) {
            OOFEM_ERROR( "assembly column %d out of range (0 to %d)", col, this->nColumns );
        }
    }

    for ( int j = 0; j < cols; j++ ) {
        int col = cloc[j];
        if ( col == 0 ) {
            continue; // constrained DOF
        }
        for ( int i = 0; i < rows; i++ ) {
            int row = rloc[i];
            double value = mat( i, j );
            // Skip off-diagonal zeros, which are particularly frequent in IGA patch matrices.
            if ( row != 0 && ( value != 0. || row == col ) ) {
                this->triplets.emplace_back( row - 1, col - 1, value );
            }
        }
    }

    this->version++;
    return 1;
}

void EigenMtrx::zero()
{
    EigMat.setZero();
    this->triplets.clear();
    this->mutableEntryExposed = false;
    this->version++;
}

void EigenMtrx::checkBounds( int i, int j ) const
{
    if ( i < 1 || i > this->nRows || j < 1 || j > this->nColumns ) {
        OOFEM_ERROR( "entry (%d,%d) is outside the %d x %d matrix", i, j, this->nRows, this->nColumns );
    }
}

double &EigenMtrx::at( int i, int j )
{
    this->checkBounds( i, j );
    this->createMatrixFromTriplets();

    const int row = i - 1, col = j - 1;
    const int *outer = EigMat.outerIndexPtr();
    const int start = outer[col], end = outer[col + 1];
    const int *inner = EigMat.innerIndexPtr();
    if ( start == end || !std::binary_search( inner + start, inner + end, row ) ) {
        // Compress before taking the reference because compression can move an inserted entry.
        EigMat.insert( row, col ) = 0.;
        EigMat.makeCompressed();
    }

    this->mutableEntryExposed = true;
    this->version++;
    return EigMat.coeffRef( row, col );
}

double EigenMtrx::at( int i, int j ) const
{
    this->checkBounds( i, j );
    return this->giveMatrix().coeff( i - 1, j - 1 );
}

const Eigen::SparseMatrix<double> &EigenMtrx::giveMatrix() const
{
    this->createMatrixFromTriplets();
    return EigMat;
}

const SimplicialLDLTderived<Eigen::SparseMatrix<double> > &EigenMtrx::giveLDLTFactorization()
{
    if ( this->nRows != this->nColumns ) {
        OOFEM_ERROR( "LDL^T factorization requires a square matrix, got %d x %d", this->nRows, this->nColumns );
    }
    // A retained at() reference may change an entry after the version was recorded.
    if ( this->mutableEntryExposed || this->ldltVersion != this->version ) {
        this->ldltFactorization.compute( this->giveMatrix() );
        this->ldltVersion = this->version;
    }
    return this->ldltFactorization;
}

void EigenMtrx::times( double scale )
{
    this->createMatrixFromTriplets();
    this->EigMat *= scale;
    this->version++;
}

void EigenMtrx::times( const FloatArray &x, FloatArray &answer ) const
{
    if ( x.giveSize() != this->nColumns ) {
        OOFEM_ERROR( "dimension mismatch: matrix %d x %d, vector %d", this->nRows, this->nColumns, x.giveSize() );
    }

    Eigen::Map<const Eigen::VectorXd> values( x.givePointer(), x.giveSize() );
    Eigen::VectorXd product = this->giveMatrix() * values;
    answer = FloatArray( product.begin(), product.end() );
}

void EigenMtrx::createMatrixFromTriplets() const
{
    if ( this->triplets.empty() ) {
        return;
    }

    if ( this->EigMat.nonZeros() == 0 ) {
        this->EigMat.setFromTriplets( this->triplets.begin(), this->triplets.end() );
    } else {
        Eigen::SparseMatrix<double> contributions( this->nRows, this->nColumns );
        contributions.setFromTriplets( this->triplets.begin(), this->triplets.end() );
        this->EigMat += contributions;
    }
    this->EigMat.makeCompressed();
    this->triplets.clear();
}

void EigenMtrx::printYourself() const
{
    std::cout << this->giveMatrix() << std::endl;
}

std::unique_ptr<EigenMtrx> EigenMtrx::getBlock( int i, int j, int p, int q ) const
{
    if ( i < 1 || j < 1 || p < 0 || q < 0 || i - 1 > this->nRows || j - 1 > this->nColumns ||
         p > this->nRows - ( i - 1 ) || q > this->nColumns - ( j - 1 ) ) {
        OOFEM_ERROR( "block at (%d,%d) of size %d x %d is outside the %d x %d matrix",
                     i, j, p, q, this->nRows, this->nColumns );
    }
    Eigen::SparseMatrix<double> block = this->giveMatrix().block( i - 1, j - 1, p, q );
    return std::make_unique<EigenMtrx>( std::move( block ) );
}

Eigen::SparseMatrix<double> EigenMtrx::computeSchurComplement( int i ) const
{
    if ( this->nRows != this->nColumns ) {
        OOFEM_ERROR( "static condensation requires a square matrix, got %d x %d", this->nRows, this->nColumns );
    }
    if ( i < 1 || i - 1 > this->nRows ) {
        OOFEM_ERROR( "the condensed block starts outside the %d equations: %d", this->nRows, i );
    }

    const int uuSize = i - 1, ppSize = this->nRows - uuSize;
    const Eigen::SparseMatrix<double> &matrix = this->giveMatrix();
    Eigen::SparseMatrix<double> UU = matrix.topLeftCorner( uuSize, uuSize );
    if ( ppSize == 0 ) {
        return UU;
    }
    Eigen::SparseMatrix<double> PP = matrix.bottomRightCorner( ppSize, ppSize );
    Eigen::SparseMatrix<double> PU = matrix.bottomLeftCorner( ppSize, uuSize );
    Eigen::SparseMatrix<double> UP = matrix.topRightCorner( uuSize, ppSize );

    const Eigen::Map<const Eigen::VectorXd> entries( PP.valuePtr(), PP.nonZeros() );
    if ( !entries.allFinite() ) {
        OOFEM_ERROR( "non-finite block K_PP in equations %d to %d", i, this->nRows );
    }
    // Pivoted LU uses the entire block, including for nonsymmetric coupled tangents.
    Eigen::SparseLU<Eigen::SparseMatrix<double> > lu( PP );
    if ( lu.info() != Eigen::Success ) {
        OOFEM_ERROR( "cannot factorize the block K_PP of equations %d to %d", i, this->nRows );
    }
    if ( uuSize == 0 ) {
        return UU;
    }

    Eigen::SparseMatrix<double> solved = lu.solve( PU );
    Eigen::SparseMatrix<double> residual = PP * solved - PU;
    auto norm = []( const Eigen::SparseMatrix<double> &A ) {
        return Eigen::Map<const Eigen::VectorXd>( A.valuePtr(), A.nonZeros() ).stableNorm();
    };
    double error = norm( residual );
    double scale = std::max( norm( PU ), norm( PP ) * norm( solved ) );
    if ( lu.info() != Eigen::Success || !std::isfinite( error ) || error > 1.e-10 * scale ) {
        OOFEM_ERROR( "cannot solve with the block K_PP of equations %d to %d", i, this->nRows );
    }
    return UU - UP * solved;
}

std::unique_ptr<EigenMtrx> EigenMtrx::doStaticCondensation( int i ) const
{
    return std::make_unique<EigenMtrx>( this->computeSchurComplement( i ) );
}

void EigenMtrx::doStaticCondensationOwn( int i )
{
    this->EigMat = this->computeSchurComplement( i );
    this->EigMat.makeCompressed();
    this->nRows = this->nColumns = (int)this->EigMat.rows();
    this->triplets.clear();
    this->mutableEntryExposed = false;
    this->version++;
}

std::unique_ptr<EigenMtrx> EigenMtrx::doStaticCondensationLagrange( int i ) const
{
    if ( i < 1 ) {
        OOFEM_ERROR( "the multiplier block must start at a positive equation number, got %d", i );
    }
    return this->getBlock( 1, 1, i - 1, i - 1 );
}

std::unique_ptr<EigenMtrx> EigenMtrx::removeRowsAndColumns( const IntArray &indsToDelete ) const
{
    if ( this->nRows != this->nColumns ) {
        OOFEM_ERROR( "row and column removal requires a square matrix, got %d x %d", this->nRows, this->nColumns );
    }
    const Eigen::SparseMatrix<double> &matrix = this->giveMatrix();
    std::vector<int> indexMap( this->nRows, 0 );
    for ( int index : indsToDelete ) {
        if ( index < 1 || index > this->nRows ) {
            OOFEM_ERROR( "equation %d is outside the matrix", index );
        }
        indexMap[index - 1] = -1;
    }
    int newSize = 0;
    for ( int &index : indexMap ) {
        if ( index != -1 ) {
            index = newSize++;
        }
    }

    std::vector<Eigen::Triplet<double> > kept;
    kept.reserve( matrix.nonZeros() );
    for ( int col = 0; col < matrix.outerSize(); col++ ) {
        if ( indexMap[col] == -1 ) {
            continue;
        }
        for ( Eigen::SparseMatrix<double>::InnerIterator entry( matrix, col ); entry; ++entry ) {
            if ( indexMap[entry.row()] != -1 ) {
                kept.emplace_back( indexMap[entry.row()], indexMap[col], entry.value() );
            }
        }
    }

    Eigen::SparseMatrix<double> reduced( newSize, newSize );
    reduced.setFromTriplets( kept.begin(), kept.end() );
    return std::make_unique<EigenMtrx>( std::move( reduced ) );
}

void EigenMtrx::printToFile( const std::string &filename ) const
{
    std::ofstream file( filename );
    file << this->giveMatrix() << std::endl;
    if ( !file ) {
        OOFEM_ERROR( "cannot write matrix to '%s'", filename.c_str() );
    }
}

} // end namespace oofem
