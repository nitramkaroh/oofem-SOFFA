#include "eigenmtrx.h"
#include "eigensolverstability.h"

#include <cmath>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <utility>

using namespace oofem;

namespace {
void require( bool condition, const char *message )
{
    if ( !condition ) {
        throw std::runtime_error( message );
    }
}

EigenMtrx diagonal( std::initializer_list<double> values )
{
    Eigen::SparseMatrix<double> matrix( values.size(), values.size() );
    int row = 0;
    for ( double value : values ) {
        matrix.insert( row, row ) = value;
        ++row;
    }
    return EigenMtrx( std::move( matrix ) );
}

void checkSpectrum( EigenSolverStability &solver, EigenMtrx &matrix, double smallest, double closest )
{
    FloatArray values;
    FloatMatrix vectors;
    require( solver.computeEigenValues( matrix, values ) == 1 && std::abs( values[0] - smallest ) < 1e-8,
             "Wrong smallest algebraic eigenvalue" );
    require( solver.computeEigenValuesVectors( matrix, values, vectors ) == 1 && std::abs( values[0] - closest ) < 1e-8,
             "Wrong eigenvalue closest to zero" );
    FloatArray mode, action;
    vectors.copyColumn( mode, 1 );
    matrix.times( mode, action );
    action.add( -values[0], mode );
    require( action.computeNorm() < 1e-8, "Returned eigenvector fails the eigenproblem" );
}
} // namespace

int main()
{
    try {
        EigenSolver solver( nullptr, nullptr );
        EigenSolverStability stability( nullptr, nullptr );

        auto small = diagonal( { 1., 10., 100. } );
        checkSpectrum( stability, small, 1., 1. );
        EigenMtrx large( 40 );
        for ( int row = 1; row <= 40; ++row ) {
            large.at( row, row ) = 1. + row;
        }
        large.at( 1, 1 ) = -50.;
        large.at( 2, 2 ) = -0.5;
        large.at( 3, 3 ) = 0.25;
        checkSpectrum( stability, large, -50., 0.25 );
        large.at( 3, 3 ) = 0.;
        checkSpectrum( stability, large, -50., 0. );

        EigenMtrx zeroPivot( 2 );
        zeroPivot.at( 1, 2 ) = zeroPivot.at( 2, 1 ) = 1.;
        require( !stability.checkPD( zeroPivot ) && !stability.givePDInertiaComplete(),
                 "A zero pivot must be reported as incomplete inertia" );
        auto indefinite = diagonal( { -2., 4. } );
        require( !stability.checkPD( indefinite ) && stability.givePDInertiaComplete() && stability.giveNumNegPivots() == 1,
                 "Wrong inertia for a symmetric indefinite matrix" );
        FloatArray rhs{ 1., 1. }, solution{ -7. };
        require( stability.CholeskyUpdate( indefinite, rhs, solution )
                 && std::abs( solution[0] - 0.5 ) < 1e-14 && std::abs( solution[1] - 0.25 ) < 1e-14,
                 "Wrong solution with absolute LDL^T pivots" );
        require( !stability.checkPD( indefinite ) && stability.giveNumNegPivots() == 1,
                 "The Cholesky update modified the cached inertia" );

        auto singular = diagonal( { 1., 0. } );
        require( stability.solve( singular, rhs, solution ) == CR_FAILED
                 && std::abs( solution[0] - 0.5 ) < 1e-14 && std::abs( solution[1] - 0.25 ) < 1e-14,
                 "The stability solver failed to propagate a failed linear solve" );
        auto asymmetric = diagonal( { 3., 4. } );
        asymmetric.at( 1, 2 ) = 1.;
        require( solver.solve( asymmetric, rhs, solution ) == CR_FAILED,
                 "LLT accepted a solution with a residual in the assembled system" );
        solver.setMethod( "lu" );
        require( solver.solve( asymmetric, rhs, solution ) == CR_CONVERGED
                 && std::abs( solution[0] - 0.25 ) < 1e-14 && std::abs( solution[1] - 0.25 ) < 1e-14,
                 "LU failed on the same asymmetric tangent" );

        FloatArray values{ 5. };
        FloatMatrix eigenvectors( 1, 1 );
        require( stability.computeEigenValuesVectors( asymmetric, values, eigenvectors ) == 0
                 && values.giveSize() == 0 && eigenvectors.giveNumberOfColumns() == 0,
                 "Failed spectral solve left an obsolete mode available" );
        require( !stability.checkPD( asymmetric ) && !stability.givePDInertiaComplete(),
                 "The stability solver classified an asymmetric tangent" );
        auto nonfinite = diagonal( { 1., std::numeric_limits<double>::infinity() } );
        require( stability.computeEigenValues( nonfinite, values ) == 0 && values.giveSize() == 0,
                 "The spectral solver accepted an infinite stiffness" );
        return 0;
    } catch ( const std::exception &error ) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
