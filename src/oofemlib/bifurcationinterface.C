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

#include "bifurcationinterface.h"
#include "convergenceexception.h"
#include "error.h"

#include <algorithm>
#include <cmath>

namespace oofem {

void BifurcationInterface::printPDStatus( FILE *outputStream ) const
{
    if ( !this->pdCheckPerformed ) {
        return; // no converged solution has been checked in this step
    }

    if ( this->pdInertiaComplete ) {
        const char *verdict = this->pdLastResult ? "positive definite"
            : this->pdNumNegPivots == this->pdMatrixSize ? "negative definite" : "INDEFINITE";
        fprintf( outputStream, "Stability of converged solution : %s\n", verdict );
        // A complete LDL^T gives the inertia by Sylvester's law. Report D separately.
        fprintf( outputStream, "  number of negative eigenvalues : %d\n", this->pdNumNegPivots );
        fprintf( outputStream, "  smallest diagonal pivot of D   : %+11.5e\n", this->pdMinPivot );
    } else {
        fprintf( outputStream, "Stability of converged solution : undetermined (inertia incomplete)\n" );
        fprintf( outputStream, "  negative pivots computed       : %d\n", this->pdNumNegPivots );
    }
    fprintf( outputStream, "  size of the checked matrix     : %d\n\n", this->pdMatrixSize );
}


void BifurcationInterface::setEigenValuesVectors( SparseMtrx &A, FloatArray &X )
{
    FloatArray values;
    FloatMatrix vectors;
    const int count = this->computeEigenValuesVectors( A, values, vectors );
    if ( count <= 0 || values.giveSize() != count || vectors.giveNumberOfColumns() != count
         || vectors.giveNumberOfRows() != A.giveNumberOfRows() || vectors.giveNumberOfRows() > X.giveSize() ) {
        this->eigenvalues.clear();
        this->evectors.clear();
        this->Xeigs.clear();
        throw ConvergenceException( "Could not compute an eigenmode for bifurcation" );
    }
    this->storeEigenValuesVectors( values, vectors, X );
}

bool BifurcationInterface::performBifurcation( SparseMtrx &A, FloatArray &b, FloatArray &x )
{
    if ( !this->bifurcation ) {
        return true;
    }
    if ( this->choleskyBif ) {
        return this->CholeskyUpdate( A, b, x );
    }
    if ( this->deflationBifurcation ) {
        if ( this->dx_Defl.giveSize() != x.giveSize() ) {
            OOFEM_WARNING( "Deflation displacement has the wrong size" );
            return false;
        }
        const double distance = this->dx_Defl.computeNorm();
        const double referenceNorm = this->x0_Defl.computeNorm();
        const double gamma = this->p / ( distance * distance + std::pow( distance, this->p + 2 ) / std::pow( referenceNorm, this->p ) );
        // Sherman-Morrison correction, simplified to avoid cancellation.
        const double denominator = 1. + gamma * this->dx_Defl.dotProduct( x );
        if ( denominator == 0. || !std::isfinite( denominator ) ) {
            OOFEM_WARNING( "Deflation correction has a singular denominator" );
            return false;
        }
        x.times( 1. / denominator );
    } else {
        const int column = this->evectors.giveNumberOfColumns();
        if ( column == 0 || this->evectors.giveNumberOfRows() != x.giveSize() ) {
            OOFEM_WARNING( "No compatible eigenmode is available for bifurcation" );
            return false;
        }
        this->evectors.copyColumn( x, column );
        x.times( this->alpha );
    }
    if ( !std::all_of( x.begin(), x.end(), []( double value ) { return std::isfinite( value ); } ) ) {
        OOFEM_WARNING( "Bifurcation correction is not finite" );
        return false;
    }
    if ( !this->deflationBifurcation ) {
        this->setBifurcation( false ); // The eigenmode perturbation is applied once.
    }
    return true;
}

void BifurcationInterface::storeEigenValuesVectors( FloatArray &evaluesFA, FloatMatrix &evectorsFM, FloatArray &Xeigs )
{
    this->eigenvalues = evaluesFA;
    this->evectors    = evectorsFM;
    this->Xeigs       = Xeigs;

    // For the legacy condensation path the eliminated pressure DOFs are last.
    if ( this->evectors.giveNumberOfRows() < Xeigs.giveSize() ) {
        this->evectors.resizeWithData( Xeigs.giveSize(), evectorsFM.giveNumberOfColumns() );
    }
}

} // namespace oofem
