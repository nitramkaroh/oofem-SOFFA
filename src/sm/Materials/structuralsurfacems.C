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

#include "sm/Materials/structuralsurfacems.h"
#include "sm/Materials/structuralmaterial.h"
#include "datastream.h"
#include "contextioerr.h"
#include "gausspoint.h"
#include "iga/iga.h"
#include "tensor/tensor1.h"
#include "tensor/tensor2.h"

namespace oofem {
namespace {
// Negative, so it cannot be confused with the legacy first array size (grad F: 0 or 27).
constexpr int surfaceContextMarker = -20261125;
constexpr int surfaceContextVersion = 1;
}

StructuralSurfaceMaterialStatus ::StructuralSurfaceMaterialStatus( GaussPoint *g ) :
    StructuralMaterialStatus( g )
{
    // Surface identity in the frame with the normal as the third axis, which all Lagrange
    // surface elements (NLStructuralSurfaceElement, 2D and 3D) use for F
    // (StructuralMaterialStatus has already set F = diag(1, 1, 1) for nlgeo 1)
    FVector.resize( 9 );
    FVector.zero();
    FVector.at( 1 ) = FVector.at( 2 ) = 1.;

    if ( IGAElement *el = dynamic_cast<IGAElement *>( gp->giveElement() ) ) {
        // IGA surfaces work in the global frame: I - N x N of the reference normal
        FloatArray normal = el->giveNormal( g );
        FloatArrayF<3> vN( normal );
        Tensor1_3d N( vN );
        Tensor2_3d Is;
        FloatArrayF<9> vI = { 1., 1., 1., 0., 0., 0., 0., 0., 0. };
        Tensor2_3d Identity3d( vI );

        Is( i_3, j_3 ) = Identity3d( i_3, j_3 ) - N( i_3 ) * N( j_3 );
        FVector          = Is.to_voigt_form();
    }
    tempFVector = FVector;
    KVector.resize( 9 );
    tempKVector = KVector;

    // Empty gradients mark a fresh status. The surface evaluator supplies the reference
    // gradients before the first tangent; on a curved surface they are not zero.
}


void StructuralSurfaceMaterialStatus ::updateYourself( TimeStep *tStep )
// Performs end-of-step updates.
{
    StructuralMaterialStatus ::updateYourself( tStep );
    CVector = tempCVector;
    KVector = tempKVector;
    GVector = tempGVector;
    dIVector = tempdIVector;
}


void StructuralSurfaceMaterialStatus ::initTempStatus()
//
// initialize record at the begining of new load step
//
{
    StructuralMaterialStatus ::initTempStatus();

    // reset temp vars.
    tempCVector = CVector;
    tempKVector = KVector;
    tempGVector = GVector;
    tempdIVector = dIVector;
}


void StructuralSurfaceMaterialStatus::saveContext( DataStream &stream, ContextMode mode )
{
    StructuralMaterialStatus::saveContext( stream, mode );
    // The base status stores strain/stress only. Surface tangents also need the committed F,
    // and P/C are needed for reactions/output before another constitutive evaluation.
    if ( !stream.write( surfaceContextMarker ) || !stream.write( surfaceContextVersion ) ) {
        THROW_CIOERR( CIO_IOERR );
    }
    for ( const FloatArray *value : { &FVector, &PVector, &CVector, &GVector, &KVector, &dIVector } ) {
        contextIOResultType result = value->storeYourself( stream );
        if ( result != CIO_OK ) {
            THROW_CIOERR( result );
        }
    }
}


void StructuralSurfaceMaterialStatus::restoreContext( DataStream &stream, ContextMode mode )
{
    StructuralMaterialStatus::restoreContext( stream, mode );
    int marker;
    if ( !stream.read( marker ) ) {
        THROW_CIOERR( CIO_IOERR );
    }
    if ( marker == surfaceContextMarker ) {
        int version;
        if ( !stream.read( version ) ) {
            THROW_CIOERR( CIO_IOERR );
        }
        if ( version != surfaceContextVersion ) {
            THROW_CIOERR( CIO_BADVERSION );
        }
        for ( FloatArray *value : { &FVector, &PVector, &CVector, &GVector, &KVector, &dIVector } ) {
            contextIOResultType result = value->restoreYourself( stream );
            if ( result != CIO_OK ) {
                THROW_CIOERR( result );
            }
        }
    } else {
        // Legacy contexts contained grad F, K and grad I only. The first array size was
        // already read as marker. Preserve their readability; F/P/C were never stored,
        // so those contexts still require a constitutive update before a tangent/output.
        if ( marker != 0 && marker != 27 ) {
            THROW_CIOERR( CIO_BADVERSION );
        }
        GVector.resize( marker );
        if ( marker && !stream.read( GVector.givePointer(), marker ) ) {
            THROW_CIOERR( CIO_IOERR );
        }
        for ( FloatArray *value : { &KVector, &dIVector } ) {
            contextIOResultType result = value->restoreYourself( stream );
            if ( result != CIO_OK ) {
                THROW_CIOERR( result );
            }
        }
    }
    // A checkpoint contains the committed state, never an uncommitted iteration.
    this->initTempStatus();
}


void StructuralSurfaceMaterialStatus::printOutputAt( FILE *file, TimeStep *tStep ) const
{
    // Surface elements store all nine components in their constitutive frame, including IGA
    // elements, which do not derive from NLStructuralElement.
    MaterialStatus::printOutputAt( file, tStep );
    fprintf( file, "  F " );
    for ( double value : FVector ) {
        fprintf( file, " %+.4e", value );
    }
    fprintf( file, "\n  P" );
    for ( double value : PVector ) {
        fprintf( file, " %+.4e", value );
    }
    fprintf( file, "\n" );
}


void StructuralSurfaceMaterialStatus ::copyStateVariables( const MaterialStatus &iStatus )
{
    StructuralMaterialStatus ::copyStateVariables(iStatus );

    const StructuralSurfaceMaterialStatus &structStatus = static_cast<const StructuralSurfaceMaterialStatus &>( iStatus );

    KVector     = structStatus.giveKVector();
    tempKVector = structStatus.giveTempKVector();

    GVector     = structStatus.giveGVector();
    tempGVector = structStatus.giveTempGVector();

    dIVector     = structStatus.givedIVector();
    tempdIVector = structStatus.giveTempdIVector();
}

} // end namespace oofem
