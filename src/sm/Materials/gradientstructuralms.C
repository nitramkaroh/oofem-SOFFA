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

#include "sm/Materials/gradientstructuralms.h"

namespace oofem {
GradientStructuralMaterialStatus::GradientStructuralMaterialStatus( GaussPoint *g ) :
    StructuralMaterialStatus( g ), GVector(), tempGVector()
{
    GVector.resize( 27 );
    tempGVector = GVector;
}

GradientStructuralMaterialStatus::~GradientStructuralMaterialStatus()
{
}

void GradientStructuralMaterialStatus::initTempStatus()
{
    StructuralMaterialStatus::initTempStatus();
    // the iteration starts from the equilibrated grad F
    this->tempGVector = this->GVector;
}

void GradientStructuralMaterialStatus::updateYourself( TimeStep *tStep )
{
    StructuralMaterialStatus::updateYourself( tStep );
    this->GVector = this->tempGVector;
}

void GradientStructuralMaterialStatus::copyStateVariables( const MaterialStatus &iStatus )
{
    StructuralMaterialStatus::copyStateVariables( iStatus );

    const GradientStructuralMaterialStatus &structStatus = static_cast<const GradientStructuralMaterialStatus &>( iStatus );

    GVector     = structStatus.giveGVector();
    tempGVector = structStatus.giveTempGVector();
}
} // end namespace oofem
