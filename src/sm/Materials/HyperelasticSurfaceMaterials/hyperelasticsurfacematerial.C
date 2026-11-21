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
 *               Copyright (C) 1993 - 2020   Borek Patzak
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

#include "hyperelasticsurfacematerial.h"
namespace oofem {
HyperElasticSurfaceMaterial::HyperElasticSurfaceMaterial( int n, Domain *d ) :
    BaseHyperElasticSurfaceMaterial() ,
    StructuralMaterial( n, d )
{}

FloatMatrixF<9, 9>
HyperElasticSurfaceMaterial::give3dSurfaceMaterialStiffnessMatrix_dPdF( MatResponseMode mode, const FloatArray &normal, GaussPoint *gp, TimeStep *tStep ) const
{
    // A conversion of a small-strain stiffness would need the surface Green-Lagrange strain (with I - N x N);
    // every surface material implements the large-strain tangent itself.
    OOFEM_ERROR( "material %d (%s) does not implement the large-strain surface tangent dP/dF", this->giveNumber(), this->giveClassName() );
}


FloatArrayF<9>
HyperElasticSurfaceMaterial::giveFirstPKSurfaceStressVector_3d( const FloatArrayF<9> &vF, const FloatArray &normal, GaussPoint *gp, TimeStep *tStep ) const
{
    // A small-strain stress would need the surface Green-Lagrange strain (with I - N x N); every surface material
    // implements the large-strain stress itself.
    OOFEM_ERROR( "material %d (%s) does not implement the large-strain surface stress P", this->giveNumber(), this->giveClassName() );
}

int HyperElasticSurfaceMaterial::giveIPValue( FloatArray &answer, GaussPoint *gp, InternalStateType type, TimeStep *tStep )
{
    StructuralMaterialStatus *status = static_cast<StructuralMaterialStatus *>( this->giveStatus( gp ) );
    if ( type == IST_CauchyStressTensor ) {
        answer = status->giveCVector();
        return 1;
    } else {
        return StructuralMaterial::giveIPValue( answer, gp, type, tStep );
    }
}

} // namespace oofem;
