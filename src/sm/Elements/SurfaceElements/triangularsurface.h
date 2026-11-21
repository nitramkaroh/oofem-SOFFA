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

#ifndef triangularsurface_h
#define triangularsurface_h

#include "sm/Elements/structural3dsurfaceelement.h"
#include "floatmatrixf.h"


#define _IFT_TriangularSurface_Name "triangularsurface"
#define _IFT_TriangularSurface_anisodir "anisodir"

namespace oofem {
class FEI2dTrLin;

/**
 * Three-node linear triangular surface element in 3D (FEI2dTrLin), for a surface energy given by a
 * SimpleSurfaceCrossSection with a surface material.
 *
 * The element is planar. Its frame is e1 = (N2 - N1) / |N2 - N1|, the normal e3 = e1 x (N3 - N1) normalized and
 * e2 = e3 x e1; the interpolation works with the nodal coordinates in this frame (the coordinate along e3 is
 * not used); all nodes must lie in this plane. The unknowns D_u, D_v, D_w of each node are rotated to it.
 * BH is 9 x 9 (see Structural3DSurfaceElement), 1 Gauss point by default (nip).
 *
 * Optional input:
 * - anisodir 3 ...: fibre direction for the anisotropic material (global coordinates).
 *
 * giveIPValue also reports IST_AnisotropyDirection (anisodir as given) and IST_DisplacementVector (global, at the Gauss point).
 */
class TriangularSurface : public Structural3DSurfaceElement
{
protected:
    static FEI2dTrLin interpolation;
    static ParamKey IPK_TriangularSurface_anisodir;

    /// Nodal coordinates in the element frame (for the geometry wrapper).
    std ::vector<Coordinates> lc;
    /// Cached 3x3 rotation from the global to the element frame, rows e1, e2, e3.
    FloatMatrix *GtoLRotationMatrix;
    int anisoDirGiven = 0; // 1: the input anisodir is given
    FloatArrayF<3> anisoDir; // direction of anisotropy (global coordinates, one for the element)


public:
    TriangularSurface( int n, Domain *d );
    virtual ~TriangularSurface()
    {
        delete this->GtoLRotationMatrix;
    };
    FEInterpolation *giveInterpolation() const override;
    Element_Geometry_Type giveGeometryType() const override { return EGT_triangle_1; }


    // definition & identification
    const char *giveInputRecordName() const override { return _IFT_TriangularSurface_Name; }
    const char *giveClassName() const override { return "TriangularSurface"; }
    /// Reads and checks the optional anisodir (see the class description).
    void initializeFrom( const std::shared_ptr<InputRecord> &ir, int priority ) override;

    /// Unit normal e3 = e1 x (X3 - X1) / |...| in global coordinates.
    FloatArray giveNormal( GaussPoint *gp ) const override;

    /// Vertex list geometry with the nodal coordinates in the element frame (see computeLocalNodalCoordinates).
    FEICellGeometry *giveCellGeometryWrapper() override;
    /// Nodal coordinates rotated to the element frame, lxy[i] = R X_i (no translation).
    void computeLocalNodalCoordinates( std::vector<Coordinates> &lxy );

    int computeNumberOfDofs() override { return 9; }
    int computeNumberOfGlobalDofs() override { return 9; }

    /// The cached 3 x 3 rotation R (rows e1, e2, e3), computed on the first call.
    const FloatMatrix *computeGtoLRotationMatrix();
    /// Rotation of the element unknowns, 9 x 9 block diagonal with R: (u, v, w)_local = R (u, v, w)_global.
    bool computeGtoLRotationMatrix( FloatMatrix &answer ) override;
    /// R itself (3 x 3): rotates the pointwise components of a body load, and gives the material frame.
    int computeLoadGToLRotationMtrx( FloatMatrix &answer ) override;



    /// Also gives IST_AnisotropyDirection (anisodir, global).
    int giveIPValue( FloatArray &answer, GaussPoint *gp, InternalStateType type, TimeStep *tStep ) override;

protected:
    int giveNumberOfIPForMassMtrxIntegration() override { return 3; }


};
} // end namespace oofem
#endif // triangularsurface_h