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

#ifndef feibspline_h
#define feibspline_h

#include "feinterpol.h"
#include "floatarray.h"
#include <array>

///@name Input fields for BSplineInterpolation
//@{
#define _IFT_BSplineInterpolation_degree "degree"
#define _IFT_BSplineInterpolation_knotVectorU "knotvectoru"
#define _IFT_BSplineInterpolation_knotVectorV "knotvectorv"
#define _IFT_BSplineInterpolation_knotVectorW "knotvectorw"
#define _IFT_BSplineInterpolation_knotMultiplicityU "knotmultiplicityu"
#define _IFT_BSplineInterpolation_knotMultiplicityV "knotmultiplicityv"
#define _IFT_BSplineInterpolation_knotMultiplicityW "knotmultiplicityw"
//@}

namespace oofem {
class FloatMatrix;
class FloatArray;
class IntArray;
class ParamKey;

/**
 * Interpolation for B-splines.
 *
 * The services of the patch (evalN, evaldNdx, local2global, giveJacobianMatrixAt) are written out for each number
 * nsd of parametric directions. The second derivatives (evald2Ndx2) are computed for any nsd from the basis of
 * evalBasis (rational for NURBS) and the geometry of evalGeometry.
 * Notation of the comments and the code: k is a basis function of the knot span (a row of the basis matrix), a and b
 * are parameters, i and j coordinates, p and q pairs of them in the Voigt order. X_k are the control points, A_a = X_,a
 * the tangents and A^a the dual basis (A^a . A_b = delta_ab). For a patch filling its space J is the matrix of the
 * tangents with the parameters in the rows, J_ai = X_i,a (as giveJacobianMatrixAt returns it, the transpose of
 * dX/dxi), so that A^a is the column a of J^-1.
 */
class OOFEM_EXPORT BSplineInterpolation : public FEInterpolation
{
protected:
    /// Number of spatial directions.
    int nsd;
    /// Degree in each direction.
    std::array<int, 3> degree;                                   // eg. 2
    /// Knot values [nsd]
    std::array<FloatArray, 3> knotValues;                        // eg. 0 1 2 3 4 5
    /// Knot multiplicity [nsd]
    std::array<IntArray, 3> knotMultiplicity;                    // eg. 3 1 1 1 2 3
    /// numberOfControlPoints[nsd]
    /**
     * For TSpline this is filled by values corresponding to case when there are no T-junctions
     * (i.e. TSpline = BSpline)
     */
    std::array<int, 3> numberOfControlPoints;
    /// Knot vectors [nsd][knot_vector_size]
    std::array<FloatArray, 3> knotVector;                           // eg. 0 0 0 1 2 3 4 4 5 5 5
    /// Nonzero spans in each directions [nsd]
    std::array<int, 3> numberOfKnotSpans;                        // eg. 5 (0-1,1-2,2-3,3-4,4-5)

    static ParamKey IPK_BSplineInterpolation_degree;
    static ParamKey IPK_BSplineInterpolation_knotVectorU;
    static ParamKey IPK_BSplineInterpolation_knotVectorV;
    static ParamKey IPK_BSplineInterpolation_knotVectorW;
    static ParamKey IPK_BSplineInterpolation_knotMultiplicityU;
    static ParamKey IPK_BSplineInterpolation_knotMultiplicityV;
    static ParamKey IPK_BSplineInterpolation_knotMultiplicityW;

public:
    BSplineInterpolation(int nsd) : FEInterpolation(0),
        nsd(nsd)
    {}

    integrationDomain giveIntegrationDomain(const Element_Geometry_Type egt) const override {
        if ( nsd == 3 ) {
            return _Cube;
        } else if ( nsd == 2 ) {
            return _Square;
        } else if ( nsd == 1 ) {
            return _Line;
        } else {
            return _UnknownIntegrationDomain;
        }
    }
    const Element_Geometry_Type giveGeometryType() const override { return EGT_unknown; }
    const Element_Geometry_Type giveBoundaryGeometryType(int boundary) const override { return EGT_unknown; } 


    integrationDomain giveBoundaryIntegrationDomain(int ib, const Element_Geometry_Type) const override {
        if ( nsd == 3 ) {
            return _Square;
        } else if ( nsd == 2 ) {
            return _Line;
        } else if ( nsd == 1 ) {
            return _Point;
        } else {
            return _UnknownIntegrationDomain;
        }
    }
    integrationDomain giveBoundarySurfaceIntegrationDomain(int isurf, const Element_Geometry_Type) const override {
        if ( nsd == 3 ) {
            return _Square;
        } else if ( nsd == 2 ) {
            return _Square;
        } else {
            return _UnknownIntegrationDomain;
        }
    }
    integrationDomain giveBoundaryEdgeIntegrationDomain(int iedge, const Element_Geometry_Type) const override {
        if ( nsd >= 2 ) {
            return _Line;
        } else {
            return _UnknownIntegrationDomain;
        }
    }

    int giveNsd(const Element_Geometry_Type)  const override { return nsd; }
    void initializeFrom(const std::shared_ptr<InputRecord> &ir, ParameterManager&pm, int elnum, int priority) override;
    void postInitialize(ParameterManager&pm, int elnum) override;

    IntArray boundaryEdgeGiveNodes(int boundary, const Element_Geometry_Type, bool includeHierarchical=false) const override
    { OOFEM_ERROR("Functions not supported for this interpolator.");}
    void boundaryEdgeEvalN(FloatArray &answer, int boundary, const FloatArray &lcoords, const FEICellGeometry &cellgeo) const override
    { OOFEM_ERROR("Functions not supported for this interpolator."); }
    double boundaryEdgeGiveTransformationJacobian(int boundary, const FloatArray &lcoords, const FEICellGeometry &cellgeo) const override
    { OOFEM_ERROR("Functions not supported for this interpolator.");}
    void boundaryEdgeLocal2Global(Coordinates &answer, int boundary, const FloatArray &lcoords, const FEICellGeometry &cellgeo) const override
    { OOFEM_ERROR("Functions not supported for this interpolator."); }
    double boundaryEdgeEvalNormal(FloatArray &answer, int isurf, const FloatArray &lcoords, const FEICellGeometry &cellgeo) const override
    { OOFEM_ERROR("Functions not supported for this interpolator."); }


    /**@name Surface interpolation services */
    //@{
    void boundarySurfaceEvalN(FloatArray &answer, int isurf, const FloatArray &lcoords, const FEICellGeometry &cellgeo) const override
    { OOFEM_ERROR("Functions not supported for this interpolator."); }
    void boundarySurfaceEvaldNdx(FloatMatrix &answer, int isurf, const FloatArray &lcoords, const FEICellGeometry &cellgeo) const override
    { OOFEM_ERROR("Functions not supported for this interpolator."); }
    double boundarySurfaceEvalNormal(FloatArray &answer, int isurf, const FloatArray &lcoords, const FEICellGeometry &cellgeo) const override
    { OOFEM_ERROR("Functions not supported for this interpolator."); }
    void boundarySurfaceLocal2global(Coordinates &answer, int isurf, const FloatArray &lcoords, const FEICellGeometry &cellgeo) const override
    { OOFEM_ERROR("Functions not supported for this interpolator."); }
    double boundarySurfaceGiveTransformationJacobian(int isurf, const FloatArray &lcoords, const FEICellGeometry &cellgeo) const override
    { OOFEM_ERROR("Functions not supported for this interpolator."); }
    IntArray boundarySurfaceGiveNodes(int boundary, const Element_Geometry_Type, bool includeHierarchical=false) const override
    { OOFEM_ERROR("Functions not supported for this interpolator.");}
    //@}


    IntArray boundaryGiveNodes(int boundary, const Element_Geometry_Type) const override
    { OOFEM_ERROR("Not implemented"); }
    void boundaryEvalN(FloatArray &answer, int boundary, const FloatArray &lcoords, const FEICellGeometry &cellgeo) const override
    { OOFEM_ERROR("Not implemented"); }
    double boundaryEvalNormal(FloatArray &answer, int boundary, const FloatArray &lcoords, const FEICellGeometry &cellgeo) const override
    { OOFEM_ERROR("Not implemented"); }
    double boundaryGiveTransformationJacobian(int boundary, const FloatArray &lcoords, const FEICellGeometry &cellgeo) const override
    { OOFEM_ERROR("boundaryGiveTransformationJacobian - Not implemented"); }
    void boundaryLocal2Global(Coordinates &answer, int boundary, const FloatArray &lcoords, const FEICellGeometry &cellgeo) const override
    { OOFEM_ERROR("boundaryLocal2Global - Not implemented"); }


    int giveNumberOfKnotSpans(int dim) const override { return numberOfKnotSpans [ dim - 1 ]; }
    virtual int giveNumberOfControlPoints(int dim) const { return numberOfControlPoints [ dim - 1 ]; }
    const FloatArray *giveKnotVector()  const override {
        return this->knotVector.data();
    }
    const IntArray *giveKnotMultiplicity(int dim) const override { return & this->knotMultiplicity [ dim - 1 ]; }
    const FloatArray *giveKnotValues(int dim) const override { return & this->knotValues [ dim - 1 ]; }
    void evalN(FloatArray &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo) const override;
    double evaldNdx(FloatMatrix &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo) const override;
    void local2global(Coordinates &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo) const override;
    int global2local(FloatArray &answer, const Coordinates &lcoords, const FEICellGeometry &cellgeo) const override {
        OOFEM_ERROR("Not yet implemented.");
    }
    void giveJacobianMatrixAt(FloatMatrix &jacobianMatrix, const FloatArray &lcoords, const FEICellGeometry &cellgeo) const override;
    int giveKnotSpanBasisFuncMask(const IntArray &knotSpan, IntArray &mask) const override;
    int giveNumberOfKnotSpanBasisFunctions(const IntArray &knotSpan) const override;

    const char *giveClassName() const { return "BSplineInterpolation"; }
    bool hasSubPatchFormulation() const override { return true; }

    std::unique_ptr<IntegrationRule> giveIntegrationRule(int order, const Element_Geometry_Type) const override
    { OOFEM_ERROR("Not supported."); }
    std::unique_ptr<IntegrationRule> giveBoundaryIntegrationRule(int order, int boundary, Element_Geometry_Type) const override
    { OOFEM_ERROR("Not supported."); }
    std::unique_ptr<IntegrationRule> giveBoundaryEdgeIntegrationRule(int order, int boundary, Element_Geometry_Type) const override
    { OOFEM_ERROR("Not supported."); }

    /**
     * Second derivatives (N_,ab - X_,ab . grad N) A^a x A^b of the nonzero basis functions of the knot span with respect
     * to the coordinates, with grad N = N_,a A^a and the dual basis A^a and X_,ab of evalGeometry: the Hessian
     * J^-1 C J^-T with C_ab = N_,ab - X_,ab . grad N (nsd = 2 or 3). The rows are in the order of
     * giveKnotSpanBasisFuncMask. answer is count x 3 with the columns xx, yy, xy (two coordinates) or count x 6 with
     * xx, yy, zz, yz, xz, xy (three coordinates), without an engineering factor 2. The parametric derivatives come from
     * evalBasis (rational for NURBS). The knot span is taken from the geometry wrapper when given, otherwise found from
     * lcoords. Degree >= 2 and C^1 continuity are not checked here; the elements require them through
     * supportsSecondGradient.
     */
    void evald2Ndx2(FloatMatrix &answer, const FloatArray &lcoords, const FEICellGeometry &cellgeo) const override;

    /**
     * Lowest continuity C^k of the basis inside the patch in parametric direction dim (one based):
     * the degree minus the largest multiplicity of an interior knot (the degree when there is none).
     * The second gradient needs C^1, i.e. interior knot multiplicities at most degree - 1.
     */
    int giveMinimalContinuity(int dim) const;

protected:
    /// Geometry of the reference map at a point (evalGeometry).
    struct PointGeometry
    {
        /// Tangents A_a = X_,a of the nsd parameters.
        std::array<std::array<double, 3>, 3> tangent;
        /// Second derivatives X_,ab in the Voigt order of the parameter pairs of evalBasis (for nder = 2).
        std::array<std::array<double, 3>, 6> second;
        /// Dual basis A^a with A^a . A_b = delta_ab (when requested).
        std::array<std::array<double, 3>, 3> dual;
        /// Measure: det J of the patch (signed, J_ai = X_i,a).
        double measure;
    };

    /**
     * Knot spans of lcoords in the parametric directions (zero based): those of the geometry wrapper when given (at an
     * interior knot they select the one sided derivatives), otherwise found from lcoords.
     */
    IntArray giveSpans(const FloatArray &lcoords, const FEICellGeometry &cellgeo) const;
    /**
     * The nonzero basis functions of the knot span of lcoords and their derivatives with respect to the parameters up
     * to the order nder (0, 1 or 2). The rows of answer are the functions in the order of giveKnotSpanBasisFuncMask
     * (u index fastest); cps gets the one based numbers of their control points. The columns are N | N_,a | N_,ab up to
     * the order nder (1, 1 + nsd or 1 + nsd + nsd (nsd + 1) / 2 columns) with the pairs of parameters in the Voigt order:
     *     nsd = 1: N, N_,u, N_,uu
     *     nsd = 2: N, N_,u, N_,v, N_,uu, N_,vv, N_,uv
     *     nsd = 3: N, N_,u, N_,v, N_,w, N_,uu, N_,vv, N_,ww, N_,vw, N_,uw, N_,uv.
     * The derivatives above the degree of a direction are zero (they vanish on the knot span). Here the tensor products
     * of the B-spline functions; NURBSInterpolation overrides it with the rational functions (evalRationalBasis).
     * T-splines override it with an error; their own services use the local knot vectors.
     */
    virtual void evalBasis(int nder, const FloatArray &lcoords, const FEICellGeometry &cellgeo, FloatMatrix &answer, IntArray &cps) const;
    /**
     * The rational step of the NURBS interpolations, shared by their evalBasis: turns the B-spline basis of evalBasis
     * (rows the functions of the control points cps, columns N | N_,a | N_,ab up to the order nder, nsd parameters) into
     * the rational functions R = w N / W with the weights w of the control points, W = sum_B w_B N_B and, from R W = w N,
     *     R_,a = (w N_,a - R W_,a) / W,   R_,ab = (w N_,ab - R_,a W_,b - R_,b W_,a - R W_,ab) / W.
     */
    static void evalRationalBasis(FloatMatrix &basis, const IntArray &cps, const FloatArray &weights, int nsd, int nder);
    /**
     * Geometry of the reference map at lcoords from the basis of evalBasis (up to the order nder >= 1, control points
     * cps) and the coordinates of the control points (a patch filling its space, as many coordinates as parameters):
     * J_ai = X_i,a, measure det J (signed), dual vector A^a = column a of J^-1. The dual basis needs a finite nonzero
     * det J and tangents that are not nearly linearly dependent, i.e. |det J| >= 1e-10 after each row of J is divided
     * by its largest entry (independent of the scales of the coordinates and the knots). The dual basis is computed only
     * when dual is true; the measure needs no inverse.
     */
    void evalGeometry(int nder, bool dual, const FloatMatrix &basis, const IntArray &cps, const FloatArray &lcoords,
        const FEICellGeometry &cellgeo, PointGeometry &g) const;

    /**
     * Evaluates the nonvanishing basis functions of 1d BSpline (algorithm A2.2 from NURBS book)
     * @param span Knot span index (zero based).
     * @param u Value at which to evaluate.
     * @param p Degree.
     * @param U Knot vector.
     * @param N Computed p+1 nonvanishing functions (N_{span-p,p}-N_{span,p})
     * @warning Parameter u and span must be in a valid range.
     */
    void basisFuns(FloatArray &N, int span, double u, int p, const FloatArray &U) const;
    /**
     * Computes nonzero basis functions and their derivatives at u.
     *
     * For information on the algorithm, see A2.3 on p72 of
     * the NURBS book. The result is stored in the ders matrix, where
     * ders is of size (n+1,p+1) and the derivative
     * @f{align*}{
     * N(u)   &= \mathit{ders}(0,span-p+j) \quad\text{where } j=0...p \ \
     * N'(u)  &= \mathit{ders}(1,span-p+j) \quad\text{where } j=0...p \ \
     * N''(u) &= \mathit{ders}(2,span-p+j) \quad\text{where } j=0...p
     * @f}
     *
     * @param n Degree of the derivation.
     * @param u Parametric value.
     * @param span Knot span index (zero based).
     * @param p Degree.
     * @param U Knot vector.
     * @param ders Matrix containing the derivatives of the basis functions.
     *
     * @warning Parameters n, u and span must be in a valid range.
     */
    void dersBasisFuns(int n, double u, int span, int p, const FloatArray &U, FloatMatrix &ders) const;
    /**
     * Determines the knot span index (Algorithm A2.1 from the NURBS book)
     *
     * Returns the index k such that U[k] <= u < U[k+1]. At an internal knot this
     * selects the nonzero span on its right. The right endpoint u = U[n+1] is
     * assigned to the last span, k = n.
     *
     * @param n Number of control points - 1.
     * @param u Parametric value.
     * @param p Degree.
     * @param U Knot vector.
     * @return Span index at u (zero based).
     * @warning Parameters outside [U[p], U[n+1]] (and NaN) are rejected with an error; no endpoint tolerance is applied.
     */
    int findSpan(int n, int p, double u, const FloatArray &U) const;
    /**
     * Returns the range of nonzero basis functions for given knot span and given degree.
     */
    void giveNonzeroBasisFuncInterval(int span, int deg, int &s, int &e) const {
        s = span - deg;
        e = span;
    }
};
} // end namespace oofem
#endif // feibspline_h
