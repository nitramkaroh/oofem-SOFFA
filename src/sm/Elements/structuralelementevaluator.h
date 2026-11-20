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

#ifndef structuralelementevaluator_h
#define structuralelementevaluator_h

#include "iga/iga.h"
#include "matresponsemode.h"
#include "paramkey.h"

///@name Input fields for StructuralElementEvaluator
//@{
#define _IFT_StructuralElementEvaluator_nlgeoflag "nlgeo"
//@}

namespace oofem {
/**
 * This class represent a new concept on how to define elements.
 * Traditionally, Elements are derived from problem specific class (structural element, for example)
 * define their interpolation and implement methods to evaluate shape function matrix, geometrical matrix, etc.
 * This new concept, here represented by  StructuralElementEvaluator and derived classes allows to
 * define all problem specific methods (including shape function matrix, geometrical matrix evaluation) to be defined
 * once for all elements of the same type (plane stress elements, space3d elements, etc) just relying on
 * services of finite element interpolation classes.
 * Definition of particular element is then done simply by deriving if from evaluator and providing interpolation.
 *
 * StructuralElementEvaluator - base class of all structural elements
 * Individual elements supposed to be derived from StructuralElementEvaluator and IGAElement
 *
 * The integration rules are the knot spans (IGAIntegrationElement); the B, BH and G matrices have the columns
 * of the nonzero basis functions of the span only and are assembled through giveIntegrationElementLocalCodeNumbers.
 * nlgeo 0: small strains, stress from B u. nlgeo 1: total Lagrangian formulation with the first Piola-Kirchhoff
 * stress P(F), F = I + BH u. A second gradient material, W(F, grad F), adds the third order stress A conjugate
 * to grad F = G x (x the current positions of the control points); the internal forces are then
 * int( BH^T P + G^T A ) dV (nlgeo 1 only).
 * BH and G are computed here for all evaluators, from the first and second derivatives of the interpolation
 * (computeBHmatrixAt, computeGMatrixAt); only the axisymmetric evaluators add their hoop terms.
 * @todo{Class is missing much documentation.}
 */
class StructuralElementEvaluator
{
protected:
    /// The material needs the second gradient (grad F) of the deformation, set by setupEvaluator.
    bool hasSecondGradient = false;
    FloatMatrix rotationMatrix;
    /// Flag indicating if transformation matrix has been already computed
    int rotationMatrixDefined;
    /// Flag indicating if geometrical nonlinearities apply (0 small strains, 1 first Piola-Kirchhoff), read by initializeFrom.
    int nlGeometry = 0;

    StructuralElementEvaluator();
    virtual ~StructuralElementEvaluator() { }
    virtual void giveCharacteristicMatrix(FloatMatrix &answer, CharType mtrx, TimeStep *tStep);
    virtual void giveCharacteristicVector(FloatArray &answer, CharType type, ValueModeType mode, TimeStep *tStep);

    /**
     * Returns the integration rule for mass matrices, if relevant.
     * @return Number of integration points for mass matrix.
     */
    virtual IntegrationRule *giveMassMtrxIntegrationRule() { return nullptr; }
    /**
     * Returns mask indicating, which unknowns (their type and ordering is the same as
     * element unknown vector) participate in mass matrix integration.
     * Nonzero value at i-th position
     * indicates that corresponding row in interpolation matrix N will participate in
     * mass matrix integration (typically only displacements are taken into account).
     * @param answer Integration mask, if zero sized, all unknowns participate. This is default.
     */
    virtual void giveMassMtrxIntegrationMask(IntArray &answer) { answer.clear(); }
    /**
     * Computes lumped mass matrix of receiver. Default implementation returns lumped consistent mass matrix.
     * Then returns lumped mass transformed into nodal coordinate system.
     * The lumping procedure zeros all off-diagonal members and zeros also all diagonal members
     * corresponding to non-displacement DOFs. Such diagonal matrix is then rescaled, to preserve
     * the element mass.
     * Requires the computeNmatrixAt and giveMassMtrxIntegrationgMask services to be implemented.
     * @param answer Lumped mass matrix.
     * @param tStep Time step.
     */
    virtual void computeLumpedMassMatrix(FloatMatrix &answer, TimeStep *tStep);
    /**
     * Computes consistent mass matrix of receiver using numerical integration over element volume.
     * Mass matrix is computed as @f$ M = \int_V N^{\mathrm{T}} \rho N dV @f$, where @f$ N @f$ is displacement approximation matrix.
     * The number of necessary integration points  is determined using this->giveNumberOfIPForMassMtrxIntegration
     * service. Only selected degrees of freedom participate in integration of mass matrix. This is described
     * using dof mass integration mask. This mask is obtained from this->giveMassMtrxIntegrationgMask service.
     * The nonzero mask value at i-th position indicates that i-th element DOF participates in mass matrix
     * computation. The result is in element local coordinate system.
     * @param answer Mass matrix.
     * @param tStep Time step.
     * @param mass Total mass of receiver.
     */
    virtual void computeConsistentMassMatrix(FloatMatrix &answer, TimeStep *tStep, double &mass);

protected:
    virtual Element *giveElement() = 0;

    /// The element provides the G matrix of a second gradient material (checked by setupEvaluator).
    virtual bool supportsSecondGradient() const { return false; }

    /**
     * Computes the matrix for which the unknown field is obtained, typically [N1, 0, N2, 0, ...; 0, N1, 0, N2, ...].
     */
    virtual void computeNMatrixAt(FloatMatrix &answer, GaussPoint *gp) = 0;
    virtual void computeBMatrixAt(FloatMatrix &answer, GaussPoint *gp) = 0;
    /**
     * Displacement gradient matrix for nlgeo 1, H = BH u with the displacements u of the control points of the knot
     * span: the gradients of the basis functions (evaldNdx of the interpolation) placed by assembleGradientMatrix.
     * The rows are the components of F in the reduced form of the material mode of gp (9 in 3d, order 11, 22, 33,
     * 23, 13, 12, 32, 31, 21). The same for all evaluators; the axisymmetric ones add the hoop stretch.
     */
    virtual void computeBHmatrixAt( GaussPoint *gp, FloatMatrix &answer );
    /**
     * Second gradient matrix, grad F = G x with the positions x of the control points of the knot span (27 rows):
     * the second derivatives of the basis functions (evald2Ndx2 of the interpolation) placed by
     * assembleSecondGradientMatrix. The component (i, j, k) = d F_ij / dX_k has the index 9 (k - 1) + v(i, j), v the
     * 9 component order of F. The same for all evaluators; the axisymmetric ones add the hoop terms.
     */
    virtual void computeGMatrixAt( GaussPoint *gp, FloatMatrix &answer );
    virtual void computeStiffnessMatrix(FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep);
    virtual double computeVolumeAround(GaussPoint *gp) { return 0.; }
    virtual void giveInternalForcesVector(FloatArray &answer, TimeStep *tStep, bool useUpdatedGpRecord = false);
    void computeVectorOf(ValueModeType u, TimeStep *tStep, FloatArray &answer) {
        this->giveElement()->computeVectorOf(u, tStep, answer);
    }
    void computeVectorOf(PrimaryField &field, const IntArray &dofIdMask, ValueModeType u, TimeStep *tStep, FloatArray &answer) {
        this->giveElement()->computeVectorOf(field, dofIdMask, u, tStep, answer);
    }
    bool isActivated(TimeStep *tStep) { return true; }
    void updateInternalState(TimeStep *tStep);

    /**
     * Computes the stress vector.
     * @param answer Stress vector.
     * @param strain Strain vector.
     * @param gp Integration point for which stress is computed.
     * @param tStep Time step.
     */
    virtual void computeStressVector(FloatArray &answer, const FloatArray &strain, GaussPoint *gp, TimeStep *tStep) = 0;
    /**
     * Computes the first Piola-Kirchhoff stress tensor on Voigt format, used for nlgeo 1 (total Lagrangian).
     * This method computes the deformation gradient F and passes it on to the cross section which then asks
     * for the stress from the material.
     * @param answer Computed stress vector in Voigt form (a material may give all 9 components, see giveInternalForcesVector).
     * @param gp Gauss point at which the stress is evaluated.
     * @param tStep Time step.
     */
    virtual void computeFirstPKStressVector( FloatArray &answer, GaussPoint *gp, TimeStep *tStep );
    /// Third order stress A (27 components) conjugate to grad F, for second gradient materials.
    virtual void computeSecondOrderStressVector( FloatArray &answer, GaussPoint *gp, TimeStep *tStep );
    /**
     * Computes constitutive matrix of receiver.
     * @param answer Constitutive matrix.
     * @param rMode Material response mode of answer.
     * @param gp Integration point for which constitutive matrix is computed.
     * @param tStep Time step.
     */
    virtual void computeConstitutiveMatrixAt(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep) = 0;
    /**
     * Computes large strain constitutive matrix of receiver.
     * @param answer Constitutive matrix.
     * @param rMode Material response mode of answer.
     * @param gp Integration point for which constitutive matrix is computed.
     * @param tStep Time step.
     */
    virtual void computeConstitutiveMatrix_dPdF_At( FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep )
    {
        OOFEM_ERROR( "method not implemented for this element" );
    }
    /// dA/d(grad F), 27 x 27.
    virtual void computeConstitutiveMatrix_dAddF_At( FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep );
    /// dA/dF, 27 x (rows of BH); dP/d(grad F) is taken as its transpose.
    virtual void computeConstitutiveMatrix_dAdF_At( FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep );

    /**
     * Optimized version, allowing to pass element displacements as parameter.
     * Standard version has a huge performance leak; in typical IGA element the element vector is VERY large
     * and its querying for each point take more time than strain evaluation. And this has to be done for each
     * integration point. This optimized version allows to assemble displacement vector only once (for all IP)
     * and pass this vector as parameter
     */
    void computeStrainVector(FloatArray &answer, GaussPoint *gp, TimeStep *tStep, FloatArray &u);

    /**
     * Computes the deformation gradient in Voigt form at the integration point gp and at time
     * step tStep: the displacement gradient H = BH u plus the identity tensor, in the reduced form of the
     * material mode (3d: 11, 22, 33, 23, 13, 12, 32, 31, 21; plane strain: 11, 22, 33, 12, 21;
     * plane stress: 11, 22, 12, 21; 1d: 11).
     *
     * @param answer Deformation gradient vector
     * @param gp Gauss point.
     * @param tStep Time step.
     */
    virtual void computeDeformationGradientVector( FloatArray &answer, GaussPoint *gp, TimeStep *tStep );
    /// grad F = G x (27 components, see computeGMatrixAt) with the current positions x = X + u of the control points of the knot span.
    void computeGradientOfDeformationGradientVector( FloatArray &answer, GaussPoint *gp, TimeStep *tStep );
    /**
     * Reference coordinates of the control points of the knot span of gp, in the order of the local code
     * numbers (giveIntegrationElementLocalCodeNumbers): for each nonzero basis function the coordinates of
     * its displacement directions.
     */
    void giveSpanCoordinates( FloatArray &answer, GaussPoint *gp );
    /// Total displacements of the control points of the knot span of gp, in the order of giveSpanCoordinates.
    void giveSpanDisplacements( FloatArray &answer, GaussPoint *gp, TimeStep *tStep );
    /// Stops with an error unless the radius r at gp (axisymmetric evaluators, axis x = 0) is positive and finite.
    static void checkRadius( double r, GaussPoint *gp );
    /// Reference radius (x coordinate) at gp for the axisymmetric evaluators, checked by checkRadius.
    double computeRadiusAt( GaussPoint *gp );

    /**
     * Displacement gradient matrix (see computeBHmatrixAt) from the gradients dNdx of the nonzero basis functions of
     * the knot span with respect to the coordinates, as given by FEInterpolation::evaldNdx (rows: basis functions;
     * columns: the n = 2 or 3 coordinates, which are also the displacement directions):
     * H_ij = d u_i / dX_j = sum_A u_Ai N_A,j, i.e. the row of F_ij has N_A,j in the column n A + i (i, j < n, zero
     * based). Of the 9 components 11, 22, 33, 23, 13, 12, 32, 31, 21 the rows keep those of the material mode
     * (StructuralMaterial::giveVoigtVectorMask): 11, 22, 12, 21 for plane stress, 11, 22, 33, 12, 21 for plane
     * strain, all 9 in 3d. The components with the third direction of a plane problem stay zero.
     */
    static void assembleGradientMatrix( FloatMatrix &answer, const FloatMatrix &dNdx, MaterialMode mode );
    /**
     * Second gradient matrix (27 rows, see computeGMatrixAt) from the second derivatives d2Ndx2 of the nonzero
     * basis functions of the knot span with respect to the coordinates, as given by FEInterpolation::evald2Ndx2
     * (rows: basis functions; columns xx, yy, xy for n = 2 displacement directions, xx, yy, zz, yz, xz, xy for
     * n = 3): d F_ij / dX_k = sum_A x_Ai N_A,jk, i.e. G(9 k + v(i, j), n A + i) = N_A,jk for i, j, k < n
     * (zero based). The other rows (components with the third direction of a plane problem) are zero.
     */
    static void assembleSecondGradientMatrix( FloatMatrix &answer, const FloatMatrix &d2Ndx2 );
    /**
     * Adds the hoop stretch of the axisymmetric displacement gradient at the reference radius R, H_33 = u_R / R
     * (u_R = sum_A N_A u_AR): N_A / R in the row of F_33 (the third of the 9 component order) and the column 2 A of
     * the radial dof of basis function A.
     */
    static void addAxisymmetricHoopStretch( FloatMatrix &answer, const FloatArray &N, double R );
    /**
     * Adds the hoop terms of the axisymmetric second gradient matrix at the reference radius R; the directions
     * R, Z, theta are 0, 1, 2, the columns 2 A and 2 A + 1 belong to the radial and axial dofs of basis function A.
     * N are the basis functions, dNdx their gradients (rows: basis functions, columns R, Z: the gradient in the
     * cross section of a bulk element, the surface gradient along a meridian curve) and gradR the gradient of the
     * reference radius (e_R in the bulk, t_R t along a meridian). With d = grad N_A and q = (d - N_A gradR / R) / R:
     * d F_thth / dX_R = d F_thR / dX_th = q_R, d F_thth / dX_Z = d F_thZ / dX_th = q_Z,
     * d F_Rth / dX_th = (d_R - N_A / R) / R for the radial dof and d F_Zth / dX_th = d_R / R for the axial dof.
     * The terms come from the turning base vectors e_R, e_theta of the displacement field, not from the basis
     * functions, so they belong here and not to the interpolation.
     */
    static void addAxisymmetricHoopTerms( FloatMatrix &answer, const FloatArray &N, const FloatMatrix &dNdx, const FloatArray &gradR, double R );

    /*
     * Assembles the code numbers of given integration element (sub-patch)
     * This is done by obtaining list of nonzero shape functions and
     * by collecting the code numbers of nodes corresponding to these
     * shape functions
     * @returns returns nonzero if integration rule code numbers differ from element code numbers
     */
    //virtual int giveIntegrationElementCodeNumbers(IntArray &answer, Element *elem,
    //                                              IntegrationRule *ie,);

    /**
     * Assembles the local element code numbers of given integration element (sub-patch)
     * This is done by obtaining list of nonzero shape functions and
     * by collecting the code numbers of nodes corresponding to these
     * shape functions
     * @return Nonzero if integration rule code numbers differ from element code numbers
     */
    virtual int giveIntegrationElementLocalCodeNumbers(IntArray &answer, Element *elem,
                                                       IntegrationRule *ie);
#ifdef __OOFEG
    friend void drawIGAPatchDeformedGeometry(Element *elem, StructuralElementEvaluator *se, oofegGraphicContext &gc, TimeStep *tStep, UnknownType);
#endif

public:
    static ParamKey IPK_StructuralElementEvaluator_nlgeoflag;
    /// Reads nlgeo: 0 small strains (default), 1 first Piola-Kirchhoff (total Lagrangian); setupEvaluator rejects other values.
    virtual void initializeFrom( const std::shared_ptr<InputRecord> &ir, int priority );
    /// Returns nlgeo (0 small strains, 1 first Piola-Kirchhoff), like NLStructuralElement::giveGeometryMode.
    int giveGeometryMode() const { return nlGeometry; }
    /**
     * Sets up the services of the evaluator which need the element and its material: checks nlgeo, decides
     * whether the second gradient is used (hasSecondGradient) and stops with an error if only some integration
     * points have a second gradient material or the element does not support it.
     * Elements reading nlgeo call it from their postInitialize, after the base class one (integration rules must exist).
     */
    virtual void setupEvaluator();
};
} // end namespace oofem
#endif //structuralelementevaluator_h
