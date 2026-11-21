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

#include "sm/Elements/structuralelementevaluator.h"
#include "sm/Elements/structuralelement.h"
#include "sm/CrossSections/structuralcrosssection.h"
#include "sm/Materials/structuralmaterial.h"
#include "sm/Materials/structuralms.h"
#include "floatarray.h"
#include "floatmatrix.h"
#include "domain.h"
#include "engngm.h"
#include "node.h"
#include "gausspoint.h"
#include "gaussintegrationrule.h"
#include "matresponsemode.h"
#include "mathfem.h"
#include "iga/iga.h"
#include "parametermanager.h"
#include "paramkey.h"

#include <cmath>

namespace oofem {
ParamKey StructuralElementEvaluator::IPK_StructuralElementEvaluator_nlgeoflag( _IFT_StructuralElementEvaluator_nlgeoflag );

StructuralElementEvaluator :: StructuralElementEvaluator()
{
    this->rotationMatrix.clear();
}

/*
 * int StructuralElementEvaluator :: giveIntegrationElementCodeNumbers(IntArray &answer, Element *elem,
 *                                                                  IntegrationRule *ie) {
 *  int i;
 *  IntArray mask, nodeDofIDMask, nodalArray;
 *
 *  // first evaluate nonzero basis function mask
 *  if ( elem->giveInterpolation()->hasSubPatchFormulation() ) {
 *      IGAIntegrationElement *ee = static_cast< IGAIntegrationElement * >( ie );
 *      elem->giveInterpolation()->giveKnotSpanBasisFuncMask(* ee->giveKnotSpan(), mask);
 *      // loop over nonzero shape functions and assemble localization array
 *      answer.clear();
 *      for ( i = 1; i <= mask.giveSize(); i++ ) {
 *          elem->giveDofManDofIDMask(mask.at(i), nodeDofIDMask);
 *          elem->giveDofManager( mask.at(i) )->giveLocationArray(nodeDofIDMask, nodalArray);
 *          answer.followedBy(nodalArray);
 *      }
 *
 *      return 1;
 *  } else {
 *      return 0;
 *  }
 * }
 */

int StructuralElementEvaluator :: giveIntegrationElementLocalCodeNumbers(IntArray &answer, Element *elem,
                                                                         IntegrationRule *ie)
{
    IntArray mask, nodeDofIDMask, nodalArray;
    int dofmandof;

    // get number of dofs in node
    elem->giveDofManDofIDMask(1, nodeDofIDMask);
    dofmandof = nodeDofIDMask.giveSize();

    // first evaluate nonzero basis function mask
    if ( elem->giveInterpolation()->hasSubPatchFormulation() ) {
        IGAIntegrationElement *ee = static_cast< IGAIntegrationElement * >(ie);
        elem->giveInterpolation()->giveKnotSpanBasisFuncMask(* ee->giveKnotSpan(), mask);
        // loop over nonzero shape functions and assemble localization array
        answer.clear();
        for ( int i = 1; i <= mask.giveSize(); i++ ) {
            nodalArray.resize( nodeDofIDMask.giveSize() );
            for ( int j = 1; j <= dofmandof; j++ ) {
                nodalArray.at(j) = dofmandof * ( mask.at(i) - 1 ) + j;
            }

            answer.followedBy(nodalArray);
        }

        return 1;
    } else {
        return 0;
    }
}


void StructuralElementEvaluator :: giveCharacteristicVector(FloatArray &answer, CharType type, ValueModeType mode, TimeStep *tStep)
{
    if ( type == InternalForcesVector ) {
        this->giveInternalForcesVector(answer, tStep, false); /// @todo Only for total value mode type (?)
    } else if ( type == LastEquilibratedInternalForcesVector ) {
        this->giveInternalForcesVector(answer, tStep, true); /// @todo Only for total value mode type (?)
    } else {
        answer.clear();
    }
}


void StructuralElementEvaluator :: giveCharacteristicMatrix(FloatMatrix &answer,
                                                            CharType mtrx, TimeStep *tStep)
//
// returns characteristics matrix of receiver according to mtrx
//
{
    if ( mtrx == TangentStiffnessMatrix ) {
        this->computeStiffnessMatrix(answer, TangentStiffness, tStep);
    } else if ( mtrx == MassMatrix ) {
        double mass;
        this->computeConsistentMassMatrix(answer, tStep, mass);
    } else if ( mtrx == LumpedMassMatrix ) {
        this->computeLumpedMassMatrix(answer, tStep);
    } else {
        OOFEM_ERROR( "Unknown Type of characteristic mtrx (%s)", __CharTypeToString(mtrx) );
    }
}


void StructuralElementEvaluator :: computeLumpedMassMatrix(FloatMatrix &answer, TimeStep *tStep)
// Returns the lumped mass matrix of the receiver.
{
    double mass;
    Element *elem = this->giveElement();
    int numberOfDofMans = elem->giveNumberOfDofManagers();
    IntArray nodeDofIDMask, dimFlag(3);
    int indx = 0, ldofs, dim;
    double summ;

    if ( !this->isActivated(tStep) ) {
        int ndofs = elem->computeNumberOfDofs();
        answer.resize(ndofs, ndofs);
        answer.zero();
        return;
    }

    this->computeConsistentMassMatrix(answer, tStep, mass);
    ldofs = answer.giveNumberOfRows();

    for ( int i = 1; i <= numberOfDofMans; i++ ) {
        elem->giveDofManDofIDMask(i, nodeDofIDMask);
        for ( int j = 1; j <= nodeDofIDMask.giveSize(); j++ ) {
            indx++;
            // zero all off-diagonal terms
            for ( int k = 1; k <= ldofs; k++ ) {
                if ( k != indx ) {
                    answer.at(indx, k) = 0.;
                    answer.at(k, indx) = 0.;
                }
            }

            if ( ( nodeDofIDMask.at(j) != D_u ) && ( nodeDofIDMask.at(j) != D_v ) && ( nodeDofIDMask.at(j) != D_w ) ) {
                // zero corresponding diagonal member too <= no displacement dof
                answer.at(indx, indx) = 0.;
            } else if ( nodeDofIDMask.at(j) == D_u ) {
                dimFlag.at(1) = 1;
            } else if ( nodeDofIDMask.at(j) == D_v ) {
                dimFlag.at(2) = 1;
            } else if ( nodeDofIDMask.at(j) == D_w ) {
                dimFlag.at(3) = 1;
            }
        }
    }

    if ( indx != ldofs ) {
        OOFEM_ERROR("internal consistency check failed");
    }

    dim = dimFlag.at(1) + dimFlag.at(2) + dimFlag.at(3);
    summ = 0.;
    for ( int k = 1; k <= ldofs; k++ ) {
        summ += answer.at(k, k);
    }

    answer.times(dim * mass / summ);
}


void StructuralElementEvaluator :: computeConsistentMassMatrix(FloatMatrix &answer, TimeStep *tStep, double &mass)
// Computes numerically the consistent (full) mass matrix of the receiver.
{
    //Element *elem = this->giveElement();
    StructuralElement *elem = static_cast< StructuralElement * >( this->giveElement() );
    int ndofs = elem->computeNumberOfDofs();
    FloatMatrix n;
    IntegrationRule *iRule;
    IntArray mask;

    answer.resize(ndofs, ndofs);
    answer.zero();
    if ( !this->isActivated(tStep) ) {
        return;
    }

    if ( !( iRule = this->giveMassMtrxIntegrationRule() ) ) {
        OOFEM_ERROR("element %d (%s): the mass matrix is not implemented (no mass integration rule)", elem->giveNumber(), elem->giveClassName());
    }

    this->giveMassMtrxIntegrationMask(mask);

    mass = 0.;

    for ( GaussPoint *gp: *iRule ) {
        double density = elem->giveStructuralCrossSection()->give('d', gp);
        double dV      = this->computeVolumeAround(gp);
        mass   += density * dV;
        this->computeNMatrixAt(n, gp);

        if ( mask.isEmpty() ) {
            answer.plusProductSymmUpper(n, n, density * dV);
        } else {
            for ( int i = 1; i <= ndofs; i++ ) {
                for ( int j = i; j <= ndofs; j++ ) {
                    double summ = 0.;
                    for ( int k = 1; k <= n.giveNumberOfRows(); k++ ) {
                        if ( mask.at(k) == 0 ) {
                            continue;
                        }

                        summ += n.at(k, i) * n.at(k, j);
                    }

                    answer.at(i, j) += summ * density * dV;
                }
            }
        }
    }

    answer.symmetrized();
}


void StructuralElementEvaluator :: giveInternalForcesVector(FloatArray &answer, TimeStep *tStep, bool useUpdatedGpRecord)
{
    Element *elem = this->giveElement();
    int ndofs = elem->computeNumberOfDofs();
    FloatMatrix b;
    FloatArray strain, stress, u, temp;
    IntArray irlocnum;
    FloatMatrix Gmat;
    FloatArray secondOrderStress;

    elem->computeVectorOf(VM_Total, tStep, u);

    answer.resize(ndofs);
    answer.zero();
    FloatArray *m = & answer;
    if ( elem->giveInterpolation()->hasSubPatchFormulation() ) {
        m = & temp;
    }

    int numberOfIntegrationRules = elem->giveNumberOfIntegrationRules();
    // loop over individual integration rules
    for ( int ir = 0; ir < numberOfIntegrationRules; ir++ ) {
        m->clear();
        IntegrationRule *iRule = elem->giveIntegrationRule(ir);
        for ( GaussPoint *gp: *iRule ) {
            if ( nlGeometry == 1 ) { // First Piola-Kirchhoff stress
                // The second order stress comes first: a second gradient material may keep the quantities it
                // computes from grad F in the temporary status and use them for the first Piola-Kirchhoff stress.
                if ( this->hasSecondGradient ) {
                    this->computeGMatrixAt( gp, Gmat );
                    this->computeSecondOrderStressVector( secondOrderStress, gp, tStep );
                }

                if ( useUpdatedGpRecord ) {
                    // P from the status; A (second gradient) is recomputed above from the displacements of
                    // tStep, which gives the stored value for a converged step (reactions)
                    stress = static_cast< StructuralMaterialStatus * >( gp->giveMaterialStatus() )->givePVector();
                } else {
                    ///@todo BH is evaluated twice, in computeFirstPKStressVector and below.
                    this->computeFirstPKStressVector( stress, gp, tStep );
                }
                this->computeBHmatrixAt( gp, b );

                if ( stress.giveSize() == 0 ) {
                    break;
                }

                // f = int( BH^T P + G^T A ) dV; BH has the rows of the reduced form of the material mode, so a
                // P with all 9 components (e.g. stored in the status) is reduced first (in 3d this changes nothing)
                double dV = this->computeVolumeAround(gp);
                if ( stress.giveSize() == 9 ) {
                    FloatArray stressTemp;
                    StructuralMaterial::giveReducedVectorForm( stressTemp, stress, gp->giveMaterialMode() );
                    m->plusProduct( b, stressTemp, dV );
                } else {
                    m->plusProduct( b, stress, dV );
                }

                if ( this->hasSecondGradient ) {
                    m->plusProduct( Gmat, secondOrderStress, dV );
                }
                continue;
            }

            this->computeBMatrixAt(b, gp);
            if ( useUpdatedGpRecord ) {
                stress = static_cast< StructuralMaterialStatus * >( gp->giveMaterialStatus() )->giveStressVector();
            } else {
                this->computeStrainVector(strain, gp, tStep, u); ///@todo This part computes the B matrix again; Inefficient.
                this->computeStressVector(stress, strain, gp, tStep);
            }

            if ( stress.giveSize() == 0 ) {
                break;
            }

            // compute nodal representation of internal forces using f = B^T*Sigma dV
            double dV = this->computeVolumeAround(gp);
            m->plusProduct(b, stress, dV);
        }
        // localize irule contribution into element matrix
        if ( this->giveIntegrationElementLocalCodeNumbers(irlocnum, elem, iRule) ) {
            answer.assemble(* m, irlocnum);
        }
    } // end loop over irules

    // if inactive update state, but no contribution to global system
    if ( !this->isActivated(tStep) ) {
        answer.zero();
    }
}


void StructuralElementEvaluator :: computeStrainVector(FloatArray &answer, GaussPoint *gp, TimeStep *tStep, FloatArray &u)
// Computes the vector containing the strains at the Gauss point gp of
// the receiver, at time step tStep. The nature of these strains depends
// on the element's type.
{
    FloatMatrix b;
    FloatArray ur;
    Element *elem = this->giveElement();

    if ( !this->isActivated(tStep) ) {
        answer.resize( StructuralMaterial :: giveSizeOfVoigtSymVector( gp->giveMaterialMode() ) );
        answer.zero();
        return;
    }

    this->computeBMatrixAt(b, gp);

    // get local code numbers corresponding to ir
    IntArray lc;
    this->giveIntegrationElementLocalCodeNumbers(lc, elem, gp->giveIntegrationRule());
    ur.resize( b.giveNumberOfColumns() );
    for ( int i = 1; i <= lc.giveSize(); i++ ) {
        ur.at(i) = u.at( lc.at(i) );
    }

    answer.beProductOf(b, ur);
}

void StructuralElementEvaluator :: updateInternalState(TimeStep *tStep)
// Updates the receiver at end of step.
{
    FloatArray u;
    Element *elem = this->giveElement();

    elem->computeVectorOf(VM_Total, tStep, u);

#if 0
    // subtract initial displacements, if defined
    if ( initialDisplacements ) {
        u.subtract(initialDisplacements);
    }
#endif

    FloatArray strain, stress;
    FloatArray secondOrderStress;

    // force updating strains & stresses
    for ( int i = 0; i < elem->giveNumberOfIntegrationRules(); i++ ) {
#ifdef __MPI_PARALLEL_MODE
        if ( this->giveElement()->giveKnotSpanParallelMode(i) == Element_remote ) {
            continue;
        }
#endif
        for ( GaussPoint *gp: *elem->giveIntegrationRule(i) ) {
            if ( nlGeometry == 1 ) {
                // the same order as in giveInternalForcesVector
                if ( this->hasSecondGradient ) {
                    this->computeSecondOrderStressVector( secondOrderStress, gp, tStep );
                }
                this->computeFirstPKStressVector( stress, gp, tStep );
                continue;
            }
            this->computeStrainVector(strain, gp, tStep, u);
            this->computeStressVector(stress, strain, gp, tStep);
        }
    }
}


void StructuralElementEvaluator :: computeStiffnessMatrix(FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep)
{
    int numberOfIntegrationRules;
    FloatMatrix temp, bj, d, dbj;
    FloatMatrix Gmat, dAddF, dAdF, dAG, dAB, dAdFt, dPG;
    Element *elem = this->giveElement();
    StructuralCrossSection *cs = static_cast< StructuralCrossSection * >( elem->giveCrossSection() );
    int ndofs = elem->computeNumberOfDofs();
    bool matStiffSymmFlag = cs->isCharacteristicMtrxSymmetric(rMode);
    IntArray irlocnum;

    answer.resize(ndofs, ndofs);
    answer.zero();

    FloatMatrix *m = & answer;
    if ( elem->giveInterpolation()->hasSubPatchFormulation() ) {
        m = & temp;
    }

    numberOfIntegrationRules = elem->giveNumberOfIntegrationRules();
    // loop over individual integration rules
    for ( int ir = 0; ir < numberOfIntegrationRules; ir++ ) {
#ifdef __MPI_PARALLEL_MODE
        if ( this->giveElement()->giveKnotSpanParallelMode(ir) == Element_remote ) {
            continue;
        }
        //fprintf (stderr, "[%d] Computing element.knotspan %d.%d\n", elem->giveDomain()->giveEngngModel()->giveRank(), elem->giveNumber(), ir);
#endif
        m->clear();
        IntegrationRule *iRule = elem->giveIntegrationRule(ir);
        // loop over individual integration points
        for ( GaussPoint *gp: *iRule ) {
            double dV = this->computeVolumeAround(gp);
            if ( nlGeometry == 1 ) {
                // The tangents of a second gradient material may use the temporary status left by the last
                // evaluation of the second order stress (giveInternalForcesVector or updateInternalState).
                if ( this->hasSecondGradient ) {
                    this->computeGMatrixAt( gp, Gmat );
                    this->computeConstitutiveMatrix_dAddF_At( dAddF, rMode, gp, tStep );
                    this->computeConstitutiveMatrix_dAdF_At( dAdF, rMode, gp, tStep );
                }
                this->computeBHmatrixAt( gp, bj );
                this->computeConstitutiveMatrix_dPdF_At( d, rMode, gp, tStep );
            } else {
                this->computeBMatrixAt(bj, gp);
                this->computeConstitutiveMatrixAt(d, rMode, gp, tStep);
            }

            dbj.beProductOf(d, bj);
            if ( matStiffSymmFlag ) {
                m->plusProductSymmUpper(bj, dbj, dV);
            } else {
                m->plusProductUnsym(bj, dbj, dV);
            }

            // Second gradient: the linearization of int( BH^T P + G^T A ) dV adds
            //   G^T dA/d(grad F) G + G^T dA/dF BH + BH^T dP/d(grad F) G
            // to BH^T dP/dF BH above. The two mixed terms are transposes of each other (dP/d(grad F) = (dA/dF)^T),
            // so their sum is symmetric: copying the upper triangle to the lower one after the loop (matStiffSymmFlag)
            // keeps it.
            if ( this->hasSecondGradient ) {
                dAG.beProductOf( dAddF, Gmat ); // G^T dA/d(grad F) G
                if ( matStiffSymmFlag ) { // the upper triangle is mirrored below, after the loop
                    m->plusProductSymmUpper( Gmat, dAG, dV );
                } else {
                    m->plusProductUnsym( Gmat, dAG, dV );
                }

                // dA/dF must be reduced like F (27 x 5 in plane strain); the products below check this only in Debug
                if ( dAdF.giveNumberOfColumns() != bj.giveNumberOfRows() ) {
                    OOFEM_ERROR( "dA/dF has %d columns but the BH matrix has %d rows", dAdF.giveNumberOfColumns(), bj.giveNumberOfRows() );
                }
                dAB.beProductOf( dAdF, bj ); // G^T dA/dF BH
                m->plusProductUnsym( Gmat, dAB, dV );

                dAdFt.beTranspositionOf( dAdF );
                dPG.beProductOf( dAdFt, Gmat ); // BH^T dP/d(grad F) G with dP/d(grad F) = (dA/dF)^T
                m->plusProductUnsym( bj, dPG, dV );
            }
        }

        if ( matStiffSymmFlag ) {
            m->symmetrized();
        }

        // localize irule contribution into element matrix
        if ( this->giveIntegrationElementLocalCodeNumbers(irlocnum, elem, iRule) ) {
            answer.assemble(* m, irlocnum);
        }
    } // end loop over irules
}


void StructuralElementEvaluator::initializeFrom( const std::shared_ptr<InputRecord> &ir, int priority )
{
    Element *elem = this->giveElement();
    ParameterManager &ppm = elem->giveDomain()->elementPPM;
    PM_UPDATE_PARAMETER( nlGeometry, ppm, ir, elem->giveNumber(), IPK_StructuralElementEvaluator_nlgeoflag, priority );
}

void StructuralElementEvaluator::computeFirstPKStressVector( FloatArray &answer, GaussPoint *gp, TimeStep *tStep )
{
    Element *elem = this->giveElement();
    StructuralCrossSection *cs = static_cast<StructuralCrossSection *>( elem->giveCrossSection() );

    FloatArray vF;
    this->computeDeformationGradientVector( vF, gp, tStep );
    answer = cs->giveFirstPKStresses( vF, gp, tStep );
}

void StructuralElementEvaluator::computeDeformationGradientVector( FloatArray &answer, GaussPoint *gp, TimeStep *tStep )
{
    // Computes the deformation gradient in the Voigt format at the Gauss point gp of
    // the receiver at time step tStep.
    // Order of components: 11, 22, 33, 23, 13, 12, 32, 31, 21 in the 3D.

    // Displacement gradient H = du/dX from the control points of the knot span
    FloatMatrix B;
    FloatArray ur;
    this->computeBHmatrixAt( gp, B );
    this->giveSpanDisplacements( ur, gp, tStep );
    answer.beProductOf( B, ur );

    // Deformation gradient F = H + I; the diagonal components come first in every reduced form
    // (plane strain 11, 22, 33, 12, 21; plane stress 11, 22, 12, 21; 1d 11)
    MaterialMode matMode = gp->giveMaterialMode();
    if ( matMode == _3dMat || matMode == _PlaneStrain ) {
        answer.at( 1 ) += 1.0;
        answer.at( 2 ) += 1.0;
        answer.at( 3 ) += 1.0;
    } else if ( matMode == _PlaneStress ) {
        answer.at( 1 ) += 1.0;
        answer.at( 2 ) += 1.0;
    } else if ( matMode == _1dMat ) {
        answer.at( 1 ) += 1.0;
    } else {
        OOFEM_ERROR( "MaterialMode is not supported yet (%s)", __MaterialModeToString( matMode ) );
    }
}

void StructuralElementEvaluator::setupEvaluator()
{
    // The second gradient is used if the material needs it; the element must then support it.
    // The material is resolved through the element's own integration points (they exist after IGAElement::initializeFinish),
    // because a cross section without its own material takes the one of the element (mat keyword) from the point.
    Element *elem    = this->giveElement();
    // checked here and not in initializeFrom: nlgeo may also come from the element properties of a set;
    // other values would silently be taken as small strains
    if ( this->nlGeometry != 0 && this->nlGeometry != 1 ) {
        OOFEM_ERROR( "Element %d (%s): nlgeo must be 0 (small strains) or 1 (first Piola-Kirchhoff)", elem->giveNumber(), elem->giveClassName() );
    }
    if ( this->nlGeometry == 1 && elem->giveDomain()->giveEngngModel()->giveFormulation() == AL ) {
        OOFEM_ERROR( "Element %d (%s): nlgeo 1 requires the total Lagrangian formulation (nonlinform 1)", elem->giveNumber(), elem->giveClassName() );
    }
    CrossSection *cs = elem->giveCrossSection();
    this->hasSecondGradient = false;
    if ( !cs ) {
        return;
    }

    StructuralMaterial *needs = nullptr; // a material which needs the second gradient
    bool withoutSecondGradient = false;
    for ( int ir = 0; ir < elem->giveNumberOfIntegrationRules(); ir++ ) {
        for ( GaussPoint *gp : *elem->giveIntegrationRule( ir ) ) {
            auto strmat = dynamic_cast<StructuralMaterial *>( cs->giveMaterial( gp ) );
            if ( strmat && strmat->supportsSecondGradient() ) {
                needs = strmat;
            } else {
                withoutSecondGradient = true;
            }
        }
    }

    if ( needs ) {
        if ( withoutSecondGradient ) {
            OOFEM_ERROR( "Element %d (%s): material %d (%s) needs the second gradient, but not all integration points have such a material",
                elem->giveNumber(), elem->giveClassName(), needs->giveNumber(), needs->giveClassName() );
        }
        if ( this->nlGeometry != 1 ) {
            OOFEM_ERROR( "element %d (%s): material %d (%s) needs the second gradient, which is implemented only for nlgeo 1",
                elem->giveNumber(), elem->giveClassName(), needs->giveNumber(), needs->giveClassName() );
        }
        if ( !this->supportsSecondGradient() ) {
            OOFEM_ERROR( "element %d (%s) does not support the second gradient required by material %d (%s); it is provided by the IGA "
                "elements bsplineplanestrainelement, bsplineaxisymelement and nurbs3delement (bulk materials) and bsplineplanestrainsurfaceelement, "
                "bsplineaxisymsurfaceelement, bspline3dsurfaceelement and nurbs3dsurfaceelement (surface materials) with C1 continuity inside "
                "the patch (degree >= 2, interior knot multiplicities <= degree - 1)",
                elem->giveNumber(), elem->giveClassName(), needs->giveNumber(), needs->giveClassName() );
        }
        this->hasSecondGradient = true;
    }
}


// Second order stuff
void StructuralElementEvaluator::computeSecondOrderStressVector( FloatArray &answer, GaussPoint *gp, TimeStep *tStep )
{
    FloatArray vF, vG;
    this->computeDeformationGradientVector( vF, gp, tStep );
    this->computeGradientOfDeformationGradientVector( vG, gp, tStep );
    answer = static_cast<StructuralCrossSection *>( this->giveElement()->giveCrossSection() )->giveSecondOrderStresses( vF, vG, gp, tStep );
}


void StructuralElementEvaluator::computeGradientOfDeformationGradientVector( FloatArray &answer, GaussPoint *gp, TimeStep *tStep )
{
    // grad F = G x with the current positions x = X + u of the control points of the knot span
    FloatMatrix G;
    FloatArray x, u;
    this->computeGMatrixAt( gp, G );
    this->giveSpanCoordinates( x, gp );
    this->giveSpanDisplacements( u, gp, tStep );
    x.add( u );
    answer.beProductOf( G, x );
}


void StructuralElementEvaluator::giveSpanCoordinates( FloatArray &answer, GaussPoint *gp )
{
    Element *elem = this->giveElement();
    IntArray mask, dofIDMask;
    elem->giveInterpolation()->giveKnotSpanBasisFuncMask( *gp->giveIntegrationRule()->giveKnotSpan(), mask );
    answer.clear();
    for ( int node : mask ) {
        const auto &coords = elem->giveNode( node )->giveCoordinates();
        elem->giveDofManDofIDMask( node, dofIDMask );
        for ( int dofid : dofIDMask ) {
            answer.resizeWithValues( answer.giveSize() + 1 );
            answer.at( answer.giveSize() ) = coords.at( dofid ); // the displacement directions D_u, D_v, D_w are 1, 2, 3
        }
    }
}


void StructuralElementEvaluator::giveSpanDisplacements( FloatArray &answer, GaussPoint *gp, TimeStep *tStep )
{
    // the same values as Element::computeVectorOf, which IGA elements do not rotate
    Element *elem = this->giveElement();
    IntArray mask, dofIDMask;
    FloatArray u;
    elem->giveInterpolation()->giveKnotSpanBasisFuncMask( *gp->giveIntegrationRule()->giveKnotSpan(), mask );
    answer.clear();
    for ( int node : mask ) {
        elem->giveDofManDofIDMask( node, dofIDMask );
        elem->giveDofManager( node )->giveUnknownVector( u, dofIDMask, VM_Total, tStep, true );
        answer.copySubVector( u, answer.giveSize() + 1 );
    }
}


void StructuralElementEvaluator::checkRadius( double r, GaussPoint *gp )
{
    if ( !( r > 0. ) || !std::isfinite( r ) ) {
        OOFEM_ERROR( "element %d: the radius at an integration or export point is %g, it must be positive (the axis of rotation is x = 0)",
            gp->giveElement()->giveNumber(), r );
    }
}


double StructuralElementEvaluator::computeRadiusAt( GaussPoint *gp )
{
    Coordinates gcoords;
    gp->giveElement()->giveInterpolation()->local2global( gcoords, gp->giveNaturalCoordinates(),
        FEIIGAElementGeometryWrapper( gp->giveElement(), gp->giveIntegrationRule()->giveKnotSpan() ) );
    double r = gcoords.at( 1 );
    checkRadius( r, gp );
    return r;
}


void StructuralElementEvaluator::computeBHmatrixAt( GaussPoint *gp, FloatMatrix &answer )
{
    // gradients of the nonzero basis functions of the knot span of gp
    FloatMatrix dNdx;
    gp->giveElement()->giveInterpolation()->evaldNdx( dNdx, gp->giveNaturalCoordinates(),
        FEIIGAElementGeometryWrapper( gp->giveElement(), gp->giveIntegrationRule()->giveKnotSpan() ) );
    assembleGradientMatrix( answer, dNdx, gp->giveMaterialMode() );
}

void StructuralElementEvaluator::computeGMatrixAt( GaussPoint *gp, FloatMatrix &answer )
{
    // second derivatives of the nonzero basis functions of the knot span of gp
    FloatMatrix d2Ndx2;
    gp->giveElement()->giveInterpolation()->evald2Ndx2( d2Ndx2, gp->giveNaturalCoordinates(),
        FEIIGAElementGeometryWrapper( gp->giveElement(), gp->giveIntegrationRule()->giveKnotSpan() ) );
    assembleSecondGradientMatrix( answer, d2Ndx2 );
}

void StructuralElementEvaluator::assembleGradientMatrix( FloatMatrix &answer, const FloatMatrix &dNdx, MaterialMode mode )
{
    // position of F_ij in the 9 component order 11, 22, 33, 23, 13, 12, 32, 31, 21 (as in assembleSecondGradientMatrix)
    static const int v[3][3] = { { 0, 5, 4 }, { 8, 1, 3 }, { 7, 6, 2 } };
    // the components of the material mode (one based positions in the 9 component order) and the row of each of
    // the 9 components in the answer, -1 for those the mode leaves out
    IntArray mask;
    if ( StructuralMaterial::giveVoigtVectorMask( mask, mode ) != 9 ) {
        OOFEM_ERROR( "material mode %s is not supported", __MaterialModeToString( mode ) );
    }
    int rowOf[9] = { -1, -1, -1, -1, -1, -1, -1, -1, -1 };
    for ( int r = 0; r < mask.giveSize(); r++ ) {
        rowOf[mask[r] - 1] = r;
    }
    const int n = dNdx.giveNumberOfColumns(), nno = dNdx.giveNumberOfRows();
    if ( n != 2 && n != 3 ) {
        OOFEM_ERROR( "gradients with 2 or 3 components expected, got %d", n );
    }

    // H_ij = sum_A u_Ai N_A,j: N_A,j in the row of F_ij and the column of the dof i of basis function A
    answer.resize( mask.giveSize(), n * nno );
    answer.zero();
    for ( int a = 0; a < nno; a++ ) {
        for ( int i = 0; i < n; i++ ) {
            for ( int j = 0; j < n; j++ ) {
                const int row = rowOf[v[i][j]];
                if ( row >= 0 ) {
                    answer( row, n * a + i ) = dNdx( a, j );
                }
            }
        }
    }
}

void StructuralElementEvaluator::assembleSecondGradientMatrix( FloatMatrix &answer, const FloatMatrix &d2Ndx2 )
{
    // Voigt column of the component (j, k) of the symmetric Hessian: xx, yy, xy or xx, yy, zz, yz, xz, xy
    static const int c2[2][2] = { { 0, 2 }, { 2, 1 } };
    static const int c3[3][3] = { { 0, 5, 4 }, { 5, 1, 3 }, { 4, 3, 2 } };
    // position of F_ij in the component order 11, 22, 33, 23, 13, 12, 32, 31, 21
    static const int v[3][3] = { { 0, 5, 4 }, { 8, 1, 3 }, { 7, 6, 2 } };
    const int ncol = d2Ndx2.giveNumberOfColumns();
    if ( ncol != 3 && ncol != 6 ) {
        OOFEM_ERROR( "second derivatives with 3 or 6 components expected, got %d", ncol );
    }
    const int n = ncol == 3 ? 2 : 3, nno = d2Ndx2.giveNumberOfRows();
    answer.resize( 27, n * nno );
    answer.zero();
    for ( int a = 0; a < nno; a++ ) {
        for ( int j = 0; j < n; j++ ) {
            for ( int k = 0; k < n; k++ ) {
                const double h = d2Ndx2( a, n == 2 ? c2[j][k] : c3[j][k] );
                for ( int i = 0; i < n; i++ ) {
                    answer( 9 * k + v[i][j], n * a + i ) = h;
                }
            }
        }
    }
}


void StructuralElementEvaluator::addAxisymmetricHoopStretch( FloatMatrix &answer, const FloatArray &N, double R )
{
    // F_33 = 1 + u_R / R: the row of F_33 is the third one (zero based 2), the radial dof of basis function A the column 2 A
    for ( int a = 0; a < N.giveSize(); a++ ) {
        answer( 2, 2 * a ) += N[a] / R;
    }
}

void StructuralElementEvaluator::addAxisymmetricHoopTerms( FloatMatrix &answer, const FloatArray &N, const FloatMatrix &dNdx, const FloatArray &gradR, double R )
{
    // zero based rows 9 k + v(i, j) of the components with theta (direction 2)
    const int ththR = 2, ththZ = 11, thRth = 25, thZth = 24, Rthth = 22, Zthth = 21;
    for ( int a = 0; a < N.giveSize(); a++ ) {
        const double dR = dNdx( a, 0 ), dZ = dNdx( a, 1 );
        const double qR = ( dR - N[a] * gradR[0] / R ) / R, qZ = ( dZ - N[a] * gradR[1] / R ) / R;
        answer( ththR, 2 * a ) += qR;
        answer( thRth, 2 * a ) += qR;
        answer( ththZ, 2 * a ) += qZ;
        answer( thZth, 2 * a ) += qZ;
        answer( Rthth, 2 * a ) += ( dR - N[a] / R ) / R;
        answer( Zthth, 2 * a + 1 ) += dR / R;
    }
}


void StructuralElementEvaluator ::computeConstitutiveMatrix_dAddF_At( FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep )
{
    answer = static_cast<StructuralCrossSection *>( this->giveElement()->giveCrossSection() )->giveStiffnessMatrix_dAddF_3d( rMode, gp, tStep );
}

void StructuralElementEvaluator ::computeConstitutiveMatrix_dAdF_At( FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep )
{
    answer = static_cast<StructuralCrossSection *>( this->giveElement()->giveCrossSection() )->giveStiffnessMatrix_dAdF_3d( rMode, gp, tStep );
}

} // end namespace oofem
