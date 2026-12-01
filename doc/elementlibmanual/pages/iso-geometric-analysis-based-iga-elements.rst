.. _IGAElements:

Isogeometric analysis (IGA) elements
====================================

In isogeometric analysis the same spline basis describes the geometry and the displacement field. The basis
functions are piecewise polynomial for B-splines and rational for NURBS (non-uniform rational B-splines) and the
T-splines used here. The parameter values where the polynomial pieces meet are the *knots*. One IGA element is a
whole *patch*. Its nodes are the *control points*, which can lie outside the body. The displacement degrees of
freedom are the coefficients of the spline field. For open tensor-product patches, they coincide with physical
displacements at the patch corners. Integration takes place on each *knot span*, a nonzero interval between two
successive distinct knots or a product of such intervals in two or three directions.

Common record
-------------

.. record::

   :descitem:`IGAElement` :elemparam:`num{in}` :elemparam:`nodes{ia}` :optelemparam:`mat{in}`
   :optelemparam:`crossSect{in}` :elemparam:`degree{ia}` :elemparam:`knotvectoru{ra}`
   :optelemparam:`knotvectorv{ra}` :optelemparam:`knotvectorw{ra}` :optelemparam:`knotmultiplicityu{ia}`
   :optelemparam:`knotmultiplicityv{ia}` :optelemparam:`knotmultiplicityw{ia}` :optelemparam:`nip{in}`
   :optelemparam:`nlgeo{in}` :optelemparam:`numexp{in}`

:descitem:`IGAElement` is one of the element keywords described below, which may add parameters of their own.

:param:`nodes{ia}`
    The control points of the patch. For B-splines and NURBS they form a rectangular array, ordered with the
    index in the parametric direction :math:`u` changing fastest, then :math:`v`, then :math:`w`; their number
    has to be the product of the numbers of basis functions in the parametric directions. For T-splines the order
    is arbitrary.

:param:`degree{ia}`
    The polynomial degree :math:`p` in each parametric direction. The first integer gives the number of values.
    For example, ``degree 2 2 1`` gives degree 2 in :math:`u` and degree 1 in :math:`v`. Plane patches need two
    degrees and :param:`nurbs3delement` needs three.

:param:`knotvectoru{ra}`, :optparam:`knotvectorv{ra}`, :optparam:`knotvectorw{ra}`
    Give at least two strictly increasing, distinct values in each active parametric direction. Supply
    :param:`knotvectoru` in all cases, :param:`knotvectorv` for elements with at least two directions, and
    :param:`knotvectorw` for three directions. The first and last knots have multiplicity :math:`p+1`.

:optparam:`knotmultiplicityu{ia}`, :optparam:`knotmultiplicityv{ia}`, :optparam:`knotmultiplicityw{ia}`
    The multiplicity :math:`m` of each distinct knot. An interior knot may have the multiplicity 1 (the default)
    to :math:`p`. This guarantees :math:`C^{p-m}` continuity of the basis. A multiplicity of :math:`p` permits
    a change in slope across the knot.
    The first and the last knot always get :math:`p+1`; other values are replaced, with a note in the log.

:optparam:`nip{in}`
    Requested total number of Gauss points in each knot span, with default 1. In two directions the rule uses
    :math:`\lfloor\sqrt{\mathrm{nip}}\rfloor` points per direction. In three directions it rounds the cube root to
    the nearest integer, so ``nip 20`` gives 27 points. Give a square or cube number for an exact count. Rules
    exist for 1 to 8, 16, 24, 32 and 64 points per direction. The default can under-integrate a patch. For a
    polynomial patch, :math:`p+1` points per direction is a starting point, where :math:`p` is the largest degree.
    Check quadrature convergence for curved, rational or nonlinear problems.

:optparam:`nlgeo{in}`
    For elements that read it, 0 selects small strains (the default) and 1 selects large strains, using the
    deformation gradient :math:`\mathbf{F}` and first Piola-Kirchhoff stress :math:`\mathbf{P}`. Use the total
    Lagrangian formulation for these large-strain elements: ``nonlinform 1`` in the engineering model record
    (the default). The element rejects ``nlgeo 1`` with the updated Lagrangian option ``nonlinform 2``. See
    :doc:`geometric-nonlinear-analysis`. Elements that require large strains need an explicit ``nlgeo 1``.
    Plane stress IGA elements read no :param:`nlgeo` field and warn of an unread token if it is given.

:optparam:`numexp{in}`
    Number of VTK sample points per knot span and parametric direction. This field applies to the B-spline and
    NURBS elements with composite VTK export (default 2, at least 2). See :ref:`IGAVTKExport`.

For a tensor-product patch, the number of basis functions, and so of control points, in a direction is the number
of knots counted with their multiplicities minus :math:`p+1`. For degree 2, ``knotvectoru 3 0 0.5 1`` gives the knots
:math:`0, 0, 0, 0.5, 1, 1, 1`, i.e. two knot spans and :math:`7 - 3 = 4` control points in :math:`u`.
A plane strain patch with :math:`4 \times 3` control points (degree 2 in both directions, two knot spans in
:math:`u` and one in :math:`v`), :math:`3 \times 3` Gauss points in each knot span and large strains is

.. code-block:: none

   bsplineplanestrainelement 1 nodes 12 1 2 3 4 5 6 7 8 9 10 11 12 crossSect 1 degree 2 2 2 knotvectoru 3 0. 0.5 1. knotvectorv 2 0. 1. nip 9 nlgeo 1

Give loads as nodal forces in the control points. Such a force is conjugate to a displacement coefficient: for a
distributed reference traction :math:`\mathbf{t}`, the consistent force in control point :math:`A` is
:math:`\int_{\partial\Omega_t} N_A\,\mathbf{t}\,\mathrm{d}A`. Reactions have the same meaning. The element load
interfaces for body, edge and surface loads are unsupported. Analyses requiring the IGA mass matrix, such as a
natural-frequency calculation, stop with an error. :param:`gpexportmodule` evaluates the global coordinates on
the patch geometry and exports Gauss points in every knot span.

Plane stress patches
--------------------

.. table:: bsplineplanestresselement element summary
   :name: bsplineplanestresselementsummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | bsplineplanestresselement                                                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | B-spline patch in plane stress                                                               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Specific parameters      | \-                                                                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Two dofs (u-displacement, v-displacement) in each control point.                             |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | B-splines of the degrees :param:`degree` (two values), the same for the geometry and the     |
   |                          | displacements.                                                                               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | :param:`nip` Gauss points in each knot span.                                                 |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | The thickness of the cross section multiplies the volume.                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 0 (:param:`nlgeo` is not read).                                                              |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/ex-bspline-01.in <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/ex-bspli |
   |                          | ne-01.in>`_, `sm/ex-bspline-02.in <https://github.com/oofem/oofem/blob/devel/tests/regressio |
   |                          | n/sm/ex-bspline-02.in>`_, `sm/ex-bspline-gpcoords.in <https://github.com/oofem/oofem/blob/de |
   |                          | vel/tests/regression/sm/ex-bspline-gpcoords.in>`_ with                                       |
   |                          | `sm/ex-bspline-gpcoords.sh <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/ex |
   |                          | -bspline-gpcoords.sh>`_, `sm/iga-vtk-export.sh <https://github.com/oofem/oofem/blob/devel/te |
   |                          | sts/regression/sm/iga-vtk-export.sh>`_                                                       |
   +--------------------------+----------------------------------------------------------------------------------------------+

.. table:: nurbsplanestresselement element summary
   :name: nurbsplanestresselementsummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | nurbsplanestresselement                                                                      |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | NURBS patch in plane stress                                                                  |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Specific parameters      | :elemparam:`weights{ra}`                                                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Parameters               | :param:`weights`: one weight per control point, in the order of the nodes, positive. The     |
   |                          | number of weights is checked, and they have to be finite and positive.                       |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Two dofs (u-displacement, v-displacement) in each control point.                             |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | Rational B-splines of the degrees :param:`degree` (two values), the same for the geometry    |
   |                          | and the displacements.                                                                       |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | :param:`nip` Gauss points in each knot span.                                                 |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | The thickness of the cross section multiplies the volume.                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 0 (:param:`nlgeo` is not read).                                                              |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/iga-vtk-export.sh <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/iga-vtk |
   |                          | -export.sh>`_                                                                                |
   +--------------------------+----------------------------------------------------------------------------------------------+

.. table:: tsplineplanestresselement element summary
   :name: tsplineplanestresselementsummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | tsplineplanestresselement                                                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | T-spline patch in plane stress                                                               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Specific parameters      | :elemparam:`localindexknotvectoru{ia}` :elemparam:`localindexknotvectorv{ia}`                |
   |                          | :elemparam:`weights{ra}`                                                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Parameters               | :param:`localindexknotvectoru`, :param:`localindexknotvectorv`: the local knot vectors of    |
   |                          | all control points, in the order of the nodes, each as :math:`p+2` one-based indices into    |
   |                          | the distinct knots of :param:`knotvectoru` (:param:`knotvectorv`), non-decreasing and not    |
   |                          | all equal.                                                                                   |
   |                          |                                                                                              |
   |                          | :param:`weights`: supply one finite, positive weight per control point, in node order. The   |
   |                          | reader checks the number of weights.                                                         |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Two dofs (u-displacement, v-displacement) in each control point.                             |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | T-splines of the degrees :param:`degree` (two values), the same for the geometry and the     |
   |                          | displacements.                                                                               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | :param:`nip` Gauss points in each knot span.                                                 |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | The thickness of the cross section multiplies the volume.                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 0 (:param:`nlgeo` is not read).                                                              |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Features                 | Exclude this element from :param:`vtkxml` with :param:`regionsets` (see                      |
   |                          | :ref:`IGAVTKExport`).                                                                        |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/iga-tspline-nip.in <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/iga-ts |
   |                          | pline-nip.in>`_, `sm/iga-tspline-checks.sh <https://github.com/oofem/oofem/blob/devel/tests/ |
   |                          | regression/sm/iga-tspline-checks.sh>`_                                                       |
   +--------------------------+----------------------------------------------------------------------------------------------+

Plane strain and axisymmetric patches
-------------------------------------

.. table:: bsplineplanestrainelement element summary
   :name: bsplineplanestrainelementsummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | bsplineplanestrainelement                                                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | B-spline patch in plane strain                                                               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Specific parameters      | \-                                                                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Two dofs (u-displacement, v-displacement) in each control point.                             |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | B-splines of the degrees :param:`degree` (two values), the same for the geometry and the     |
   |                          | displacements.                                                                               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | :param:`nip` Gauss points in each knot span.                                                 |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | The thickness of the cross section multiplies the volume.                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 0 or 1.                                                                                      |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Features                 | Second gradient materials, see :ref:`IGASecondGradient`.                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/iga-bulk-gradient-affine.in <https://github.com/oofem/oofem/blob/devel/tests/regression/ |
   |                          | sm/iga-bulk-gradient-affine.in>`_, `sm/iga-bulk-gradient-nonaffine.in <https://github.com/oo |
   |                          | fem/oofem/blob/devel/tests/regression/sm/iga-bulk-gradient-nonaffine.in>`_                   |
   +--------------------------+----------------------------------------------------------------------------------------------+

.. table:: bsplineaxisymelement element summary
   :name: bsplineaxisymelementsummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | bsplineaxisymelement                                                                         |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | Axisymmetric B-spline patch: :math:`x` is the radius and :math:`y` the axis of rotation, as  |
   |                          | for the other axisymmetric elements                                                          |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Specific parameters      | \-                                                                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Two dofs (radial u-displacement, axial v-displacement) in each control point.                |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | B-splines of the degrees :param:`degree` (two values), the same for the geometry and the     |
   |                          | displacements. The hoop stretch is :math:`r/R = 1 + u_r/R`, with reference radius :math:`R`, |
   |                          | deformed radius :math:`r` and radial displacement :math:`u_r`. The material is evaluated in  |
   |                          | the full 3D mode.                                                                            |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | :param:`nip` Gauss points in each knot span, where the radius has to be positive. The volume |
   |                          | is taken per radian, :math:`r \, \mathrm{d}r \, \mathrm{d}y`.                                |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | The thickness of the cross section is not used.                                              |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 1 (0 stops the analysis).                                                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Features                 | Second gradient materials, see :ref:`IGASecondGradient`.                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/iga-bulk-gradient-affine.in <https://github.com/oofem/oofem/blob/devel/tests/regression/ |
   |                          | sm/iga-bulk-gradient-affine.in>`_, `sm/iga-bulk-gradient-nonaffine.in <https://github.com/oo |
   |                          | fem/oofem/blob/devel/tests/regression/sm/iga-bulk-gradient-nonaffine.in>`_                   |
   +--------------------------+----------------------------------------------------------------------------------------------+

Solid patches
-------------

.. table:: nurbs3delement element summary
   :name: nurbs3delementsummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | nurbs3delement                                                                               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | NURBS patch with three parametric directions (a solid)                                       |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Specific parameters      | :elemparam:`weights{ra}`                                                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Parameters               | :param:`weights`: one weight per control point, in the order of the nodes, positive. The     |
   |                          | number of weights is checked, and they have to be finite and positive.                       |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Three dofs (u-displacement, v-displacement, w-displacement) in each control point.           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | Rational B-splines of the degrees :param:`degree` (three values), the same for the geometry  |
   |                          | and the displacements.                                                                       |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | :param:`nip` Gauss points in each knot span.                                                 |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | \-                                                                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 0 or 1.                                                                                      |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Features                 | Second gradient materials, see :ref:`IGASecondGradient`.                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/ex3d-nurbs-01.in <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/ex3d-nur |
   |                          | bs-01.in>`_, `sm/ex3d-nurbs-02.in <https://github.com/oofem/oofem/blob/devel/tests/regressio |
   |                          | n/sm/ex3d-nurbs-02.in>`_, `sm/iga-nurbs3d-nlgeo-homogeneous.in <https://github.com/oofem/oof |
   |                          | em/blob/devel/tests/regression/sm/iga-nurbs3d-nlgeo-homogeneous.in>`_,                       |
   |                          | `sm/iga-nurbs3d-nlgeo-curved.in <https://github.com/oofem/oofem/blob/devel/tests/regression/ |
   |                          | sm/iga-nurbs3d-nlgeo-curved.in>`_, `sm/iga-nurbs3d-nlgeo-lspace.in <https://github.com/oofem |
   |                          | /oofem/blob/devel/tests/regression/sm/iga-nurbs3d-nlgeo-lspace.in>`_,                        |
   |                          | `sm/iga-nurbs3d-gradient-axisym.in <https://github.com/oofem/oofem/blob/devel/tests/regressi |
   |                          | on/sm/iga-nurbs3d-gradient-axisym.in>`_, `sm/iga-nurbs3d-checks.sh <https://github.com/oofem |
   |                          | /oofem/blob/devel/tests/regression/sm/iga-nurbs3d-checks.sh>`_,                              |
   |                          | `sm/iga-vtk-export-3d.sh <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/iga- |
   |                          | vtk-export-3d.sh>`_                                                                          |
   +--------------------------+----------------------------------------------------------------------------------------------+

.. _IGASecondGradient:

Second gradient materials
-------------------------

Some materials depend also on the gradient of the deformation gradient, :math:`W(\mathbf{F}, \nabla\mathbf{F})`:
:param:`gradientsimopistermat` and :param:`gradientmooneyrivlin` (see the hyperelastic materials in the Material
Library Manual). The elements :param:`bsplineplanestrainelement`, :param:`bsplineaxisymelement` and
:param:`nurbs3delement` support them: the element recognizes such a material from its cross section, evaluates
:math:`\nabla\mathbf{F}` from the second derivatives of the basis functions and adds the virtual work of the
second order stress :math:`\mathbf{A} = \partial W / \partial \nabla\mathbf{F}` to that of :math:`\mathbf{P}`.
The analysis stops unless

* :param:`nlgeo` is 1,
* the patch is :math:`C^1` continuous: the degree is at least 2 and every interior knot has a multiplicity of at
  most :math:`p-1`, in every parametric direction,
* all integration points of the element have a second gradient material.

Use the listed bulk elements for the gradient bulk materials and the listed surface elements for bending.
The continuity check applies inside each patch. Sharing boundary control points with a compatible trace basis
ties the displacement values. The first derivatives across patch boundaries require compatible constraints
relating the control points on both sides.

Symmetry conditions have to keep the slope as well. Where a coordinate plane of symmetry cuts the patch
perpendicularly, the control points in the plane get a zero normal displacement, and the control points of the
next row get the in-plane displacements of their neighbours in the plane (simple slave dofs, ``doftype 1`` with
``mastermask`` in the node records). Example: ``iga-nurbs3d-gradient-axisym.in``, a quarter of a tube cut by two
planes.

.. _IGAVTKExport:

VTK export
----------

The composite VTK export (:param:`vtkxml`) of the B-spline and NURBS elements samples each knot span in
:param:`numexp` points per parametric direction, equally spaced in the parameters and including the ends of the
span, and connects them by quadrilaterals (two parametric directions) or hexahedra (:param:`nurbs3delement`). A
larger :param:`numexp` follows a curved geometry more closely.
Exclude :param:`tsplineplanestresselement` from :param:`vtkxml` by selecting sets of supported elements with
:param:`regionsets`. An export region containing a T-spline element stops with an unsupported-geometry error.
Omit :param:`numexp` from the T-spline element record.

* The positions and the primary variable DisplacementVector are interpolated from the control points. Other
  primary variables stop the analysis.
* The composite patch exporter writes zeros for requested internal variables and cell variables.
* The :param:`ipvars` output of :param:`vtkxml` uses the default integration rule, which is the first knot span
  of an IGA patch. Use :param:`gpexportmodule` for Gauss-point values in all spans.
* A hexahedron of a left-handed parametrization is written with the reversed vertex order, so that its volume is
  positive. The exporter checks the signed Jacobian at the corners, the eight Gauss points and the centre.
  If a sampled Jacobian is nonpositive in the chosen orientation, or the orientation cannot be determined, a
  warning asks for a larger :param:`numexp`. The check samples the geometry at these points only.
