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
    The surface elements below have one (curves) or two (surfaces in space).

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
    A curve uses exactly :param:`nip` points per span.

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

.. _IGASurfaceElements:

IGA surface elements
--------------------

The IGA surface elements carry surface tension, membrane elasticity and, with :param:`surfacebendingmat`,
bending. Use a :param:`simplesurfacecs` with an isotropic surface material and set ``nlgeo 1``. See the surface
materials in the Material Library Manual. The Lagrange surface elements are described in :doc:`surface-elements`.

* :param:`bsplineplanestrainsurfaceelement` and :param:`bsplineaxisymsurfaceelement` are B-spline curves in the
  :math:`xy` plane. Give one degree (e.g. ``degree 1 2``) and one knot vector (e.g. ``knotvectoru 2 0 1``).
  To attach a curve to a plane strain or axisymmetric B-spline patch, use the boundary control points, degree
  and knot vector of the bulk patch so that the curve has the same geometry and displacement field.
* :param:`bspline3dsurfaceelement` and :param:`nurbs3dsurfaceelement` are surfaces in space with two parametric
  directions. To match a rational face of a :param:`nurbs3delement`, use :param:`nurbs3dsurfaceelement` and copy
  the face control points and weights together with the degrees and knot vectors in the two face directions.
  Keep the ordering consistent with the chosen face orientation. A B-spline surface can match a polynomial
  face, for example when all the face weights are equal.

The reference unit normal :math:`\mathbf{N}` sets the sign convention for curvature and for the prescribed
spontaneous curvature. The membrane energies are independent of its sign. Below :math:`\xi` and :math:`\eta`
are the parameters in directions :math:`u` and :math:`v`.

* A curve has the normal :math:`\mathbf{N} = (t_y, -t_x, 0)/|\mathbf{t}|` with the tangent
  :math:`\mathbf{t} = \partial\mathbf{X}/\partial\xi`. It points to the right of the direction of increasing
  :math:`\xi`, i.e. of the order of the nodes, so it points outwards on a boundary traversed counterclockwise. The
  planar Lagrange surface elements use the same convention.
* A surface in space has the normal
  :math:`\mathbf{N} = \mathbf{A}_1 \times \mathbf{A}_2 / |\mathbf{A}_1 \times \mathbf{A}_2|` with the tangents
  :math:`\mathbf{A}_1 = \partial\mathbf{X}/\partial\xi` and :math:`\mathbf{A}_2 = \partial\mathbf{X}/\partial\eta`
  (right-hand rule in :math:`u`, :math:`v`). A curve in the :math:`xy` plane extruded in the positive :math:`z`
  direction of increasing :math:`v` gets
  the normal of the curve.

A zero or non-finite reference length or area at a point where the geometry is evaluated stops the analysis.

The rational basis of :param:`nurbs3dsurfaceelement` represents conic sections exactly, e.g. the circles of a
surface of revolution: a quarter circle of radius :math:`r` in one knot span of degree 2 has the control points
:math:`(r, 0)`, :math:`(r, r)`, :math:`(0, r)` with the weights :math:`1, 1/\sqrt{2}, 1`. Such a surface can be
compared with :param:`bsplineaxisymsurfaceelement` on the same generatrix under a prescribed axisymmetric
deformation. For each generatrix control point, project the spatial nodal reactions onto the prescribed radial
and axial displacement directions and sum them over the corresponding row of circumferential control points.
These generalized reactions equal the revolution angle in radians times the per-radian axisymmetric reactions,
to the accuracy of the circumferential quadrature. The test ``iga-nurbs-axisym-checks.sh`` uses a quarter turn
and compares with :math:`\pi/2` times the axisymmetric reactions.

.. table:: bsplineplanestrainsurfaceelement element summary
   :name: bsplineplanestrainsurfaceelementsummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | bsplineplanestrainsurfaceelement                                                             |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | Surface energy on a planar B-spline curve, the surface of a plane strain body                |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Specific parameters      | \-                                                                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Two dofs (u-displacement, v-displacement) in each control point.                             |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | B-spline curve of the degree :param:`degree` (one value).                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | :param:`nip` Gauss points in each knot span.                                                 |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | A :param:`simplesurfacecs` cross section with a surface material and the thickness           |
   |                          | :param:`thick`, which multiplies the length of the curve as it multiplies the volume of the  |
   |                          | plane strain patches.                                                                        |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 1 (0 stops the analysis).                                                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Features                 | Bending (second gradient), see :ref:`IGASecondGradient`; VTK export of the curvature.        |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/iga-surface-reactions.in <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/ |
   |                          | iga-surface-reactions.in>`_, `sm/iga-surface-rigid.in <https://github.com/oofem/oofem/blob/d |
   |                          | evel/tests/regression/sm/iga-surface-rigid.in>`_,                                            |
   |                          | `sm/iga-surface-bending-curve.in <https://github.com/oofem/oofem/blob/devel/tests/regression |
   |                          | /sm/iga-surface-bending-curve.in>`_, `sm/surface-membrane-parameters.in <https://github.com/ |
   |                          | oofem/oofem/blob/devel/tests/regression/sm/surface-membrane-parameters.in>`_,                |
   |                          | `sm/surface-tangent-check.in <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/ |
   |                          | surface-tangent-check.in>`_, `sm/iga-curve-checks.sh <https://github.com/oofem/oofem/blob/de |
   |                          | vel/tests/regression/sm/iga-curve-checks.sh>`_                                               |
   +--------------------------+----------------------------------------------------------------------------------------------+

.. table:: bsplineaxisymsurfaceelement element summary
   :name: bsplineaxisymsurfaceelementsummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | bsplineaxisymsurfaceelement                                                                  |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | Surface energy on the surface of revolution of a B-spline curve in the :math:`xy` plane      |
   |                          | (:math:`x` the radius, :math:`y` the axis of rotation)                                       |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Specific parameters      | \-                                                                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Two dofs (radial u-displacement, axial v-displacement) in each control point.                |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | B-spline curve of the degree :param:`degree` (one value). The hoop stretch is                |
   |                          | :math:`r/R = 1 + u_r/R` with reference radius :math:`R`, deformed radius :math:`r` and       |
   |                          | radial displacement :math:`u_r`.                                                             |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | :param:`nip` Gauss points in each knot span, where the radius has to be positive; a control  |
   |                          | point on the axis is allowed. The energy is per radian.                                      |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | A :param:`simplesurfacecs` cross section with a surface material; the thickness is not used. |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 1 (0 stops the analysis).                                                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Features                 | Bending (second gradient), see :ref:`IGASecondGradient`; VTK export of the curvature, except |
   |                          | at points on the axis, where it stops the analysis.                                          |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/iga-surface-reactions.in <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/ |
   |                          | iga-surface-reactions.in>`_, `sm/iga-surface-rigid.in <https://github.com/oofem/oofem/blob/d |
   |                          | evel/tests/regression/sm/iga-surface-rigid.in>`_, `sm/iga-nurbs-axisym-checks.sh <https://gi |
   |                          | thub.com/oofem/oofem/blob/devel/tests/regression/sm/iga-nurbs-axisym-checks.sh>`_            |
   +--------------------------+----------------------------------------------------------------------------------------------+

.. table:: bspline3dsurfaceelement element summary
   :name: bspline3dsurfaceelementsummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | bspline3dsurfaceelement                                                                      |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | Surface energy on a B-spline surface in space                                                |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Specific parameters      | \-                                                                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Three dofs (u-displacement, v-displacement, w-displacement) in each control point.           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | B-spline surface of the degrees :param:`degree` (two values, each at least 1), with          |
   |                          | :param:`knotvectoru` and :param:`knotvectorv`; control points with three coordinates.        |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | :param:`nip` Gauss points in each knot span (a square number). The energy is per unit area   |
   |                          | of the reference surface.                                                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | A :param:`simplesurfacecs` cross section with a surface material; the thickness is not used. |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 1 (0 stops the analysis).                                                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Features                 | Bending (second gradient), see :ref:`IGASecondGradient`; VTK export of the curvature.        |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/iga-surface3d-quad.in <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/iga |
   |                          | -surface3d-quad.in>`_, `sm/iga-surface3d-extruded.in <https://github.com/oofem/oofem/blob/de |
   |                          | vel/tests/regression/sm/iga-surface3d-extruded.in>`_,                                        |
   |                          | `sm/iga-surface3d-curved.in <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/i |
   |                          | ga-surface3d-curved.in>`_, `sm/iga-surface3d-skew.in <https://github.com/oofem/oofem/blob/de |
   |                          | vel/tests/regression/sm/iga-surface3d-skew.in>`_, `sm/iga-surface3d-nonlinear.in <https://gi |
   |                          | thub.com/oofem/oofem/blob/devel/tests/regression/sm/iga-surface3d-nonlinear.in>`_,           |
   |                          | `sm/iga-surface3d-bending.in <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/ |
   |                          | iga-surface3d-bending.in>`_, `sm/iga-surface3d-bending-extruded.in <https://github.com/oofem |
   |                          | /oofem/blob/devel/tests/regression/sm/iga-surface3d-bending-extruded.in>`_,                  |
   |                          | `sm/iga-surface3d-checks.sh <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/i |
   |                          | ga-surface3d-checks.sh>`_                                                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+

.. table:: nurbs3dsurfaceelement element summary
   :name: nurbs3dsurfaceelementsummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | nurbs3dsurfaceelement                                                                        |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | Surface energy on a NURBS surface in space                                                   |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Specific parameters      | :elemparam:`weights{ra}`                                                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Parameters               | :param:`weights`: one weight per control point, in the order of the nodes, finite and        |
   |                          | positive. Only their ratios matter. The weights are divided by the largest one, and the      |
   |                          | resulting smallest value must be at least the smallest positive normal double-precision      |
   |                          | value (approximately :math:`2.225\,10^{-308}`).                                              |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Three dofs (u-displacement, v-displacement, w-displacement) in each control point.           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | Rational B-spline surface of the degrees :param:`degree` (two values, each at least 1);      |
   |                          | control points with three coordinates.                                                       |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | :param:`nip` Gauss points in each knot span (a square number). The energy is per unit area   |
   |                          | of the reference surface.                                                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | A :param:`simplesurfacecs` cross section with a surface material; the thickness is not used. |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 1 (0 stops the analysis).                                                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Features                 | Bending (second gradient), see :ref:`IGASecondGradient`; VTK export of the curvature.        |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/iga-nurbs-surface3d-bending.in <https://github.com/oofem/oofem/blob/devel/tests/regressi |
   |                          | on/sm/iga-nurbs-surface3d-bending.in>`_, `sm/iga-nurbs-axisym-checks.sh <https://github.com/ |
   |                          | oofem/oofem/blob/devel/tests/regression/sm/iga-nurbs-axisym-checks.sh>`_                     |
   +--------------------------+----------------------------------------------------------------------------------------------+

.. _IGASecondGradient:

Second gradient materials
-------------------------

Some materials depend also on the gradient of the deformation gradient, :math:`W(\mathbf{F}, \nabla\mathbf{F})`:
:param:`gradientsimopistermat` and :param:`gradientmooneyrivlin` in the bulk (see the hyperelastic materials in the
Material Library Manual) and the bending of :param:`surfacebendingmat` on the surfaces (see the surface materials).
The elements :param:`bsplineplanestrainelement`, :param:`bsplineaxisymelement`, :param:`nurbs3delement`,
:param:`bsplineplanestrainsurfaceelement`, :param:`bsplineaxisymsurfaceelement`, :param:`bspline3dsurfaceelement`
and :param:`nurbs3dsurfaceelement` support them: the element recognizes such a material from its cross section,
evaluates :math:`\nabla\mathbf{F}` from the second derivatives of the basis functions and adds the virtual work of
the second order stress :math:`\mathbf{A} = \partial W / \partial \nabla\mathbf{F}` to that of :math:`\mathbf{P}`.
The analysis stops unless

* :param:`nlgeo` is 1,
* the patch is :math:`C^1` continuous: the degree is at least 2 and every interior knot has a multiplicity of at
  most :math:`p-1`, in every parametric direction,
* all integration points of the element have a second gradient material.

Use the listed bulk elements for the gradient bulk materials and the listed surface elements for bending.
The continuity check applies inside each patch. Sharing boundary control points with a compatible trace basis
ties the displacement values. The first derivatives across patch boundaries require compatible constraints
relating the control points on both sides.
The same applies across a seam where the two sides of a surface are joined. A pole, where the surface
parametrization loses rank, is a separate issue of geometric regularity.

Symmetry conditions have to keep the slope as well. Where a coordinate plane of symmetry cuts the patch
perpendicularly, the control points in the plane get a zero normal displacement, and the control points of the
next row get the in-plane displacements of their neighbours in the plane (simple slave dofs, ``doftype 1`` with
``mastermask`` in the node records). Example: ``iga-nurbs3d-gradient-axisym.in``, a quarter of a tube cut by two
planes.
The standard degree-2 representation of a full circle with double knots at the quarters gives only a
:math:`C^0` guarantee for the displacement space there, even though the geometry is circular. For an
axisymmetric problem with these symmetry planes, one can model a quarter or half instead.

.. _IGAVTKExport:

VTK export
----------

The composite VTK export (:param:`vtkxml`) of the B-spline and NURBS elements samples each knot span in
:param:`numexp` points per parametric direction, equally spaced in the parameters and including the ends of the
span, and connects them by lines (curves), quadrilaterals (two parametric directions, also the surfaces in space)
or hexahedra (:param:`nurbs3delement`). A larger :param:`numexp` follows a curved geometry more closely.
Exclude :param:`tsplineplanestresselement` from :param:`vtkxml` by selecting sets of supported elements with
:param:`regionsets`. An export region containing a T-spline element stops with an unsupported-geometry error.
Omit :param:`numexp` from the T-spline element record.

* The positions and the primary variable DisplacementVector are interpolated from the control points. Other
  primary variables stop the analysis.
* The surface elements with a bending material export the internal variable IST_CurvatureTensor,
  :math:`\mathbf{K} = -\mathbf{n} \cdot \nabla\mathbf{F}` with the current normal :math:`\mathbf{n}`: the curvature
  of the deformed surface in the reference coordinates (unchanged by a rigid motion), evaluated at the export point
  (nine components, row by row). Request it with ``vtkxml tstep_all domain_all primvars 1 1 vars 1 11`` for a
  region of compatible bending elements. An element whose surface material has no bending stiffness stops the
  analysis with an error when this output is requested.
* The composite patch exporter writes zeros for other requested internal variables and for all cell variables.
* The :param:`ipvars` output of :param:`vtkxml` uses the default integration rule, which is the first knot span
  of an IGA patch. Use :param:`gpexportmodule` for Gauss-point values in all spans.
* A hexahedron of a left-handed parametrization is written with the reversed vertex order, so that its volume is
  positive. The exporter checks the signed Jacobian at the corners, the eight Gauss points and the centre.
  If a sampled Jacobian is nonpositive in the chosen orientation, or the orientation cannot be determined, a
  warning asks for a larger :param:`numexp`. The check samples the geometry at these points only.
