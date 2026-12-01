.. _SurfaceElements:

Surface elements
================

The surface elements add a surface energy (surface tension, a surface membrane) to a body modelled by ordinary bulk
elements. A surface element has no volume of its own: it is defined on the nodes of the bulk elements on the
boundary, so that the surface deforms together with the bulk, and it takes a surface material (see the surface
materials in the Material Library Manual) from a :param:`simplesurfacecs` cross section. The elements on this page
interpolate by Lagrange polynomials and are only :math:`C^0` continuous.
The IGA surface elements, B-spline and NURBS curves and surfaces which can also carry bending, are described with
the IGA elements in :ref:`IGASurfaceElements`.

Kinematics
----------

Use ``nlgeo 1`` and the total Lagrangian formulation (``nonlinform 1``, the default in the engineering model).
See :doc:`geometric-nonlinear-analysis`. Each element works in an orthonormal frame
:math:`(\mathbf{e}_1, \mathbf{e}_2, \mathbf{e}_3)` whose axis
:math:`\mathbf{e}_3` is the unit normal of the reference surface. The surface deformation gradient

.. math::

   \mathbf{F} = \mathbf{I}_s + \nabla_s \mathbf{u}, \qquad
   \mathbf{I}_s = \mathbf{I} - \mathbf{e}_3 \otimes \mathbf{e}_3,

with the surface gradient :math:`\nabla_s \mathbf{u}` of the displacement, has nine components in this frame, in
the order 11, 22, 33, 23, 13, 12, 32, 31, 21, and :math:`\mathbf{F} \mathbf{e}_3 = \mathbf{0}`. The material gets
:math:`\mathbf{F}` and the normal :math:`\mathbf{N} = \mathbf{e}_3` and returns the first Piola-Kirchhoff stress;
the energy is integrated over the reference surface.

* The planar elements :param:`lineplanestrainsurface` and :param:`axilinesurface` are straight segments in the
  :math:`xy` plane. :math:`\mathbf{e}_1` is the unit tangent :math:`\mathbf{t}` from node 1 to node 2,
  :math:`\mathbf{e}_2 = \mathbf{e}_z` the out-of-plane direction (the hoop direction of the axisymmetric element),
  and :math:`\mathbf{e}_3 = \mathbf{t} \times \mathbf{e}_z = (t_y, -t_x)` the in-plane normal. It points to the
  right of the direction from node 1 to node 2, i.e. outwards on a boundary traversed counterclockwise, as the
  normal of the IGA curves. The
  out-of-plane stretch is 1 in plane strain and :math:`r/R = 1 + u_r/R` in axisymmetry. Here :math:`R` is the
  reference radius (the :math:`x` coordinate), :math:`r` is the deformed radius, :math:`u_r` is the radial
  displacement and the axis of rotation is :math:`y`. The axisymmetric element integrates over the surface per
  radian. In plane strain the reference area is the length of the segment times the required cross-section
  thickness. Use the same thickness in the surface and adjacent plane strain bulk elements.

* The spatial elements :param:`quadsurface`, :param:`quadsurfacequadratic`, :param:`triangularsurface` and
  :param:`triangularsurfacequadratic` are flat. :math:`\mathbf{e}_1 = (\mathbf{X}_2 - \mathbf{X}_1) /
  |\mathbf{X}_2 - \mathbf{X}_1|` points from node 1 to node 2, :math:`\mathbf{e}_3` is
  :math:`\mathbf{e}_1 \times (\mathbf{X}_3 - \mathbf{X}_1)` normalized, so the normal follows the order of the nodes
  by the right-hand rule, and :math:`\mathbf{e}_2 = \mathbf{e}_3 \times \mathbf{e}_1`. The geometry is given by the
  coordinates of the nodes in the plane of :math:`\mathbf{e}_1, \mathbf{e}_2`, so all nodes, also the midside
  nodes, have to lie in the plane of the corners 1, 2 and 3. The distance tolerance is :math:`10^{-4}` times the
  largest absolute coordinate difference from node 1, taken over all nodes and coordinate components. This
  accommodates rounding of the written coordinates. The energy is per unit reference area.

The unknowns are the displacements of the nodes in global coordinates, which the elements rotate to their frame. The
isotropic surface energies do not depend on the orientation of the normal.

The elements provide no second gradient of the deformation, so they reject a material with bending stiffness
(:param:`surfacebendingmat`, even with a zero bending modulus).

Input checks, loads and output
------------------------------

The elements require ``nlgeo 1`` and a :param:`simplesurfacecs` cross section with a supported surface material.
The analysis stops for

* the updated Lagrangian formulation (``nonlinform 2``),
* a :param:`lineplanestrainsurface` whose cross section has no thickness :param:`thick`,
* a non-finite node coordinate, a segment of zero length, or coinciding or collinear corners 1, 2, 3,
* a node off the plane of the corners 1, 2, 3 (see above),
* a folded quadrilateral, i.e. a negative Jacobian at an integration point,
* an :param:`axilinesurface` with a node at a negative radius or with a zero radius at an integration point; a node
  on the axis is allowed.

Nodal loads and body forces (:param:`DeadWeight`, rotated into the frame of the element) are supported. Point loads
(:param:`PointLoad`) and edge and surface loads stop the analysis, since they are not implemented in the frame of the
element; give them as nodal loads.

The integration points store :math:`\mathbf{F}`, :math:`\mathbf{P}` and the surface Cauchy stress of the material
in the frame of the element. The elements also report the displacement at the integration point in global
coordinates (IST_DisplacementVector) and :math:`\mathbf{F}` in global coordinates,
:math:`\mathbf{R}^T \mathbf{F} \mathbf{R}` with the rotation :math:`\mathbf{R}` to the frame of the element
(IST_GlobalDeformationGradientTensor, 165); :param:`triangularsurface` also the fibre direction :param:`anisodir` as
given (IST_AnisotropyDirection, 166).

Planar surface elements
-----------------------

.. table:: lineplanestrainsurface element summary
   :name: lineplanestrainsurfacesummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | lineplanestrainsurface                                                                       |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | Straight two-node surface segment of a plane strain body                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Specific parameters      | :optelemparam:`NIP{in}`                                                                      |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Parameters               | :param:`NIP`: number of integration points.                                                  |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Two dofs (u-displacement, v-displacement) in each node.                                      |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | Linear approximation of the displacements and the geometry.                                  |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | Gauss integration with 2 points by default, which :param:`NIP` changes.                      |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | A :param:`simplesurfacecs` cross section with a surface material and the thickness           |
   |                          | :param:`thick`, which multiplies the length of the segment.                                  |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 1 (0 stops the analysis).                                                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/surface-membrane-parameters.in <https://github.com/oofem/oofem/blob/devel/tests/regressi |
   |                          | on/sm/surface-membrane-parameters.in>`_, `sm/surface-calm-reference-load.in <https://github. |
   |                          | com/oofem/oofem/blob/devel/tests/regression/sm/surface-calm-reference-load.in>`_,            |
   |                          | `sm/iga-surface-reactions.in <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/ |
   |                          | iga-surface-reactions.in>`_, `sm/surface-input-checks.sh <https://github.com/oofem/oofem/blo |
   |                          | b/devel/tests/regression/sm/surface-input-checks.sh>`_,                                      |
   |                          | `sm/surface-bending-support.sh <https://github.com/oofem/oofem/blob/devel/tests/regression/s |
   |                          | m/surface-bending-support.sh>`_                                                              |
   +--------------------------+----------------------------------------------------------------------------------------------+

.. table:: axilinesurface element summary
   :name: axilinesurfacesummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | axilinesurface                                                                               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | Straight two-node segment of an axisymmetric surface (a surface of revolution)               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Specific parameters      | :optelemparam:`NIP{in}`                                                                      |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Parameters               | :param:`NIP`: number of integration points.                                                  |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Two dofs (radial u-displacement, axial v-displacement) in each node.                         |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | Linear approximation of the displacements and the geometry.                                  |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | Gauss integration with 2 points by default, which :param:`NIP` changes.                      |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | A :param:`simplesurfacecs` cross section with a surface material; the thickness is not used. |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 1 (0 stops the analysis).                                                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/iga-surface-reactions.in <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/ |
   |                          | iga-surface-reactions.in>`_, `sm/surface-input-checks.sh <https://github.com/oofem/oofem/blo |
   |                          | b/devel/tests/regression/sm/surface-input-checks.sh>`_                                       |
   +--------------------------+----------------------------------------------------------------------------------------------+

Spatial surface elements
------------------------

The node numbering of the spatial elements is that of the plane stress elements with the same interpolation, see
the figures of :ref:`PlaneStress2d <Planestress2dfig>`, :ref:`QPlaneStress2d <qplanstrssfig>`,
:ref:`TrPlaneStress2d <TrPlanestressfig>` and :ref:`QTrPlStr <qtrplanstressfig>`.

.. table:: quadsurface element summary
   :name: quadsurfacesummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | quadsurface                                                                                  |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | Flat four-node quadrilateral surface element in 3D                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Specific parameters      | :optelemparam:`NIP{in}`                                                                      |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Parameters               | :param:`NIP`: number of integration points.                                                  |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Three dofs (u-displacement, v-displacement, w-displacement) in each node.                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | Bilinear approximation of the displacements and the geometry.                                |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | Gauss integration with 4 points by default, which :param:`NIP` changes.                      |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | A :param:`simplesurfacecs` cross section with a surface material; the thickness is not used. |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 1 (0 stops the analysis).                                                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/surface-lagrange-3d.in <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/su |
   |                          | rface-lagrange-3d.in>`_, `sm/iga-surface3d-quad.in <https://github.com/oofem/oofem/blob/deve |
   |                          | l/tests/regression/sm/iga-surface3d-quad.in>`_, `sm/surface-input-checks.sh <https://github. |
   |                          | com/oofem/oofem/blob/devel/tests/regression/sm/surface-input-checks.sh>`_                    |
   +--------------------------+----------------------------------------------------------------------------------------------+

.. table:: quadsurfacequadratic element summary
   :name: quadsurfacequadraticsummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | quadsurfacequadratic                                                                         |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | Flat eight-node quadrilateral surface element in 3D                                          |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Specific parameters      | :optelemparam:`NIP{in}`                                                                      |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Parameters               | :param:`NIP`: number of integration points.                                                  |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Three dofs (u-displacement, v-displacement, w-displacement) in each node.                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | Quadratic (serendipity) approximation of the displacements and the geometry.                 |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | Gauss integration with 16 points by default, which :param:`NIP` changes.                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | A :param:`simplesurfacecs` cross section with a surface material; the thickness is not used. |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 1 (0 stops the analysis).                                                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/surface-lagrange-3d.in <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/su |
   |                          | rface-lagrange-3d.in>`_, `sm/surface-input-checks.sh <https://github.com/oofem/oofem/blob/de |
   |                          | vel/tests/regression/sm/surface-input-checks.sh>`_                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+

.. table:: triangularsurface element summary
   :name: triangularsurfacesummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | triangularsurface                                                                            |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | Flat three-node triangular surface element in 3D                                             |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Specific parameters      | :optelemparam:`NIP{in}` :optelemparam:`anisodir{ra}`                                         |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Parameters               | :param:`NIP`: number of integration points.                                                  |
   |                          |                                                                                              |
   |                          | :param:`anisodir`: the fibre direction for the anisotropic surface material, three           |
   |                          | components in global coordinates; its part in the plane of the element, normalized, is used. |
   |                          | It replaces the direction defined by :param:`p_1` and :param:`p_2` of the material and has   |
   |                          | to be a finite nonzero vector with a nonzero part in the plane of the element.               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Three dofs (u-displacement, v-displacement, w-displacement) in each node.                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | Linear approximation of the displacements and the geometry.                                  |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | Gauss integration with one point by default, which :param:`NIP` changes.                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | A :param:`simplesurfacecs` cross section with a surface material; the thickness is not used. |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 1 (0 stops the analysis).                                                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/surface-lagrange-3d.in <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/su |
   |                          | rface-lagrange-3d.in>`_, `sm/surface-tangent-check.in <https://github.com/oofem/oofem/blob/d |
   |                          | evel/tests/regression/sm/surface-tangent-check.in>`_,                                        |
   |                          | `sm/surface-input-checks.sh <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/s |
   |                          | urface-input-checks.sh>`_                                                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+

.. table:: triangularsurfacequadratic element summary
   :name: triangularsurfacequadraticsummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | triangularsurfacequadratic                                                                   |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | Flat six-node triangular surface element in 3D                                               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Specific parameters      | :optelemparam:`NIP{in}`                                                                      |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Parameters               | :param:`NIP`: number of integration points.                                                  |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Three dofs (u-displacement, v-displacement, w-displacement) in each node.                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | Quadratic approximation of the displacements and the geometry.                               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | Gauss integration with 4 points by default, which :param:`NIP` changes.                      |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | A :param:`simplesurfacecs` cross section with a surface material; the thickness is not used. |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 1 (0 stops the analysis).                                                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/surface-lagrange-3d.in <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/su |
   |                          | rface-lagrange-3d.in>`_                                                                      |
   +--------------------------+----------------------------------------------------------------------------------------------+
