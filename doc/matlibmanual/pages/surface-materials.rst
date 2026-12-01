.. _SurfaceMaterials:

Surface materials
=================

Hyperelastic materials of the surface elements (see the surface elements in the Element Library Manual), which get
them from a :param:`simplesurfacecs` cross section. They are formulated for large deformations only, so the elements
have to use :param:`nlgeo` 1.

The element hands over the surface deformation gradient :math:`\mathbf{F}` (nine components in the order 11, 22, 33,
23, 13, 12, 32, 31, 21) and the unit normal :math:`\mathbf{N}` of the reference surface, both in the same orthonormal
frame and with :math:`\mathbf{F}\mathbf{N} = \mathbf{0}`. The Lagrange surface elements use the frame of the element,
the IGA surface elements global coordinates.
With the surface identity :math:`\mathbf{I}_s = \mathbf{I} - \mathbf{N} \otimes \mathbf{N}`, the area ratio
:math:`J = |\mathrm{cof}(\mathbf{F}) \mathbf{N}|` and the norm :math:`|\mathbf{F}| = \sqrt{\mathbf{F} : \mathbf{F}}`,
the energy :math:`W` below is per unit area of the reference surface, and the material returns the first
Piola-Kirchhoff stress :math:`\mathbf{P} = \partial W / \partial \mathbf{F}`. The surface Cauchy stress
:math:`\mathbf{P}\mathbf{F}^T / J` is stored as the Cauchy stress of the integration point, in the frame of
:math:`\mathbf{F}`.

The energy coefficients are optional, default to zero and can be scaled by time functions. See
:ref:`SurfaceMaterialsTime`. The density :param:`d` is required and is a mass per unit reference area. For
example, the Lagrange surface elements use it with :param:`DeadWeight`.

Membrane
--------

The energy of the material :param:`surfacemembranemat` is

.. math::
   :label: surfaceMembraneEnergy

   W(\mathbf{F}) = \gamma J + \alpha |\mathbf{F}| + \frac{1}{2} \alpha_s (J - 1)^2
   + \mu \left( \frac{1}{2} |\mathbf{F}|^2 - 1 - \ln J \right) + \frac{\lambda}{2} (\ln J)^2 .

The terms :math:`\gamma J` (surface tension) and :math:`\alpha |\mathbf{F}|` are the isotropic model of
M. Horák, M. Šmejkal and M. Kružík, *Surface-polyconvex models for soft elastic solids*, J. Mech. Phys. Solids 204 (2025)
106250, `equation (90) <https://doi.org/10.1016/j.jmps.2025.106250>`_. For nonnegative :math:`\gamma` and
:math:`\alpha` they give a convex, positively one-homogeneous function of the independent variables
:math:`\mathbf{F}\times\mathbf{N}` and :math:`\mathrm{cof}(\mathbf{F})\mathbf{N}`. Here
:math:`|\mathbf{F}\times\mathbf{N}|=|\mathbf{F}|` because :math:`\mathbf{F}\mathbf{N}=\mathbf{0}`. If time
functions are used, the sign condition applies to the scaled coefficients. The existence theorem in the paper
has additional hypotheses. The optional :math:`\alpha_s`, :math:`\mu` and :math:`\lambda` terms extend the
isotropic model beyond that one-homogeneous energy.
This material has no bending stiffness and rejects a nonzero :param:`omega`; bending needs
:param:`surfacebendingmat`.

.. table:: Surface membrane - summary.
   :name: SurfaceMembraneMat_table
   :widths: 20 94

   +--------------------+----------------------------------------------------------------------------------------------+
   | Description        | Isotropic surface membrane: surface tension and surface elasticity                           |
   +--------------------+----------------------------------------------------------------------------------------------+
   | Record Format      | :descitem:`surfacemembranemat` :elemparam:`num{in}` :elemparam:`d{rn}`                       |
   |                    | :optelemparam:`gamma{rn}` :optelemparam:`gamma_ltf{in}` :optelemparam:`alpha{rn}`            |
   |                    | :optelemparam:`alpha_ltf{in}` :optelemparam:`alphas{rn}` :optelemparam:`alphas_ltf{in}`      |
   |                    | :optelemparam:`mu{rn}` :optelemparam:`mu_ltf{in}` :optelemparam:`lambda{rn}`                 |
   |                    | :optelemparam:`lambda_ltf{in}` :optelemparam:`checktangent{rn}`                              |
   +--------------------+----------------------------------------------------------------------------------------------+
   | Parameters         | - material number                                                                            |
   |                    | - :param:`d` material density                                                                |
   |                    | - :param:`gamma` surface tension :math:`\gamma`                                              |
   |                    | - :param:`alpha` coefficient :math:`\alpha` of :math:`|\mathbf{F}|`                          |
   |                    | - :param:`alphas` coefficient :math:`\alpha_s` of the area term                              |
   |                    | - :param:`mu`, :param:`lambda` the neo-Hookean coefficients :math:`\mu`, :math:`\lambda`     |
   |                    | - :param:`gamma_ltf`, :param:`alpha_ltf`, :param:`alphas_ltf`, :param:`mu_ltf`,              |
   |                    |   :param:`lambda_ltf` time functions of the parameters, see :ref:`SurfaceMaterialsTime`      |
   |                    | - :param:`checktangent` tolerance of the check of the tangent stiffness, see                 |
   |                    |   :ref:`SurfaceMaterialsCheck`                                                               |
   +--------------------+----------------------------------------------------------------------------------------------+
   | Supported modes    | 3dMat, through the surface elements and :param:`simplesurfacecs`                             |
   +--------------------+----------------------------------------------------------------------------------------------+
   | Elements           | All surface elements, Lagrange and IGA.                                                      |
   +--------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples     | `sm/surface-membrane-parameters.in <https://github.com/oofem/oofem/blob/devel/tests/regressi |
   |                    | on/sm/surface-membrane-parameters.in>`_, `sm/surface-lagrange-3d.in <https://github.com/oofe |
   |                    | m/oofem/blob/devel/tests/regression/sm/surface-lagrange-3d.in>`_,                            |
   |                    | `sm/surface-tangent-check.in <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/ |
   |                    | surface-tangent-check.in>`_, `sm/surface-calm-reference-load.in <https://github.com/oofem/oo |
   |                    | fem/blob/devel/tests/regression/sm/surface-calm-reference-load.in>`_,                        |
   |                    | `sm/iga-surface-reactions.in <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/ |
   |                    | iga-surface-reactions.in>`_, `sm/iga-surface3d-curved.in <https://github.com/oofem/oofem/blo |
   |                    | b/devel/tests/regression/sm/iga-surface3d-curved.in>`_,                                      |
   |                    | `sm/surface-input-checks.sh <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/s |
   |                    | urface-input-checks.sh>`_                                                                    |
   +--------------------+----------------------------------------------------------------------------------------------+

Membrane with bending stiffness
-------------------------------

The material :param:`surfacebendingmat` adds the bending energy to the membrane :eq:`surfaceMembraneEnergy`:

.. math::

   W(\mathbf{F}, \nabla \mathbf{F}) = W_{membrane}(\mathbf{F}) + \frac{1}{2} \omega J (H - H_0)^2, \qquad
   H = \frac{1}{2} \mathrm{tr}\, \mathbf{b}, \qquad
   \mathbf{b} = -\mathbf{F}^{+T} \mathbf{K} \mathbf{F}^{+}, \qquad
   K_{jk} = -n_i \frac{\partial F_{ij}}{\partial X_k},

where :math:`\mathbf{n}` is the unit normal of the deformed surface (oriented by :math:`\mathbf{N}`) and
:math:`\mathbf{F}^{+}` the pseudoinverse of :math:`\mathbf{F}`. :math:`H` is the mean curvature of the deformed
surface; :math:`\mathbf{b}` is minus the surface gradient of :math:`\mathbf{n}`, so a sphere of radius :math:`R`
with the outward normal has :math:`H = -1/R`. The spontaneous curvature :math:`H_0` is chosen by :param:`useh0`:
0 (default) :math:`H_0 = 0`; 1 the mean curvature of the reference surface, so that the reference shape is free of
bending stress; 2 the value :param:`h0`, which is then required (and allowed only then). The sign of the curvature,
and so that of :param:`h0`, follows the orientation of the reference normal given by the element; reversing the
orientation needs the opposite :param:`h0` for the same preferred shape.

The bending term needs the second gradient of the deformation, which only :math:`C^1` continuous elements provide.
These are the IGA surface elements of degree at least 2 whose interior knots have multiplicities at most the degree
minus 1 (see the IGA elements in the Element Library Manual); the other surface elements reject this material, even
with :math:`\omega = 0`.

.. table:: Surface membrane with bending stiffness - summary.
   :name: SurfaceBendingMat_table
   :widths: 20 94

   +--------------------+----------------------------------------------------------------------------------------------+
   | Description        | Isotropic surface membrane with bending stiffness                                            |
   +--------------------+----------------------------------------------------------------------------------------------+
   | Record Format      | :descitem:`surfacebendingmat` :elemparam:`num{in}` :elemparam:`d{rn}`                        |
   |                    | :optelemparam:`gamma{rn}` :optelemparam:`gamma_ltf{in}` :optelemparam:`alpha{rn}`            |
   |                    | :optelemparam:`alpha_ltf{in}` :optelemparam:`alphas{rn}` :optelemparam:`alphas_ltf{in}`      |
   |                    | :optelemparam:`mu{rn}` :optelemparam:`mu_ltf{in}` :optelemparam:`lambda{rn}`                 |
   |                    | :optelemparam:`lambda_ltf{in}` :optelemparam:`omega{rn}` :optelemparam:`omega_ltf{in}`       |
   |                    | :optelemparam:`useh0{in}` :optelemparam:`h0{rn}` :optelemparam:`checktangent{rn}`            |
   +--------------------+----------------------------------------------------------------------------------------------+
   | Parameters         | - the parameters of :param:`surfacemembranemat`                                              |
   |                    | - :param:`omega` bending modulus :math:`\omega`, :param:`omega_ltf` its time function        |
   |                    | - :param:`useh0` choice of the spontaneous curvature :math:`H_0` (0, 1 or 2, default 0)      |
   |                    | - :param:`h0` spontaneous curvature :math:`H_0` for :param:`useh0` 2                         |
   +--------------------+----------------------------------------------------------------------------------------------+
   | Supported modes    | 3dMat, through the surface elements and :param:`simplesurfacecs`                             |
   +--------------------+----------------------------------------------------------------------------------------------+
   | Elements           | :param:`bsplineplanestrainsurfaceelement`, :param:`bsplineaxisymsurfaceelement`,             |
   |                    | :param:`bspline3dsurfaceelement` and :param:`nurbs3dsurfaceelement` of degree at least 2     |
   |                    | with :math:`C^1` continuity.                                                                 |
   +--------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples     | `sm/iga-surface-bending-curve.in <https://github.com/oofem/oofem/blob/devel/tests/regression |
   |                    | /sm/iga-surface-bending-curve.in>`_, `sm/iga-surface-rigid.in <https://github.com/oofem/oofe |
   |                    | m/blob/devel/tests/regression/sm/iga-surface-rigid.in>`_,                                    |
   |                    | `sm/surface-bending-reference.in <https://github.com/oofem/oofem/blob/devel/tests/regression |
   |                    | /sm/surface-bending-reference.in>`_, `sm/iga-surface3d-bending.in <https://github.com/oofem/ |
   |                    | oofem/blob/devel/tests/regression/sm/iga-surface3d-bending.in>`_,                            |
   |                    | `sm/iga-surface3d-bending-extruded.in <https://github.com/oofem/oofem/blob/devel/tests/regre |
   |                    | ssion/sm/iga-surface3d-bending-extruded.in>`_,                                               |
   |                    | `sm/iga-nurbs-surface3d-bending.in <https://github.com/oofem/oofem/blob/devel/tests/regressi |
   |                    | on/sm/iga-nurbs-surface3d-bending.in>`_, `sm/surface-tangent-check.in <https://github.com/oo |
   |                    | fem/oofem/blob/devel/tests/regression/sm/surface-tangent-check.in>`_,                        |
   |                    | `sm/surface-bending-support.sh <https://github.com/oofem/oofem/blob/devel/tests/regression/s |
   |                    | m/surface-bending-support.sh>`_                                                              |
   +--------------------+----------------------------------------------------------------------------------------------+

Anisotropic membrane
--------------------

The material :param:`anisosurfacemembranemat` adds the energy of one family of fibres to the membrane
:eq:`surfaceMembraneEnergy`. See Horák, Šmejkal and Kružík, J. Mech. Phys. Solids 204 (2025) 106250,
`equation (100) <https://doi.org/10.1016/j.jmps.2025.106250>`_:

.. math::

   W(\mathbf{F}) = W_{membrane}(\mathbf{F}) + \eta |\mathbf{F}\mathbf{a}|
   + \beta \sqrt{|\mathbf{C}\mathbf{a}|}, \qquad \mathbf{C} = \mathbf{F}^T \mathbf{F},

with the unit fibre direction :math:`\mathbf{a}` in the plane of the element (the energy is even in
:math:`\mathbf{a}`, so its sign does not matter). The direction is given in global coordinates in one of two ways;
the material rotates it into the frame of the element, keeps its part in the element plane and normalizes it.

- :param:`anisodir` of the element (only :param:`triangularsurface`) is a general direction for any fibre layout,
  e.g. computed for each element by a script.
- Otherwise :param:`p_1` and :param:`p_2` of the material define an axis, a construction made for fibres wound
  around it. The vector

  .. math::

     \mathbf{m} = (\mathbf{X} - \mathbf{p}_1) \times (\mathbf{X} - \mathbf{p}_2)

  is normal to the plane through the integration point :math:`\mathbf{X}` and the axis, so it points along the
  circle through :math:`\mathbf{X}` around the axis. By default :math:`\mathbf{a}` is the normalized part of
  :math:`\mathbf{m}` in the element plane, fibres along the parallels; :param:`meridional` 1 rotates it by 90
  degrees in that plane, fibres along the meridians. With :param:`anisodir` of the element, :param:`meridional` is
  not used.

On a surface of revolution about the axis (a sphere with its centre on the axis, a cylinder, a cone)
:math:`\mathbf{m}` is tangent, so the two options give exactly the parallels and the meridians. On a mesh of flat
elements this holds only approximately, and on other surfaces :math:`\mathbf{m}` has a normal part: the meridional
fibres then lie in the plane through the axis and :math:`\mathbf{X}`, the default ones are perpendicular to them in
the surface. On the axis, or where the circle is normal to the element (when the part of the direction in the element
plane is zero or only round-off), there is no fibre direction and the analysis stops; so does an :param:`anisodir`
normal to the element.

The direction is rotated with the frame of the element, so only the spatial Lagrange surface elements support this
material; other elements stop the analysis.

.. table:: Anisotropic surface membrane - summary.
   :name: AnisoSurfaceMembraneMat_table
   :widths: 20 94

   +--------------------+----------------------------------------------------------------------------------------------+
   | Description        | Surface membrane with one family of fibres                                                   |
   +--------------------+----------------------------------------------------------------------------------------------+
   | Record Format      | :descitem:`anisosurfacemembranemat` :elemparam:`num{in}` :elemparam:`d{rn}`                  |
   |                    | :optelemparam:`gamma{rn}` :optelemparam:`gamma_ltf{in}` :optelemparam:`alpha{rn}`            |
   |                    | :optelemparam:`alpha_ltf{in}` :optelemparam:`alphas{rn}` :optelemparam:`alphas_ltf{in}`      |
   |                    | :optelemparam:`mu{rn}` :optelemparam:`mu_ltf{in}` :optelemparam:`lambda{rn}`                 |
   |                    | :optelemparam:`lambda_ltf{in}` :optelemparam:`p_1{ra}` :optelemparam:`p_2{ra}`               |
   |                    | :optelemparam:`meridional{in}` :optelemparam:`eta{rn}` :optelemparam:`eta_ltf{in}`           |
   |                    | :optelemparam:`beta{rn}` :optelemparam:`beta_ltf{in}` :optelemparam:`checktangent{rn}`       |
   +--------------------+----------------------------------------------------------------------------------------------+
   | Parameters         | - the parameters of :param:`surfacemembranemat` (no bending: a nonzero :param:`omega` is     |
   |                    |   rejected)                                                                                  |
   |                    | - :param:`p_1`, :param:`p_2` two different points on the axis of the fibres, three           |
   |                    |   components each, given together; required unless every element gives :param:`anisodir`     |
   |                    | - :param:`meridional` 1 puts the fibres along the meridians of the axis instead of the       |
   |                    |   parallels (0 or 1, default 0; needs :param:`p_1` and :param:`p_2`)                         |
   |                    | - :param:`eta`, :param:`beta` the fibre coefficients :math:`\eta`, :math:`\beta`,            |
   |                    |   :param:`eta_ltf`, :param:`beta_ltf` their time functions                                   |
   +--------------------+----------------------------------------------------------------------------------------------+
   | Supported modes    | 3dMat, through the surface elements and :param:`simplesurfacecs`                             |
   +--------------------+----------------------------------------------------------------------------------------------+
   | Elements           | :param:`quadsurface`, :param:`quadsurfacequadratic`, :param:`triangularsurface`,             |
   |                    | :param:`triangularsurfacequadratic`.                                                         |
   +--------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples     | `sm/surface-tangent-check.in <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/ |
   |                    | surface-tangent-check.in>`_, `sm/surface-input-checks.sh <https://github.com/oofem/oofem/blo |
   |                    | b/devel/tests/regression/sm/surface-input-checks.sh>`_                                       |
   +--------------------+----------------------------------------------------------------------------------------------+

.. _SurfaceMaterialsTime:

Time dependence of the parameters
---------------------------------

Each parameter can follow its own time function: :param:`gamma_ltf` for :param:`gamma`, :param:`alpha_ltf` for
:param:`alpha`, :param:`alphas_ltf` for :param:`alphas`, :param:`mu_ltf` for :param:`mu`, :param:`lambda_ltf` for
:param:`lambda`, :param:`omega_ltf` for :param:`omega`, :param:`eta_ltf` for :param:`eta` and :param:`beta_ltf` for
:param:`beta`. An input coefficient :math:`c` with a time function :math:`f` is evaluated as :math:`c f(t)`
at the intrinsic time of the step. Without a time function, the coefficient is constant. A time-function index
must name a defined function, and its coefficient must be specified. For example,
:math:`\gamma(t) = \gamma_0 + \gamma_1 t` is :param:`gamma` 1 with the time function
:math:`f(t) = \gamma_0 + \gamma_1 t` (``PiecewiseLinFunction`` or ``UsrDefLTF``).

.. _SurfaceMaterialsCheck:

Check of the tangent stiffness
------------------------------

:param:`checktangent` greater than 0 compares, at every evaluation of the tangent stiffness, the derivative
:math:`\partial\mathbf{P}/\partial\mathbf{F}` (for :param:`surfacebendingmat` also the derivatives of the second
order stress) with central finite differences and stops the analysis when the relative difference exceeds the given
tolerance; a negative value only writes the differences to the log, and 0 (the default) switches the check off. It
is meant for testing and makes the computation considerably slower. A non-finite compared value stops the analysis,
also when only logging is requested.
