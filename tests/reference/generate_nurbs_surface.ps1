<#
Regenerate the independent generally weighted NURBS surface regression.
Example: powershell -NoProfile -File tests/reference/generate_nurbs_surface.ps1
Requires only PowerShell/.NET System.Numerics; it never runs or links OOFEM.
Use -OutputPath for a separate reference input, or -Check to verify the committed file without writing.
#>
param(
    [string]$OutputPath = (Join-Path $PSScriptRoot '../sm/iga-nurbs-surface3d-general.in'),
    [switch]$Check
)
$ErrorActionPreference = 'Stop'
[Threading.Thread]::CurrentThread.CurrentCulture = [Globalization.CultureInfo]::InvariantCulture
Add-Type -Path (Join-Path $PSScriptRoot 'nurbs_surface_energy.cs') -ReferencedAssemblies System.Numerics
[NurbsSurfaceEnergyReference]::Initialize()
$x = [NurbsSurfaceEnergyReference]::X
$d = [NurbsSurfaceEnergyReference]::D
$force = [NurbsSurfaceEnergyReference]::Forces($d, 1, $true)

function F([double]$value) {
    return $value.ToString('G17', [Globalization.CultureInfo]::InvariantCulture)
}

$lines = [Collections.Generic.List[string]]::new()
$lines.Add('iga-nurbs-surface3d-general.out')
$lines.Add('General NURBS surface: nonseparable weights, unequal degrees, nonaffine deformation and bending')
$lines.Add('StaticStructural nsteps 1 deltat 1 rtolv 1.e-11 maxiter 25 manrmsteps 1 nmodules 1')
$lines.Add('errorcheck')
$lines.Add('domain 3d')
$lines.Add('OutputManager tstep_all dofman_all element_all')
$lines.Add('ndofman 20 nelem 1 ncrosssect 1 nmat 1 nbc 21 nic 0 nltf 1 nset 20')
foreach ($comment in @(
 '# A doubly curved, rotated NURBS patch: p=2, q=3, two nonuniform spans in each direction.',
 '# Weights vary nonseparably in both directions: w_a=1+.45 sin(.7(a+1))+.1(a mod 3), a=0,...,19.',
 '# Thus W_u, W_v and mixed rational derivatives are active. All displacements vary nonaffinely.',
 '# Only w of control point 11 is free. Its applied force gives the independent target displacement.',
 '#',
 '# Reproducible reference: tests/reference/generate_nurbs_surface.ps1 and nurbs_surface_energy.cs.',
 '# The generator uses Cox-de Boor recursion and homogeneous Taylor jets for rational derivatives,',
 '# independently of the C++ basis, Hessian, BH and G matrices. With classical surface metrics A,a:',
 '# J=sqrt(det(a)/det(A)), |F|^2=A^ab a_ab, H=a^ab(n dot x_,ab)/2 and H0 from the reference surface.',
 '# W=.4 J+.2 |F|+.5(|F|^2/2-1-ln J)+.6(ln J)^2/2+.3(J-1)^2/2+.7/2 J(H-H0)^2.',
 '# Forces are complex-step derivatives (h=1e-25), with the same 4x4 Gauss rule per span.',
 '# Reaction references below are independent energy derivatives, not recorded solver output.',
 '# The C++ surface_mechanics unit additionally checks the entire 60x60 tangent against residual FD',
 '# and a true fresh-status checkpoint restore, including the first tangent before stress recomputation.'
)) {
    $lines.Add($comment)
}
for ($a = 0; $a -lt 20; $a++) {
    $record = "node $($a+1) coords 3 $(F $x[$a,0]) $(F $x[$a,1]) $(F $x[$a,2])"
    if ($a -eq 10) {
        $record += ' load 1 21'
    }
    $lines.Add($record)
}
$weights = for ($a = 0; $a -lt 20; $a++) {
    F ([NurbsSurfaceEnergyReference]::Weights[$a])
}
$lines.Add("nurbs3dsurfaceelement 1 nodes 20 $((1..20)-join' ') crosssect 1 knotvectoru 3 0 .42 1 knotvectorv 3 0 .37 1 degree 2 2 3 nip 16 nlgeo 1 weights 20 $($weights -join ' ')")
$lines.Add('simplesurfacecs 1 material 1')
$lines.Add('surfacetensionmat2 1 gamma1 .4 alpha1 .2 mu .5 lambda .6 alphas .3 omega1 .7 useh0 1 d 1 checktangent 1.e-5')
for ($a = 0; $a -lt 20; $a++) {
    if ($a -eq 10) {
        $lines.Add("BoundaryCondition $($a+1) loadTimeFunction 1 dofs 2 1 2 values 2 $(F $d[$a,0]) $(F $d[$a,1]) set $($a+1)")
    } else {
        $lines.Add("BoundaryCondition $($a+1) loadTimeFunction 1 dofs 3 1 2 3 values 3 $(F $d[$a,0]) $(F $d[$a,1]) $(F $d[$a,2]) set $($a+1)")
    }
}
$lines.Add("NodalLoad 21 loadTimeFunction 1 dofs 3 1 2 3 components 3 0 0 $(F $force[10,2])")
$lines.Add('ConstantFunction 1 f(t) 1')
for ($a = 1; $a -le 20; $a++) {
    $lines.Add("Set $a nodes 1 $a")
}
$lines.Add('#%BEGIN_CHECK% tolerance 1.e-9')
$lines.Add("#NODE tStep 1 number 11 dof 3 unknown d value $(F $d[10,2])")
for ($a = 0; $a -lt 20; $a++) {
    for ($k = 0; $k -lt 3; $k++) {
        if ($a -eq 10 -and $k -eq 2) {
            continue
        }
        $lines.Add("#REACTION tStep 1 number $($a+1) dof $($k+1) value $(F $force[$a,$k])")
    }
}
$lines.Add('#%END_CHECK%')
$text = ($lines -join "`n") + "`n"
$OutputPath = [IO.Path]::GetFullPath($OutputPath)
if ($Check) {
    $existing = [IO.File]::ReadAllText($OutputPath).Replace("`r`n", "`n")
    if ($existing -cne $text) {
        throw 'Committed NURBS input differs from the independent generated reference'
    }
    Write-Output 'Independent NURBS reference matches the committed input (60 numerical checks).'
} else {
    [IO.File]::WriteAllText($OutputPath, $text, (New-Object Text.UTF8Encoding($false)))
    Write-Output "Generated $OutputPath (60 independent numerical checks)."
}
