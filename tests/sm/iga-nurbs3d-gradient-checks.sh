# Regression checks of 3D bulk second gradients and a coupled bulk + surface bending problem.
# The meridional model is reconstructed from the first twelve control points of the existing bulk fixture.
# Its free displacements must rotate to the 3D quarter; generalized end-ring reactions must be pi/2 times
# the meridional reactions (per radian). The rational arc control coefficients, not unit radial vectors,
# weight the virtual work. Both load steps and every end ring are checked. The coupled case shares the
# outer bulk control points with a bending surface and uses the same symmetry/slope constraints.
# Six negative cases have the correct number of control points: degree 1 and C0 in each direction.
# Run: bash iga-nurbs3d-gradient-checks.sh <oofem executable> [oofem options]
OOFEM=$1
shift
OOFEM_ARGS=("$@")
case "$OOFEM" in
    /* | ?:*) ;;
    *) OOFEM="$PWD/$OOFEM" ;;
esac
SOURCE_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd) || exit 1
WORK=$(mktemp -d) || exit 1
trap 'cd / && rm -rf "$WORK"' EXIT
cd "$WORK" || exit 1
echo "target executable: $OOFEM ${OOFEM_ARGS[*]}"
failures=0
fail() { echo "FAIL $1"; failures=$((failures + 1)); }

run_ok() {
    "$OOFEM" "${OOFEM_ARGS[@]}" -f "$1.in" > "$1.log" 2>&1 &&
        [ -s "$1.out" ] && grep -q 'ANALYSIS FINISHED' "$1.log" &&
        ! grep -Eqi 'Check failed|unread|failed to converge' "$1.log"
}

# Output data as "d|r step node dof value", checking completion and finite numeric values.
extract() {
    awk -v num='^[+-]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][+-]?[0-9]+)?$' '
        { sub(/\r$/, "") }
        /^Output for time/ { step++; next }
        $1 == "Node" && $3 == "iDof" && $5 == "reaction" {
            if ( $6 !~ num ) bad = 1
            print "r", step, $2, $4, $6; next
        }
        $1 == "Node" { node = $2 }
        $1 == "dof" && $3 == "d" {
            if ( $4 !~ num ) bad = 1
            print "d", step, node, $2, $4
        }
        END { exit bad || step != 2 }' "$1.out" > "$1.data"
}

SURFACE='surfacetensionmat2 2 gamma1 0.4 gamma_ltf 2 alpha1 0.2 alpha_ltf 2 mu 0.5 lambda 0.6 alphas 0.3 omega1 0.7 useh0 1 d 1.0'
write_meridional() {
    coupled=$2
    nelem=$((1 + coupled))
    {
        cat <<EOF
$1.out
Independent meridional reference, bulk gradient with coupled surface flag $coupled
StaticStructural nsteps 2 deltat .5 rtolv 1.e-11 maxiter 30 manrmsteps 1 nmodules 0
domain 2dPlaneStress
OutputManager tstep_all dofman_all
ndofman 12 nelem $nelem ncrosssect $nelem nmat $nelem nbc 2 nic 0 nltf 2 nset 2
EOF
        awk '$1 == "node" && $2 <= 12 { print "node", $2, "coords 2", $5, $6 }' "$SOURCE_DIR/iga-nurbs3d-gradient-axisym.in"
        echo 'bsplineaxisymelement 1 nodes 12 1 2 3 4 5 6 7 8 9 10 11 12 crosssect 1 knotvectoru 3 0 .5 1 knotvectorv 2 0 1 degree 2 2 2 nip 36 nlgeo 1'
        [ "$coupled" -eq 1 ] && echo 'bsplineaxisymsurfaceelement 2 nodes 4 9 10 11 12 crosssect 2 knotvectoru 3 0 .5 1 degree 1 2 nip 6 nlgeo 1'
        echo 'SimpleCS 1 material 1'
        [ "$coupled" -eq 1 ] && echo 'simplesurfacecs 2 material 2'
        echo 'gradientmooneyrivlin 1 d 1 c1 1 c2 .5 k 10 omega .1'
        [ "$coupled" -eq 1 ] && echo "$SURFACE"
        cat <<EOF
BoundaryCondition 1 loadTimeFunction 1 dofs 2 1 2 values 2 0 0 set 1
BoundaryCondition 2 loadTimeFunction 2 dofs 2 1 2 values 2 0 .25 set 2
ConstantFunction 1 f(t) 1
PiecewiseLinFunction 2 t 2 0 1 f(t) 2 0 1
Set 1 nodes 3 1 5 9
Set 2 nodes 3 4 8 12
EOF
    } > "$1.in"
}

sed '1s/.*/quarter.out/' "$SOURCE_DIR/iga-nurbs3d-gradient-axisym.in" > quarter.in
write_meridional meridional 0
# Preserve all original 3D cut-plane slope constraints and add the matching outer surface.
awk -v material="$SURFACE" '
    { sub(/\r$/, "") }
    NR == 1 { print "coupled-quarter.out"; next }
    /^StaticStructural/ { sub(/nmodules 1/, "nmodules 0") }
    /^errorcheck$/ { next }
    /^ndofman/ { sub(/nelem 1 ncrosssect 1 nmat 1/, "nelem 2 ncrosssect 2 nmat 2") }
    /^SimpleCS/ {
        print "nurbs3dsurfaceelement 2 nodes 16 9 10 11 12 21 22 23 24 33 34 35 36 45 46 47 48 crosssect 2 knotvectoru 3 0 .5 1 knotvectorv 3 0 .5 1 degree 2 2 2 weights 16 1 1 1 1 .8535533905932737 .8535533905932737 .8535533905932737 .8535533905932737 .8535533905932737 .8535533905932737 .8535533905932737 .8535533905932737 1 1 1 1 nip 36 nlgeo 1"
        print; print "simplesurfacecs 2 material 2"; next
    }
    /^gradientmooneyrivlin/ { print; print material; next }
    /^#%BEGIN_CHECK%/ { exit }
    { print }
    ' "$SOURCE_DIR/iga-nurbs3d-gradient-axisym.in" > coupled-quarter.in
write_meridional coupled-meridional 1

# The two inputs are independently discretized; no recorded 3D reaction is used as its own reference.
compare_models() {
    awk '
        function abs(x) { return x < 0 ? -x : x }
        FNR == NR { ref[$1, $2, $3, $4] = $5; next }
        { actual[$1, $2, $3, $4] = $5 }
        END {
            split("2 3 6 7 10 11", free)
            split("1 4 5 8 9 12", ends)
            t = sqrt(2) - 1; c[0] = 1; c[1] = 1; c[2] = t; c[3] = 0
            s[0] = 0; s[1] = t; s[2] = 1; s[3] = 1
            pi2 = atan2(1, 0)
            for ( step = 1; step <= 2; step++ ) {
                for ( f = 1; f <= 6; f++ ) {
                    n = free[f]
                    if ( !( ("d", step, n, 1) in ref ) || !( ("d", step, n, 2) in ref ) ) bad = 1
                    for ( j = 0; j < 4; j++ ) for ( d = 1; d <= 3; d++ ) {
                        m = n + 12 * j
                        if ( !( ("d", step, m, d) in actual ) ) bad = 1
                        expected = d == 1 ? c[j] * ref["d", step, n, 1] : d == 2 ? ref["d", step, n, 2] : s[j] * ref["d", step, n, 1]
                        delta = abs(actual["d", step, m, d] - expected)
                        if ( delta > umax ) umax = delta
                        if ( delta > 5e-9 * (1 + abs(expected)) ) bad = 1
                        nd++
                    }
                    n = ends[f]; radial = axial = 0
                    for ( j = 0; j < 4; j++ ) {
                        m = n + 12 * j
                        for ( d = 1; d <= 3; d++ ) if ( !( ("r", step, m, d) in actual ) ) bad = 1
                        radial += c[j] * actual["r", step, m, 1] + s[j] * actual["r", step, m, 3]
                        axial += actual["r", step, m, 2]
                    }
                    for ( d = 1; d <= 2; d++ ) {
                        if ( !( ("r", step, n, d) in ref ) ) bad = 1
                        expected = pi2 * ref["r", step, n, d]
                        delta = abs((d == 1 ? radial : axial) - expected)
                        if ( delta > rmax ) rmax = delta
                        if ( abs(expected) > scale ) scale = abs(expected)
                        if ( delta > 5e-9 * (1 + abs(expected)) ) bad = 1
                        nr++
                    }
                }
            }
            printf "     %d rotated displacement checks, %d generalized reactions: max differences %.3e, %.3e\n", nd, nr, umax, rmax
            exit bad || nd != 144 || nr != 24 || scale < .01
        }' "$1.data" "$2.data"
}

for name in quarter meridional coupled-quarter coupled-meridional; do
    if ! run_ok "$name" || ! extract "$name"; then
        fail "$name: must finish with complete finite results"
        cat "$name.log"
    fi
done
if [ "$failures" -eq 0 ]; then
    compare_models meridional quarter && echo 'OK   bulk: rotated DOFs and generalized reactions, both steps' || fail 'bulk: axisymmetric comparison'
    compare_models coupled-meridional coupled-quarter && echo 'OK   bulk + surface bending: rotated DOFs and generalized reactions, both steps' || fail 'bulk + surface bending: axisymmetric comparison'
    awk 'FNR == NR { if ( $1 == "d" && $2 == 2 && $3 == 22 && $4 == 1 ) { u = $5; first++ }; next }
         $1 == "d" && $2 == 2 && $3 == 22 && $4 == 1 { v = $5; second++ }
         END { exit first != 1 || second != 1 || (u - v)^2 < 1e-10 }' quarter.data coupled-quarter.data &&
        echo 'OK   coupled surface changes the free equilibrium' || fail 'coupled surface has no detectable effect'
fi

# The other two directions remain quadratic/C1. Grid sizes and weights follow the changed knot vectors.
expect_gradient_error() {
    name="$1-$2"
    degree=(2 2 2); count=(3 3 3)
    knots=('2 0 1' '2 0 1' '2 0 1'); multiplicity=('' '' '')
    if [ "$1" = degree1 ]; then
        degree[$3]=1; count[$3]=2
    else
        count[$3]=5; knots[$3]='3 0 .5 1'; multiplicity[$3]="knotmultiplicity$2 3 3 2 3"
    fi
    total=$((count[0] * count[1] * count[2]))
    {
        cat <<EOF
$name.out
Correctly dimensioned $1 in the $2 direction: second gradient must be rejected
StaticStructural nsteps 1 nmodules 0
domain 3d
OutputManager tstep_all dofman_all
ndofman $total nelem 1 ncrosssect 1 nmat 1 nbc 1 nic 0 nltf 1 nset 1
EOF
        awk -v nu="${count[0]}" -v nv="${count[1]}" -v nw="${count[2]}" 'BEGIN {
            for ( k = 0; k < nw; k++ ) for ( j = 0; j < nv; j++ ) for ( i = 0; i < nu; i++ )
                print "node", ++n, "coords 3", i / (nu - 1), j / (nv - 1), k / (nw - 1)
        }'
        printf 'nurbs3delement 1 nodes %s' "$total"
        for ((i = 1; i <= total; i++)); do printf ' %s' "$i"; done
        printf ' crosssect 1 knotvectoru %s %s knotvectorv %s %s knotvectorw %s %s degree 3 %s %s %s weights %s' "${knots[0]}" "${multiplicity[0]}" "${knots[1]}" "${multiplicity[1]}" "${knots[2]}" "${multiplicity[2]}" "${degree[0]}" "${degree[1]}" "${degree[2]}" "$total"
        for ((i = 1; i <= total; i++)); do printf ' 1'; done
        printf ' nip 8 nlgeo 1\n'
        echo 'SimpleCS 1 material 1'
        echo 'gradientmooneyrivlin 1 d 1 c1 1 c2 .5 k 10 omega .1'
        echo 'BoundaryCondition 1 loadTimeFunction 1 dofs 3 1 2 3 values 3 0 0 0 set 1'
        echo 'ConstantFunction 1 f(t) 1'
        printf 'Set 1 nodes %s' "$total"
        for ((i = 1; i <= total; i++)); do printf ' %s' "$i"; done
        printf '\n'
    } > "$name.in"
    if "$OOFEM" "${OOFEM_ARGS[@]}" -f "$name.in" > "$name.log" 2>&1; then
        fail "$name: must be rejected"
    elif grep -q 'does not support the second gradient' "$name.log"; then
        echo "OK   $name: rejected for missing second-gradient support"
    else
        fail "$name: rejected for another reason"
        cat "$name.log"
    fi
}
for mode in degree1 c0; do
    expect_gradient_error "$mode" u 0
    expect_gradient_error "$mode" v 1
    expect_gradient_error "$mode" w 2
done
[ "$failures" -eq 0 ]
