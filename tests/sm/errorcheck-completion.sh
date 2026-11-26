# Exercise errorcheck at the actual end of an analysis, including an adaptive
# final time, a missing step/version and a continuation from a saved context.
set -eu
OOFEM=$1
case "$OOFEM" in
    /* | ?:*) ;;
    *) OOFEM="$PWD/$OOFEM" ;;
esac
INPUTS=$(cd -- "$(dirname -- "$0")" && pwd)
source "$INPUTS/helpers/finite-analysis.sh"

WORK=$(mktemp -d)
trap 'cd / && rm -rf -- "$WORK"' EXIT
cd "$WORK"

expect_rejected() {
    local name=$1 reason=$2
    shift 2
    if "$OOFEM" "$@" -f "$name.in" > "$name.log" 2>&1 ||
       ! grep -Fq "$reason" "$name.log"; then
        echo "FAIL $name: expected $reason"
        cat "$name.log"
        exit 1
    fi
    echo "OK   $name: expected failure"
}

sed '1s/.*/requiredtimes.out/' "$INPUTS/calmstability-requiredtimes-first.in" > requiredtimes.in
run_finite_analysis "$OOFEM" requiredtimes
awk '
    BEGIN { expected[1] = 1.25; expected[2] = 2.5; expected[3] = 4.0 }
    /^Output for time / {
        if (++step > 3 || ($4 + 0) != expected[step]) bad = 1
    }
    END { exit (bad || step != 3) }
' requiredtimes.out || { echo 'FAIL requiredtimes: expected times 1.25, 2.5, 4.0'; exit 1; }
echo 'OK   requiredtimes: checks and all three accepted times passed'

sed -e '1s/.*/generated.out/' -e 's/^errorcheck$/errorcheck writeist 0/' requiredtimes.in > generated.in
run_finite_analysis "$OOFEM" generated
awk '
    /^#%BEGIN_CHECK%/ { if (++begins != 1 || ends) bad = 1 }
    /^#NODE tStep / {
        if (!begins || ends) bad = 1
        if ($3 == 1) first = 1
        if ($3 == 3) last = 1
    }
    /^#%END_CHECK%/ { if (++ends != 1 || !first || !last) bad = 1 }
    END { exit (bad || begins != 1 || ends != 1) }
' generated.log || { echo 'FAIL generated: expected one complete check block'; exit 1; }
echo 'OK   generated: one check block includes the final adaptive step'

sed -e '1s/.*/wrong-load.out/' -e 's/^#LOADLEVEL tStep 1 value .*/#LOADLEVEL tStep 1 value 10.75/' \
    requiredtimes.in > wrong-load.in
expect_rejected wrong-load 'Rule not passed'

sed -e '1s/.*/missed-step.out/' -e 's/ nsteps 2 / nsteps 1 /' \
    "$INPUTS/ltrspace-prestrain.in" > missed-step.in
expect_rejected missed-step 'at step 2, version 0'

sed -e '1s/.*/missed-version.out/' -e 's/^#NODE tStep 2 number 4 dof 1 /#NODE tStep 2 tStepVer 99 number 4 dof 1 /' \
    "$INPUTS/ltrspace-prestrain.in" > missed-version.in
expect_rejected missed-version 'at step 2, version 99'

# Step 1 is checked by the original analysis; after restart, step 2
# must still be evaluated, while rules for the saved step are out of scope.
sed -e '1s/.*/restart.out/' -e 's/^##%BEGIN_CHECK%/#%BEGIN_CHECK%/' \
    -e 's/^##%END_CHECK%/#%END_CHECK%/' "$INPUTS/context01.in.0" > restart.in
run_finite_analysis "$OOFEM" restart -c
run_finite_analysis "$OOFEM" restart -r 1
echo 'OK   restart: checked the continuation after the saved step'

sed 's/^#NODE tStep 2 number 4 dof 1 /#NODE tStep 3 number 4 dof 1 /' restart.in > restart-missed.in
expect_rejected restart-missed 'at step 3, version 0' -r 1

# The outer model must finalize checks owned by both subproblems.
sed '1s/.*/staggered-1.out/' "$INPUTS/truss2d_01.in" > staggered-1.in
sed '1s/.*/staggered-2.out/' "$INPUTS/truss2d_01.in" > staggered-2.in
cat > staggered.in <<'EOF'
staggered.out
Check analysis completion in a secondary subproblem
StaggeredProblem nsteps 1 deltat 1 prob1 "staggered-1.in" prob2 "staggered-2.in"
EOF
run_finite_analysis "$OOFEM" staggered
echo 'OK   staggered: both subproblems passed'
sed 's/^#NODE tStep 1 number 4 dof 1 /#NODE tStep 2 number 4 dof 1 /' \
    staggered-2.in > staggered-2-missed.in
mv staggered-2-missed.in staggered-2.in
expect_rejected staggered 'staggered-2.in: NodeErrorCheckingRule at step 2, version 0'

