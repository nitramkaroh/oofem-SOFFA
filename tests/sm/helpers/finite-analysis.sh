# Successful regression runs must produce a complete, finite result.
# Usage: run_finite_analysis <executable> <case basename> [solver arguments]
run_finite_analysis() {
    local executable=$1 name=$2
    shift 2
    if ! "$executable" "$@" -f "$name.in" > "$name.log" 2>&1; then
        echo "FAIL $name: solver failed"
        cat "$name.log"
        return 1
    fi
    if [ ! -s "$name.out" ] || ! grep -q '^ANALYSIS FINISHED[[:space:]]*$' "$name.log"; then
        echo "FAIL $name: missing results or unfinished analysis"
        return 1
    fi
    if ! awk '
        function nonfinite(value) {
            value = tolower(value)
            sub(/^[([]/, "", value)
            sub(/[,;]$/, "", value)
            if (value ~ /^[+-]?(nan(\([^)]*\))?|inf(inity)?|1[.]#(inf|ind|qnan|snan))$/) return 1
            sub(/[)\]]$/, "", value)
            return value ~ /^[+-]?(nan(\([^)]*\))?|inf(inity)?|1[.]#(inf|ind|qnan|snan))$/
        }
        { for (i = 1; i <= NF; i++) if (nonfinite($i)) exit 1 }
        ' "$name.out"; then
        echo "FAIL $name: unreadable or nonfinite results"
        return 1
    fi
}
