#!/bin/bash
# ab_compare.sh A B [C ...]: compares cuADMM trace logs (results/<tag>_cuadmm.log)
# line by line (iteration, pinf, dinf, primal and dual objective, gap, as
# printed) against the first, and lists the files of kept work folders
# %TEMP%/cr_<tag> with sizes and hashes (identical input?).
# Reach study, 11/29/2026: installed cuADMM against the supernodal copy.
# AB_TMP: folder for the extracted traces (default: a new mktemp folder).
R="$(cd "$(dirname "$0")" && pwd)/results"
T="/c/Users/mpeet/AppData/Local/Temp"
W="${AB_TMP:-$(mktemp -d)}"
for t in "$@"; do
    f="$R/${t}_cuadmm.log"
    echo "== $t: $(grep -E 'CHOL mode|Solver ended|CUADMM_TIMING' "$f" | cut -c1-120 | tr '\n' ' ')"
    grep -E '^ *[0-9]+ \|' "$f" | awk '{print $1, $3, $4, $6, $7, $8}' > "$W/ab_$t.txt"
    tail -n 1 "$W/ab_$t.txt" | awk '{print "   last line: it", $1, "pinf", $2, "dinf", $3, "dobj", $5, "gap", $6}'
done
a="$1"
for t in "${@:2}"; do
    echo "== $a vs $t:"
    awk -v A="$a" -v B="$t" '
        NR == FNR { k[$1] = $0; next }
        ($1 in k) { n++; split(k[$1], x, " ")
                    same = (x[2] == $2 && x[3] == $3 && x[4] == $4 && x[5] == $5 && x[6] == $6)
                    if (same) ns++
                    else if (!shown) { print "   first differing line: it", $1, "|", A, x[2], x[3], x[5], x[6], "|", B, $2, $3, $5, $6; shown = 1 } }
        END { print "   printed lines in common", n + 0, "identical", ns + 0 }' "$W/ab_$a.txt" "$W/ab_$t.txt"
done
for t in "$@"; do
    d="$T/cr_$t"
    [ -d "$d" ] || continue
    echo "== files of $t:"
    (cd "$d" && for g in $(ls | sort); do
        printf '   %-16s %12s  %s\n' "$g" "$(stat -c %s "$g")" "$(sha256sum "$g" | cut -c1-16)"; done)
done
