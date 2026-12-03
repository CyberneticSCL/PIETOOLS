#!/bin/bash
# h2h_cu2sdpa.sh DIN FOUT: streaming (constant-memory) version of h2h_cu2sdpa.m, for programs
# whose triplets do not fit MATLAB three times over (11/30/2026, the 3-D one-field 'Q' program:
# 1.86e8 entries). Same SDPA file up to the order of the entry lines (CARDAL stores entries as
# an unsorted coordinate list): svec off-diagonal coefficient / sqrt(2); the 'u' block (k free
# variables) becomes the last block, an LP block of size 2k, x = x(1:k) - x(k+1:2k).
# Requires a zero objective (C.txt the single token 0), as on every program of this study.
# 12/01/2026: the awk is $AWK (default mawk); Sol has only gawk (AWK=gawk), same output.
din=$1; fout=$2
m=$(tr -d '\r\n ' < "$din/con_num.txt")
[ "$(tr -d '\r\n ' < "$din/C.txt")" = "0" ] || { echo "h2h_cu2sdpa.sh: nonzero C not handled" >&2; exit 1; }
${AWK:-mawk} -v m="$m" -v title="cuADMM input $din" '
FILENAME ~ /blk\.txt$/ { nb++; ty[nb] = $1; n[nb] = $2 + 0; next }
FILENAME ~ /b\.txt$/   { if (NF == 3) b[$1 + 1] = $3 + 0; next }
FILENAME ~ /At\.txt$/  {
    if (!hdr) header()
    p = $1 + 0;  con = $2 + 1;  v = $3 + 0
    lo = 1;  hi = nb                       # block q with off[q] <= p < off[q+1]
    while (lo < hi) { mid = int((lo + hi + 1) / 2); if (off[mid] <= p) lo = mid; else hi = mid - 1 }
    q = lo;  t = p - off[q]
    if (ty[q] == "s") {                    # column-major upper triangle: t = j(j-1)/2 + i - 1
        j = int((1 + sqrt(1 + 8 * t)) / 2)
        while (j * (j - 1) / 2 > t) j--
        while ((j + 1) * j / 2 <= t) j++
        i = t - j * (j - 1) / 2 + 1
        if (i != j) v = v / sq2
        printf "%d %d %d %d %.17g\n", con, sb[q], i, j, v
    } else {
        f = fb[q] + t + 1
        printf "%d %d %d %d %.17g\n", con, lp, f, f, v
        printf "%d %d %d %d %.17g\n", con, lp, k + f, k + f, -v
    }
}
function header(   q, s, line) {
    hdr = 1;  sq2 = sqrt(2);  off[1] = 0;  nS = 0;  k = 0
    for (q = 1; q <= nb; q++) {
        if (ty[q] == "s") { nS++; sb[q] = nS; ns[nS] = n[q]; off[q + 1] = off[q] + n[q] * (n[q] + 1) / 2 }
        else if (ty[q] == "u") { fb[q] = k; k += n[q]; off[q + 1] = off[q] + n[q] }
        else { print "h2h_cu2sdpa.sh: block type " ty[q] " not handled" > "/dev/stderr"; exit 1 }
    }
    lp = nS + 1
    printf "\"%s\"\n%d\n%d\n", title, m, nS + (k > 0)
    for (s = 1; s <= nS; s++) printf "%d ", ns[s]
    if (k > 0) printf "%d ", -2 * k
    printf "\n"
    for (s = 1; s <= m; s++) printf "%.17g ", (s in b) ? b[s] : 0
    printf "\n"
}
' "$din/blk.txt" "$din/b.txt" "$din/At.txt" > "$fout"
