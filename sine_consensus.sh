#!/bin/bash
# sine_consensus.sh — Bootstrapped SINE consensus builder
#
# Usage:  bash sine_consensus.sh [options] input.fasta
#
# Options:
#   -n SIZE    Subsample size per iteration (default: 100)
#   -m ITERS   Maximum iterations (default: 50)
#   -s THRESH  Convergence threshold for Hamming distance (default: 0.01)
#   -t PCT     Capital-letter threshold 0-100: top_base/total_seqs >= t -> capital (default: 50)
#   -c PCT     Lowercase threshold 0-100: c < top_base/total_seqs < t -> lowercase; <= c -> gap (default: 30)
#              Gaps are in the denominator for both — this is what suppresses ragged flanks.
#   -a ITERS   Anchor phase: activate after this many iters without convergence (default: 0 = off)
#              Off by default: at 50 % anchors the anchors alone reach the 50 % call threshold, so the round reproduces the best consensus and "converges" by construction. Use -p below the threshold if enabled.
#   -p PCT     Anchor phase: max anchor fraction of subsample, 0-100 (default: 50)
#              Anchors grow linearly from 0% to this value over subsequent iterations.
#   -k         Keep intermediate files (trace alignment, log)
#   -h         Show this help
#
# Consensus algorithm (rule A, owner 2026-12-03), per alignment column, f = top_base_count / nseq
# (gaps IN the denominator):
#     1. f >= t      → the base in capitals
#     2. c < f < t   → the base in lowercase (weak: e.g. decayed CpG sites, ends cut in many copies)
#     3. f <= c      → '-'
#     A tie between top bases → IUPAC code of the tied bases (capital or lowercase by 1-2).
#   Before 2026-12-03 rule 2 wrote '-', which deleted every real position whose bases split below 50 %
#   (decayed CpG sites lost both letters; see SINE_discriminator ACAR_PEEL_LOG.md, steps 6-8).
#   Flank columns present in only 20-30% of sequences still score <= 0.3 and are trimmed.
#
# Master step: the mini-consensuses are aligned with mafft --preservecase and voted on column by column:
#   one vote per mini, an IUPAC letter splits its vote equally among its bases, the same thresholds on
#   f = top_base_votes / n_minis, and the letter is lowercase if f < t or if most minis voting for it
#   have it in lowercase (case kept in the vote).
#
# Anchor phase (anti-oscillation):
#   If convergence is not achieved within -a iterations, the anchor phase
#   begins. Each subsequent iteration includes increasing copies of the current
#   best consensus alongside random copies, linearly ramping from 0% to -p% of
#   the subsample. This stabilises oscillating consensus frames caused by
#   unlucky subsamples. A minimum of (100 - max_anchor_pct)% random copies is
#   always retained to avoid bias lock-in. Disable with -a 0.
#
# Output:
#   ${BASENAME}_consensus.fasta  — ungapped consensus
# With -k:
#   ${BASENAME}_trace.aln.fasta  — mini-consensuses per iteration + final
#   ${BASENAME}_consensus.log    — convergence log
#
# Requires: mafft, shuf, awk, bc

set -euo pipefail

# .. Defaults ...............................................................
SUBSAMPLE_SIZE=100
MAX_ITERS=50
STABILITY_THRESH=0.01
CONS_THRESH=50
MIN_COVERAGE=30
KEEP=0
MIN_ITERS=5
ANCHOR_AFTER=0      # iters before anchor phase kicks in
ANCHOR_MAX_PCT=50    # max anchor fraction (% of subsample)

# .. Parse arguments ........................................................
usage() {
    grep '^#' "$0" | grep -v '^#!/' | sed 's/^# \{0,1\}//'
    exit 0
}

while getopts "n:m:s:t:c:a:p:kh" opt; do
    case $opt in
        n) SUBSAMPLE_SIZE=$OPTARG ;;
        m) MAX_ITERS=$OPTARG ;;
        s) STABILITY_THRESH=$OPTARG ;;
        t) CONS_THRESH=$OPTARG ;;
        c) MIN_COVERAGE=$OPTARG ;;
        a) ANCHOR_AFTER=$OPTARG ;;
        p) ANCHOR_MAX_PCT=$OPTARG ;;
        k) KEEP=1 ;;
        h) usage ;;
        *) usage ;;
    esac
done
shift $((OPTIND - 1))

INPUT_FASTA=${1:?Error: input FASTA required}
[ -f "$INPUT_FASTA" ] || { echo "Error: $INPUT_FASTA not found" >&2; exit 1; }

BASENAME=$(basename "$INPUT_FASTA" | sed 's/\.\(fasta\|fa\|fas\)$//')
WORKDIR=$(mktemp -d "${BASENAME}_cons_XXXXXX")
LOG="${BASENAME}_consensus.log"

# .. Cleanup on exit ........................................................
cleanup() {
    rm -rf "$WORKDIR"
    [ "$KEEP" -eq 0 ] && rm -f "$LOG"
}
trap cleanup EXIT

# .. Progress display .......................................................
progress() {
    printf '\r\033[K%s' "$*" >&2
}

# .. Random subsample (shuf/awk, no seqkit) ................................
random_subsample() {
    local INFILE=$1 N=$2 OUTFILE=$3
    awk '/^>/ { if(i>0) printf("\n"); i++; printf("%s\t",$0); next }
         { printf("%s",$0) }
         END { printf("\n") }' "$INFILE" \
        | shuf > "$WORKDIR/shuffled.tmp"
    head -n "$N" "$WORKDIR/shuffled.tmp" \
        | awk 'BEGIN{FS="\t"}{printf("%s\n%s\n",$1,$2)}' > "$OUTFILE"
    rm -f "$WORKDIR/shuffled.tmp"
}

# .. Replicate a single-sequence FASTA N times .............................
replicate_fasta() {
    local INFILE=$1 N=$2 OUTFILE=$3
    local seq header
    header=$(grep '^>' "$INFILE" | head -1)
    seq=$(grep -v '^>' "$INFILE" | tr -d '\n')
    > "$OUTFILE"
    local i
    for i in $(seq 1 "$N"); do
        printf "%s_anchor%d\n%s\n" "$header" "$i" "$seq" >> "$OUTFILE"
    done
}

# .. Consensus of an alignment of copies (rule A) ...........................
# f = top base count / all sequences; f >= CONS_THRESH -> capital; MIN_COVERAGE < f < CONS_THRESH ->
# lowercase; f <= MIN_COVERAGE -> '-'; tie -> IUPAC code of the tied bases (case by the same rule).
compute_consensus() {
    local ALN=$1 CONS=$2
    awk -v upper="$CONS_THRESH" -v lower="$MIN_COVERAGE" '
    BEGIN { iu["AG"]="R"; iu["CT"]="Y"; iu["AC"]="M"; iu["GT"]="K"; iu["AT"]="W"; iu["CG"]="S";
            iu["ACG"]="V"; iu["ACT"]="H"; iu["AGT"]="D"; iu["CGT"]="B"; iu["ACGT"]="N" }
    function add(sq,   i, line) { nseq++; line = toupper(sq); if (length(line) > maxcol) maxcol = length(line)
        for (i = 1; i <= length(line); i++) count[i, substr(line, i, 1)]++ }
    /^>/ { if (seq != "") add(seq); seq = ""; next }
    { seq = seq $0 }
    END {
        if (seq != "") add(seq)
        printf ">consensus\n"
        split("A C G T", B, " ")
        for (i = 1; i <= maxcol; i++) {
            mx = 0; for (b = 1; b <= 4; b++) if (count[i, B[b]] + 0 > mx) mx = count[i, B[b]] + 0
            f = mx / nseq
            if (mx == 0 || f <= lower / 100.0) { printf "-"; continue }
            key = ""; for (b = 1; b <= 4; b++) if (count[i, B[b]] + 0 == mx) key = key B[b]
            ch = (length(key) == 1) ? key : iu[key]
            printf "%s", (f >= upper / 100.0) ? ch : tolower(ch)
        }
        print ""
    }' "$ALN" > "$CONS"
}

# .. Consensus of the master alignment of mini-consensuses (case kept in the vote)
# One vote per mini per column; an IUPAC letter splits its vote equally among its bases; the same
# thresholds on f = top base votes / number of minis; tie -> IUPAC; the letter is lowercase if
# f < CONS_THRESH or if most minis voting for it have it in lowercase.
master_consensus() {
    local ALN=$1 CONS=$2
    awk -v upper="$CONS_THRESH" -v lower="$MIN_COVERAGE" '
    BEGIN { iu["AG"]="R"; iu["CT"]="Y"; iu["AC"]="M"; iu["GT"]="K"; iu["AT"]="W"; iu["CG"]="S";
            iu["ACG"]="V"; iu["ACT"]="H"; iu["AGT"]="D"; iu["CGT"]="B"; iu["ACGT"]="N"
            for (k in iu) dec[iu[k]] = k; dec["A"]="A"; dec["C"]="C"; dec["G"]="G"; dec["T"]="T" }
    function add(sq,   i, ch, up, bs, j) { nseq++; if (length(sq) > maxcol) maxcol = length(sq)
        for (i = 1; i <= length(sq); i++) { ch = substr(sq, i, 1); up = toupper(ch); if (!(up in dec)) continue
            bs = dec[up]; for (j = 1; j <= length(bs); j++) { v[i, substr(bs, j, 1)] += 1 / length(bs)
                if (ch != up) lowv[i, substr(bs, j, 1)] += 1 / length(bs) } } }
    /^>/ { if (seq != "") add(seq); seq = ""; next }
    { seq = seq $0 }
    END {
        if (seq != "") add(seq)
        printf ">consensus\n"; split("A C G T", B, " ")
        for (i = 1; i <= maxcol; i++) {
            mx = 0; for (b = 1; b <= 4; b++) if (v[i, B[b]] + 0 > mx + 1e-9) mx = v[i, B[b]] + 0
            f = mx / nseq
            if (mx == 0 || f <= lower / 100.0 + 1e-9) { printf "-"; continue }
            key = ""; lw = 0; tot = 0
            for (b = 1; b <= 4; b++) if (v[i, B[b]] + 0 > mx - 1e-9) { key = key B[b]; lw += lowv[i, B[b]] + 0; tot += v[i, B[b]] }
            ch = (length(key) == 1) ? key : iu[key]
            if (f < upper / 100.0 - 1e-9 || lw > tot / 2) ch = tolower(ch)
            printf "%s", ch
        }
        print ""
    }' "$ALN" > "$CONS"
}

# .. Change between two consensuses ........................................
# The two consensuses come from different alignments, so their columns do not
# correspond. Degap both, align them to each other (mafft), and count the
# columns where they differ (substitution or indel) over the aligned length.
# An empty consensus gives 1.
approx_distance() {
    local PAIR="$WORKDIR/dist_pair.fasta" PALN="$WORKDIR/dist_pair.aln.fasta"
    awk 'FNR==1 { f++ } /^>/ { print ">s" f; next } { gsub(/[-.]/, ""); print toupper($0) }' \
        "$1" "$2" > "$PAIR"
    if ! awk '/^>/ { n++; next } length($0) > 0 { ok[n] = 1 } END { exit !(ok[1] && ok[2]) }' "$PAIR"; then
        echo 1; return
    fi
    mafft --auto --quiet "$PAIR" > "$PALN"
    awk '
    /^>/ { n++; next }
    { s[n] = s[n] toupper($0) }
    END {
        cols = 0; diff = 0
        for (i = 1; i <= length(s[1]); i++) {
            a = substr(s[1], i, 1); b = substr(s[2], i, 1)
            if (a == "-" && b == "-") continue
            cols++
            if (a != b) diff++
        }
        print (cols ? diff / cols : 1)
    }' "$PALN"
}

# .. Init ...................................................................
SEQ_COUNT=$(grep -c '^>' "$INPUT_FASTA")
[ "$SEQ_COUNT" -lt 3 ] && { echo "Error: need at least 3 sequences, got $SEQ_COUNT" >&2; exit 1; }
[ "$SUBSAMPLE_SIZE" -gt "$SEQ_COUNT" ] && SUBSAMPLE_SIZE=$SEQ_COUNT

# Anchor disabled if ANCHOR_AFTER=0
ANCHOR_ENABLED=1
[ "$ANCHOR_AFTER" -eq 0 ] && ANCHOR_ENABLED=0

{
    echo "=== sine_consensus.sh ==="
    echo "Input:  $INPUT_FASTA  ($SEQ_COUNT sequences)"
    echo "Params: subsample=$SUBSAMPLE_SIZE  max_iters=$MAX_ITERS  capital>=$CONS_THRESH%  lowercase>$MIN_COVERAGE%  stability=$STABILITY_THRESH"
    if [ "$ANCHOR_ENABLED" -eq 1 ]; then
        echo "Anchor: enabled (after $ANCHOR_AFTER iters, ramp to ${ANCHOR_MAX_PCT}% of subsample)"
    else
        echo "Anchor: disabled"
    fi
    echo "Algorithm: rule A (gaps in frequency denominator; weak letters lowercase; ties IUPAC; master keeps case)"
    echo "---"
} > "$LOG"

MASTER_RAW="$WORKDIR/master_raw.fasta"
MASTER_ALN="$WORKDIR/master.aln.fasta"
PREV_CONS="$WORKDIR/prev_cons.fasta"
CURR_CONS="$WORKDIR/curr_cons.fasta"
BEST_CONS="$WORKDIR/best_cons.fasta"   # lowest-change consensus seen so far
BEST_CHANGE="1.0"

# .. Iteration 1 ............................................................
progress "Iter 1/$MAX_ITERS: subsampling..."
random_subsample "$INPUT_FASTA" "$SUBSAMPLE_SIZE" "$WORKDIR/sub_1.fasta"

progress "Iter 1/$MAX_ITERS: aligning..."
mafft --auto --quiet "$WORKDIR/sub_1.fasta" > "$WORKDIR/aln_1.fasta"

compute_consensus "$WORKDIR/aln_1.fasta" "$WORKDIR/mini_1.fasta"

cp "$WORKDIR/mini_1.fasta" "$MASTER_RAW"
cp "$WORKDIR/mini_1.fasta" "$MASTER_ALN"
cp "$WORKDIR/mini_1.fasta" "$PREV_CONS"
cp "$WORKDIR/mini_1.fasta" "$BEST_CONS"

echo "Iter  1: init" >> "$LOG"
rm -f "$WORKDIR/sub_1.fasta" "$WORKDIR/aln_1.fasta"

# .. Main loop ..............................................................
CONVERGED=0
ITER=1
ANCHOR_STEP=0       # how many anchor-phase iters have elapsed

for ITER in $(seq 2 "$MAX_ITERS"); do

    # -- Decide anchor count for this iteration ---------------------
    # Anchor phase triggers simply after ANCHOR_AFTER total iterations.
    # This handles both stagnation AND oscillation (which looks like large
    # random spikes in change rather than near-zero values).
    ANCHOR_N=0
    if [ "$ANCHOR_ENABLED" -eq 1 ] && [ "$ITER" -gt "$ANCHOR_AFTER" ]; then
        ANCHOR_STEP=$((ANCHOR_STEP + 1))
        # Linear ramp over ANCHOR_AFTER steps from 0% to ANCHOR_MAX_PCT%
        ANCHOR_PCT=$(echo "scale=0; $ANCHOR_MAX_PCT * $ANCHOR_STEP / $ANCHOR_AFTER" | bc)
        [ "$ANCHOR_PCT" -gt "$ANCHOR_MAX_PCT" ] && ANCHOR_PCT=$ANCHOR_MAX_PCT
        ANCHOR_N=$(echo "scale=0; $SUBSAMPLE_SIZE * $ANCHOR_PCT / 100" | bc)
    fi

    RANDOM_N=$((SUBSAMPLE_SIZE - ANCHOR_N))
    [ "$RANDOM_N" -lt 1 ] && RANDOM_N=1

    # -- Build subsample for this iter -----------------------------
    SUB="$WORKDIR/sub_${ITER}.fasta"
    random_subsample "$INPUT_FASTA" "$RANDOM_N" "$SUB"

    if [ "$ANCHOR_N" -gt 0 ]; then
        # Anchor from BEST consensus seen, not just previous — more stable
        replicate_fasta "$BEST_CONS" "$ANCHOR_N" "$WORKDIR/anchors_${ITER}.fasta"
        cat "$WORKDIR/anchors_${ITER}.fasta" >> "$SUB"
        rm -f "$WORKDIR/anchors_${ITER}.fasta"
        progress "Iter $ITER/$MAX_ITERS: aligning (${RANDOM_N} copies + ${ANCHOR_N} anchors)..."
    else
        progress "Iter $ITER/$MAX_ITERS: aligning subsample..."
    fi

    mafft --auto --quiet "$SUB" > "$WORKDIR/aln_${ITER}.fasta"

    compute_consensus "$WORKDIR/aln_${ITER}.fasta" "$WORKDIR/mini_${ITER}.fasta"

    if [ "$ANCHOR_N" -eq 0 ]; then
        # Pure random round: add its mini-consensus to the master, realign the
        # master, and compare the master consensus with the previous one.
        cat "$WORKDIR/mini_${ITER}.fasta" >> "$MASTER_RAW"
        progress "Iter $ITER/$MAX_ITERS: aligning master..."
        mafft --auto --preservecase --quiet "$MASTER_RAW" > "$MASTER_ALN"
        master_consensus "$MASTER_ALN" "$CURR_CONS"
        CHANGE=$(approx_distance "$PREV_CONS" "$CURR_CONS")
    else
        # Anchored round: its mini-consensus is NOT added to the master (that
        # would feed the anchors back in). The master is therefore unchanged,
        # so comparing master consensuses would give 0 by construction. The
        # round's own consensus is compared with the best consensus so far.
        cp "$WORKDIR/mini_${ITER}.fasta" "$CURR_CONS"
        CHANGE=$(approx_distance "$BEST_CONS" "$CURR_CONS")
    fi

    # Track best (most stable) consensus
    if [ "$(echo "$CHANGE < $BEST_CHANGE" | bc -l)" -eq 1 ]; then
        BEST_CHANGE=$CHANGE
        cp "$CURR_CONS" "$BEST_CONS"
    fi

    if [ "$ANCHOR_N" -gt 0 ]; then
        echo "Iter $(printf '%2d' "$ITER"): change=$CHANGE [anchor ${ANCHOR_N}/${SUBSAMPLE_SIZE}]" >> "$LOG"
        progress "Iter $ITER/$MAX_ITERS: change=$CHANGE [anchored ${ANCHOR_N}/${SUBSAMPLE_SIZE}]"
    else
        echo "Iter $(printf '%2d' "$ITER"): change=$CHANGE" >> "$LOG"
        progress "Iter $ITER/$MAX_ITERS: change=$CHANGE"
    fi

    if [ "$ITER" -ge "$MIN_ITERS" ] && [ "$(echo "$CHANGE < $STABILITY_THRESH" | bc -l)" -eq 1 ]; then
        echo "Converged at iter $ITER (change=$CHANGE < $STABILITY_THRESH)" >> "$LOG"
        CONVERGED=1
        break
    fi

    cp "$CURR_CONS" "$PREV_CONS"
    rm -f "$SUB" "$WORKDIR/aln_${ITER}.fasta"
done

progress ""
echo "" >&2

[ "$CONVERGED" -eq 0 ] && echo "Warning: did not converge within $MAX_ITERS iterations" >> "$LOG"
[ ! -f "$CURR_CONS" ] && cp "$PREV_CONS" "$CURR_CONS"

# .. Output: use BEST consensus if final didn't converge ....................
# On oscillating sequences, final iter may be a spike — use best seen instead
if [ "$CONVERGED" -eq 0 ] && [ -f "$BEST_CONS" ]; then
    OUTCONS="$BEST_CONS"
    echo "Output: using best consensus (change=$BEST_CHANGE) rather than final iter" >> "$LOG"
else
    OUTCONS="$CURR_CONS"
fi

OUTFILE="${BASENAME}_consensus.fasta"
printf ">%s\n" "$BASENAME" > "$OUTFILE"
grep -v '^>' "$OUTCONS" | tr -d '-' >> "$OUTFILE"
CONS_LEN=$(grep -v '^>' "$OUTFILE" | tr -d '\n' | wc -c)
echo "Output: $OUTFILE (${CONS_LEN} bp)" >> "$LOG"

# .. Trace alignment (if -k) ...............................................
if [ "$KEEP" -eq 1 ]; then
    TRACE="${BASENAME}_trace.aln.fasta"
    > "$TRACE"
    for f in $(ls "$WORKDIR"/mini_*.fasta 2>/dev/null | sort -t_ -k2 -n); do
        ITER_NUM=$(basename "$f" | grep -oP '\d+')
        awk -v n="$ITER_NUM" '/^>/{print ">iter_"n; next}{print}' "$f" >> "$TRACE"
    done
    awk -v name="$BASENAME" '/^>/{print ">FINAL_"name; next}{print}' "$OUTCONS" >> "$TRACE"
    echo "Trace: $TRACE" >> "$LOG"
    trap 'rm -rf "$WORKDIR"' EXIT
fi

# .. Summary ...............................................................
if [ "$CONVERGED" -eq 1 ]; then
    echo "$BASENAME: converged at iter $ITER — ${CONS_LEN} bp" >&2
else
    echo "$BASENAME: NOT converged after $MAX_ITERS iters — ${CONS_LEN} bp" >&2
fi
