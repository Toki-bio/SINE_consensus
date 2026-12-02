# SINE Consensus Builder

Tools for building consensus sequences of SINE (Short Interspersed Nuclear Element) families from collections of genomic copies. Designed for repeat annotation pipelines where thousands of diverged copies must be distilled into a single representative consensus.

## Scripts

### `sine_consensus.sh` — Bootstrap consensus

Iterative bootstrap approach. Repeatedly subsamples copies, aligns them with MAFFT, extracts a mini-consensus, then re-aligns all accumulated mini-consensuses until the result stabilizes (Hamming distance converges below a threshold).

```
bash sine_consensus.sh [options] input.fasta
```

**Options:**

| Flag | Default | Description |
|------|---------|-------------|
| `-n SIZE` | 100 | Subsample size per iteration |
| `-m ITERS` | 50 | Maximum iterations |
| `-s THRESH` | 0.01 | Convergence threshold (Hamming distance) |
| `-t PCT` | 50 | Base-call threshold: best base / ALL sequences ≥ t (gaps in denominator) |
| `-c PCT` | 30 | Min coverage: non-gap / ALL sequences ≥ c to try a call |
| `-a ITERS` | 0 (off) | Anchor phase starts after this many iterations (`0` disables it) |
| `-p PCT` | 50 | Anchor phase: max share of the subsample taken by copies of the best consensus so far |
| `-k` | off | Keep intermediate files (trace, log) |

**Output:**
- `{name}_consensus.fasta` — ungapped consensus
- With `-k`: `{name}_trace.aln.fasta` (mini-consensus of every iteration + final) and `{name}_consensus.log`

**Algorithm:**
- Consensus rule is the same as MSA-viewer's (see [Consensus rule](#consensus-rule)): gaps are **in** the denominator, so ragged flank columns present in only part of the copies are trimmed by themselves
- Minimum 5 iterations; stops when the change between rounds is below `-s`
- Anchor phase (anti-oscillation): from iteration `-a`+1 on, a growing share of each subsample (up to `-p` %) is copies of the best consensus seen so far; anchored rounds are not added to the master set
- If it does not converge within `-m` iterations, the output is the most stable consensus seen (lowest change), with a warning in the log

---

### `sine_pairwise_consensus.sh` — Pairwise-alignment consensus

Each copy is individually aligned to a reference using MAFFT with high gap-opening penalty (`--op 5`), then projected onto the reference coordinate system. Per-position nucleotide frequencies are tallied across all copies. The reference is used only as a coordinate frame — its own bases do not vote.

```
bash sine_pairwise_consensus.sh [options] input.fasta
```

**Options:**

| Flag | Default | Description |
|------|---------|-------------|
| `-r FILE` | — | Reference consensus FASTA (skip auto-generation) |
| `-n SIZE` | 10000 | Max copies for pairwise step |
| `-t PCT` | 30 | Base-call frequency threshold of the pairwise call (gaps in denominator) |
| `-c PCT` | 10 | Min non-gap coverage of the pairwise call |
| `-j JOBS` | 4 | Parallel alignment jobs |
| `-N SIZE` | 100 | Bootstrap subsample size (Step 0) |
| `-M ITERS` | 50 | Max bootstrap iterations (Step 0) |
| `-S THRESH` | 0.01 | Bootstrap convergence threshold (Step 0) |
| `-A ITERS` | 0 (off) | Step 0 anchor phase starts after this many iterations (`0` disables it) |
| `-P PCT` | 50 | Step 0 anchor phase: max anchor share of the subsample |
| `-k` | off | Keep intermediate files (freq table, insertions, log) |

Step 0 calls its consensus with the same rule and fixed thresholds as `sine_consensus.sh` (50 % / 30 %); `-t`/`-c` apply only to the pairwise call.

**Output:**
- `{name}_pw_consensus.fasta` — ungapped consensus
- With `-k`: frequency table, insertion hotspot map, log, reference

**Steps:**
1. **Step 0** — Auto-generate reference via bootstrap consensus (same algorithm and consensus rule as `sine_consensus.sh`), then a refinement: every non-anchored mini-consensus is aligned pairwise to the converged consensus and called again; the refined version is kept if it is not shorter. Or use `-r` to provide a reference
2. **Step 1** — Pairwise MAFFT alignment of each copy to the reference (`--op 5`)
3. **Step 2** — Project each aligned copy onto reference coordinates
4. **Step 3** — Count per-position frequencies, call consensus (gaps in denominator)
5. **Step 4** — Insertion hotspot analysis
6. **Step 5** — Output

If Step 0 does not converge, the most stable consensus seen is used as the reference. Only if that is shorter than 10 bp is it replaced by a fallback: min(100, all) random copies, MAFFT, plurality ≥ 35 % with gaps in the denominator, min coverage 30 %. The pairwise steps always run.

---

## When to use which

| Scenario | Script | Why |
|----------|--------|-----|
| **Quick consensus** from a SINE family | `sine_consensus.sh` | Fast, no reference needed, works with any number of copies |
| **High-copy family** (thousands of copies) | `sine_pairwise_consensus.sh` | Pairwise alignment scales better than full MSA; avoids MSA artifacts from massive datasets |
| **Reference already available** | `sine_pairwise_consensus.sh -r ref.fa` | Skips bootstrap, directly uses your reference as coordinate frame |
| **Diverged or fragmented copies** | `sine_pairwise_consensus.sh` | High gap-opening penalty (`--op 5`) prevents spurious gap insertions in diverged copies |
| **Subfamily splitting** | `sine_consensus.sh` per subfamily | Run separately on each cluster of copies after subfamily assignment |

## Consensus rule

One rule everywhere, the same as MSA-viewer's consensus line (threshold 50 %, min coverage 30 % by default there too). For each alignment column, with `n` = number of sequences:

1. `non_gap / n < min_cov` → `-`
2. `best_base / n ≥ threshold` → that base (**gaps in the denominator**); a tie between bases → `-`
3. otherwise → `-`

Because gaps count in the denominator, flank columns that only some copies reach score low and drop out of the consensus by themselves.

### Bootstrap consensus (`sine_consensus.sh`, and Step 0 of `sine_pairwise_consensus.sh`)

- The rule above at 50 % / 30 % (`-t`/`-c` in `sine_consensus.sh`; fixed in Step 0)

### Pairwise consensus (sine_pairwise_consensus.sh, Steps 3–5)

- Per reference position, count what each copy has at that position after pairwise alignment
- **Gaps included in denominator** — a base must appear in ≥ threshold % of ALL copies (not just those with a base)
- This is stricter and trims positions where many copies have deletions
- Insertion hotspots (positions where copies have insertions relative to the reference) are tracked separately

### Fallback consensus (`sine_pairwise_consensus.sh` Step 0 only)

- Triggered only when the Step 0 reference is shorter than 10 bp
- Takes min(100, total copies) random copies
- Aligns with MAFFT, calls consensus with **plurality ≥ 35%** and **gaps in denominator** (min coverage 30%); a tie gives `N`
- `sine_consensus.sh` has no fallback: on non-convergence it outputs the most stable consensus seen

## Input format

Standard FASTA file containing SINE copies. Can be:
- Raw copies (no consensus sequence) — e.g., extracted from a genome with RepeatMasker or BLAST
- `.bnk` files from repeat annotation pipelines
- Files with an existing consensus as the first sequence (will be treated as just another copy)

Minimum 3 sequences required.

## Dependencies

- [MAFFT](https://mafft.cbrc.jp/alignment/software/) — multiple sequence alignment
- [seqkit](https://bioinf.shenwei.me/seqkit/) — FASTA manipulation (pairwise script only)
- Standard Unix tools: `awk`, `shuf`, `bc`

## Example

```bash
# Quick bootstrap consensus
bash sine_consensus.sh copies.fasta
# → copies_consensus.fasta

# Pairwise consensus with 8 parallel jobs, keep intermediates
bash sine_pairwise_consensus.sh -j 8 -k copies.fasta
# → copies_pw_consensus.fasta, copies_pw_freqtable.tsv, etc.

# Pairwise with existing reference, relaxed threshold
bash sine_pairwise_consensus.sh -r reference.fa -t 35 copies.fasta
# → copies_pw_consensus.fasta

# Bootstrap with stricter calls (shorter, higher-confidence consensus)
bash sine_consensus.sh -t 70 -c 30 copies.fasta
```
