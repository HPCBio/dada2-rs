#!/usr/bin/env bash
# verbose_cost_ab.sh — what does --verbose cost a pooled run, before and after #236?
# ---------------------------------------------------------------------------
# Before #236, --verbose implied MeasureLevel::Attribution (2-4 Instant::now()
# calls on every comparison) and ran a serial screen-occupancy pass over every
# raw before the loop. After it, --verbose only prints. Four arms:
#
#   base-quiet    base-verbose    branch-quiet    branch-verbose
#
# Expected: base-verbose slower than base-quiet; branch-verbose ~ branch-quiet.
# The base pair is the instrument check: if base shows no verbose penalty on
# this workload, the branch pair cannot show a removed one, and the PR is a
# cleanup, not a speedup.
#
# No arm passes --metrics-json, so the quiet arms measure nothing and each
# verbose arm runs exactly what --verbose alone turns on. Wall and peak RSS
# come from a wait4 wrapper. Reps are interleaved (all four arms per rep) so node drift
# lands on every arm alike.
#
# Every arm must write the same ASVs. Within a binary the outputs must be
# byte-identical; across binaries they are compared with `dada2_rs_version`
# removed, since that names the build. Build <base-bin> from the branch's
# merge base: an older build writes a different provenance block (#297) and
# fails this check without any ASV having moved.
#
# Usage: verbose_cost_ab.sh <base-bin> <branch-bin> <error-model.json> <out-dir> <input>...
#
# Environment:
#   THREADS    dada-pooled --threads (default 32)
#   REPS       replicates per arm (default 3)
#   DADA_ARGS  extra dada-pooled flags, whitespace-split; e.g.
#              DADA_ARGS="--screen-backend minimizer --kdist-cutoff 0.30" for
#              the minimizer arm, or the PacBio band / homopolymer settings
#
# Writes out-dir/times.tsv and out-dir/summary.tsv. Exits non-zero if outputs differ.
set -euo pipefail

BASE_BIN="${1:?usage: verbose_cost_ab.sh <base-bin> <branch-bin> <err.json> <out-dir> <input>...}"
BRANCH_BIN="${2:?missing branch binary}"
ERR="${3:?missing error model}"
OUT="${4:?missing out-dir}"
shift 4
[ "$#" -gt 0 ] || { echo "no inputs" >&2; exit 2; }

THREADS="${THREADS:-32}"
REPS="${REPS:-3}"
read -r -a dada_args <<< "${DADA_ARGS:-}"

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=dev/numa_pin.sh
. "$HERE/numa_pin.sh"
numa_pin_init "$THREADS"

mkdir -p "$OUT"
printf "arm\trep\twall_s\tmax_rss_kb\n" > "$OUT/times.tsv"

# Wall and peak RSS from wait4, not GNU time, which the cluster nodes lack.
# Writes "<wall_s> <max_rss_kb>" to the file named by the first argument.
TIMER="$OUT/timer.py"
cat > "$TIMER" <<'PY'
import resource, subprocess, sys, time
out, cmd = sys.argv[1], sys.argv[2:]
t = time.perf_counter()
rc = subprocess.run(cmd).returncode
wall = time.perf_counter() - t
rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
if sys.platform == "darwin":
    rss //= 1024  # bytes on macOS, KiB on Linux
with open(out, "w") as f:
    f.write(f"{wall:.2f} {rss}\n")
sys.exit(rc)
PY

run_arm() {
    local arm="$1" bin="$2" rep="$3"
    shift 3
    local d="$OUT/${arm}_rep${rep}"
    rm -rf "$d"
    echo "=== $arm rep $rep" >&2
    python3 -I "$TIMER" "$d.time" \
        ${NUMA_PREFIX_ARGS[@]+"${NUMA_PREFIX_ARGS[@]}"} \
        "$bin" dada-pooled --threads "$THREADS" --error-model "$ERR" \
        --output-dir "$d" ${dada_args[@]+"${dada_args[@]}"} "$@" "${INPUTS[@]}" \
        2> "$d.stderr" || { echo "$arm rep $rep FAILED; see $d.stderr" >&2; tail -20 "$d.stderr" >&2; exit 1; }
    read -r wall rss < "$d.time"
    printf "%s\t%s\t%s\t%s\n" "$arm" "$rep" "$wall" "$rss" >> "$OUT/times.tsv"
}

INPUTS=("$@")
for rep in $(seq 1 "$REPS"); do
    run_arm base-quiet "$BASE_BIN" "$rep"
    run_arm base-verbose "$BASE_BIN" "$rep" --verbose
    run_arm branch-quiet "$BRANCH_BIN" "$rep"
    run_arm branch-verbose "$BRANCH_BIN" "$rep" --verbose
done

python3 -I - "$OUT" "$REPS" <<'PY'
import json, os, statistics, sys, gzip

out, reps = sys.argv[1], int(sys.argv[2])
arms = ["base-quiet", "base-verbose", "branch-quiet", "branch-verbose"]

rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(out, "times.tsv"))][1:]
wall = {a: [float(r[2]) for r in rows if r[0] == a] for a in arms}
rss = {a: [int(r[3]) for r in rows if r[0] == a] for a in arms}

def load(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        return json.load(f)

def digest(d, strip):
    files = sorted(f for f in os.listdir(d) if ".json" in f)
    if not files:
        sys.exit(f"no outputs in {d}")
    docs = []
    for f in files:
        j = load(os.path.join(d, f))
        if strip:
            j.pop("dada2_rs_version", None)
        docs.append((f, json.dumps(j, sort_keys=True)))
    return docs

ref_raw = {b: digest(os.path.join(out, f"{b}-quiet_rep1"), False) for b in ("base", "branch")}
ref_norm = digest(os.path.join(out, "base-quiet_rep1"), True)
bad = []
for a in arms:
    b = a.split("-")[0]
    for r in range(1, reps + 1):
        d = os.path.join(out, f"{a}_rep{r}")
        if digest(d, False) != ref_raw[b]:
            bad.append(f"{a} rep{r}: differs from {b}-quiet rep1")
        if digest(d, True) != ref_norm:
            bad.append(f"{a} rep{r}: ASVs differ from base-quiet rep1")

med = {a: statistics.median(wall[a]) for a in arms}
lines = ["arm\tmedian_wall_s\tmin_s\tmax_s\tmedian_rss_mb\tverbose_penalty_pct"]
for a in arms:
    quiet = med[a.split("-")[0] + "-quiet"]
    pen = 100.0 * (med[a] - quiet) / quiet if a.endswith("verbose") else 0.0
    lines.append(f"{a}\t{med[a]:.2f}\t{min(wall[a]):.2f}\t{max(wall[a]):.2f}\t"
                 f"{statistics.median(rss[a]) / 1024:.0f}\t{pen:+.1f}")
summary = "\n".join(lines) + "\n"
open(os.path.join(out, "summary.tsv"), "w").write(summary)
print(summary)
print("outputs: identical across all arms" if not bad else "OUTPUTS DIFFER:\n  " + "\n  ".join(bad))
sys.exit(1 if bad else 0)
PY
