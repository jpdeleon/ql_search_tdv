#!/usr/bin/env bash
# Shared-server limits, see AGENTS.md (same rule as ql_search_cbp/scripts/limits.sh).
# usage: scripts/limits.sh N command...
# - one library thread per process (the login environment sets OMP_NUM_THREADS=100)
# - niceness exactly 18, idle I/O priority
# - pinned to the N least-busy logical CPUs (at most 30): a hard cap on every
#   process and thread of the job; least-busy so concurrent jobs do not stack
# - memory hard-capped at MEMORY_PER_CPU_GB x N (default 2 GB per CPU) with
#   systemd-run when available. A systemd CPUQuota is not used: this server
#   delegates only the memory and pids cgroup controllers to users, so it would
#   be silently ignored.
set -euo pipefail

for var in OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS NUMEXPR_NUM_THREADS \
    NUMEXPR_MAX_THREADS VECLIB_MAXIMUM_THREADS NUMBA_NUM_THREADS; do
    export "$var"=1
done
# 30 per AGENTS.md; SURVEY_MAX_CORES raises it for one run on an idle server.
MAX_CORES="${SURVEY_MAX_CORES:-30}"
export SURVEY_MAX_CORES="$MAX_CORES"
NICENESS=18

cores=$1
shift
if [ "$cores" -gt "$MAX_CORES" ]; then cores=$MAX_CORES; fi
if [ "$cores" -lt 1 ]; then cores=1; fi

# `nice -n` adds to the current niceness; make the result exactly NICENESS.
increment=$((NICENESS - $(nice)))
if [ "$increment" -lt 0 ]; then increment=0; fi

# The N least-busy logical CPUs over a 1 s sample, as a taskset list.
cpus=$(python3 - "$cores" <<'PY'
import sys
import time


def sample():
    out = {}
    with open("/proc/stat") as stat:
        for line in stat:
            name, *values = line.split()
            if name.startswith("cpu") and name[3:].isdigit():
                ticks = list(map(int, values))
                out[int(name[3:])] = (sum(ticks), ticks[3] + ticks[4])  # total, idle + iowait
    return out


before = sample()
time.sleep(1)
after = sample()


def busy(cpu):
    total = after[cpu][0] - before[cpu][0]
    return 1 - (after[cpu][1] - before[cpu][1]) / max(total, 1)


print(",".join(map(str, sorted(sorted(after, key=busy)[: int(sys.argv[1])]))))
PY
)

run=(nice -n "$increment" ionice -c 3 taskset -c "$cpus" "$@")
echo "limits.sh: $cores CPUs ($cpus), niceness $NICENESS" >&2
if systemd-run --user --scope --quiet true 2>/dev/null; then
    exec systemd-run --user --scope --quiet -p MemoryMax="$((cores * ${MEMORY_PER_CPU_GB:-2}))G" "${run[@]}"
fi
exec "${run[@]}"
