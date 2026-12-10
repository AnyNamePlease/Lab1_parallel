#!/usr/bin/env bash
set -euo pipefail

OUT_FILE="macos_benchmark_results.txt"
exec > >(tee "$OUT_FILE") 2>&1

echo "============================================================"
echo "1. SYSTEM & COMPILER INFO (macOS)"
echo "============================================================"
sw_vers || true
echo "---"
clang --version || true
echo "---"
echo "CPU Brand: $(sysctl -n machdep.cpu.brand_string 2>/dev/null || echo 'N/A')"
echo "Logical CPUs (hw.ncpu): $(sysctl -n hw.ncpu 2>/dev/null || echo 'N/A')"
echo "Physical CPUs (hw.physicalcpu): $(sysctl -n hw.physicalcpu 2>/dev/null || echo 'N/A')"
echo "P-cores (perflevel0): $(sysctl -n hw.perflevel0.physicalcpu 2>/dev/null || echo 'N/A')"
echo "E-cores (perflevel1): $(sysctl -n hw.perflevel1.physicalcpu 2>/dev/null || echo 'N/A')"
MEM_BYTES=$(sysctl -n hw.memsize 2>/dev/null || echo 0)
echo "RAM (GB): $(awk "BEGIN {printf \"%.1f\", $MEM_BYTES / (1024^3)}")"

echo ""
echo "============================================================"
echo "2. COMPILATION"
echo "============================================================"
clang -std=c11 -O3 -Wall -Wextra -pthread task1_mandelbrot.c -o task1_mandelbrot -lm
clang -std=c11 -O3 -Wall -Wextra -pthread task2_nbody.c -o task2_nbody -lm
clang -std=c11 -O3 -Wall -Wextra -pthread task3_rwlock_ll.c -o task3_rwlock_ll -lm
echo "Compiled all 3 programs successfully."

# Helper: run command 5 times, extract time=... or Time: ..., print avg & min
run_5x_task2() {
    local label="$1"
    shift
    local times=""
    for r in 1 2 3 4 5; do
        local out
        out=$("$@" 2>&1)
        local t
        t=$(echo "$out" | sed -n 's/.*time=\([0-9.]*\).*/\1/p')
        times="$times $t"
    done
    echo "$times" | awk -v lbl="$label" '{
        min = $1; sum = 0;
        for (i = 1; i <= NF; i++) {
            sum += $i;
            if ($i < min) min = $i;
        }
        printf "%-48s | avg=%.6f s | min=%.6f s\n", lbl, sum/NF, min
    }'
}

run_5x_task3() {
    local label="$1"
    shift
    local times=""
    for r in 1 2 3 4 5; do
        local out
        out=$("$@" 2>&1)
        local t
        t=$(echo "$out" | sed -n 's/.*time=\([0-9.]*\).*/\1/p')
        times="$times $t"
    done
    echo "$times" | awk -v lbl="$label" '{
        min = $1; sum = 0;
        for (i = 1; i <= NF; i++) {
            sum += $i;
            if ($i < min) min = $i;
        }
        printf "%-52s | avg=%.6f s | min=%.6f s\n", lbl, sum/NF, min
    }'
}

echo ""
echo "============================================================"
echo "3. GENERATING N-BODY INPUTS (N = 256, 512, 1024, 2048)"
echo "============================================================"
mkdir -p bench_inputs
for N in 256 512 1024 2048; do
    awk -v n="$N" 'BEGIN {
        srand(42);
        print n;
        for (i = 0; i < n; i++) {
            m = 1e24 + rand() * 1e26;
            x = (rand() - 0.5) * 1e11;
            y = (rand() - 0.5) * 1e11;
            z = (rand() - 0.5) * 1e11;
            vx = (rand() - 0.5) * 1e4;
            vy = (rand() - 0.5) * 1e4;
            vz = (rand() - 0.5) * 1e4;
            printf "%.6e %.6e %.6e %.6e %.6e %.6e %.6e\n", m, x, y, z, vx, vy, vz;
        }
    }' > "bench_inputs/nbody_${N}.txt"
done
echo "Generated input files in bench_inputs/."

echo ""
echo "============================================================"
echo "4. TASK 2 BENCHMARKS (N-Body, 5 runs each, tend=0.5, dt=0.01)"
echo "============================================================"
echo "--- 4A. Thread scaling (N=1024, Euler: Newton3 vs No-Newton3) ---"
for T in 1 2 4 8; do
    run_5x_task2 "N=1024 T=${T} euler newton3=1" ./task2_nbody 0.5 bench_inputs/nbody_1024.txt --threads "$T" --dt 0.01 --bench
    run_5x_task2 "N=1024 T=${T} euler newton3=0" ./task2_nbody 0.5 bench_inputs/nbody_1024.txt --threads "$T" --dt 0.01 --no-newton3 --bench
done

echo "--- 4B. Problem size N & Integrator (T=4: Euler vs Verlet, Newton3 vs No-Newton3) ---"
for N in 256 512 1024 2048; do
    run_5x_task2 "N=${N} T=4 euler  newton3=1" ./task2_nbody 0.5 "bench_inputs/nbody_${N}.txt" --threads 4 --dt 0.01 --bench
    run_5x_task2 "N=${N} T=4 euler  newton3=0" ./task2_nbody 0.5 "bench_inputs/nbody_${N}.txt" --threads 4 --dt 0.01 --no-newton3 --bench
    run_5x_task2 "N=${N} T=4 verlet newton3=1" ./task2_nbody 0.5 "bench_inputs/nbody_${N}.txt" --threads 4 --dt 0.01 --verlet --bench
    run_5x_task2 "N=${N} T=4 verlet newton3=0" ./task2_nbody 0.5 "bench_inputs/nbody_${N}.txt" --threads 4 --dt 0.01 --verlet --no-newton3 --bench
done

echo ""
echo "============================================================"
echo "5. TASK 3 BENCHMARKS (Linked List, 5 runs each, init=1000, ops=100000)"
echo "============================================================"
for MIX in "0.999 0.0005 read_heavy" "0.80 0.10 balanced" "0.50 0.25 write_heavy"; do
    set -- $MIX
    M_FRAC=$1
    I_FRAC=$2
    MIX_NAME=$3
    echo "--- Mix: ${MIX_NAME} (Member=${M_FRAC}, Insert=${I_FRAC}) ---"
    for T in 1 2 4 8; do
        for LOCK in my_rwlock pthread_rwlock mutex; do
            run_5x_task3 "${MIX_NAME} T=${T} ${LOCK}" ./task3_rwlock_ll "$LOCK" "$T" 1000 100000 "$M_FRAC" "$I_FRAC"
        done
    done
done

echo ""
echo "============================================================"
echo "DONE! Results saved to ${OUT_FILE}"
echo "============================================================"