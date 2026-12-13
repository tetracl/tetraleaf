#!/bin/sh
# spikes/fft-device/run.sh: S5's runs on locust (Helmholtz CH0.5), into <out>/.
#
#     run.sh <out> [all|tests|accuracy|times|cpu|cpu-accuracy|cpu-times]
#
# On locust, detached, outside the synced tree (tools/gh200/sync.sh deletes what is not in the
# local tree):
#     tools/gh200/remote.sh 'setsid nohup bash -c "echo \$\$ > /data/ucahtbe/logs/ch0-5/run.pid; \
#         exec spikes/fft-device/run.sh /data/ucahtbe/logs/ch0-5 all" > /data/ucahtbe/logs/ch0-5/run.log 2>&1 &'
# The timed steps (times, cpu) wait for a quiet node: a 1-minute load below 3 and no other
# cargo build or test, nor another lane's harness, at three checks a minute apart; a sampler logs
# the load and those processes every 30 s to <out>/load.txt for the whole run.
set -eu
cd "$(dirname "$0")/.."
out=$1
what=${2:-all}
mkdir -p "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
features=cpu,cuda
bin=${CARGO_TARGET_DIR:-../target/spikes}/release/examples/s5

busy() {
    ps -eo pid,pcpu,args | grep -E '[c]argo (build|test|run)|[t]etraloma|[t]etraleaf-bench|[h]elmholtz_|[r]ustc ' |
        grep -v "$$" || true
}

sampler() {
    while :; do
        { date -u '+%Y-%m-%dT%H:%M:%SZ'; uptime; busy; nvidia-smi --query-gpu=utilization.gpu,memory.used \
            --format=csv,noheader 2>/dev/null || true; } >>"$out/load.txt"
        sleep 30
    done
}

quiet_gate() {
    ok=0
    while [ "$ok" -lt 3 ]; do
        load=$(cut -d' ' -f1 /proc/loadavg)
        if [ "$(echo "$load < 3" | bc)" = 1 ] && [ -z "$(busy)" ]; then
            ok=$((ok + 1))
        else
            ok=0
            echo "gate: load $load, busy: $(busy | head -3)" >>"$out/gate.txt"
        fi
        [ "$ok" -lt 3 ] && sleep 60
    done
    { date -u '+%Y-%m-%dT%H:%M:%SZ'; echo "gate passed"; } >>"$out/gate.txt"
}

cargo build --release --features "$features" --examples -p tetraleaf-spike-fft-device
cargo test --release --features "$features" --no-run -p tetraleaf-spike-fft-device
sampler &
sampler_pid=$!
trap 'kill $sampler_pid 2>/dev/null || true' EXIT
{ hostname; uname -a; nvidia-smi -L; rustc --version; } >"$out/machine.txt" 2>&1

case $what in all | tests)
    cargo test --release --features "$features" -p tetraleaf-spike-fft-device -- --include-ignored \
        --nocapture --test-threads=1 >"$out/tests.txt" 2>&1
    ;;
esac
case $what in all | accuracy)
    "$bin" accuracy --backend cuda --base 64 >"$out/accuracy-cuda.md"
    ;;
esac
case $what in all | times)
    quiet_gate
    "$bin" times --backend cuda --gemm-pow2 >"$out/times-cuda.md"
    ;;
esac
# The CPU runtime: the library GEMMs and the FFTs (the tiled GEMM's 256-unit cubes with
# barriers are emulated very slowly there, spikes/cubecl-gemm).
cpu_paths=gemm:simple_unit,gemm:double_unit,fft:cubek,fft:f64-pi,fft:table
case $what in all | cpu | cpu-accuracy)
    "$bin" accuracy --backend cpu --base 16 --paths "$cpu_paths" >"$out/accuracy-cpu.md"
    ;;
esac
case $what in all | cpu | cpu-times)
    # The largest batches capped at 2^12 rings: at 2^16 one FFT launch took 9.6 s (p = 10,
    # N = 64; the first run, stopped, times-cpu-65536-stopped.md).
    quiet_gate
    "$bin" times --backend cpu --batches largest --cap-rings 4096 --paths "$cpu_paths" \
        >"$out/times-cpu.md"
    ;;
esac
echo "S5 runs ($what): $out"
