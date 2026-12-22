#!/bin/bash
#SBATCH --job-name=lj_transport
#SBATCH --output=run_all_%j.out
#SBATCH --time=3:00:00
#SBATCH --mem=4G
#SBATCH --account=torch_pr_146_chemistry
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
set -euo pipefail
MODE=${1:-full}
if [ "$MODE" = quick ]; then OUT=results_test; else OUT=results; fi
if ls $OUT/*_corr_blocks.dat >/dev/null 2>&1; then
    echo "$OUT/ already holds results. Rename or move it first."; exit 1
fi
mkdir -p bin $OUT/inputs $OUT/logs

B="src/params.cpp src/system.cpp src/force.cpp src/thermostat.cpp src/integrator.cpp src/init.cpp src/observables.cpp src/output.cpp src/correlation.cpp src/transport.cpp"
g++ -std=c++17 -O2 -Wall -Wextra -o bin/md src/main.cpp $B
g++ -std=c++17 -O2 -Wall -Wextra -o bin/combine src/combine.cpp $B
echo "compiled"

make_input() {
    local src=$1 dst=$2; shift 2
    cp "$src" "$dst"
    for kv in "$@"; do
        local key=${kv%%=*} val=${kv#*=}
        grep -qE "^$key[[:space:]]" "$dst" || { echo "$key not found in $src"; exit 1; }
        sed -i -E "s|^($key[[:space:]]+)[^[:space:]#]+|\1$val|" "$dst"
    done
}
I=$OUT/inputs
if [ "$MODE" = quick ]; then
    ND=3; NC=3; NS=20000; AVG=2000; EQ="n_equil=1000"; TOL=1.0
else
    ND=250; NC=200; NS=800000; AVG=200000; EQ="n_equil=10000"; TOL=0.1
fi
for k in 1 2 3 4; do
    make_input input_direct.txt $I/direct$k.txt output_prefix=$OUT/direct${k}_ seed=20$k n_snapshots=$ND $EQ
done
make_input input_single.txt $I/single.txt output_prefix=$OUT/single_ seed=102 nve_steps=$NS \
    n_blocks=20 energy_tol=$TOL energy_avg_steps=$AVG $EQ
make_input input_combined.txt $I/combined.txt output_prefix=$OUT/combined_ seed=103 n_snapshots=$NC nve_steps=4000 $EQ
if [ "$MODE" = quick ]; then sed -i -E 's/^(n_blocks +)[0-9]+/\12/' $I/single.txt; fi

run() { ./bin/md $I/$1.txt > $OUT/logs/$1.log 2>&1; }
echo "started $(date)"
run single & p1=$!
run combined & p2=$!
(run direct1 && run direct2) & p3=$!
(run direct3 && run direct4) & p4=$!
fail=0
for p in $p1 $p2 $p3 $p4; do wait $p || fail=1; done
if [ $fail = 1 ]; then echo "A RUN FAILED:"; grep -H Error $OUT/logs/*.log || true; exit 1; fi

./bin/combine $I/direct1.txt $OUT/direct_ $OUT/direct1_ $OUT/direct2_ $OUT/direct3_ $OUT/direct4_ > $OUT/logs/direct.log

echo "finished $(date)"
for m in direct single combined; do sed -n '/summary/,/NVE/p' $OUT/logs/$m.log; done