#!/bin/sh
set -eu
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
for p in contact strongcontact markcontact quickcontact extreme group3 compact_sparse; do
  c++ -O3 -std=c++17 -mbmi2 -mpopcnt -fopenmp "$p.cpp" -lgmpxx -lgmp -o "$p"
done
for role in same different; do
  ./contact 64 2 "ct64_2_$role.dat" "$role"
  ./strongcontact 128 2 "st128_2_$role.dat" "$role" "ct64_2_$role.dat"
  test "$(tail -n 1 "st128_2_$role.dat")" = "end 0 0"
done
./contact 64 1 ct64_1_same.dat same
./markcontact 128 1 mk128_1_same.dat same ct64_1_same.dat
test "$(tail -n 1 mk128_1_same.dat)" = "end 0 0"
./quickcontact 64 1 qc64_1_different.dat different
./quickcontact 128 1 qc128_1_different.dat different qc64_1_different.dat
test "$(tail -n 1 qc128_1_different.dat)" = "end 0 0"
./extreme 64 0 ex64_0_stat.dat stat
./extreme 128 0 ex128_0_stat.dat stat ex64_0_stat.dat
./extreme 256 0 ex256_0_stat.dat stat ex128_0_stat.dat
test "$(tail -n 1 ex256_0_stat.dat)" = "end 0 0"
./extreme 64 0 ex64_0_third.dat third
for i in 40 41 42 43 44 45 46 47 48 49 50; do
  python az_slice.py ex64_0_third.dat "seed64_$i.dat" "$i" "$i"
  ./group3 128 0 "seed128_$i.dat" third "seed64_$i.dat"
  python run_sector.py "seed128_$i.dat" "complete_$i" ./compact_sparse
  python verify_partition.py "seed128_$i.dat" "complete_$i"
done
