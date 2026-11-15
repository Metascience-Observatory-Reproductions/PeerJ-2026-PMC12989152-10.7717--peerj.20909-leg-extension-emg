#!/bin/bash
for s in $(seq 0 100) 1234 12345 2023 2024 2025 123 1337 31337; do
  if [ $s -ne 42 ]; then echo "== seed $s"; SPECS=numpy_legacy:normal:even,numpy_legacy:normal:odd OMP_NUM_THREADS=1 nice -n 10 /home/dan/anaconda3/bin/python trend_scan2.py $s 1500 1 2>&1 | grep -v '^done'; fi
done
echo ALLDONE
