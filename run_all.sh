#!/bin/sh
set -eu

cd "$(dirname "$0")"
mkdir -p logs

echo "Running Program 1 (exact rational, algebraic certificates, and negative controls)..."
python3 -I -B verify_all.py > logs/verify_all.log
cat logs/verify_all.log

echo ""
echo "Running Program 2 (independent 2D Euclidean + exhaustive packing/group/linear solvers)..."
python3 -I -B verify_independent.py > logs/verify_independent.log
cat logs/verify_independent.log

echo ""
echo "ALL CHECKS COMPLETED SUCCESSFULLY."
