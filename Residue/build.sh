#!/bin/sh
set -eu
cd "$(dirname "$0")"
clang++ -O3 -std=c++17 -mcpu=native -ffp-contract=off -Wall evaluate.cpp -framework Accelerate -o evaluate
