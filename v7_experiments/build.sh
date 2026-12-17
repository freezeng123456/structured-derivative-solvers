#!/bin/sh
set -eu
cd "$(dirname "$0")"
clang++ -O3 -std=c++17 -mcpu=native -ffp-contract=off -Wall v7_evaluate.cpp -framework Accelerate -o v7_evaluate
