#!/bin/sh
set -eu
cd "$(dirname "$0")"
${CXX:-g++} -O3 -DNDEBUG -std=c++17 -march=native -fopenmp -pthread main.cpp -o rootweave
