#!/bin/sh
set -eu
cd "$(dirname "$0")"
c++ -O3 -march=native -std=c++17 -pthread -static-libstdc++ -static-libgcc -o search main.cpp
