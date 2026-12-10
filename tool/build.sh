#!/bin/sh
set -eu
HERE=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
c++ -O3 -march=native -std=c++17 -pthread "$HERE/main.cpp" -o "$HERE/orthologs-bin"
