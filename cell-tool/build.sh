#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p build
export TMPDIR="$PWD/build" CLANG_MODULE_CACHE_PATH="$PWD/build/modules"
if [ "$#" = 0 ]; then set -- check solve; fi
for name do
    case "$name" in
        check|solve) file=$name.cpp; math= ;;
        alternate) file=check.cpp; math=-DALT_MATH ;;
        *) exit 2 ;;
    esac
    nice -n 15 "${CXX:-clang++}" -std=c++20 -O3 -fno-fast-math -ffp-contract=off $math "$file" -o "build/$name"
done
