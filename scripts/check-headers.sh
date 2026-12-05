#!/bin/sh
# Compiles every public header on its own to prove each is self-contained.
#   sh scripts/check-headers.sh [compiler]
set -eu
root=$(cd "$(dirname "$0")/.." && pwd)
cxx=${1:-${CXX:-c++}}
for h in "$root"/include/millrace/*.hpp; do
  printf '#include "millrace/%s"\n' "$(basename "$h")" |
    "$cxx" -std=c++20 -Wall -Wextra -Werror -ffp-contract=off -fsyntax-only -x c++ \
      -I "$root/include" -
  echo "ok $(basename "$h")"
done
