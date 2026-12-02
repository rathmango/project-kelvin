#!/usr/bin/env bash
# Reproducible headless Apple Silicon (arm64 macOS) build script for Surface Evolver 2.70a.
# Downloads Ken Brakke's official evolver-2.70.tar.gz into vendor/ (gitignored),
# adds the missing no-op set_graphics_title stub to nulgraph.c, and builds vendor/src/evolver.

set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
VENDOR_DIR="${ROOT_DIR}/vendor"
TARBALL="${VENDOR_DIR}/evolver-2.70.tar.gz"
URL="https://kenbrakke.com/evolver/downloads/evolver-2.70.tar.gz"

mkdir -p "${VENDOR_DIR}"

if [[ ! -f "${TARBALL}" ]]; then
  curl -fSL -o "${TARBALL}" "${URL}"
fi

if [[ ! -d "${VENDOR_DIR}/src" ]]; then
  tar -xzf "${TARBALL}" -C "${VENDOR_DIR}"
fi

# Add missing nulgraph stub referenced by evalmore.c (proto.h: void set_graphics_title(int, char*))
if ! grep -q "set_graphics_title" "${VENDOR_DIR}/src/nulgraph.c"; then
  printf '\nvoid set_graphics_title(int which, char *title) {}\n' >> "${VENDOR_DIR}/src/nulgraph.c"
fi

cd "${VENDOR_DIR}/src"
make -j8 CC="clang -O3 -Wno-everything" CFLAGS="-DGENERIC -DOOGL" GRAPH="nulgraph.o" GRAPHLIB=""
echo "Built Surface Evolver binary: ${VENDOR_DIR}/src/evolver"
ls -lh "${VENDOR_DIR}/src/evolver"
