#!/usr/bin/env bash
# Launch Project Kelvin Interactive 3D Viewer & Live Record Dashboard locally.
set -euo pipefail
ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PORT="${1:-8765}"
"${ROOT_DIR}/.venv/bin/python" "${ROOT_DIR}/dashboard/build_manifest.py"
echo "Serving Project Kelvin 3D Dashboard at http://localhost:${PORT}/"
cd "${ROOT_DIR}/dashboard"
exec python3 -m http.server "${PORT}" --bind 127.0.0.1
