#!/bin/bash
# Build the Debian package of WienX Studio. usage: tools/package.sh
set -euo pipefail
cd "$(dirname "$0")/.."
export PATH="$HOME/.cargo/bin:$HOME/.local/node/bin:$PATH"
(cd frontend && { [ -d node_modules ] || npm ci --no-audit --no-fund; } && npm run --silent build)
# the command-line programs go into the package as /usr/bin/wienx
cargo build --release -p wienx-cli
cd apps/wienx-desktop
npx --yes @tauri-apps/cli@2 build --bundles deb
ls -la ../../target/release/bundle/deb/*.deb
