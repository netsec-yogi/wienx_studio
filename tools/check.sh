#!/bin/bash
# Run every quality gate of MASTER_PROMPT.md part 20. Stops at the first failure.
# usage: tools/check.sh
set -euo pipefail
cd "$(dirname "$0")/.."
export PATH="$HOME/.cargo/bin:$HOME/.local/node/bin:$PATH"
step() { echo; echo "== $*"; }
step "cargo fmt";    cargo fmt --all -- --check
step "cargo check";  cargo check --workspace --quiet
step "cargo clippy"; cargo clippy --workspace --all-targets --all-features --quiet -- -D warnings
step "cargo test";   cargo test --workspace --release --quiet 2>&1 | grep -E "^test result|FAILED|panicked|error" | awk '/^test result: ok/{p+=$4; next} {print; bad=1} END{print "rust tests passed:", p; exit bad}'
if [ -f frontend/package.json ]; then
  cd frontend
  [ -d node_modules ] || npm ci --no-audit --no-fund
  step "npm run typecheck"; npm run --silent typecheck
  step "npm run lint";      npm run --silent lint
  step "npm test";          npm test --silent
  step "npm run build";     npm run --silent build
  cd ..
  if [ -n "${WIENX_E2E_BROWSER:-}" ]; then
    step "end-to-end (headless browser against wienx-server)"
    cargo build --release --quiet -p wienx-server
    (cd tools/e2e && { [ -d node_modules ] || npm ci --no-audit --no-fund; } && node run.mjs)
  else
    echo; echo "end-to-end test skipped: WIENX_E2E_BROWSER is not set"
  fi
fi
echo; echo "all gates passed"
