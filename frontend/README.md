# WienX Studio — frontend

React + TypeScript + Vite interface of WienX Studio. It talks to the WienX backend only through the
contract in `../API_CONTRACTS.md` (`src/services/api.ts`): the Tauri command `api_request` inside the
desktop shell, `fetch("/api/v1…")` otherwise. It contains no scientific logic; structures are edited,
validated and analysed by the backend.

```
export PATH=$HOME/.local/node/bin:$PATH
npm install
npm run dev        # http://localhost:5173, proxies /api to http://127.0.0.1:7878 (override with WIENX_BACKEND)
npm run typecheck  # tsc --noEmit (strict)
npm run lint       # eslint, zero warnings allowed
npm test           # vitest, single run
npm run build      # dist/ with relative asset paths and hash routing, to be served by the WienX server or Tauri
```

Layout: `src/types` (contract types), `src/services` (transport), `src/state` (application and
structure-session state), `src/lib` (pure helpers), `src/components` (shell and design-system parts),
`src/pages` (one file per workspace; `pages/structure` holds Structure Studio and its Three.js scene),
`src/styles` (design tokens and CSS), `src/test` (contract-shaped test double of the backend).
