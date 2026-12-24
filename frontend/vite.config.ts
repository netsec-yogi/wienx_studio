import { ServerResponse } from "node:http";
import react from "@vitejs/plugin-react";
import { defineConfig } from "vitest/config";

// The production bundle is served by the WienX server from its own origin and
// embedded in the Tauri shell, hence relative asset paths and hash routing.
export default defineConfig({
  base: "./",
  plugins: [react()],
  server: {
    port: 5173,
    proxy: {
      "/api": {
        // The WienX server; set WIENX_BACKEND to reach one on another address during development.
        target: process.env.WIENX_BACKEND ?? "http://127.0.0.1:7878",
        changeOrigin: false,
        configure: (proxy) => {
          // Without a backend behind the proxy the interface gets a plain 502 it reports as "backend unavailable".
          proxy.on("error", (_error, _request, response) => {
            if (response instanceof ServerResponse && !response.headersSent) {
              response.writeHead(502, { "Content-Type": "text/plain" });
              response.end("The WienX backend is not reachable.");
            }
          });
        },
      },
    },
  },
  build: {
    outDir: "dist",
    sourcemap: false,
    target: "es2022",
    // Three.js makes up nearly all of the Structure Studio chunk, which is loaded on demand.
    chunkSizeWarningLimit: 700,
  },
  test: {
    environment: "node",
    include: ["src/**/*.test.{ts,tsx}"],
    restoreMocks: true,
  },
});
