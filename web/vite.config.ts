import react from "@vitejs/plugin-react";
import { defineConfig } from "vite";

// The UI is served by FastAPI from web/dist in production (`uv run genomemo serve`).
// In development, Vite serves the UI and forwards /api to the local API server.
export default defineConfig({
  plugins: [react()],
  server: {
    host: "127.0.0.1",
    port: 5173,
    proxy: { "/api": "http://127.0.0.1:8765" },
  },
  preview: { host: "127.0.0.1", proxy: { "/api": "http://127.0.0.1:8765" } },
  build: {
    outDir: "dist",
    emptyOutDir: true,
    sourcemap: false,
    // Everything runs offline; keep assets local and hashed under /assets.
    assetsDir: "assets",
    chunkSizeWarningLimit: 400,
  },
});
