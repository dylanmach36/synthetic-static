import { defineConfig } from "vitest/config";
import react from "@vitejs/plugin-react";

// base "./" makes every asset URL relative, so the site works at
// https://USER.github.io/REPO/ as well as on a custom domain.
// The production build goes to ../docs, the folder GitHub Pages serves.
export default defineConfig({
  base: "./",
  plugins: [react()],
  build: { outDir: "../docs", emptyOutDir: true },
  test: { environment: "node", include: ["src/**/*.test.{ts,tsx}"] },
});
