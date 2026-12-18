import { defineConfig } from 'vite'
import react from '@vitejs/plugin-react'
import { fileURLToPath } from 'node:url'

// The UI is plain static files: Tauri loads them from ui/dist, and
// gclab-devserver serves the same folder to a browser. The root is this folder (ui/).
export default defineConfig({
  root: fileURLToPath(new URL('.', import.meta.url)),
  base: './',
  plugins: [react()],
  clearScreen: false,
  server: { port: 5174, strictPort: true, proxy: { '/rpc': 'http://127.0.0.1:4318' } },
  build: { outDir: 'dist', emptyOutDir: true, target: ['es2022', 'safari16'] },
})
