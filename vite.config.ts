import { defineConfig } from 'vite'
import react from '@vitejs/plugin-react'

// The UI is plain static files: Tauri loads them from ui/dist, and
// gclab-devserver serves the same folder to a browser.
export default defineConfig({
  root: 'ui',
  base: './',
  plugins: [react()],
  clearScreen: false,
  server: { port: 5174, strictPort: true, proxy: { '/rpc': 'http://127.0.0.1:4318' } },
  build: { outDir: 'dist', emptyOutDir: true, target: ['es2022', 'safari16'] },
})
