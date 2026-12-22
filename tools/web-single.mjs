// Makes one file out of `ui/dist-web`: GCLab.html with the interface and the engine inside. It opens from a disk
// with a double click, without a server. Usage: node tools/web-single.mjs [output]
import { readFileSync, readdirSync, writeFileSync } from 'node:fs'

const dir = new URL('../ui/dist-web/', import.meta.url)
const out = process.argv[2] ?? new URL('GCLab.html', dir)
const read = (name) => readFileSync(new URL(name, dir), 'utf8')
const assets = readdirSync(new URL('assets/', dir))
const js = assets.filter((n) => n.endsWith('.js')).map((n) => read(`assets/${n}`)).join('\n').replaceAll('</script', '<\\/script')
const css = assets.filter((n) => n.endsWith('.css')).map((n) => read(`assets/${n}`)).join('\n')
const wasm = readFileSync(new URL('gclab.wasm.gz', dir)).toString('base64')

const page = read('index.html')
  .replace(/\s*<script type="module"[^>]*><\/script>/, '')
  .replace(/\s*<link rel="stylesheet"[^>]*>/, () => `\n    <style>${css}</style>`)
  .replace('</body>', () => `  <script type="text/plain" id="gclab-wasm">${wasm}</script>\n    <script type="module">${js}</script>\n  </body>`)
writeFileSync(out, page)
