# GCLab in a browser

The browser version is the same program: the Rust core built as WebAssembly (`crates/web`) and the same interface
(`ui/`). There is no server. The page runs the calculations in a worker, and the files live in the memory of the page
until it is closed. The only request it makes to the network is the download of a record from NCBI, when you ask for one.

## Build

```
rustup target add wasm32-wasip1
cargo build --release -p gclab-web --target wasm32-wasip1
mkdir -p ui/public-web
gzip -9 -c target/wasm32-wasip1/release/gclab_web.wasm > ui/public-web/gclab.wasm.gz
npm ci
npm run build:web
node tools/web-single.mjs
```

The result is `ui/dist-web`: static files that any web server can serve, and `GCLab.html`, the same program in one file.

A ready build is in `web-build/`. The simplest way to use it: download `web-build/GCLab.html` and open it with a double
click. It works without a server and without the internet.

## Languages

The switch in the top line shows the interface in English, Russian or Chinese. The texts are in `tools/lang/*.tsv`
(English, Russian, Chinese, separated by tabs); `npm run build:web` collects them. `?lang=ru` sets the language at the start.

## Trial

`<html data-trial>` in `index.html` leaves four sections open (map, restriction, primers, CRISPR): this is how the trial
on enzymed.tech is made.

## In a frame

`index.html?theme=dark` (or `light`) sets the theme at the start; the page around it can change it later with
`frame.contentWindow.postMessage({ gcTheme: 'light' }, location.origin)`. When the program is ready it sends
`{ gcReady: true }` to the page around it.

## Differences from the application

- One thread: a long calculation takes longer than in the application.
- Files are kept only while the page is open: save the ones you need.
- No connection to AI assistants (MCP) and no updates: both belong to the installed application.
