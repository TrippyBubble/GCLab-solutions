// The map as a picture: the SVG that is on screen, with its colours written into it (they come from the
// theme's CSS), on white, so it suits a paper or a message. SVG is a vector file; PNG is drawn from it at 2×.

import { saveBytes, saveText } from './api'
import { fail, getState, setTab, setView, toast } from './store'

const COPIED = ['fill', 'stroke', 'stroke-width', 'font-size', 'font-weight', 'font-family', 'opacity', 'font-variant-numeric']

function standalone(svg: SVGSVGElement): string {
  const copy = svg.cloneNode(true) as SVGSVGElement
  const from = [svg, ...svg.querySelectorAll<SVGElement>('*')]
  const to = [copy, ...copy.querySelectorAll<SVGElement>('*')]
  from.forEach((el, i) => {
    const cs = getComputedStyle(el)
    for (const p of COPIED) { const v = cs.getPropertyValue(p); if (v) to[i].style.setProperty(p, v) }
  })
  copy.querySelectorAll('.map-sel, .map-caret').forEach((el) => el.remove())
  const [, , w, h] = (svg.getAttribute('viewBox') ?? '0 0 1000 780').split(/\s+/).map(Number)
  copy.setAttribute('xmlns', 'http://www.w3.org/2000/svg')
  copy.setAttribute('width', String(w))
  copy.setAttribute('height', String(h))
  const bg = document.createElementNS('http://www.w3.org/2000/svg', 'rect')
  bg.setAttribute('width', '100%')
  bg.setAttribute('height', '100%')
  bg.setAttribute('fill', '#ffffff')
  copy.insertBefore(bg, copy.firstChild)
  return new XMLSerializer().serializeToString(copy)
}

export async function exportMap(name: string, format: 'svg' | 'png') {
  // the picture is always drawn in the light theme's colours on white
  if (getState().tab !== 'map' || getState().view.mapMode === 'sequence') { setTab('map'); setView({ mapMode: 'map' }) }
  await new Promise((r) => setTimeout(r, 120))
  const svg = document.querySelector<SVGSVGElement>('svg.map-svg')
  if (!svg) { toast('Карта не нарисована: откройте вкладку «Карта»', 'error'); return }
  const root = document.documentElement
  const theme = root.dataset.theme
  root.dataset.theme = 'light'
  let text: string
  try { text = standalone(svg) } finally { root.dataset.theme = theme }
  try {
    if (format === 'svg') { if (await saveText(`${name}.svg`, text)) toast('Карта сохранена', 'ok'); return }
    const img = new Image()
    const [, , w, h] = (svg.getAttribute('viewBox') ?? '0 0 1000 780').split(/\s+/).map(Number)
    await new Promise<void>((resolve, reject) => { img.onload = () => resolve(); img.onerror = () => reject(new Error('Картинку не удалось нарисовать')); img.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(text) })
    const canvas = document.createElement('canvas')
    canvas.width = w * 2
    canvas.height = h * 2
    canvas.getContext('2d')!.drawImage(img, 0, 0, canvas.width, canvas.height)
    if (await saveBytes(`${name}.png`, canvas.toDataURL('image/png').split(',')[1])) toast('Карта сохранена', 'ok')
  } catch (e) { fail(e) }
}
