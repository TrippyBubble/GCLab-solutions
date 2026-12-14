// A Sanger chromatogram: four signal channels, the called bases above their peaks and the quality bars.
// Only the visible window is drawn, so a 16,000-sample read scrolls smoothly.

import { useEffect, useLayoutEffect, useRef, useState } from 'react'

export interface Trace { name: string; bases: string; qualities: string; peaks: number[]; channels: number[][] }

const COLORS: Record<string, string> = { A: '#2FA84F', C: '#2E5BFF', G: '#8A8F9C', T: '#FF383C' }
const ORDER = 'ACGT'

export const traceQuality = (t: Trace, i: number) => t.qualities.charCodeAt(i) || 0
export const traceHasSignal = (t: Trace) => t.channels.length === 4 && t.channels[0].length > 0

/** `marks`: base indices drawn with a coral background (differences from the reference).
 *  `focus`: a base index to scroll to; `range`: bases outside it are dimmed (the trimmed ends). */
export function Chromatogram({ trace, height = 190, marks, focus, range, onPick, picked }: {
  trace: Trace; height?: number; marks?: Set<number>; focus?: number | null; range?: { start: number; end: number } | null
  onPick?: (base: number) => void; picked?: number | null
}) {
  const host = useRef<HTMLDivElement>(null)
  const canvas = useRef<HTMLCanvasElement>(null)
  const [scale, setScale] = useState(1.6)
  const [left, setLeft] = useState(0)
  const [width, setWidth] = useState(800)
  const signal = traceHasSignal(trace)
  // without a signal the bases are laid out evenly, 12 samples apart
  const peaks = signal ? trace.peaks : trace.bases.split('').map((_, i) => 6 + i * 12)
  const samples = signal ? trace.channels[0].length : trace.bases.length * 12 + 12
  const total = Math.ceil(samples * scale)

  useLayoutEffect(() => {
    const el = host.current
    if (!el) return
    const ro = new ResizeObserver(() => setWidth(el.clientWidth))
    ro.observe(el)
    setWidth(el.clientWidth)
    return () => ro.disconnect()
  }, [])

  useEffect(() => {
    if (focus == null || !host.current) return
    const x = (peaks[focus] ?? 0) * scale
    host.current.scrollLeft = Math.max(0, x - width / 2)
  }, [focus]) // eslint-disable-line react-hooks/exhaustive-deps

  useEffect(() => {
    const c = canvas.current
    if (!c) return
    const dpr = window.devicePixelRatio || 1
    c.width = Math.max(1, Math.floor(width * dpr))
    c.height = Math.floor(height * dpr)
    const g = c.getContext('2d')!
    g.setTransform(dpr, 0, 0, dpr, 0, 0)
    g.clearRect(0, 0, width, height)
    const css = getComputedStyle(document.documentElement)
    const textColor = css.getPropertyValue('--text').trim() || '#141A2B'
    const muted = css.getPropertyValue('--text-muted').trim() || '#8A8F9C'
    const top = 44, bottom = height - 4
    const s0 = Math.max(0, Math.floor(left / scale) - 2), s1 = Math.min(samples, Math.ceil((left + width) / scale) + 2)
    // the tallest point of the visible window sets the vertical scale, so weak ends are still readable
    let peak = 1
    if (signal) for (const ch of trace.channels) for (let i = s0; i < s1; i++) if (ch[i] > peak) peak = ch[i]
    // first and last base in view
    let b0 = 0
    while (b0 < peaks.length && peaks[b0] < s0) b0++
    let b1 = b0
    while (b1 < peaks.length && peaks[b1] <= s1) b1++
    g.font = '11px ui-monospace, SFMono-Regular, Menlo, monospace'
    g.textAlign = 'center'
    for (let i = b0; i < b1; i++) {
      const x = peaks[i] * scale - left
      const q = traceQuality(trace, i)
      const out = range ? i < range.start || i >= range.end : false
      if (marks?.has(i)) { g.fillStyle = 'rgba(255,56,60,0.22)'; g.fillRect(x - 6, 0, 12, height) }
      if (picked === i) { g.fillStyle = 'rgba(46,91,255,0.18)'; g.fillRect(x - 6, 0, 12, height) }
      // quality bar: 60 is the full height of the strip
      g.fillStyle = q >= 30 ? 'rgba(47,168,79,0.45)' : q >= 20 ? 'rgba(230,160,40,0.5)' : 'rgba(255,56,60,0.45)'
      const h = Math.min(1, q / 60) * 12
      g.fillRect(x - 3, 25 - h, 6, h)
      const b = trace.bases[i]?.toUpperCase() ?? 'N'
      g.globalAlpha = out ? 0.35 : 1
      g.fillStyle = b === 'G' ? textColor : COLORS[b] ?? muted
      g.fillText(b, x, 38)
      g.globalAlpha = 1
      if ((i + 1) % 10 === 0) { g.fillStyle = muted; g.font = '9px ui-sans-serif, system-ui'; g.fillText(String(i + 1), x, 9); g.font = '11px ui-monospace, SFMono-Regular, Menlo, monospace' }
    }
    if (signal) {
      g.lineWidth = 1.1
      ORDER.split('').forEach((letter, k) => {
        const ch = trace.channels[k]
        g.strokeStyle = letter === 'G' ? textColor : COLORS[letter]
        g.beginPath()
        for (let i = s0; i < s1; i++) {
          const x = i * scale - left, y = bottom - (Math.max(0, ch[i]) / peak) * (bottom - top)
          if (i === s0) g.moveTo(x, y); else g.lineTo(x, y)
        }
        g.stroke()
      })
    } else {
      g.fillStyle = muted
      g.textAlign = 'left'
      g.font = '12px ui-sans-serif, system-ui'
      g.fillText('В файле нет сигнала: только буквы и качество.', 8, top + 24)
    }
  }, [trace, left, width, scale, height, marks, range, picked, signal]) // eslint-disable-line react-hooks/exhaustive-deps

  const pick = (clientX: number) => {
    if (!onPick || !host.current) return
    const x = clientX - host.current.getBoundingClientRect().left + left
    let best = -1, dist = 1e9
    for (let i = 0; i < peaks.length; i++) { const d = Math.abs(peaks[i] * scale - x); if (d < dist) { dist = d; best = i } }
    if (best >= 0 && dist < 14) onPick(best)
  }

  return (
    <div>
      <div ref={host} className="chroma" style={{ height: height + 12 }} onScroll={(e) => setLeft(e.currentTarget.scrollLeft)}>
        <div style={{ width: total, height: 1 }} />
        <canvas ref={canvas} style={{ width, height, position: 'sticky', left: 0, display: 'block', cursor: onPick ? 'pointer' : undefined }} onClick={(e) => pick(e.clientX)} />
      </div>
      <div className="row small muted" style={{ gap: 10, marginTop: 4 }}>
        <span>{trace.bases.length} оснований{signal ? '' : ' · без сигнала'}</span>
        <span className="grow" />
        <span><b style={{ color: COLORS.A }}>A</b> <b style={{ color: COLORS.C }}>C</b> <b>G</b> <b style={{ color: COLORS.T }}>T</b></span>
        <span>масштаб</span>
        <input type="range" min={0.5} max={5} step={0.1} value={scale} onChange={(e) => setScale(Number(e.target.value))} style={{ width: 110 }} />
      </div>
    </div>
  )
}
