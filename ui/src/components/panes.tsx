// Panels the user can resize: a thin handle on the edge between two parts of the window. Each size is
// kept in the app's settings, so a panel comes back the size it was left; a double click on the handle
// returns it to the usual size.

import { useRef, useState, type CSSProperties } from 'react'

const KEY = 'gc.pane.'
const clamp = (v: number, lo: number, hi: number) => Math.min(Math.max(v, lo), hi)

/** A remembered size in pixels: [size, set, reset]. */
export function usePaneSize(key: string, initial: number, min: number, max: number) {
  const [size, setSize] = useState(() => {
    const v = Number(localStorage.getItem(KEY + key))
    return Number.isFinite(v) && v > 0 ? clamp(v, min, max) : initial
  })
  const set = (v: number) => {
    const x = clamp(Math.round(v), min, max)
    setSize(x)
    localStorage.setItem(KEY + key, String(x))
  }
  const reset = () => { setSize(initial); localStorage.removeItem(KEY + key) }
  return [size, set, reset] as const
}

/** The handle. `dir` is the axis the edge moves along: `x` for an edge between columns, `y` between rows.
 *  `sign` is +1 when moving the pointer right or down makes the panel bigger, −1 when it makes it smaller.
 *  `inline` keeps the handle in the flow of the page (under a picture) instead of over an edge. */
export function Splitter({ dir, size, sign, onSize, onReset, style, inline }: {
  dir: 'x' | 'y'; size: number; sign: 1 | -1; onSize: (v: number) => void; onReset: () => void; style?: CSSProperties; inline?: boolean
}) {
  const start = useRef<{ p: number; size: number } | null>(null)
  const body = dir === 'x' ? 'resizing-x' : 'resizing-y'
  const end = () => { start.current = null; document.body.classList.remove(body) }
  return (
    <div className={`splitter ${dir} ${inline ? 'inline' : ''}`} style={style} title="Потяните, чтобы изменить размер. Двойной щелчок возвращает обычный."
      onPointerDown={(e) => {
        if (e.button !== 0) return
        e.preventDefault()
        start.current = { p: dir === 'x' ? e.clientX : e.clientY, size }
        e.currentTarget.setPointerCapture(e.pointerId)
        document.body.classList.add(body)
      }}
      onPointerMove={(e) => {
        const s = start.current
        if (s) onSize(s.size + sign * ((dir === 'x' ? e.clientX : e.clientY) - s.p))
      }}
      onPointerUp={end} onPointerCancel={end} onDoubleClick={onReset} />
  )
}
