// Small questions the app asks in a sheet: a name to type, a yes/no before something is removed, and the
// right-click menu. `ask`, `confirm` and `menu` return promises; `<Dialogs />` in the window draws them.

import { useEffect, useLayoutEffect, useRef, useState, useSyncExternalStore, type CSSProperties, type ReactNode } from 'react'
import { createPortal } from 'react-dom'
import { Sheet } from './ui'

interface Ask { kind: 'ask'; title: string; label?: string; value: string; ok: string; mono?: boolean; multiline?: boolean; resolve: (v: string | null) => void }
interface Confirm { kind: 'confirm'; title: string; text?: ReactNode; ok: string; danger?: boolean; resolve: (v: boolean) => void }
export interface MenuItem { label: string; onClick?: () => void; danger?: boolean; disabled?: boolean; sep?: boolean; title?: string
  /** a tick before the label (the current choice of a picker menu); a menu with any ticked item leaves room for it on every row */
  checked?: boolean
  /** a small grey heading over the items that follow */
  head?: boolean }
interface Menu { x: number; y: number; items: MenuItem[] }

let current: Ask | Confirm | null = null
let currentMenu: Menu | null = null
const listeners = new Set<() => void>()
const emit = () => listeners.forEach((f) => f())
const subscribe = (f: () => void) => { listeners.add(f); return () => listeners.delete(f) }

export function ask(o: { title: string; label?: string; value?: string; ok?: string; mono?: boolean; multiline?: boolean }): Promise<string | null> {
  return new Promise((resolve) => { current = { kind: 'ask', title: o.title, label: o.label, value: o.value ?? '', ok: o.ok ?? 'Done', mono: o.mono, multiline: o.multiline, resolve }; emit() })
}
export function confirm(o: { title: string; text?: ReactNode; ok?: string; danger?: boolean }): Promise<boolean> {
  return new Promise((resolve) => { current = { kind: 'confirm', title: o.title, text: o.text, ok: o.ok ?? 'Yes', danger: o.danger, resolve }; emit() })
}
/** A menu at the pointer (right click) or under a button. */
export function menu(at: { clientX: number; clientY: number } | HTMLElement, items: MenuItem[]) {
  if (at instanceof HTMLElement) { const r = at.getBoundingClientRect(); currentMenu = { x: r.left, y: r.bottom + 4, items } }
  else currentMenu = { x: at.clientX, y: at.clientY, items }
  emit()
}

function MenuView({ m }: { m: Menu }) {
  const ticks = m.items.some((x) => x.checked)
  const ref = useRef<HTMLDivElement>(null)
  const [pos, setPos] = useState<CSSProperties>({ left: m.x, top: m.y, visibility: 'hidden' })
  useLayoutEffect(() => {
    const r = ref.current!.getBoundingClientRect()
    setPos({ left: Math.max(6, Math.min(m.x, window.innerWidth - r.width - 6)), top: Math.max(6, Math.min(m.y, window.innerHeight - r.height - 6)) })
  }, [m])
  useEffect(() => {
    const close = (e: Event) => { if (e.type === 'keydown' && (e as KeyboardEvent).key !== 'Escape') return; if (e.type === 'mousedown' && ref.current?.contains(e.target as Node)) return; currentMenu = null; emit() }
    window.addEventListener('mousedown', close)
    window.addEventListener('keydown', close)
    window.addEventListener('blur', close)
    return () => { window.removeEventListener('mousedown', close); window.removeEventListener('keydown', close); window.removeEventListener('blur', close) }
  }, [])
  return createPortal(
    <div ref={ref} className="menu" style={pos} onContextMenu={(e) => e.preventDefault()}>
      {m.items.map((it, i) => it.sep ? <div key={i} className="sep" /> : it.head ? <div key={i} className="menu-title">{it.label}</div> : (
        <button key={i} className={it.danger ? 'danger' : ''} disabled={it.disabled} title={it.title} style={it.disabled ? { opacity: 0.4, pointerEvents: 'none' } : undefined}
          onClick={() => { currentMenu = null; emit(); it.onClick?.() }}>{ticks && <span className="menu-tick">{it.checked ? '✓' : ''}</span>}{it.label}</button>
      ))}
    </div>,
    document.body,
  )
}

function AskView({ a }: { a: Ask }) {
  const [v, setV] = useState(a.value)
  const done = (out: string | null) => { current = null; emit(); a.resolve(out) }
  const ok = v.trim().length > 0
  return (
    <Sheet title={a.title} onClose={() => done(null)} foot={<><button className="pill" onClick={() => done(null)}>Cancel</button><button className="pill accent" disabled={!ok} onClick={() => done(v)}>{a.ok}</button></>}>
      {a.label && <div className="muted small" style={{ marginBottom: 6 }}>{a.label}</div>}
      {a.multiline
        ? <textarea autoFocus className={`textarea ${a.mono ? 'mono' : ''}`} rows={7} style={{ width: '100%' }} value={v} onChange={(e) => setV(e.target.value)} />
        : <input autoFocus className={`input ${a.mono ? 'mono' : ''}`} style={{ width: '100%' }} value={v} onChange={(e) => setV(e.target.value)} onFocus={(e) => e.target.select()} onKeyDown={(e) => e.key === 'Enter' && ok && done(v)} />}
    </Sheet>
  )
}

export function Dialogs() {
  const d = useSyncExternalStore(subscribe, () => current)
  const m = useSyncExternalStore(subscribe, () => currentMenu)
  return (
    <>
      {d?.kind === 'ask' && <AskView key={d.title + d.value} a={d} />}
      {d?.kind === 'confirm' && (
        <Sheet title={d.title} onClose={() => { current = null; emit(); d.resolve(false) }}
          foot={<><button className="pill" onClick={() => { current = null; emit(); d.resolve(false) }}>Cancel</button><button autoFocus className={`pill ${d.danger ? 'solid-danger' : 'accent'}`} onClick={() => { current = null; emit(); d.resolve(true) }}>{d.ok}</button></>}>
          {d.text && <div>{d.text}</div>}
        </Sheet>
      )}
      {m && <MenuView m={m} />}
    </>
  )
}
