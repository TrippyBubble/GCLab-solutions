// Small building blocks shared by all screens, in YourLab's visual language (taken from FlowLab).

import { useEffect, useLayoutEffect, useRef, useState, type ComponentType, type CSSProperties, type ReactNode } from 'react'
import { createPortal } from 'react-dom'
import type { LucideIcon } from 'lucide-react'
import { X } from 'lucide-react'

/** A lucide icon, or any small component that draws one at a given size (the MCP mark, for one). */
export type IconLike = LucideIcon | ComponentType<{ size?: number }>

/** A rounded square with an icon: rail items, page heads, list rows. */
export function Tile({ icon: Icon, size = 30, active, color }: { icon: LucideIcon; size?: number; active?: boolean; color?: string }) {
  return (
    <span className={`tile ${active ? 'on' : ''} ${color ? 'tinted' : ''}`} style={{ width: size, height: size, borderRadius: size * 0.3, background: color && !active ? color : undefined }}>
      <Icon size={Math.round(size * 0.46)} strokeWidth={2.1} />
    </span>
  )
}

export function PageHead({ icon, color, title, sub, children }: { icon: LucideIcon; color?: string; title: ReactNode; sub?: ReactNode; children?: ReactNode }) {
  return (
    <div className="page-head">
      <Tile icon={icon} size={34} color={color} />
      <div className="titles">
        <h1>{title}</h1>
        {sub && <div className="sub">{sub}</div>}
      </div>
      <div className="actions">{children}</div>
    </div>
  )
}

export function Empty({ icon: Icon, title, text, children }: { icon: LucideIcon; title: string; text?: ReactNode; children?: ReactNode }) {
  return (
    <div className="empty">
      <div className="big"><Icon size={24} /></div>
      <h3>{title}</h3>
      {text && <div style={{ maxWidth: 460, margin: '0 auto' }}>{text}</div>}
      {children && <div className="row" style={{ justifyContent: 'center', marginTop: 14 }}>{children}</div>}
    </div>
  )
}

/** A small «?» that explains a number or a word on hover (or on a click). */
export function Help({ children, width = 280 }: { children: ReactNode; width?: number }) {
  const ref = useRef<HTMLSpanElement>(null)
  const [open, setOpen] = useState(false)
  const [pos, setPos] = useState<CSSProperties>({ visibility: 'hidden' })
  useLayoutEffect(() => {
    if (!open || !ref.current) return
    const r = ref.current.getBoundingClientRect()
    const left = Math.max(8, Math.min(r.left + r.width / 2 - width / 2, window.innerWidth - width - 8))
    const below = r.bottom + 8
    setPos(below + 140 > window.innerHeight ? { bottom: window.innerHeight - r.top + 8, left, width } : { top: below, left, width })
  }, [open, width])
  return (
    <span ref={ref} className={`help ${open ? 'on' : ''}`} role="button" tabIndex={0} aria-label="Explanation"
      onMouseEnter={() => setOpen(true)} onMouseLeave={() => setOpen(false)} onFocus={() => setOpen(true)} onBlur={() => setOpen(false)}>
      ?
      {open && createPortal(<div className="help-pop" style={pos}>{children}</div>, document.body)}
    </span>
  )
}

/** The one way the app shows a wait: a calm sweep, one line saying what is going on, the time after 5 s. */
export function Wait({ text, since, inline }: { text: string; since?: number; inline?: boolean }) {
  const [now, setNow] = useState(Date.now())
  const start = useRef(since ?? Date.now())
  useEffect(() => {
    const t = setInterval(() => setNow(Date.now()), 1000)
    return () => clearInterval(t)
  }, [])
  const secs = Math.floor((now - start.current) / 1000)
  const time = secs >= 5 ? ` · ${secs} s` : ''
  if (inline) return <span className="wait-inline"><span className="wait-spin" aria-hidden />{text}{time}</span>
  return (
    <div className="wait" role="status" aria-live="polite">
      <div className="wait-bar"><div className="sweep" /></div>
      <div className="wait-text">{text}<span className="muted">{time}</span></div>
    </div>
  )
}

/** A panel that drops from a button and closes on an outside click. */
export function Drop({ anchor, onClose, children, width = 260, align = 'left' }: { anchor: HTMLElement | null; onClose: () => void; children: ReactNode; width?: number; align?: 'left' | 'right' }) {
  const ref = useRef<HTMLDivElement>(null)
  const [pos, setPos] = useState<CSSProperties>({ visibility: 'hidden' })
  useLayoutEffect(() => {
    if (!anchor) return
    const r = anchor.getBoundingClientRect()
    const left = align === 'right' ? Math.max(8, r.right - width) : Math.min(r.left, window.innerWidth - width - 8)
    setPos({ top: r.bottom + 6, left, width })
  }, [anchor, width, align])
  useEffect(() => {
    const onDown = (e: MouseEvent) => {
      if (!ref.current?.contains(e.target as Node) && !anchor?.contains(e.target as Node)) onClose()
    }
    const onKey = (e: KeyboardEvent) => e.key === 'Escape' && onClose()
    window.addEventListener('mousedown', onDown)
    window.addEventListener('keydown', onKey)
    return () => {
      window.removeEventListener('mousedown', onDown)
      window.removeEventListener('keydown', onKey)
    }
  }, [anchor, onClose])
  return createPortal(<div ref={ref} className="drop" style={pos}>{children}</div>, document.body)
}

export function Segmented<T extends string>({ value, onChange, items, full }: { value: T; onChange: (v: T) => void; items: { id: T; label: ReactNode; title?: string }[]; full?: boolean }) {
  return (
    <div className={`segmented ${full ? 'full' : ''}`}>
      {items.map((x) => (
        <button key={x.id} title={x.title} className={x.id === value ? 'on' : ''} onClick={() => onChange(x.id)}>{x.label}</button>
      ))}
    </div>
  )
}

export function Field({ label, hint, children }: { label: ReactNode; hint?: ReactNode; children: ReactNode }) {
  return (
    <div className="field">
      <label>{label}</label>
      {children}
      {hint && <span className="hint tiny">{hint}</span>}
    </div>
  )
}

export function Sheet({ title, onClose, children, foot, size = '' }: { title: ReactNode; onClose: () => void; children: ReactNode; foot?: ReactNode; size?: '' | 'wide' | 'full' }) {
  useEffect(() => {
    const onKey = (e: KeyboardEvent) => e.key === 'Escape' && onClose()
    window.addEventListener('keydown', onKey)
    return () => window.removeEventListener('keydown', onKey)
  }, [onClose])
  return createPortal(
    <div className="overlay" onMouseDown={(e) => e.target === e.currentTarget && onClose()}>
      <div className={`sheet ${size}`} role="dialog" aria-modal="true">
        <div className="sheet-head">
          <h3 className="grow">{title}</h3>
          <button className="pill icon ghost sm" onClick={onClose} aria-label="Close"><X size={15} /></button>
        </div>
        <div className="sheet-body">{children}</div>
        {foot && <div className="sheet-foot">{foot}</div>}
      </div>
    </div>,
    document.body,
  )
}

/** A number with its unit, in a stat card. */
export function Stat({ label, value, unit, tone, help, wide }: { label: ReactNode; value: ReactNode; unit?: string; tone?: 'ok' | 'warn' | 'bad'; help?: ReactNode; wide?: boolean }) {
  return (
    <div className={`stat ${tone ?? ''} ${wide ? 'wide' : ''}`}>
      <div className="stat-label">{label}{help && <Help>{help}</Help>}</div>
      <div className="stat-value num">{value}{unit && <small> {unit}</small>}</div>
    </div>
  )
}

/** A number field that keeps its own text while typing and reports a number. */
export function NumInput({ value, onChange, step = 1, min, max, width = 80 }: { value: number; onChange: (v: number) => void; step?: number; min?: number; max?: number; width?: number }) {
  const [text, setText] = useState(String(value))
  useEffect(() => setText(String(value)), [value])
  return (
    <input className="input num" style={{ width }} type="number" step={step} min={min} max={max} value={text}
      onChange={(e) => { setText(e.target.value); const v = parseFloat(e.target.value.replace(',', '.')); if (Number.isFinite(v)) onChange(v) }} />
  )
}

// MARK: Controls and blocks the tool panels are built from

export function Switch({ checked, onChange, label, title }: { checked: boolean; onChange: (v: boolean) => void; label?: ReactNode; title?: string }) {
  return (
    <label className="check small" title={title}>
      <span className="switch"><input type="checkbox" checked={checked} onChange={(e) => onChange(e.target.checked)} /><span /></span>
      {label}
    </label>
  )
}

export function Check({ checked, onChange, label, title }: { checked: boolean; onChange: (v: boolean) => void; label: ReactNode; title?: string }) {
  return <label className="check small" title={title}><input type="checkbox" checked={checked} onChange={(e) => onChange(e.target.checked)} />{label}</label>
}

export function Select<T extends string | number>({ value, onChange, items, width, title }: { value: T; onChange: (v: T) => void; items: { id: T; label: string }[]; width?: number; title?: string }) {
  const numeric = typeof value === 'number'
  return (
    <select className="select" style={{ width }} title={title} value={String(value)} onChange={(e) => onChange((numeric ? Number(e.target.value) : e.target.value) as T)}>
      {items.map((x) => <option key={String(x.id)} value={String(x.id)}>{x.label}</option>)}
    </select>
  )
}

/** A labelled number with its unit in one line: "Length from [18] nt". */
export function Num({ label, value, onChange, unit, step = 1, min, max, width = 64, help }: { label?: ReactNode; value: number; onChange: (v: number) => void; unit?: string; step?: number; min?: number; max?: number; width?: number; help?: ReactNode }) {
  return (
    <span className="numline">
      {label && <span className="muted">{label}</span>}
      <NumInput value={value} onChange={onChange} step={step} min={min} max={max} width={width} />
      {unit && <span className="muted">{unit}</span>}
      {help && <Help>{help}</Help>}
    </span>
  )
}

/** A card with a title line: the frame of every tool's settings and results. */
export function Card({ title, icon: Icon, actions, children, flush, result }: { title: ReactNode; icon?: IconLike; actions?: ReactNode; children: ReactNode; flush?: boolean; result?: boolean }) {
  return (
    <section className={`tint-card ${result ? 'result' : ''}`}>
      <div className="head">
        {Icon && <Icon size={15} className="icon" />}
        <h3>{title}</h3>
        {actions}
      </div>
      <div className={`body ${flush ? 'flush' : ''}`}>{children}</div>
    </section>
  )
}

/** "Name … value" rows. */
export function KV({ rows }: { rows: [ReactNode, ReactNode, ReactNode?][] }) {
  return (
    <div>
      {rows.map(([k, v, help], i) => (
        <div key={i} className="result-row"><span className="k">{k}{help && <Help>{help}</Help>}</span><span className="v selectable">{v}</span></div>
      ))}
    </div>
  )
}

export function Chip({ children, tone, title, onClick }: { children: ReactNode; tone?: 'accent' | 'warn' | 'ok' | 'bad'; title?: string; onClick?: () => void }) {
  const c = tone === 'accent' ? 'var(--accent)' : tone === 'warn' ? 'var(--warm)' : tone === 'ok' ? 'var(--success)' : tone === 'bad' ? 'var(--danger)' : undefined
  return <span className={`chip ${tone ? 'tint' : ''} ${onClick ? 'btn' : ''}`} style={c ? ({ '--c': c } as CSSProperties) : undefined} title={title} onClick={onClick}>{children}</span>
}

/** Notes and warnings of the core, one per line. */
export function Notes({ items, tone = 'warn' }: { items: (string | null | undefined)[]; tone?: 'warn' | 'bad' | 'muted' }) {
  const list = items.filter((x): x is string => !!x)
  if (!list.length) return null
  return <div className={`notes ${tone}`}>{list.map((t, i) => <div key={i}>{t}</div>)}</div>
}

export interface Column<T> {
  title: ReactNode
  /** what the cell shows */
  cell: (row: T, index: number) => ReactNode
  /** what the column sorts by and what "copy table" writes; omit for an unsortable column */
  value?: (row: T) => string | number | null | undefined
  align?: 'right' | 'center'
  mono?: boolean
  width?: number | string
  help?: ReactNode
}

/** A table that sorts by a click on a header, marks the picked row and copies itself as tab-separated text. */
export function DataTable<T>({ rows, columns, onPick, picked, rowKey, empty, maxHeight, initialSort }: {
  rows: T[]; columns: Column<T>[]; onPick?: (row: T, index: number) => void; picked?: (row: T) => boolean
  rowKey?: (row: T, index: number) => string | number; empty?: ReactNode; maxHeight?: number | string; initialSort?: { column: number; desc?: boolean }
}) {
  const [sort, setSort] = useState<{ column: number; desc: boolean } | null>(initialSort ? { column: initialSort.column, desc: !!initialSort.desc } : null)
  const order = rows.map((_, i) => i)
  const value = sort ? columns[sort.column]?.value : undefined
  if (sort && value) {
    order.sort((a, b) => {
      const x = value(rows[a]), y = value(rows[b])
      const c = typeof x === 'number' && typeof y === 'number' ? x - y : String(x ?? '').localeCompare(String(y ?? ''), 'en', { numeric: true })
      return sort.desc ? -c : c
    })
  }
  if (!rows.length) return empty ? <div className="muted small" style={{ padding: '10px 12px' }}>{empty}</div> : null
  return (
    <div className="table-wrap" style={{ maxHeight }}>
      <table className="table">
        <thead>
          <tr>
            {columns.map((c, i) => (
              <th key={i} className={sort?.column === i ? 'sort' : ''} style={{ textAlign: c.align, width: c.width, cursor: c.value ? 'pointer' : undefined }}
                onClick={() => c.value && setSort((s) => (s?.column === i ? { column: i, desc: !s.desc } : { column: i, desc: false }))}>
                {c.title}{sort?.column === i ? (sort.desc ? ' ↓' : ' ↑') : ''}{c.help && <Help>{c.help}</Help>}
              </th>
            ))}
          </tr>
        </thead>
        <tbody>
          {order.map((i) => {
            const r = rows[i]
            return (
              <tr key={rowKey ? rowKey(r, i) : i} className={`${onPick ? 'clickable' : ''} ${picked?.(r) ? 'on' : ''}`} onClick={() => onPick?.(r, i)}>
                {columns.map((c, k) => <td key={k} className={`${c.mono ? 'mono' : ''} selectable`} style={{ textAlign: c.align }}>{c.cell(r, i)}</td>)}
              </tr>
            )
          })}
        </tbody>
      </table>
    </div>
  )
}

/** The table as tab-separated text (columns that have a `value`). */
export function tableText<T>(rows: T[], columns: Column<T>[], titles: string[]): string {
  const cols = columns.map((c, i) => ({ c, t: titles[i] })).filter((x) => x.c.value)
  return [cols.map((x) => x.t).join('\t'), ...rows.map((r) => cols.map((x) => String(x.c.value!(r) ?? '')).join('\t'))].join('\n')
}
