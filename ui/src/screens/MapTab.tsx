// Map tab: the molecule as a ring or a line with its features, the chosen enzymes and open reading frames,
// or as the sequence itself (bases in rows, cuts above, features and translations below). On the right is
// the list of features with the card of the picked one. A drag selects; a right click offers what can be
// done with the selection, a feature or an enzyme. In the sequence view the molecule is edited by typing.

import { useEffect, useLayoutEffect, useMemo, useRef, useState, type KeyboardEvent as RKeyboardEvent, type MouseEvent as RMouseEvent, type PointerEvent as RPointerEvent, type RefObject } from 'react'
import { ArrowLeft, ArrowRight, Crosshair, PanelRight, Pencil, Plus, RotateCcw, RotateCw, Sparkles, Tag, Trash2, ZoomIn, ZoomOut } from 'lucide-react'
import { copyText, readClipboard, rpc } from '../lib/api'
import {
  deleteBackward, deleteSelection, ENZYME_DISPLAYS, fail, insertBases, removeFeature, reverseComplementSelection, selectedBases, setChosen, setGroup, setOrigin, setSel, setState,
  setTab, setView, shownEnzymes, toast, updateFeature, useApp, getState, type Doc, type MapMode, type Sel,
} from '../lib/store'
import { bp, complement, drawable, featureColor, featureLength, featureName, featureSpan, featureStrand, featureTags, fmtInt, lanes, qualifier, rangeText, typeLabel, withTags } from '../lib/seq'
import type { Cutter, Feature } from '../lib/types'
import { ask, confirm, menu, type MenuItem } from '../components/dialogs'
import { Check, Chip, Segmented, Select } from '../components/ui'
import { CopyButton } from '../components/tools'
import { FeatureSheet } from './Editor'
import { Splitter, usePaneSize } from '../components/panes'

const TAU = Math.PI * 2

const clamp = (v: number, lo: number, hi: number) => Math.min(Math.max(v, lo), hi)

/** Where a mouse or trackpad event lands inside the picture, whatever the viewBox is. */
function svgPointOf(el: SVGSVGElement | null, clientX: number, clientY: number) {
  const m = el?.getScreenCTM()
  if (!el || !m) return null
  const q = new DOMPoint(clientX, clientY).matrixTransform(m.inverse())
  return { x: q.x, y: q.y }
}

interface Gestures {
  /** Two-finger swipe (or a wheel) with no modifier. `fine` is true for a trackpad's pixel deltas.
   *  Return false to let the swipe scroll the page instead (a line map that has nowhere to go). */
  scroll?: (dx: number, dy: number, fine: boolean) => boolean | void
  /** Pinch, or ⌘/⌥ with the wheel: the factor since the last call, at that point on screen. */
  zoom?: (factor: number, clientX: number, clientY: number) => void
  /** Two-finger rotation, in radians since the last call. */
  spin?: (radians: number) => void
}

/** Trackpad on a map: wheel, pinch and rotation. The listeners cannot be passive (they prevent the
 *  window from scrolling and the page from zooming), so they are attached by hand; the handlers are
 *  read out of a ref, so a listener attached once still sees the current state. WebKit sends
 *  `gesturestart/change/end` for a trackpad pinch and rotation; elsewhere a pinch is a wheel with ctrl. */
function useMapGestures(ref: RefObject<Element | null>, handlers: Gestures) {
  const live = useRef(handlers)
  live.current = handlers
  useEffect(() => {
    const el = ref.current
    if (!el) return
    const onWheel = (ev: Event) => {
      const e = ev as WheelEvent
      const fine = e.deltaMode === 0
      if (e.ctrlKey || e.metaKey || e.altKey) {
        if (!live.current.zoom) return
        e.preventDefault()
        live.current.zoom(Math.exp(-e.deltaY * (fine ? 0.005 : 0.08)), e.clientX, e.clientY)
        return
      }
      if (!live.current.scroll) return
      // Shift turns a plain mouse wheel sideways
      const [dx, dy] = e.shiftKey && e.deltaX === 0 ? [e.deltaY, 0] : [e.deltaX, e.deltaY]
      if (live.current.scroll(dx, dy, fine) !== false) e.preventDefault()
    }
    let base: { scale: number; rotation: number } | null = null
    const onStart = (e: Event) => { e.preventDefault(); base = { scale: 1, rotation: 0 } }
    const onChange = (e: Event) => {
      e.preventDefault()
      const g = e as Event & { scale: number; rotation: number; clientX: number; clientY: number }
      if (!base) base = { scale: 1, rotation: 0 }
      if (live.current.zoom && g.scale > 0 && base.scale > 0) live.current.zoom(g.scale / base.scale, g.clientX, g.clientY)
      if (live.current.spin) live.current.spin(((g.rotation - base.rotation) * Math.PI) / 180)
      base = { scale: g.scale, rotation: g.rotation }
    }
    const onEnd = (e: Event) => { e.preventDefault(); base = null }
    el.addEventListener('wheel', onWheel, { passive: false })
    el.addEventListener('gesturestart', onStart)
    el.addEventListener('gesturechange', onChange)
    el.addEventListener('gestureend', onEnd)
    return () => {
      el.removeEventListener('wheel', onWheel)
      el.removeEventListener('gesturestart', onStart)
      el.removeEventListener('gesturechange', onChange)
      el.removeEventListener('gestureend', onEnd)
    }
  }, [ref])
}

function ZoomBox({ zoom, max, out, into, reset, idle, focus, children }: {
  zoom: number; max: number; out: () => void; into: () => void; reset: () => void; idle: boolean
  focus?: () => void; children?: React.ReactNode
}) {
  return (
    <div className="map-controls">
      {children}
      <button className="pill icon ghost" title="Уменьшить (⌘ и прокрутка, щипок на трекпаде)" disabled={zoom <= 1} onClick={out}><ZoomOut size={14} /></button>
      <span className="tiny mono num">{zoom < 10 ? zoom.toFixed(1) : Math.round(zoom)}×</span>
      <button className="pill icon ghost" title="Увеличить (⌘ и прокрутка, щипок на трекпаде)" disabled={zoom >= max - 0.001} onClick={into}><ZoomIn size={14} /></button>
      {focus && <><span className="map-sep" /><button className="pill icon ghost" title="Показать выделенное" onClick={focus}><Crosshair size={14} /></button></>}
      <span className="map-sep" />
      <button className="pill ghost small" title="Вернуть исходный вид" disabled={idle} onClick={reset}>Сброс</button>
    </div>
  )
}

interface Label { key: string; text: string; pos: number; color: string; onClick: () => void; onMenu?: (e: RMouseEvent) => void; kind: 'enzyme' | 'feature' }
interface Shared { d: Doc; feats: Feature[]; enzymes: Cutter[]; showOrfs: boolean; onEdit: (f: Feature) => void }

// MARK: Tab

export function MapTab({ d }: { d: Doc }) {
  const view = useApp((s) => s.view)
  const chosen = useApp((s) => s.chosen)
  const [editing, setEditing] = useState<Feature | null>(null)
  const [creating, setCreating] = useState(false)
  const feats = useMemo(() => drawable(d.record.features), [d.record.features])
  const enzymes = useMemo(() => shownEnzymes(d, view.enzymes, chosen), [d, view.enzymes, chosen])
  const shared: Shared = { d, feats, enzymes, showOrfs: view.orfs, onEdit: setEditing }
  const n = d.record.bases.length
  const mode: MapMode = view.mapMode
  const [sideW, setSideW, resetSideW] = usePaneSize('inspector', 290, 220, 560)
  return (
    <div className="col" style={{ flex: 1, minHeight: 0, gap: 0 }}>
      <div className="groupbar">
        <Segmented value={mode} onChange={(m) => setView({ mapMode: m })} items={[{ id: 'map', label: d.record.circular ? 'Кольцо' : 'Карта' }, { id: 'line', label: 'Линия' }, { id: 'sequence', label: 'Последовательность' }]} />
        <span className="grow" />
        {mode === 'sequence'
          ? <><Check checked={view.complement} onChange={(v) => setView({ complement: v })} label="Комплемент" /><Check checked={view.translation} onChange={(v) => setView({ translation: v })} label="Трансляция" /></>
          : <Check checked={view.orfs} onChange={(v) => setView({ orfs: v })} label="ORF" title="Открытые рамки считывания; настройки поиска — на вкладке «Гены и белок»" />}
        <Select value={view.enzymes} onChange={(v) => setView({ enzymes: v })} items={ENZYME_DISPLAYS} title="Какие сайты рестрикции показывать" width={190} />
        <button className={`pill icon ${view.inspector ? 'tinted' : 'ghost'}`} title="Список признаков" onClick={() => setView({ inspector: !view.inspector })}><PanelRight size={15} /></button>
      </div>
      <div className="map-split" style={{ gridTemplateColumns: view.inspector ? `minmax(0, 1fr) ${sideW}px` : 'minmax(0, 1fr)' }}>
        {n === 0
          ? <div className="empty"><h3>Пустая последовательность</h3><div>Вставьте основания: «Правка» → «Вставить последовательность…», или печатайте в режиме «Последовательность».</div></div>
          : mode === 'sequence' ? <SequenceView {...shared} complementShown={view.complement} translationShown={view.translation} />
            : <div className="map-host" onContextMenu={(e) => selectionMenu(e, d, () => setCreating(true))}>{mode === 'map' && d.record.circular ? <RingMap {...shared} /> : <LineMap {...shared} />}</div>}
        {view.inspector && <Inspector d={d} feats={feats} onEdit={setEditing} onCreate={() => setCreating(true)} />}
        {view.inspector && <Splitter dir="x" size={sideW} sign={-1} onSize={setSideW} onReset={resetSideW} style={{ right: sideW - 4 }} />}
      </div>
      {editing && <FeatureSheet d={d} feature={d.record.features.find((f) => f.id === editing.id) ?? editing} onClose={() => setEditing(null)} />}
      {creating && <FeatureSheet d={d} onClose={() => setCreating(false)} />}
    </div>
  )
}

// MARK: Right-click menus

function selectionMenu(e: RMouseEvent, d: Doc, create: () => void) {
  e.preventDefault()
  const n = d.record.bases.length
  const has = !!d.sel && d.sel.end > d.sel.start
  menu(e, [
    { label: 'Новый признак из выделения…', disabled: !has, onClick: create },
    { label: 'Праймеры для выделенного', disabled: !has, onClick: () => { setTab('primers'); setGroup('primers', 'primers'); setState((s) => ({ designRequest: s.designRequest + 1 })) } },
    { label: 'Копировать', disabled: !has, onClick: async () => { if (await copyText(selectedBases(d))) toast('Скопировано', 'ok') } },
    { label: 'Копировать обратный комплемент', disabled: !has, onClick: async () => { try { if (await copyText(await rpc<string>('dna.reverseComplement', [selectedBases(d)]))) toast('Скопировано', 'ok') } catch (x) { fail(x) } } },
    { label: '', sep: true },
    { label: 'Обратный комплемент выделенного', disabled: !has || d.sel!.end > n, onClick: () => reverseComplementSelection(d.id) },
    { label: 'Вставить последовательность…', onClick: async () => { const t = await ask({ title: has ? 'Заменить выделенное' : 'Вставить последовательность', mono: true, multiline: true, ok: 'Вставить' }); if (t) void insertBases(d.id, t) } },
    { label: 'Удалить выделенное', disabled: !has, onClick: () => deleteSelection(d.id) },
    { label: '', sep: true },
    { label: 'Сделать началом координат', disabled: !d.record.circular || !d.sel || d.sel.start === 0, onClick: () => d.sel && setOrigin(d.id, d.sel.start) },
  ])
}

function featureMenu(e: RMouseEvent, d: Doc, f: Feature, onEdit: (f: Feature) => void) {
  e.preventDefault()
  e.stopPropagation()
  const s = featureSpan(f, d.record.bases.length, d.record.circular)
  setSel(s, f.id)
  const items: MenuItem[] = [
    { label: `Изменить «${featureName(f)}»…`, onClick: () => onEdit(f) },
    { label: 'Удалить признак', danger: true, onClick: async () => { if (await confirm({ title: `Удалить признак «${featureName(f)}»?`, text: 'Последовательность не меняется. Отменить — ⌘Z.', ok: 'Удалить', danger: true })) removeFeature(d.id, f.id) } },
    { label: '', sep: true },
    { label: 'Праймеры для этого участка', onClick: () => { setTab('primers'); setGroup('primers', 'primers'); setState((x) => ({ designRequest: x.designRequest + 1 })) } },
    { label: 'Копировать последовательность', onClick: async () => { const now = getState().docs.find((x) => x.id === d.id); if (now && (await copyText(selectedBases(now)))) toast('Скопировано', 'ok') } },
  ]
  if (f.type === 'CDS') items.push({ label: 'Свойства белка', onClick: () => { setTab('genes'); setGroup('genes', 'protein') } })
  menu(e, items)
}

function enzymeMenu(e: RMouseEvent, name: string) {
  e.preventDefault()
  e.stopPropagation()
  menu(e, [
    { label: `Добавить «${name}» в мой набор`, onClick: () => { const c = getState().chosen; if (!c.includes(name)) setChosen([...c, name].sort()); toast(`«${name}» добавлен в ваш набор ферментов`, 'ok') } },
    { label: `Переварить «${name}»`, onClick: () => { setChosen([name]); setTab('restriction'); setGroup('restriction', 'sites') } },
  ])
}

/** Callouts for the shown enzymes' cuts and for the named features whose name does not fit on them.
 *  `at` maps a position to where it is drawn (null: off screen); `featurePos` may give a feature's own
 *  anchor (null: off screen, undefined: the middle of the feature). */
function labelsFor({ d, feats, enzymes, onEdit }: Shared, fits: (f: Feature) => boolean, at: (pos: number) => number | null = (x) => x,
  featurePos?: (f: Feature) => number | null | undefined, cap = 90): Label[] {
  const n = d.record.bases.length
  const out: Label[] = []
  let count = 0
  for (const e of enzymes) {
    for (const c of e.cuts) {
      const u = at(c)
      if (u === null) continue
      if (++count > cap) break
      out.push({ key: `e-${e.name}-${c}`, text: e.name, pos: u, color: 'var(--text)', onClick: () => setSel({ start: c, end: c }), onMenu: (ev) => enzymeMenu(ev, e.name), kind: 'enzyme' })
    }
  }
  for (const f of feats) {
    if (fits(f)) continue
    // an unnamed feature (its name is just its type) gets no callout; it stays on the map and in the list
    if (featureName(f) === f.type) continue
    const s = featureSpan(f, n, d.record.circular)
    const own = featurePos?.(f)
    const u = own === undefined ? at(((s.start + s.end) / 2) % n) : own
    if (u === null) continue
    const name = featureName(f)
    out.push({ key: `f-${f.id}`, text: name.length > 32 ? `${name.slice(0, 31)}…` : name, pos: u, color: featureColor(f), onClick: () => setSel(s, f.id), onMenu: (ev) => featureMenu(ev, d, f, onEdit), kind: 'feature' })
  }
  return out
}

// MARK: Ring

// The ring grows when it is magnified: its radius is R0 (fitted to the window) times the zoom, while text, bands and lanes keep
// their size, so a magnified ring shows more detail instead of a bigger picture of the same detail. From
// LETTERS_AT picture units per base the bases of both strands are drawn, from AMINO_AT the amino acids of
// every CDS, from CUTS_AT the exact cut of each site on both strands.
const BAND = 13
const LANE = 19
const LETTERS_AT = 9
const AMINO_AT = 3.5
const CUTS_AT = 2.5
/** Room the bases of the two strands take on each side of the backbone. */
const STRANDS = 16

interface Box { x0: number; x1: number; y0: number; y1: number; unit: number }

/** The size of an element in screen points. The maps draw one picture unit per point, so text, bands and
 *  lanes keep their size whatever the size of the window. */
function useElementSize(ref: RefObject<Element | null>, initial: { w: number; h: number }) {
  const [size, setSize] = useState(initial)
  useLayoutEffect(() => {
    const el = ref.current
    if (!el) return
    const measure = () => {
      const r = el.getBoundingClientRect()
      if (r.width < 2 || r.height < 2) return
      setSize((x) => (Math.abs(x.w - r.width) < 0.5 && Math.abs(x.h - r.height) < 0.5 ? x : { w: r.width, h: r.height }))
    }
    measure()
    const ro = new ResizeObserver(measure)
    ro.observe(el)
    return () => ro.disconnect()
  }, [ref])
  return size
}

const mod = (x: number, n: number) => ((x % n) + n) % n
/** The base a zoom aims at: the middle of the selection, or the caret; null when nothing is selected. */
const focusOf = (sel: Sel | null): number | null => (!sel ? null : sel.end > sel.start ? (sel.start + sel.end) / 2 : sel.start)

/** A stretch of the molecule cut to what is on screen; `head`/`tail` say whether its real start and end
 *  are on screen (an arrowhead is drawn only at a real end). */
interface Piece { s: number; e: number; head: boolean; tail: boolean }

function RingMap(p: Shared) {
  const { d, feats, enzymes, showOrfs, onEdit } = p
  const n = d.record.bases.length || 1
  const bases = d.record.bases
  const svgRef = useRef<SVGSVGElement>(null)
  const size = useElementSize(svgRef, { w: 1000, h: 780 })
  const W = size.w
  const H = size.h
  const CX = W / 2
  const CY = H / 2
  const box: Box = { x0: 0, x1: W, y0: 0, y1: H, unit: 1 }
  // at the usual size the ring and its label columns fit the window
  const R0 = Math.max(80, Math.min(H * 0.27, W * 0.21))
  const spans = useMemo(() => feats.map((f) => featureSpan(f, n, true)), [feats, n])
  const lane = useMemo(() => lanes(spans, n, true), [spans, n])
  const maxLane = lane.length ? Math.max(...lane) : -1
  // magnified until a base is about 16 units wide
  const maxZ = Math.max(1, (16 * n) / (TAU * R0))
  const [cam, setCam] = useState({ z: 1, rot: 0 })
  useEffect(() => { setCam({ z: 1, rot: 0 }) }, [d.id, d.record.circular])

  // The ring's top stays in view: at the usual size the ring sits in the middle; magnified, its top moves
  // down to a little below the middle of the window, leaving room above for lanes and labels.
  const geom = (z: number) => {
    const R = R0 * z
    const top0 = CY - R0
    const top = top0 + (box.y0 + (box.y1 - box.y0) * 0.64 - top0) * (1 - 1 / z)
    return { R, cy: top + R }
  }
  const { R, cy } = geom(cam.z)
  const rot = cam.rot
  const perBase = (TAU * R) / n
  const letters = perBase >= LETTERS_AT
  const amino = perBase >= AMINO_AT
  const cutMarks = perBase >= CUTS_AT
  const inset = letters ? STRANDS : 0
  // bands get thicker once they carry amino acids
  const band = amino ? 17 : BAND
  const laneH = amino ? 23 : LANE
  const outer = R + 12 + inset + (maxLane + 1) * laneH

  // the window of the ring that is on screen, as unwrapped positions around the base at the top
  const halfW = (box.x1 - box.x0) / 2 + 40
  const phiX = halfW >= R ? Math.PI : Math.asin(halfW / R)
  const cosY = (cy - (box.y1 + 40)) / R
  const phiY = cosY <= -1 ? Math.PI : Math.acos(Math.min(1, cosY))
  const phi = Math.min(phiX, phiY) + 60 / R
  const whole = phi >= Math.PI
  const topU = (-rot / TAU) * n
  const w0 = whole ? 0 : topU - (phi / TAU) * n
  const w1 = whole ? n : topU + (phi / TAU) * n

  const ang = (u: number) => (u / n) * TAU - Math.PI / 2 + rot
  const pt = (u: number, r: number) => [CX + r * Math.cos(ang(u)), cy + r * Math.sin(ang(u))] as const
  const pieces = (a: number, b: number): Piece[] => {
    if (whole) return [{ s: a, e: b, head: true, tail: true }]
    const out: Piece[] = []
    for (let k = Math.floor((w0 - b) / n); k <= Math.ceil((w1 - a) / n); k++) {
      const s = Math.max(a + k * n, w0)
      const e = Math.min(b + k * n, w1)
      if (e > s) out.push({ s, e, head: s === a + k * n, tail: e === b + k * n })
    }
    return out
  }
  /** The copy of a position that is on screen, or null. */
  const seen = (x: number): number | null => {
    if (whole) return mod(x, n)
    const u = x + Math.ceil((w0 - x) / n) * n
    return u <= w1 ? u : null
  }

  // Zoom always magnifies the top of the ring, wherever the pointer is. With a selection or a caret, that
  // spot is turned to the top first (the short way round), so the zoom goes to it.
  const zoomAt = (factor: number) => setCam((c) => {
    const z = clamp(c.z * factor, 1, maxZ)
    if (Math.abs(z - c.z) < 1e-6) return c
    const at = focusOf(d.sel)
    if (at === null) return { z, rot: c.rot }
    const to = (-TAU * at) / n
    return { z, rot: c.rot + mod(to - c.rot + Math.PI, TAU) - Math.PI }
  })
  useMapGestures(svgRef, {
    // the ring follows the fingers: a swipe moves it by as many screen points along its edge
    scroll: (dx, dy, fine) => setCam((c) => ({ ...c, rot: c.rot - ((dx + dy) * (fine ? 1 : 12) * box.unit) / (R0 * c.z) })),
    zoom: (f) => zoomAt(f),
    spin: (rad) => setCam((c) => ({ ...c, rot: c.rot + rad })),
  })
  const focusSelection = () => {
    const s = d.sel
    if (!s) return
    const len = s.end > s.start ? s.end - s.start : 60
    const mid = s.end > s.start ? s.start + len / 2 : s.start
    const z = clamp(((box.x1 - box.x0) * 0.6) / ((TAU * R0 * len) / n), 1, maxZ)
    setCam({ z, rot: (-TAU * mid) / n })
  }
  const turnBy = (sign: number) => setCam((c) => ({ ...c, rot: c.rot + sign * Math.min(Math.PI / 6, ((box.x1 - box.x0) * 0.4) / (R0 * c.z)) }))

  // a drag on the bands selects; elsewhere, or with ⌥, it turns the ring
  const drag = useRef<{ turn: boolean; from: number; moved: boolean; last: number } | null>(null)
  const screenAngle = (e: RPointerEvent) => {
    const q = svgPointOf(svgRef.current, e.clientX, e.clientY)
    const x = (q?.x ?? CX) - CX
    const y = (q?.y ?? cy) - cy
    return { a: Math.atan2(y, x), dist: Math.hypot(x, y) }
  }
  const posOf = (a: number) => Math.round(mod(((a + Math.PI / 2 - rot) / TAU) * n, n)) % n
  const onDown = (e: RPointerEvent) => {
    if (e.button !== 0) return
    const { a, dist } = screenAngle(e)
    const turn = e.altKey || dist < R - 40 - inset || dist > outer + 10
    drag.current = { turn, from: posOf(a), moved: false, last: a }
    ;(e.target as Element).setPointerCapture?.(e.pointerId)
  }
  const onMove = (e: RPointerEvent) => {
    const g = drag.current
    if (!g) return
    const { a } = screenAngle(e)
    if (g.turn) {
      let da = a - g.last
      if (da > Math.PI) da -= TAU
      if (da < -Math.PI) da += TAU
      g.last = a
      if (da) { g.moved = true; setCam((c) => ({ ...c, rot: c.rot + da })) }
      return
    }
    const pos = posOf(a)
    if (pos !== g.from) g.moved = true
    // the shorter way round from where the drag began
    const fwd = (pos - g.from + n) % n
    setSel(fwd <= n / 2 ? { start: g.from, end: g.from + fwd } : { start: pos, end: pos + (n - fwd) })
  }
  const onUp = () => {
    const g = drag.current
    // a click on the bands puts the caret there; a click on empty space drops the selection, so zoom
    // goes back to the top of the ring
    if (g && !g.moved) setSel(g.turn ? null : { start: g.from, end: g.from })
    drag.current = null
  }
  const reset = () => setCam({ z: 1, rot: 0 })

  // what each feature shows on screen, and whether its name fits along its arc
  const tr = d.translations ?? {}
  const shown = feats.map((f, i) => {
    const parts = pieces(spans[i].start, spans[i].end)
    const r = R + 12 + inset + lane[i] * laneH + band / 2
    const codons = amino && f.type === 'CDS' ? tr[f.id] : undefined
    const longest = parts.reduce<Piece | null>((m, x) => (!m || x.e - x.s > m.e - m.s ? x : m), null)
    const fits = !codons && !!longest && ((longest.e - longest.s) / n) * TAU * r > featureName(f).length * 7.2 + 18
    return { f, i, parts, r, codons, longest, fits }
  })
  const fitSet = new Set(shown.filter((x) => x.fits).map((x) => x.f.id))
  const midOf = new Map(shown.map((x) => [x.f.id, x.longest ? (x.longest.s + x.longest.e) / 2 : null]))
  const columns = whole && cam.z < 1.25
  const labels = labelsFor(p, (f) => fitSet.has(f.id), seen, (f) => (whole ? undefined : midOf.get(f.id) ?? null))
  const placedCols = columns ? placeLabels(labels, outer + 18, ang, CX, cy, H) : []
  const placedRays = columns ? [] : placeRays(labels, ang, CX, cy, outer + 16, box, topU, n)

  const ticks = whole ? niceTicks(n) : ringTicks(w0, w1)
  const sel = d.sel
  const orfs = showOrfs ? d.orfs ?? [] : []
  const orfLanes = lanes(orfs.map((o) => ({ start: o.start, end: o.end < o.start ? o.end + n : o.end })), n, true)
  const rIn = R - 34 - inset

  // bases, recognition sites and cuts are drawn only for the stretch on screen
  const baseEls: React.ReactNode[] = []
  const letterSize = clamp(perBase * 0.85, 10, 14)
  if (letters) {
    const from = whole ? 0 : Math.floor(w0)
    const to = whole ? n : Math.ceil(w1)
    for (let u = from; u < to && baseEls.length < 1200; u++) {
      const b = bases[mod(u, n)] ?? ''
      const a = ang(u + 0.5)
      const deg = (a * 180) / Math.PI + 90 + (Math.sin(a) > 0.25 ? 180 : 0)
      const [x1, y1] = pt(u + 0.5, R + 8)
      const [x2, y2] = pt(u + 0.5, R - 11)
      baseEls.push(
        <g key={u} style={{ fontSize: letterSize }}>
          <text x={x1} y={y1} className="map-base" transform={`rotate(${deg} ${x1} ${y1})`}>{b}</text>
          <text x={x2} y={y2} className="map-base comp" transform={`rotate(${deg} ${x2} ${y2})`}>{complement(b)}</text>
        </g>,
      )
    }
  }
  const siteEls: React.ReactNode[] = []
  const cutEls: React.ReactNode[] = []
  if (cutMarks) {
    const out = R + (letters ? STRANDS + 2 : 8)
    const inn = R - (letters ? STRANDS + 6 : 11)
    for (const e of enzymes) {
      for (const [k, site] of e.sites.entries()) {
        const at = seen(site.position)
        if (letters && at !== null) siteEls.push(<path key={`${e.name}-${k}`} d={sector(CX, cy, R - STRANDS - 4, R + STRANDS + 1, ang(at), ang(at + site.length))} className="map-site"><title>{`${e.name} ${e.notation}`}</title></path>)
        for (const [j, c] of site.cuts.entries()) {
          const u = seen(c.top)
          if (u === null || cutEls.length > 600) continue
          const v = u + (c.bottom - c.top)
          const [ax, ay] = pt(u, out)
          const [bx, by] = pt(u, R - 1.5)
          const [cx2, cy2] = pt(v, R - 1.5)
          const [dx2, dy2] = pt(v, inn)
          cutEls.push(<polyline key={`${e.name}-${k}-${j}`} points={`${ax},${ay} ${bx},${by} ${cx2},${cy2} ${dx2},${dy2}`} className="map-cut" />)
        }
      }
    }
  }

  return (
    <>
    <div className="map-scroll">
    <svg ref={svgRef} className="map-svg ring" viewBox={`0 0 ${W} ${H}`}
      onPointerDown={onDown} onPointerMove={onMove} onPointerUp={onUp} onDoubleClick={reset}>
      {sel && sel.end > sel.start && pieces(sel.start, sel.end).map((x, k) => <path key={k} d={sector(CX, cy, rIn, outer + 4, ang(x.s), ang(x.e))} className="map-sel" />)}
      {siteEls}
      {whole
        ? <><circle cx={CX} cy={cy} r={R} className="map-backbone" /><circle cx={CX} cy={cy} r={R - 3} className="map-backbone thin" /></>
        : <><path d={arcPath(CX, cy, R, ang(w0), ang(w1), false)} className="map-backbone" /><path d={arcPath(CX, cy, R - 3, ang(w0), ang(w1), false)} className="map-backbone thin" /></>}
      {baseEls}
      {cutEls}
      {ticks.map((t) => {
        const [x1, y1] = pt(t, R - 3 - inset)
        const [x2, y2] = pt(t, R - 9 - inset)
        const [tx, ty] = pt(t, R - 22 - inset)
        const m = mod(Math.round(t), n)
        return (
          <g key={t} className="map-tick">
            <line x1={x1} y1={y1} x2={x2} y2={y2} />
            <text x={tx} y={ty} textAnchor="middle" dominantBaseline="middle">{fmtInt(m === 0 ? n : m)}</text>
          </g>
        )
      })}
      {orfs.map((o, i) => {
        const r = R - 40 - inset - orfLanes[i] * 8
        const end = o.end < o.start ? o.end + n : o.end
        return pieces(o.start, end).map((x, k) => (
          <path key={`o${i}-${k}`} d={arcArrow(CX, cy, r, 3, ang(x.s), ang(x.e), (o.strand > 0 && x.tail) || (o.strand < 0 && x.head) ? o.strand : 0)} className="map-orf"
            onPointerDown={(e) => e.stopPropagation()} onDoubleClick={(e) => e.stopPropagation()} onClick={() => setSel({ start: o.start, end })}>
            <title>{`Рамка ${o.strand > 0 ? '+' : '−'}${Math.abs(o.frame)}: ${rangeText(o.start, end, n)}, ${fmtInt(o.length)} п.н.`}</title>
          </path>
        ))
      })}
      {placedCols.map((l) => {
        const [ax, ay] = pt(l.pos, R + 1)
        const [ex, ey] = pt(l.pos, outer + 6)
        return (
          <g key={l.key} className={`map-label ${l.kind}`} onPointerDown={(e) => e.stopPropagation()} onDoubleClick={(e) => e.stopPropagation()} onClick={l.onClick} onContextMenu={l.onMenu}>
            <polyline points={`${ax},${ay} ${ex},${ey} ${l.x - (l.right ? 4 : -4)},${l.y}`} />
            <text x={l.x} y={l.y} textAnchor={l.right ? 'start' : 'end'} dominantBaseline="middle" style={{ fill: l.color }}>{l.text}</text>
          </g>
        )
      })}
      {placedRays.map((l) => {
        const [ax, ay] = pt(l.pos, l.kind === 'enzyme' ? R + (cutMarks ? (letters ? STRANDS + 2 : 8) : 1) : outer - laneH / 2)
        const [ex, ey] = pt(l.pos, l.r - 5)
        return (
          <g key={l.key} className={`map-label ${l.kind}`} onPointerDown={(e) => e.stopPropagation()} onDoubleClick={(e) => e.stopPropagation()} onClick={l.onClick} onContextMenu={l.onMenu}>
            <line x1={ax} y1={ay} x2={ex} y2={ey} />
            <text x={l.x} y={l.y} textAnchor={l.anchor} dominantBaseline="middle" style={{ fill: l.color }}>{l.text}</text>
          </g>
        )
      })}
      {shown.map(({ f, i, parts, r, codons, longest, fits }) => {
        const strand = featureStrand(f)
        const s = spans[i]
        const id = `fp-${f.id}`
        return (
          <g key={f.id} className={`map-feature ${d.feature === f.id ? 'on' : ''}`} onPointerDown={(e) => e.stopPropagation()} onClick={() => setSel(s, f.id)}
            onDoubleClick={(e) => { e.stopPropagation(); onEdit(f) }} onContextMenu={(e) => featureMenu(e, d, f, onEdit)}>
            {parts.map((x, k) => (
              <path key={k} d={arcArrow(CX, cy, r, band, ang(x.s), ang(x.e), (strand > 0 && x.tail) || (strand < 0 && x.head) ? strand : 0)} style={{ fill: featureColor(f) }}>
                <title>{`${featureName(f)} · ${typeLabel(f.type)} · ${rangeText(s.start, s.end, n)}`}</title>
              </path>
            ))}
            {fits && longest && (() => {
              const a0 = ang(longest.s)
              const a1 = ang(longest.e)
              // text runs clockwise on the top half and anticlockwise on the bottom half, so it is never upside down
              const bottom = Math.sin((a0 + a1) / 2) > 0.15
              return (
                <>
                  <path id={id} d={bottom ? arcPath(CX, cy, r - 3.6, a1, a0, true) : arcPath(CX, cy, r + 3.6, a0, a1, false)} fill="none" stroke="none" />
                  <text className="map-arc-text"><textPath href={`#${id}`} startOffset="50%" textAnchor="middle">{featureName(f)}</textPath></text>
                </>
              )
            })()}
            {codons && codons.map(([mid, aa]) => {
              const u = seen(mid + 0.5)
              if (u === null || !parts.some((x) => u >= x.s && u <= x.e)) return null
              const a = ang(u)
              const deg = (a * 180) / Math.PI + 90 + (Math.sin(a) > 0.25 ? 180 : 0)
              const [x, y] = pt(u, r)
              return <text key={mid} x={x} y={y} className="map-aa" transform={`rotate(${deg} ${x} ${y})`}>{aa}</text>
            })}
          </g>
        )
      })}
      {/* the name in the middle only while the middle is on screen */}
      {cam.z < 1.4 && <>
        <text x={CX} y={cy - 12} textAnchor="middle" className="map-title">{d.record.name || d.name}</text>
        <text x={CX} y={cy + 12} textAnchor="middle" className="map-sub">{bp(n)}</text>
        {sel && <text x={CX} y={cy + 34} textAnchor="middle" className="map-sub accent">{sel.end > sel.start ? `${rangeText(sel.start, sel.end, n)} · ${fmtInt(sel.end - sel.start)} п.н.` : `позиция ${fmtInt(sel.start)}`}</text>}
      </>}
      {sel && sel.end === sel.start && (() => {
        const u = seen(sel.start)
        if (u === null) return null
        const [x1, y1] = pt(u, rIn)
        const [x2, y2] = pt(u, outer + 4)
        return <line x1={x1} y1={y1} x2={x2} y2={y2} className="map-caret" />
      })()}
    </svg>
    </div>
    <ZoomBox zoom={cam.z} max={maxZ} out={() => zoomAt(1 / 1.6)} into={() => zoomAt(1.6)} idle={cam.z === 1 && cam.rot === 0} reset={reset}
      focus={d.sel ? focusSelection : undefined}>
      {!whole && <span className="tiny muted num" title="Показанный участок">{`${fmtInt(mod(Math.round(w0), n) + 1)}–${fmtInt(mod(Math.round(w1) - 1, n) + 1)}`}</span>}
      <button className="pill icon ghost" title="Повернуть против часовой стрелки (двумя пальцами по трекпаду, перетаскиванием)" onClick={() => turnBy(-1)}><RotateCcw size={14} /></button>
      <button className="pill icon ghost" title="Повернуть по часовой стрелке (двумя пальцами по трекпаду, перетаскиванием)" onClick={() => turnBy(1)}><RotateCw size={14} /></button>
      <span className="map-sep" />
    </ZoomBox>
    </>
  )
}

/** Labels in two columns, left and right of the whole ring, pushed apart so none overlap. */
function placeLabels(labels: Label[], radius: number, ang: (p: number) => number, cx: number, cy: number, H: number) {
  const GAP = 16
  const items = labels.map((l) => {
    const a = ang(l.pos)
    return { ...l, a, right: Math.cos(a) >= 0, y0: cy + (radius + 30) * Math.sin(a), x: 0, y: 0 }
  })
  for (const right of [true, false]) {
    const side = items.filter((i) => i.right === right).sort((a, b) => a.y0 - b.y0)
    let y = 14
    for (const it of side) { it.y = Math.max(it.y0, y); y = it.y + GAP }
    // if the column ran off the bottom, push it back up from the end
    let limit = H - 14
    for (let i = side.length - 1; i >= 0; i--) { side[i].y = Math.min(side[i].y, limit); limit = side[i].y - GAP }
    for (const it of side) {
      const dy = it.y - cy
      const r = radius + 34
      const dx = Math.sqrt(Math.max(0, r * r - dy * dy))
      it.x = cx + (right ? 1 : -1) * Math.max(dx, 40)
    }
  }
  return items
}

/** Labels of a magnified ring: each on the ray from the centre through its position, as close to the ring
 *  as it can go without touching another label. The ones nearest the top of the screen are placed first. */
function placeRays(labels: Label[], ang: (p: number) => number, cx: number, cy: number, r0: number, box: Box, topU: number, n: number) {
  const taken: [number, number, number, number][] = []
  const out: (Label & { x: number; y: number; r: number; anchor: 'start' | 'end' | 'middle' })[] = []
  const order = [...labels].sort((a, b) => Math.abs(a.pos - topU) - Math.abs(b.pos - topU))
  for (const l of order) {
    const a = ang(l.pos)
    const c = Math.cos(a)
    const s = Math.sin(a)
    const anchor = c > 0.35 ? 'start' : c < -0.35 ? 'end' : 'middle'
    const w = l.text.length * 6.9 + 6
    for (let r = r0; r < r0 + 420; r += 13) {
      const x = cx + r * c
      const y = cy + r * s
      const x0 = anchor === 'start' ? x : anchor === 'end' ? x - w : x - w / 2
      const rect: [number, number, number, number] = [x0, x0 + w, y - 7, y + 7]
      // further out along the ray only moves it further off screen
      if (rect[0] < box.x0 + 2 || rect[1] > box.x1 - 2 || rect[2] < box.y0 + 2 || rect[3] > box.y1 - 2) break
      if (taken.some((t) => t[0] < rect[1] && rect[0] < t[1] && t[2] < rect[3] && rect[2] < t[3])) continue
      taken.push(rect)
      out.push({ ...l, x, y, r, anchor })
      break
    }
  }
  void n
  return out
}

function arcPath(cx: number, cy: number, r: number, a0: number, a1: number, reverse: boolean) {
  const large = Math.abs(a1 - a0) > Math.PI ? 1 : 0
  const [x0, y0] = [cx + r * Math.cos(a0), cy + r * Math.sin(a0)]
  const [x1, y1] = [cx + r * Math.cos(a1), cy + r * Math.sin(a1)]
  return `M${x0},${y0} A${r},${r} 0 ${large} ${reverse ? 0 : 1} ${x1},${y1}`
}

/** A band along the ring from a0 to a1 (clockwise), with an arrowhead at its 3' end. */
function arcArrow(cx: number, cy: number, r: number, t: number, a0: number, a1: number, strand: number) {
  const span = a1 - a0
  const head = strand === 0 ? 0 : Math.min(9 / r, span * 0.45)
  const ro = r + t / 2
  const ri = r - t / 2
  const p = (rr: number, a: number) => `${cx + rr * Math.cos(a)},${cy + rr * Math.sin(a)}`
  const large = (x: number) => (x > Math.PI ? 1 : 0)
  if (strand >= 0) {
    const b = a1 - head
    return `M${p(ro, a0)} A${ro},${ro} 0 ${large(b - a0)} 1 ${p(ro, b)} L${p(r, a1)} L${p(ri, b)} A${ri},${ri} 0 ${large(b - a0)} 0 ${p(ri, a0)} Z`
  }
  const b = a0 + head
  return `M${p(r, a0)} L${p(ro, b)} A${ro},${ro} 0 ${large(a1 - b)} 1 ${p(ro, a1)} L${p(ri, a1)} A${ri},${ri} 0 ${large(a1 - b)} 0 ${p(ri, b)} Z`
}

function sector(cx: number, cy: number, r0: number, r1: number, a0: number, a1: number) {
  const p = (rr: number, a: number) => `${cx + rr * Math.cos(a)},${cy + rr * Math.sin(a)}`
  const large = a1 - a0 > Math.PI ? 1 : 0
  return `M${p(r0, a0)} L${p(r1, a0)} A${r1},${r1} 0 ${large} 1 ${p(r1, a1)} L${p(r0, a1)} A${r0},${r0} 0 ${large} 0 ${p(r0, a0)} Z`
}

/** A round step giving about ten marks over `len` bases. */
function tickStep(len: number): number {
  const raw = Math.max(len, 1) / 10
  const pow = 10 ** Math.floor(Math.log10(Math.max(raw, 1)))
  return [1, 2, 2.5, 5, 10].map((m) => m * pow).find((s) => s >= raw) ?? pow * 10
}

/** Round marks inside the shown stretch of a line, about ten of them. */
function ticksIn(from: number, to: number, n: number): number[] {
  const step = tickStep(to - from)
  const out: number[] = []
  for (let t = Math.ceil(from / step) * step; t <= to + 0.001; t += step) {
    const v = Math.round(t)
    if (v >= 0 && v <= n) out.push(v)
  }
  return out
}

/** Marks on the stretch of a ring on screen, as unwrapped positions (the label is taken modulo the length). */
function ringTicks(from: number, to: number): number[] {
  const step = tickStep(to - from)
  const out: number[] = []
  for (let t = Math.ceil(from / step) * step; t <= to + 0.001; t += step) out.push(Math.round(t))
  return out
}

function niceTicks(n: number): number[] {
  const step = tickStep(n)
  const out: number[] = []
  for (let t = step; t < n - step * 0.3; t += step) out.push(Math.round(t))
  return [0, ...out]
}

// MARK: Line

function LineMap(p: Shared) {
  const { d, feats, enzymes, showOrfs, onEdit } = p
  const n = d.record.bases.length || 1
  const bases = d.record.bases
  const svgRef = useRef<SVGSVGElement>(null)
  const scrollRef = useRef<HTMLDivElement>(null)
  const LW = Math.max(320, useElementSize(svgRef, { w: 1000, h: 300 }).w)
  const X0 = 30
  const X1 = LW - 30
  // the line magnifies along itself: `z` says how much of the molecule is shown, `off` where it starts
  const [cam, setCam] = useState({ z: 1, off: 0 })
  useEffect(() => { setCam({ z: 1, off: 0 }) }, [d.id, d.record.circular])
  const maxZ = Math.max(1, n / 40)
  const { z: zoom, off } = cam
  const visible = n / zoom
  const fitOff = (o: number, z: number) => clamp(o, 0, Math.max(0, n - n / z))
  const x = (v: number) => X0 + ((v - off) / visible) * (X1 - X0)
  const perBase = (X1 - X0) / visible
  const letters = perBase >= LETTERS_AT
  const amino = perBase >= AMINO_AT
  const cutMarks = perBase >= CUTS_AT
  const inset = letters ? STRANDS : 0
  // bars get thicker once they carry amino acids
  const half = amino ? 8 : 6
  const laneH = amino ? 24 : 22
  const unit = () => LW / Math.max(svgRef.current?.getBoundingClientRect().width ?? LW, 1)
  // Zoom magnifies around the selection or the caret, brought to the middle; with nothing selected, around
  // the middle of the shown stretch. The pointer does not move the zoom.
  const zoomTo = (factor: number) => setCam((c) => {
    const z = clamp(c.z * factor, 1, maxZ)
    if (Math.abs(z - c.z) < 1e-6) return c
    const f = focusOf(d.sel)
    const at = f !== null ? mod(f, n) : c.off + n / c.z / 2
    return { z, off: fitOff(at - n / z / 2, z) }
  })
  /** Moves the shown stretch by this many picture units. */
  const panBy = (units: number) => setCam((c) => ({ ...c, off: fitOff(c.off + (units * (n / c.z)) / (X1 - X0), c.z) }))
  // the whole area takes gestures, not only the strip the line occupies
  useMapGestures(scrollRef, {
    scroll: (dx, dy, fine) => {
      const k = (fine ? 1 : 12) * unit()
      if (Math.abs(dx) >= Math.abs(dy) && dx !== 0) {
        if (zoom <= 1) return false
        panBy(dx * k)
        return true
      }
      // a vertical swipe scrolls the window; only when there is nothing to scroll does it move a magnified line
      const sc = scrollRef.current
      if (zoom > 1 && sc && sc.scrollHeight <= sc.clientHeight + 1) { panBy(dy * k); return true }
      return false
    },
    zoom: (f) => zoomTo(f),
  })
  const focusSelection = () => {
    const s = d.sel
    if (!s) return
    const len = s.end > s.start ? s.end - s.start : 60
    const mid = s.end > s.start ? s.start + len / 2 : s.start
    const z = clamp(n / (len * 1.6), 1, maxZ)
    setCam({ z, off: fitOff(mid - n / z / 2, z) })
  }
  const reset = () => setCam({ z: 1, off: 0 })
  const tr = d.translations ?? {}
  // on a line an origin-crossing feature is drawn as its two parts
  const parts = feats.flatMap((f) => { const s = featureSpan(f, n, d.record.circular); return s.end <= n ? [{ f, start: s.start, end: s.end, span: s }] : [{ f, start: s.start, end: n, span: s }, { f, start: 0, end: s.end - n, span: s }] })
  const lane = lanes(parts, n, false)
  const maxLane = lane.length ? Math.max(...lane) : -1
  const named = (f: Feature) => !(amino && f.type === 'CDS' && tr[f.id])
  const labels = labelsFor(p, (f) => { const s = featureSpan(f, n, false); return named(f) && (Math.min(s.end, n) - s.start) * perBase > featureName(f).length * 6.6 + 12 }, undefined, undefined, Math.round(90 * Math.sqrt(zoom)))
  // labels in rows above the axis: each takes the lowest row where it does not touch another. The rows are
  // laid out over the whole molecule, not only the shown stretch, so moving along the line keeps the height.
  const rows: number[][] = []
  const lab = labels.sort((a, b) => a.pos - b.pos).map((l) => {
    const w = l.text.length * 6.6 + 8
    const gx = l.pos * perBase
    let row = 0
    while (rows[row]?.some((r) => Math.abs(r - gx) < w)) row++
    ;(rows[row] ??= []).push(gx)
    return { ...l, lx: x(l.pos), row }
  }).filter((l) => l.lx > -120 && l.lx < LW + 120)
  const top = 20 + rows.length * 16
  const AX = top + 20 + inset
  const orfs = showOrfs ? (d.orfs ?? []).filter((o) => o.end > o.start) : []
  const orfLanes = lanes(orfs.map((o) => ({ start: o.start, end: o.end })), n, false)
  const featTop = AX + 32 + inset
  const HH = featTop + (maxLane + 1) * laneH + (orfs.length ? 10 + (Math.max(0, ...orfLanes) + 1) * 8 : 0) + 20
  const ticks = ticksIn(off, off + visible, n)
  const sel = d.sel
  const drag = useRef<{ pan: boolean; from: number; x: number; off: number } | null>(null)
  const posAt = (e: RPointerEvent) => {
    const q = svgPointOf(svgRef.current, e.clientX, e.clientY)
    return clamp(Math.round(off + (((q?.x ?? X0) - X0) / (X1 - X0)) * visible), 0, n)
  }
  const vis = (a: number, b: number) => [clamp(x(a), -20, LW + 20), clamp(x(b), -20, LW + 20)] as const
  const selParts: [number, number][] = !sel || sel.end <= sel.start ? [] : sel.end <= n ? [[sel.start, sel.end]] : [[sel.start, n], [0, sel.end - n]]

  const strandOut = letters ? STRANDS + 2 : 8
  const marks: React.ReactNode[] = []
  if (cutMarks) {
    for (const e of enzymes) {
      for (const [k, site] of e.sites.entries()) {
        const at = mod(site.position, n)
        if (letters && x(at + site.length) > -20 && x(at) < LW + 20) {
          const [a, b] = vis(at, at + site.length)
          marks.push(<rect key={`s-${e.name}-${k}`} x={a} y={AX - STRANDS - 1} width={Math.max(0, b - a)} height={2 * STRANDS + 2} className="map-site"><title>{`${e.name} ${e.notation}`}</title></rect>)
        }
        for (const [j, c] of site.cuts.entries()) {
          const t = mod(c.top, n)
          const b = t + (c.bottom - c.top)
          if (Math.max(x(t), x(b)) < -20 || Math.min(x(t), x(b)) > LW + 20) continue
          marks.push(<polyline key={`c-${e.name}-${k}-${j}`} points={`${x(t)},${AX - strandOut} ${x(t)},${AX} ${x(b)},${AX} ${x(b)},${AX + strandOut}`} className="map-cut" />)
        }
      }
    }
  }
  const baseEls: React.ReactNode[] = []
  if (letters) {
    for (let i = Math.max(0, Math.floor(off)); i < Math.min(n, Math.ceil(off + visible)); i++) {
      const bx = x(i + 0.5)
      baseEls.push(
        <g key={i} style={{ fontSize: clamp(perBase * 0.85, 10, 14) }}>
          <text x={bx} y={AX - 8} className="map-base">{bases[i]}</text>
          <text x={bx} y={AX + 9} className="map-base comp">{complement(bases[i] ?? '')}</text>
        </g>,
      )
    }
  }

  return (
    <>
    <div className="map-scroll" ref={scrollRef}>
    <svg ref={svgRef} className="map-svg line" viewBox={`0 0 ${LW} ${Math.max(HH, 200)}`} style={{ height: Math.max(HH, 200) }}
      onPointerDown={(e) => {
        if (e.button !== 0) return
        const v = posAt(e)
        drag.current = { pan: e.altKey, from: v, x: e.clientX, off }
        if (!e.altKey) setSel({ start: v, end: v })
        ;(e.target as Element).setPointerCapture?.(e.pointerId)
      }}
      onPointerMove={(e) => {
        const g = drag.current
        if (!g) return
        if (g.pan) { const units = (g.x - e.clientX) * unit(); setCam((c) => ({ ...c, off: fitOff(g.off + (units * (n / c.z)) / (X1 - X0), c.z) })); return }
        const v = posAt(e)
        setSel({ start: Math.min(g.from, v), end: Math.max(g.from, v) })
      }}
      onPointerUp={() => { drag.current = null }}
      onDoubleClick={reset}>
      {selParts.map(([a, b], i) => { const [x0, x1] = vis(a, b); return <rect key={i} x={x0} y={AX - 8 - inset} width={Math.max(1, x1 - x0)} height={HH - AX + inset} className="map-sel" /> })}
      {sel && sel.end === sel.start && <line x1={x(sel.start)} x2={x(sel.start)} y1={AX - 8 - inset} y2={HH - 8} className="map-caret" />}
      {lab.map((l) => (
        <g key={l.key} className={`map-label ${l.kind}`} onPointerDown={(e) => e.stopPropagation()} onDoubleClick={(e) => e.stopPropagation()} onClick={l.onClick} onContextMenu={l.onMenu}>
          <line x1={l.lx} y1={AX - (l.kind === 'enzyme' && cutMarks ? strandOut : inset)} x2={l.lx} y2={top - l.row * 16 + 4} />
          <text x={l.lx} y={top - l.row * 16} textAnchor="middle" style={{ fill: l.color }}>{l.text}</text>
        </g>
      ))}
      {marks}
      <line x1={X0} y1={AX} x2={X1} y2={AX} className="map-backbone" />
      {baseEls}
      {ticks.map((t) => <g key={t} className="map-tick"><line x1={x(t)} y1={AX + inset} x2={x(t)} y2={AX + inset + 5} /><text x={x(t)} y={AX + inset + 16} textAnchor="middle">{fmtInt(t === 0 ? 1 : t)}</text></g>)}
      {parts.map((part, i) => {
        const f = part.f
        const y = featTop + lane[i] * laneH
        const rx0 = x(part.start)
        const rx1 = x(part.end)
        if (rx1 < -20 || rx0 > LW + 20) return null
        const [x0, x1] = vis(part.start, part.end)
        const strand = featureStrand(f)
        const head = Math.min(8, (x1 - x0) * 0.45)
        const pts = strand > 0 && rx1 === x1 ? `${x0},${y - half} ${x1 - head},${y - half} ${x1},${y} ${x1 - head},${y + half} ${x0},${y + half}`
          : strand < 0 && rx0 === x0 ? `${x0},${y} ${x0 + head},${y - half} ${x1},${y - half} ${x1},${y + half} ${x0 + head},${y + half}`
          : `${x0},${y - half} ${x1},${y - half} ${x1},${y + half} ${x0},${y + half}`
        const codons = amino && f.type === 'CDS' ? tr[f.id] : undefined
        const fits = !codons && x1 - x0 > featureName(f).length * 6.6 + 12
        return (
          <g key={`${f.id}-${i}`} className={`map-feature ${d.feature === f.id ? 'on' : ''}`} onPointerDown={(e) => e.stopPropagation()} onClick={() => setSel(part.span, f.id)}
            onDoubleClick={(e) => { e.stopPropagation(); onEdit(f) }} onContextMenu={(e) => featureMenu(e, d, f, onEdit)}>
            <polygon points={pts} style={{ fill: featureColor(f) }}><title>{`${featureName(f)} · ${typeLabel(f.type)} · ${rangeText(part.span.start, part.span.end, n)}`}</title></polygon>
            {fits && <text x={(x0 + x1) / 2} y={y + 0.5} textAnchor="middle" dominantBaseline="middle" className="map-arc-text">{featureName(f)}</text>}
            {codons && codons.map(([mid, aa]) => {
              if (mid < part.start || mid >= part.end) return null
              const cx = x(mid + 0.5)
              return cx < -10 || cx > LW + 10 ? null : <text key={mid} x={cx} y={y} className="map-aa">{aa}</text>
            })}
          </g>
        )
      })}
      {orfs.map((o, i) => {
        const y = featTop + 8 + (maxLane + 1) * laneH + orfLanes[i] * 8
        if (x(o.end) < -20 || x(o.start) > LW + 20) return null
        const [x0, x1] = vis(o.start, o.end)
        return <line key={`o${i}`} x1={x0} x2={x1} y1={y} y2={y} className="map-orf-line" onPointerDown={(e) => e.stopPropagation()} onDoubleClick={(e) => e.stopPropagation()} onClick={() => setSel({ start: o.start, end: o.end })}><title>{`Рамка ${o.strand > 0 ? '+' : '−'}${Math.abs(o.frame)}: ${rangeText(o.start, o.end, n)}, ${fmtInt(o.length)} п.н.`}</title></line>
      })}
    </svg>
    </div>
    <ZoomBox zoom={zoom} max={maxZ} out={() => zoomTo(1 / 1.6)} into={() => zoomTo(1.6)} idle={zoom === 1 && off === 0} reset={reset}
      focus={d.sel ? focusSelection : undefined}>
      {zoom > 1 && <span className="tiny muted num" title="Показанный участок">{`${fmtInt(Math.round(off) + 1)}–${fmtInt(Math.min(n, Math.round(off + visible)))}`}</span>}
    </ZoomBox>
    </>
  )
}

// MARK: Sequence

const FONT = '13px "SF Mono", ui-monospace, Menlo, Consolas, monospace'
const NUM_W = 64
const PAD = 18
const IUPAC = /^[ACGTURYSWKMBDHVNacgturyswkmbdhvn]$/

function measureChar(): number {
  const c = document.createElement('canvas').getContext('2d')!
  c.font = FONT
  return c.measureText('ACGTACGTAC').width / 10
}

function SequenceView({ d, feats, enzymes, onEdit, complementShown: comp, translationShown }: Shared & { complementShown: boolean; translationShown: boolean }) {
  const [width, setWidth] = useState(800)
  const [scroll, setScroll] = useState(0)
  const [height, setHeight] = useState(600)
  const [creating, setCreating] = useState(false)
  const host = useRef<HTMLDivElement>(null)
  const drag = useRef<number | null>(null)
  const cw = useMemo(measureChar, [])

  useLayoutEffect(() => {
    const el = host.current
    if (!el) return
    const ro = new ResizeObserver(() => { setWidth(el.clientWidth); setHeight(el.clientHeight) })
    ro.observe(el)
    return () => ro.disconnect()
  }, [d.id])

  const n = d.record.bases.length
  const circular = d.record.circular
  const blockW = cw * 10 + cw * 0.8
  const blocks = Math.max(1, Math.floor((width - NUM_W - PAD * 2) / blockW))
  const per = blocks * 10
  const rows = Math.max(1, Math.ceil(n / per))

  const spans = useMemo(() => feats.map((f) => featureSpan(f, n, circular)), [feats, n, circular])
  const lane = useMemo(() => lanes(spans, n, circular), [spans, n, circular])
  const maxLane = lane.length ? Math.max(...lane) : -1
  const cuts = useMemo(() => {
    const out: { pos: number; name: string }[] = []
    for (const e of enzymes) for (const c of e.cuts) out.push({ pos: c, name: e.name })
    return out.sort((a, b) => a.pos - b.pos)
  }, [enzymes])
  // names above a line take the lowest level where they do not touch the previous name
  const cutLevel = useMemo(() => {
    const lv = new Array<number>(cuts.length).fill(0)
    const ends: number[] = []
    let row = -1
    cuts.forEach((c, i) => {
      const r = Math.floor(c.pos / per)
      if (r !== row) { row = r; ends.length = 0 }
      const x = (c.pos % per) * (blockW / 10)
      let l = 0
      while (ends[l] !== undefined && ends[l] > x) l++
      ends[l] = x + c.name.length * 6.4 + 6
      lv[i] = l
    })
    return lv
  }, [cuts, per, blockW])
  const enzLevels = cutLevel.length ? Math.min(6, Math.max(...cutLevel) + 1) : 1

  const ENZ_H = 4 + 13 * enzLevels
  const LINE_H = 19
  const LANE_H = 14
  const rowH = ENZ_H + LINE_H + (comp ? LINE_H : 0) + (maxLane + 1) * LANE_H + 12

  // the caret is kept on screen when it moves by the keyboard
  const reveal = (i: number) => {
    const el = host.current
    if (!el) return
    const top = Math.floor(Math.min(i, Math.max(0, n - 1)) / per) * rowH
    if (top < el.scrollTop) el.scrollTop = top
    else if (top + rowH > el.scrollTop + el.clientHeight) el.scrollTop = top + rowH - el.clientHeight
  }
  // a selection made elsewhere (a feature in the list, a search hit, a tool) is scrolled into view
  const lastSel = useRef<string>('')
  useEffect(() => {
    const key = d.sel ? `${d.sel.start}-${d.sel.end}` : ''
    if (key === lastSel.current) return
    lastSel.current = key
    if (!d.sel || drag.current !== null) return
    const el = host.current
    if (!el) return
    const top = Math.floor(d.sel.start / per) * rowH
    if (top < el.scrollTop || top + rowH > el.scrollTop + el.clientHeight) el.scrollTop = Math.max(0, top - el.clientHeight / 3)
  })

  const bases = d.record.bases
  const first = Math.max(0, Math.floor(scroll / rowH) - 2)
  const last = Math.min(rows, Math.ceil((scroll + height) / rowH) + 2)
  const xOf = (i: number) => NUM_W + PAD + Math.floor(i / 10) * blockW + (i % 10) * cw

  const indexAt = (e: { clientX: number; clientY: number }) => {
    const r = host.current!.getBoundingClientRect()
    const y = e.clientY - r.top + host.current!.scrollTop
    const x = e.clientX - r.left - NUM_W - PAD
    const row = Math.max(0, Math.min(rows - 1, Math.floor(y / rowH)))
    const b = Math.max(0, Math.min(blocks - 1, Math.floor(x / blockW)))
    const inBlock = Math.max(0, Math.min(10, Math.round((x - b * blockW) / cw)))
    return Math.max(0, Math.min(n, row * per + b * 10 + inBlock))
  }
  const onDown = (e: RPointerEvent) => {
    if (e.button !== 0 || (e.target as HTMLElement).closest('.seq-feature, .seq-cut')) return
    const i = indexAt(e)
    if (e.shiftKey && d.sel) {
      const a = d.sel.start === d.sel.end ? d.sel.start : Math.abs(i - d.sel.start) > Math.abs(i - d.sel.end) ? d.sel.start : Math.min(d.sel.end, n)
      drag.current = a
      setSel({ start: Math.min(a, i), end: Math.max(a, i) })
    } else {
      drag.current = i
      setSel({ start: i, end: i })
    }
    ;(e.currentTarget as Element).setPointerCapture(e.pointerId)
  }
  const onMove = (e: RPointerEvent) => {
    if (drag.current === null) return
    const i = indexAt(e)
    const a = drag.current
    setSel({ start: Math.min(a, i), end: Math.max(a, i) })
  }
  const onUp = () => { drag.current = null }

  // typing edits the molecule: letters insert, Backspace and Delete remove, arrows move the caret
  const anchor = useRef<number | null>(null)
  const onKey = (e: RKeyboardEvent) => {
    const sel = d.sel
    const cmd = e.metaKey || e.ctrlKey
    if (cmd) {
      const k = e.key.toLowerCase()
      if (k === 'a') { e.preventDefault(); setSel({ start: 0, end: n }) }
      else if (k === 'c' || k === 'x') {
        const text = selectedBases(d)
        if (!text) return
        e.preventDefault()
        void copyText(text).then((ok) => { if (ok) toast(k === 'x' ? 'Вырезано' : 'Скопировано', 'ok'); if (k === 'x') void deleteSelection(d.id) })
      } else if (k === 'v') {
        e.preventDefault()
        void readClipboard().then((t) => { if (t.trim()) void insertBases(d.id, t); else toast('В буфере обмена нет последовательности') })
      }
      return
    }
    if (e.key === 'Backspace') { e.preventDefault(); void deleteBackward(d.id); return }
    if (e.key === 'Delete') {
      e.preventDefault()
      if (sel && sel.end > sel.start) void deleteSelection(d.id)
      else if (sel && sel.start < n) { setSel({ start: sel.start, end: sel.start + 1 }); void deleteSelection(d.id) }
      return
    }
    if (e.key === 'Escape') { setSel(null); return }
    const step = e.key === 'ArrowLeft' ? -1 : e.key === 'ArrowRight' ? 1 : e.key === 'ArrowUp' ? -per : e.key === 'ArrowDown' ? per : e.key === 'Home' ? -n : e.key === 'End' ? n : 0
    if (step) {
      e.preventDefault()
      const caret = !sel ? 0 : sel.start === sel.end ? sel.start : anchor.current === sel.start ? Math.min(sel.end, n) : sel.start
      const to = Math.max(0, Math.min(n, caret + step))
      if (e.shiftKey) {
        if (anchor.current === null || !sel || sel.start === sel.end) anchor.current = caret
        setSel({ start: Math.min(anchor.current, to), end: Math.max(anchor.current, to) })
      } else { anchor.current = null; setSel({ start: to, end: to }) }
      reveal(to)
      return
    }
    if (e.key.length === 1 && IUPAC.test(e.key)) { e.preventDefault(); void insertBases(d.id, e.key) }
  }

  // the selection as stretches on [0, n): a circular selection past the origin wraps
  const selParts: [number, number][] = []
  if (d.sel && d.sel.end > d.sel.start) {
    if (d.sel.end <= n) selParts.push([d.sel.start, d.sel.end])
    else selParts.push([d.sel.start, n], [0, d.sel.end - n])
  }
  const caret = d.sel && d.sel.start === d.sel.end ? d.sel.start : null
  const tr = translationShown ? d.translations ?? {} : {}

  const rowEls = []
  for (let r = first; r < last; r++) {
    const s = r * per
    const e = Math.min(n, s + per)
    const line = bases.slice(s, e)
    const top = r * rowH
    const blocksTop = []
    const blocksBot = []
    for (let b = 0; b * 10 < line.length; b++) {
      const chunk = line.slice(b * 10, b * 10 + 10)
      blocksTop.push(<span key={b} style={{ width: blockW }}>{chunk}</span>)
      if (comp) blocksBot.push(<span key={b} style={{ width: blockW }}>{complement(chunk)}</span>)
    }
    const yLine = ENZ_H
    const featTop = yLine + LINE_H * (comp ? 2 : 1) + 4
    rowEls.push(
      <div key={r} className="seq-row" style={{ top, height: rowH }}>
        <div className="seq-num num" style={{ top: yLine, width: NUM_W }}>{fmtInt(s + 1)}</div>
        {selParts.map(([a, b], k) => {
          const x0 = Math.max(a, s)
          const x1 = Math.min(b, e)
          if (x1 <= x0) return null
          return <div key={`s${k}`} className="seq-sel" style={{ left: xOf(x0 - s), width: xOf(x1 - 1 - s) + cw - xOf(x0 - s), top: yLine - 1, height: LINE_H * (comp ? 2 : 1) + 2 }} />
        })}
        {caret !== null && ((caret >= s && caret < e) || (caret === n && r === rows - 1) || (caret === e && caret === s + per && r === rows - 1)) && (
          <div className="seq-caret" style={{ left: (caret - s === per ? xOf(per - 1) + cw : xOf(caret - s)) - 1, top: yLine - 1, height: LINE_H * (comp ? 2 : 1) + 2 }} />
        )}
        {cuts.map((c, k) => (c.pos < s || c.pos >= e) ? null : (
          <div key={`c${k}`} className="seq-cut" style={{ left: xOf(c.pos - s) - 0.5, top: 1 + (enzLevels - 1 - Math.min(cutLevel[k], enzLevels - 1)) * 13, height: ENZ_H - 1 - (enzLevels - 1 - Math.min(cutLevel[k], enzLevels - 1)) * 13 }}
            onClick={() => setSel({ start: c.pos, end: c.pos })} onContextMenu={(ev) => enzymeMenu(ev, c.name)}>
            <span>{c.name}</span>
          </div>
        ))}
        <div className="seq-line" style={{ top: yLine, left: NUM_W + PAD, height: LINE_H }}>{blocksTop}</div>
        {comp && <div className="seq-line comp" style={{ top: yLine + LINE_H, left: NUM_W + PAD, height: LINE_H }}>{blocksBot}</div>}
        {feats.map((f, i) => {
          const sp = spans[i]
          const parts: [number, number][] = sp.end <= n ? [[sp.start, sp.end]] : [[sp.start, n], [0, sp.end - n]]
          const codons = f.type === 'CDS' ? tr[f.id] : undefined
          return parts.map(([a, b], k) => {
            const x0 = Math.max(a, s)
            const x1 = Math.min(b, e)
            if (x1 <= x0) return null
            const left = xOf(x0 - s)
            const w = xOf(x1 - 1 - s) + cw - left
            const name = featureName(f)
            return (
              <div key={`${f.id}-${k}`} className={`seq-feature ${d.feature === f.id ? 'on' : ''}`} title={`${name} · ${typeLabel(f.type)}`} style={{ left, width: w, top: featTop + lane[i] * LANE_H, background: featureColor(f) }}
                onClick={() => setSel(sp, f.id)} onDoubleClick={() => onEdit(f)} onContextMenu={(ev) => featureMenu(ev, d, f, onEdit)}>
                {codons
                  ? codons.filter(([mid]) => mid >= x0 && mid < x1).map(([mid, aa]) => <i key={mid} style={{ left: xOf(mid - s) - left + cw / 2 }}>{aa}</i>)
                  : w > name.length * 6 + 8 && <span>{name}</span>}
              </div>
            )
          })
        })}
      </div>,
    )
  }

  return (
    <>
      <div ref={host} className="seq-host" tabIndex={0} style={{ font: FONT }} onScroll={(e) => setScroll((e.target as HTMLDivElement).scrollTop)}
        onPointerDown={onDown} onPointerMove={onMove} onPointerUp={onUp} onKeyDown={onKey} onContextMenu={(e) => selectionMenu(e, d, () => setCreating(true))}>
        <div style={{ height: rows * rowH, position: 'relative' }}>{rowEls}</div>
      </div>
      {creating && <FeatureSheet d={d} onClose={() => setCreating(false)} />}
    </>
  )
}

// MARK: Features (the inspector)

function Inspector({ d, feats, onEdit, onCreate }: { d: Doc; feats: Feature[]; onEdit: (f: Feature) => void; onCreate: () => void }) {
  const n = d.record.bases.length
  const [q, setQ] = useState('')
  const [all, setAll] = useState(false)
  const source = all ? d.record.features : feats
  const ql = q.trim().toLowerCase()
  const list = source
    .filter((f) => !ql || featureName(f).toLowerCase().includes(ql) || f.type.toLowerCase().includes(ql) || featureTags(f).some((t) => t.toLowerCase().includes(ql)))
    .map((f) => ({ f, s: featureSpan(f, n, d.record.circular) }))
    .sort((a, b) => a.s.start - b.s.start)
  const picked = d.feature ? d.record.features.find((f) => f.id === d.feature) : undefined
  const hasRange = !!d.sel && d.sel.end > d.sel.start
  const hidden = d.record.features.length - feats.length
  return (
    <aside className="map-side">
      <div className="side-head">Признаки<span className="num">{feats.length}</span><span className="spacer" />
        <button className="pill icon ghost sm" disabled={!hasRange} title={hasRange ? 'Новый признак из выделения' : 'Выделите участок, чтобы создать признак'} onClick={onCreate}><Plus size={14} /></button>
      </div>
      <input className="input side-search" placeholder="Поиск: название, тип, метка" value={q} onChange={(e) => setQ(e.target.value)} />
      {picked && <FeatureCard d={d} f={picked} onEdit={onEdit} />}
      <div className="col" style={{ gap: 1 }}>
        {list.map(({ f, s }) => {
          const strand = featureStrand(f)
          return (
            <button key={f.id} className={`side-row feat ${d.feature === f.id ? 'on' : ''}`} onClick={() => setSel(s, f.id)} onDoubleClick={() => onEdit(f)} onContextMenu={(e) => featureMenu(e, d, f, onEdit)}>
              <span className="swatch" style={{ background: featureColor(f) }} />
              <span className="grow" style={{ minWidth: 0 }}>
                <span className="ellipsis" style={{ display: 'block' }}>{featureName(f)}</span>
                <span className="sub">{typeLabel(f.type)} · {rangeText(s.start, s.end, n)}</span>
              </span>
              {strand > 0 ? <ArrowRight size={12} className="muted" /> : strand < 0 ? <ArrowLeft size={12} className="muted" /> : null}
            </button>
          )
        })}
        {feats.length === 0 && (
          <div className="muted small" style={{ padding: 8 }}>
            В записи нет размеченных признаков.
            <div style={{ marginTop: 8 }}><button className="pill sm" onClick={() => { setTab('analysis'); setGroup('analysis', 'annotation') }}><Sparkles size={13} />Найти известные элементы</button></div>
          </div>
        )}
      </div>
      {hidden > 0 && <div style={{ padding: '8px 8px 0' }}><Check checked={all} onChange={setAll} label={`Все признаки записи (ещё ${hidden}: source, служебные)`} /></div>}
    </aside>
  )
}

function FeatureCard({ d, f, onEdit }: { d: Doc; f: Feature; onEdit: (f: Feature) => void }) {
  const n = d.record.bases.length
  const s = featureSpan(f, n, d.record.circular)
  const tags = featureTags(f)
  const strand = featureStrand(f)
  const protein = f.type === 'CDS' ? (d.translations?.[f.id] ?? []).map(([, aa]) => aa).join('') : ''
  const note = qualifier(f, 'note').split(';').map((x) => x.trim()).filter((x) => x && !x.toLowerCase().startsWith('теги:')).join('; ')
  const addTag = async () => { const t = await ask({ title: 'Метка признака', label: 'Метки хранятся в /note и остаются в файле GenBank', ok: 'Добавить' }); if (t) updateFeature(d.id, withTags(f, [...tags, t.trim()])) }
  return (
    <div className="feature-card">
      <div className="row" style={{ gap: 8 }}>
        <span className="swatch" style={{ background: featureColor(f), width: 12, height: 12 }} />
        <b className="ellipsis grow">{featureName(f)}</b>
        <button className="pill icon ghost sm" title="Изменить" onClick={() => onEdit(f)}><Pencil size={13} /></button>
        <button className="pill icon ghost sm" title="Удалить признак" onClick={async () => { if (await confirm({ title: `Удалить признак «${featureName(f)}»?`, text: 'Последовательность не меняется. Отменить — ⌘Z.', ok: 'Удалить', danger: true })) removeFeature(d.id, f.id) }}><Trash2 size={13} /></button>
      </div>
      <div className="muted small num">{typeLabel(f.type)} · {rangeText(s.start, s.end, n)} · {fmtInt(featureLength(f))} п.н. · {strand > 0 ? 'прямая цепь' : strand < 0 ? 'обратная цепь' : 'без направления'}</div>
      {qualifier(f, 'product') && <div className="small">{qualifier(f, 'product')}</div>}
      {note && <div className="small muted" style={{ overflowWrap: 'anywhere' }}>{note.length > 220 ? note.slice(0, 218) + '…' : note}</div>}
      <div className="row wrap" style={{ gap: 5 }}>
        {tags.map((t) => <Chip key={t} tone="accent" title="Нажмите, чтобы убрать метку" onClick={() => updateFeature(d.id, withTags(f, tags.filter((x) => x !== t)))}><Tag size={10} />{t}</Chip>)}
        <button className="pill ghost sm" onClick={addTag}><Tag size={11} />Метка</button>
      </div>
      {protein && (
        <div className="row" style={{ gap: 6 }}>
          <span className="small muted">Белок {fmtInt(protein.replace(/\*$/, '').length)} а.о.</span>
          <CopyButton text={protein} title="Скопировать аминокислотную последовательность" />
          <button className="pill ghost sm" onClick={() => { setTab('genes'); setGroup('genes', 'protein') }}>Свойства</button>
        </div>
      )}
    </div>
  )
}
