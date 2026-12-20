// Annotation tab: the search for known elements against the core's database, whole-sequence comparison with another
// sequence, and the calculations done before a reaction (masses, ligation, dilutions, the spectrophotometer).

import { useEffect, useState } from 'react'
import { ArrowLeftRight, Calculator, Check, Equal, Search, SparkleIcon } from 'lucide-react'
import { batch, rpc } from '../../lib/api'
import { HITS_TOTAL, MEASURED, MODE_FIGURES } from '../../lib/annotationModes'
import { addFeatures, getState, setSel, setState, toast, useApp, type Doc } from '../../lib/store'
import { usePanel } from '../../lib/store'
import type { Feature } from '../../lib/types'
import { fmt, fmtInt, plural, rangeText, text } from '../../lib/seq'
import { Card, Chip, Field, Help, Notes, Num, Stat, Switch, Wait } from '../../components/ui'
import { ErrorNote, MoleculePicker, useRun, type Picked } from '../../components/tools'
import { copiesText as copiesOf } from '../../lib/analysis'

export function ToolsPanel({ d }: { d: Doc }) {
  return (
    <div className="tool">
      <AnnotationCard d={d} />
      <CompareCard d={d} />
      <CalcCard d={d} />
    </div>
  )
}

// MARK: Known elements

interface Hit { start: number; length: number; strand: number; identity: number; missing: number; gapped: boolean; protein: boolean; element: { name: string; bases: string; synonyms: string[] } }
interface Row { hit: Hit; type: string; exact: boolean }
interface Found { library: number; hits: Row[] }

function AnnotationCard({ d }: { d: Doc }) {
  const [p, setP] = usePanel(d.id, 'annotate', () => ({
    minIdentity: 90, onlyNew: true, rows: null as Row[] | null, library: 0, picked: [] as number[],
  }))
  const { busy, error, run } = useRun()
  const n = d.record.bases.length
  // A hit is «new» when no feature of the record already covers more than half of it. `source` spans the whole
  // molecule in every GenBank file and says nothing about what is where, so it is not counted as markup.
  const marked = d.record.features.filter((f) => f.type !== 'source')
  const shown = (p.rows ?? []).map((r, i) => ({ ...r, key: i })).filter((r) => {
    if (!p.onlyNew) return true
    const a = r.hit.start, b = r.hit.start + r.hit.length
    return !marked.some((f) => f.segments.some((s) => Math.max(0, Math.min(s.end, b) - Math.max(s.start, a)) > r.hit.length / 2))
  })
  const chosen = shown.filter((r) => p.picked.includes(r.key))
  const go = () => run(async () => {
    const defaults = await rpc<any>('app.defaults')
    const found = await rpc<Found>('app.annotationHits', [d.record, { ...defaults.annotation, minIdentity: p.minIdentity, proteinSeeding: getState().proteinSeeding }], 'Finding known elements')
    setP({ rows: found.hits, library: found.library, picked: found.hits.map((r, i) => (r.exact ? i : -1)).filter((i) => i >= 0) })
  })
  const add = () => run(async () => {
    if (!chosen.length) return
    const features = await rpc<Feature[]>('annotation.features', [chosen.map((r) => r.hit), n])
    addFeatures(d.id, features, 'Annotation from the database')
    const done = new Set(chosen.map((r) => r.key))
    setP({ picked: [], rows: (p.rows ?? []).filter((_, i) => !done.has(i)) })
    toast(`${plural(features.length, 'Feature added', 'Features added', 'Features added')}`, 'ok')
  })
  const toggle = (key: number) => setP({ picked: p.picked.includes(key) ? p.picked.filter((x) => x !== key) : [...p.picked, key] })
  return (
    <Card title="Annotation from the database" icon={SparkleIcon} actions={
      <button className="pill accent sm" disabled={busy || n < 20} onClick={go}><Search size={13} />Find elements</button>
    }>
      <div className="small muted">
        The core searches the molecule for known elements: promoters, terminators, origins, resistance genes, tags.
        The database is built from annotated GenBank records{p.library ? `: ${fmtInt(p.library)} elements` : ''}.
      </div>
      <div className="row wrap">
        <Num label="Identity at least" value={p.minIdentity} onChange={(minIdentity) => setP({ minIdentity })} unit="%" min={50} max={100} />
        <Switch checked={p.onlyNew} onChange={(onlyNew) => setP({ onlyNew })} label="New only" title="Do not show what is already annotated at this place" />
        <span className="grow" />
        {p.rows && <Chip>{plural(shown.length, 'hit', 'hits', 'hits')}</Chip>}
        {p.rows && shown.length < p.rows.length && <Chip tone="warn" title="Already annotated at this place">hidden {p.rows.length - shown.length}</Chip>}
        {shown.length > 0 && (
          <button className="pill sm" onClick={() => setP({ picked: p.picked.length === shown.length ? [] : shown.map((r) => r.key) })}>
            {p.picked.length === shown.length ? 'Clear all' : 'Select all'}
          </button>
        )}
        {shown.length > 0 && (
          <button className="pill accent sm" disabled={!chosen.length} onClick={add}><Check size={13} />Add the checked ({chosen.length})</button>
        )}
      </div>
      <ErrorNote error={error} />
      {busy && <Wait text="Finding known elements" inline />}
      {p.rows && !busy && (shown.length === 0
        ? <div className="small muted">{p.rows.length ? 'Everything found is already annotated in the record. Turn off “New only” to see all.' : 'No known elements found. Try lowering the identity threshold.'}</div>
        : shown.map((r) => {
          const on = p.picked.includes(r.key)
          const whole = r.hit.element.bases.length
          return (
            <label key={r.key} className={`frag-row ${on ? 'on' : ''}`}>
              <input type="checkbox" checked={on} onChange={() => toggle(r.key)} />
              <span className="bold ellipsis" style={{ width: 190 }}>{r.hit.element.name}</span>
              <Chip>{r.type}</Chip>
              <span className="mono small num" style={{ width: 130 }}>{rangeText(r.hit.start, (r.hit.start + r.hit.length) % Math.max(n, 1), n)}</span>
              <Chip>{r.hit.strand > 0 ? 'forward' : 'reverse'}</Chip>
              <Chip tone={r.exact ? 'ok' : 'warn'}>{r.exact ? 'accurate' : `${fmt(r.hit.identity, 1)}%`}</Chip>
              {r.hit.protein && <Chip tone="warn" title="Found by protein: the gene is a homologue of the database entry">by protein</Chip>}
              {r.hit.missing > 0
                ? <Chip tone="warn" title="Only part of the element matched">partial {fmt(((whole - r.hit.missing) / Math.max(whole, 1)) * 100, 0)}%</Chip>
                : r.hit.gapped ? <Chip tone="warn" title="The element matched with an insertion or deletion">with gaps</Chip> : null}
              <span className="grow" />
              <button className="pill sm" onClick={(e) => { e.preventDefault(); setSel({ start: r.hit.start, end: (r.hit.start + r.hit.length) % Math.max(n, 1) }) }}>Show</button>
            </label>
          )
        }))}
      <AnnotationModes />
    </Card>
  )
}

function AnnotationModes() {
  const seeding = useApp((s) => s.proteinSeeding)
  return (
    <div className="annot-modes">
      <div className="row" style={{ gap: 8 }}>
        <b className="small grow">Protein search modes</b>
        <button className="pill ghost sm" onClick={() => setState({ sheet: { kind: 'settings' } })}>Change in Settings → Annotation</button>
      </div>
      <table className="annot-table">
        <thead><tr><th>Mode</th><th>Protein search speed</th><th>Hits missed (of {fmtInt(HITS_TOTAL)})</th><th>Missed hits: protein identity</th><th>False hits on shuffled DNA</th></tr></thead>
        <tbody>
          {MODE_FIGURES.map((m) => (
            <tr key={m.id} className={m.id === seeding ? 'on' : ''}>
              <td>{m.name}{m.id === seeding && <span className="muted"> · in use</span>}</td>
              <td>{m.speed} {m.id === 'exact' ? '(reference)' : 'faster'}</td><td>{m.missed}</td><td>{m.weakest}</td><td>0</td>
            </tr>
          ))}
        </tbody>
      </table>
      <div className="tiny muted" style={{ lineHeight: 1.5 }}>
        {MEASURED} No comparison with other annotation programs (pLannotate, SnapGene) has been run yet, so none is shown.
      </div>
    </div>
  )
}

// MARK: Compare with another sequence

interface Block { kind: string; a: number; b: number; first: number[]; second: number[] }
interface Pair { blocks: Block[]; matches: number; length: number; flipped: boolean }

function CompareCard({ d }: { d: Doc }) {
  const [p, setP] = usePanel(d.id, 'compare', () => ({ other: null as Picked | null, result: null as Pair | null, note: null as string | null }))
  const { busy, error, run } = useRun()
  const n = d.record.bases.length
  const go = () => run(async () => {
    if (!p.other) return
    const defaults = await rpc<any>('app.defaults')
    const result = await rpc<Pair | null>('compare.align', [d.record.bases, p.other.record.bases, defaults.cloneCompare.maxLength], 'Comparing the sequences')
    setP({ result, note: result ? null : `the sequences are too long for a full comparison (up to ${fmtInt(defaults.cloneCompare.maxLength)} bp each)` })
  })
  const differences = (p.result?.blocks ?? []).filter((b) => b.kind !== 'match')
  const short = (b: number[]) => { const s = text(b); return s.length <= 24 ? s : `${s.slice(0, 12)}…${s.slice(-8)} (${b.length})` }
  return (
    <Card title="Comparison with another sequence" icon={ArrowLeftRight} actions={
      <button className="pill accent sm" disabled={!p.other || busy} onClick={go}><Equal size={13} />Compare</button>
    }>
      <div className="small muted">Aligns this molecule with the chosen one as a whole and shows every difference: substitutions, insertions and deletions.</div>
      <div className="row wrap">
        <Field label="With"><MoleculePicker value={p.other} onChange={(other) => setP({ other, result: null })} exclude={d.id} width={300} /></Field>
      </div>
      <ErrorNote error={error} />
      <Notes items={[p.note]} />
      {busy && <Wait text="Comparing the sequences" inline />}
      {p.result && !busy && (
        <>
          <div className="stats">
            <Stat label="Identity" value={fmt(p.result.length ? (p.result.matches / p.result.length) * 100 : 0, 2)} unit="%" />
            <Stat label="Alignment length" value={fmtInt(p.result.length)} unit="bp" />
            <Stat label="Differences" value={fmtInt(differences.length)} tone={differences.length ? 'warn' : 'ok'} />
            {p.result.flipped && <Stat label="Second molecule" value="reverse complement" wide />}
          </div>
          {differences.length === 0
            ? <div className="small success-text">The sequences are identical.</div>
            : (
              <>
                {differences.slice(0, 200).map((b, i) => (
                  <div key={i} className="frag-row">
                    <Chip tone={b.kind === 'substitution' ? 'warn' : 'bad'}>{b.kind}</Chip>
                    <span className="mono small num" style={{ width: 80 }}>{fmtInt(b.a + 1)}</span>
                    <span className="mono small num muted" style={{ width: 80 }}>{fmtInt(b.b + 1)}</span>
                    <span className="mono small ellipsis grow">
                      <span className="muted">{b.first.length ? short(b.first) : '—'}</span> → {b.second.length ? short(b.second) : '—'}
                    </span>
                    <button className="pill sm" onClick={() => setSel({ start: Math.min(b.a, Math.max(n - 1, 0)), end: Math.min(b.a + Math.max(b.first.length, 1), n) })}>Show</button>
                  </div>
                ))}
                {differences.length > 200 && <div className="small muted">Showing the first 200 differences of {fmtInt(differences.length)}.</div>}
              </>
            )}
        </>
      )}
    </Card>
  )
}

// MARK: Calculators

const keep = (k: string, v: number | boolean) => localStorage.setItem(`gc.calc.${k}`, JSON.stringify(v))
const load = (k: string, fallback: number | boolean) => { try { const v = localStorage.getItem(`gc.calc.${k}`); return v === null ? fallback : JSON.parse(v) } catch { return fallback } }

interface CalcOut { pmol: number; copies: number; insert: number; insertPmol: number; take: number | null; resuspend: number | null; concentration: number; purity: string }

function CalcCard({ d }: { d: Doc }) {
  const n = d.record.bases.length
  const [v, setV] = useState(() => ({
    nanograms: load('ng', 1000) as number, length: load('length', 0) as number, doubleStranded: load('ds', true) as boolean,
    vectorNanograms: load('vectorNg', 50) as number, vectorLength: load('vectorLength', 3000) as number,
    insertLength: load('insertLength', 800) as number, ratio: load('ratio', 3) as number,
    stock: load('stock', 100) as number, final: load('final', 10) as number, volume: load('volume', 20) as number,
    nanomoles: load('nmol', 25) as number, a260: load('a260', 0.2) as number, a280: load('a280', 0.11) as number, dilution: load('dilution', 10) as number,
  }))
  const set = (patch: Partial<typeof v>) => { for (const [k, x] of Object.entries(patch)) keep({ nanograms: 'ng', length: 'length', doubleStranded: 'ds', vectorNanograms: 'vectorNg', vectorLength: 'vectorLength', insertLength: 'insertLength', ratio: 'ratio', stock: 'stock', final: 'final', volume: 'volume', nanomoles: 'nmol', a260: 'a260', a280: 'a280', dilution: 'dilution' }[k] ?? k, x as number); setV({ ...v, ...patch }) }
  const [out, setOut] = useState<CalcOut | null>(null)
  const used = v.length > 0 ? Math.round(v.length) : n
  const factor = v.doubleStranded ? 50 : 33
  // Every number comes from the core, so the interface never computes one of its own.
  useEffect(() => {
    let alive = true
    batch<any>([
      ['labMath.picomoles', [v.nanograms, used, v.doubleStranded]],
      ['labMath.copies', [v.nanograms, used, v.doubleStranded]],
      ['labMath.insertMass', [v.vectorNanograms, Math.round(v.vectorLength), Math.round(v.insertLength), v.ratio]],
      ['labMath.takeVolume', [v.stock, v.final, v.volume]],
      ['labMath.resuspend', [v.nanomoles, v.stock]],
      ['labMath.concentration', [v.a260, factor, v.dilution]],
      ['labMath.purityNote', [v.a280 > 0 ? v.a260 / v.a280 : 0]],
    ]).then(async (r) => {
      if (!alive) return
      const insert = (r[2] as number) ?? 0
      const insertPmol = await rpc<number>('labMath.picomoles', [insert, Math.round(v.insertLength), true])
      if (alive) setOut({ pmol: r[0] as number, copies: r[1] as number, insert, insertPmol, take: r[3] as number | null, resuspend: r[4] as number | null, concentration: r[5] as number, purity: (r[6] as string) ?? '' })
    }).catch(() => {})
    return () => { alive = false }
  }, [JSON.stringify(v), used, factor])
  return (
    <Card title="Calculators" icon={Calculator}>
      <div className="small bold">Mass ↔ amount</div>
      <div className="row wrap">
        <Num label="Mass" value={v.nanograms} onChange={(nanograms) => set({ nanograms })} unit="ng" step={10} min={0} width={90} />
        <Num label={v.length === 0 ? 'Length (of this molecule)' : 'Length'} value={v.length} onChange={(length) => set({ length })} unit={v.doubleStranded ? 'bp' : 'nt'} step={100} min={0} width={90} />
        <Switch checked={v.doubleStranded} onChange={(doubleStranded) => set({ doubleStranded })} label="Double-stranded" />
        <span className="grow" />
        <Stat label="Amount" value={fmt(out?.pmol, 3)} unit="pmol" />
        <Stat label="Molecules" value={copiesOf(out?.copies ?? 0, fmt)} />
      </div>
      {v.length === 0 && <div className="tiny muted">Length not set: using the open molecule “{d.record.name}”, {fmtInt(n)} {v.doubleStranded ? 'bp' : 'nt'}.</div>}
      <div className="small bold">How much insert to take for the vector</div>
      <div className="row wrap">
        <Num label="Vector" value={v.vectorNanograms} onChange={(vectorNanograms) => set({ vectorNanograms })} unit="ng" step={10} min={0} width={80} />
        <Num label="Vector length" value={v.vectorLength} onChange={(vectorLength) => set({ vectorLength })} unit="bp" step={100} min={1} width={90} />
        <Num label="Insert length" value={v.insertLength} onChange={(insertLength) => set({ insertLength })} unit="bp" step={100} min={1} width={90} />
        <Num label="Insert : vector" value={v.ratio} onChange={(ratio) => set({ ratio })} step={0.5} min={0.1} width={70} />
        <span className="grow" />
        <Stat label="Insert" value={fmt(out?.insert, 1)} unit="ng" />
        <Stat label="In picomoles" value={fmt(out?.insertPmol, 3)} />
      </div>
      <div className="tiny muted">Molar ratio {fmt(v.ratio, 1)}:1. For blunt ends 1:1 is usual, for sticky ends 3:1.</div>
      <div className="small bold">Dilution and dissolving</div>
      <div className="row wrap">
        <Num label="Stock" value={v.stock} onChange={(stock) => set({ stock })} unit="µM" step={10} min={0} width={80} />
        <Num label="Needed" value={v.final} onChange={(final) => set({ final })} unit="µM" step={1} min={0} width={80} />
        <Num label="Volume" value={v.volume} onChange={(volume) => set({ volume })} unit="µl" step={5} min={0} width={80} />
        <span className="grow" />
        {out?.take == null
          ? <div className="small danger-text">the needed concentration is above the stock</div>
          : <>
            <Stat label="Take" value={fmt(out.take, 2)} unit="µl" />
            <Stat label="Add buffer" value={fmt(v.volume - out.take, 2)} unit="µl" />
          </>}
      </div>
      <div className="row wrap">
        <Num label="Dry oligonucleotide" value={v.nanomoles} onChange={(nanomoles) => set({ nanomoles })} unit="nmol" step={5} min={0} width={90} />
        <span className="grow" />
        {out?.resuspend != null && <Stat label={`Buffer up to ${fmt(v.stock, 0)} µM`} value={fmt(out.resuspend, 0)} unit="µl" />}
      </div>
      <div className="small bold">Concentration from absorbance</div>
      <div className="row wrap">
        <Num label="A₂₆₀" value={v.a260} onChange={(a260) => set({ a260 })} step={0.05} min={0} width={80} />
        <Num label="A₂₈₀" value={v.a280} onChange={(a280) => set({ a280 })} step={0.05} min={0} width={80} />
        <Num label="Dilution" value={v.dilution} onChange={(dilution) => set({ dilution })} unit="times" step={1} min={1} width={80} />
        <span className="grow" />
        <Stat label="Concentration" value={fmt(out?.concentration, 1)} unit="ng/µl" />
        {v.a280 > 0 && <Stat label="260/280" value={fmt(v.a260 / v.a280, 2)} help={out?.purity} />}
      </div>
      <div className="tiny muted">
        Coefficient {factor} ng/µl per A₂₆₀ unit — for {v.doubleStranded ? 'double-stranded' : 'single-stranded'} DNA.
        {out?.purity ? ` Purity: ${out.purity}` : ''}
        <Help>All numbers are calculated by the GCLab core (labMath); the interface recalculates nothing.</Help>
      </div>
    </Card>
  )
}
