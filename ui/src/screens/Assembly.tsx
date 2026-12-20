// Assembly tab: cloning by restriction and ligation, Golden Gate, overlap assembly (Gibson), overlap PCR and the choice
// of a cloning strategy. The fragments, products, junctions and primers are computed by the core.

import { useEffect, useMemo, useState } from 'react'
import { ArrowRight, Check, ChevronDown, ChevronUp, CircleDashed, Copy, Layers, ListOrdered, Merge, Scissors, Trash2, Wand2 } from 'lucide-react'
import { copyText, rpc } from '../lib/api'
import { createSequence, setGroup, toast, useApp, usePanel, type Doc } from '../lib/store'
import type { Enzyme, SeqRecord } from '../lib/types'
import { complement, fmt, fmtInt, newId, plural, rangeText, text } from '../lib/seq'
import { Card, Chip, Empty, Help, Notes, Num, Segmented, Select, Stat, Switch, Wait } from '../components/ui'
import { CopyButton, ErrorNote, Expander, GroupBar, PickList, recordOfItem, useEnzymes, useMolecules, useRun, type EnzymeInfo } from '../components/tools'

type Group = 'assembly' | 'overlap' | 'strategy'
const GROUPS: { id: Group; label: string }[] = [{ id: 'assembly', label: 'Assembly' }, { id: 'overlap', label: 'Overlap PCR' }, { id: 'strategy', label: 'Strategy' }]

export function AssemblyTab({ d }: { d: Doc }) {
  const group = useApp((s) => (s.groups.assembly as Group) ?? 'assembly')
  return (
    <>
      <GroupBar items={GROUPS} value={group} onChange={(g) => setGroup('assembly', g)} />
      {group === 'assembly' ? <AssemblyPanel d={d} /> : group === 'overlap' ? <OverlapPanel d={d} /> : <StrategyPanel d={d} />}
    </>
  )
}

// MARK: Assembly (ligation, Golden Gate, overlap)

type Method = 'ligation' | 'goldenGate' | 'overlap'
const METHODS: { id: Method; label: string; hint: string }[] = [
  { id: 'ligation', label: 'Restriction and ligation', hint: 'Molecules are cut with the chosen enzymes, and fragments are joined by matching ends.' },
  { id: 'goldenGate', label: 'Golden Gate', hint: 'A type IIS enzyme cuts outside its site: no sites remain in the product, and the reaction runs to completion.' },
  { id: 'overlap', label: 'Gibson / overlaps', hint: 'Gibson, NEBuilder, In-Fusion: fragments are joined by matching ends of 15–80 bp.' },
]
const TYPE_IIS = ['BsaI', 'BsmBI', 'BbsI', 'Esp3I', 'SapI', 'AarI', 'PaqCI', 'BspQI']
const MAX_FRAGMENTS = 10
const PALETTE = ['#3f7fc4', '#3f9b6b', '#d39a2c', '#a86ec4', '#d4574e', '#2f9aa8']
const colorOf = (i: number) => PALETTE[i % PALETTE.length]

interface DnaEnd { kind: string; overhang: number[]; enzyme: string | null }
const endText = (e: DnaEnd) => (e.kind === 'blunt' ? 'blunt' : `${e.kind}-${text(e.overhang)}`)
interface Part { id: string; name: string; source: string; record: SeqRecord; left: DnaEnd; right: DnaEnd }
interface Step { name: string; source: string; flipped: boolean; start: number; length: number }
interface Junction { position: number; shared: number[]; boundary: number; kind: string; overhang: string | null; tm: number | null; left: string; right: string }
interface Product { id: string; record: SeqRecord; order: Step[]; junctions: Junction[]; warnings: string[]; leftEnd: DnaEnd | null; rightEnd: DnaEnd | null }
interface AssemblyPrimer { name: string; sequence: number[]; annealing: number; tm: number | null; note: string }

/** The user's own primer pair for one source: the fragment is amplified before it goes into the assembly. */
interface PrimerPairInput { f: string; r: string }
interface Amplicon { name: string; template: string; length: number; forwardTail: number; reverseTail: number; products: number; warnings: string[] }
interface ParsedPrimer { name: string; sequence: string; role: string }
interface ParsedPrimers { pairs: [ParsedPrimer, ParsedPrimer][]; extra: ParsedPrimer[]; notes: string[] }
const filled = (x: PrimerPairInput | undefined) => !!x && x.f.trim().length > 0 && x.r.trim().length > 0

const isPalindromic = (j: Junction) => j.kind === 'sticky ends' && j.shared.length > 0 && complement(text(j.shared).split('').reverse().join('')) === text(j.shared)

function AssemblyPanel({ d }: { d: Doc }) {
  const tm = useApp((s) => s.tm)!
  const enzymes = useEnzymes()
  const molecules = useMolecules(d.id)
  const [p, setP] = usePanel(d.id, 'assembly', () => ({
    method: 'ligation' as Method, partners: [] as string[], enzymeNames: 'EcoRI,BamHI', typeIIS: 'BsaI', minOverlap: 15, maxOverlap: 80,
    useSelection: false, show: false, products: null as Product[] | null, parts: [] as Part[], notes: [] as string[], junction: {} as Record<string, number>,
    primers: {} as Record<string, PrimerPairInput>, amplicons: null as Amplicon[] | null, showPrimers: false,
  }))
  const { busy, error, run } = useRun()
  const method = p.method
  const hint = METHODS.find((m) => m.id === method)!.hint
  const named = (name: string): Enzyme | null => enzymes.find((e) => e.name === name)?.enzyme ?? null
  const names = (raw: string) => raw.split(/[,;]/).map((s) => s.trim()).filter(Boolean)
  const unknown = names(p.enzymeNames).filter((n) => enzymes.length > 0 && !named(n))
  const iisInfo = enzymes.find((e) => e.name === p.typeIIS)
  const go = () => run(async () => {
    const notes: string[] = []
    const taking: { key: string; record: SeqRecord }[] = [{ key: OWN, record: d.record }]
    for (const id of p.partners) {
      try { const r = await recordOfItem(id); if (r) taking.push({ key: id, record: r }); else notes.push(`could not read “${id.replace(/^\w+:/, '')}”`) }
      catch (e: any) { notes.push(String(e?.message ?? e)) }
    }
    // Own primers: the fragment is amplified by PCR in the core, and the amplicon with its tails goes into the assembly.
    let amplicons: Amplicon[] | null = null
    const rows = taking.filter((x) => filled(p.primers[x.key]))
    if (rows.length) {
      const payload = rows.map((x) => ({ name: x.record.name, record: x.record, forward: p.primers[x.key].f, reverse: p.primers[x.key].r }))
      const [made, reports] = await rpc<[Part[], Amplicon[]]>('assembly.partsByPcr', [payload, 15, 2, 20000], 'Running PCR with your primers')
      amplicons = reports
      let k = 0
      const lost: string[] = []
      rows.forEach((x, i) => {
        if (reports[i]?.products > 0) { x.record = made[k++].record; return }
        notes.push(`${reports[i]?.name ?? x.record.name}: ${reports[i]?.warnings[0] ?? 'The PCR gave no product'} — this molecule did not enter the reaction`)
        lost.push(x.key)
      })
      // A molecule on which the primers did not bind drops out of the reaction: the whole molecule must not stand in for the amplicon.
      for (const key of lost) { const i = taking.findIndex((x) => x.key === key); if (i >= 0) taking.splice(i, 1) }
    }
    const records: SeqRecord[] = taking.map((x) => x.record)
    const amplified = new Set(rows.map((x) => x.key))
    let parts: Part[] = []
    let products: Product[] = []
    if (method === 'ligation') {
      const list = names(p.enzymeNames).map(named).filter(Boolean) as Enzyme[]
      if (!list.length) { setP({ products: [], parts: [], notes: [...notes, 'no enzyme selected'] }); return }
      for (const r of records) {
        const pieces = await rpc<Part[]>('assembly.digest', [r, list], 'Cutting the molecules')
        if (!pieces.length) notes.push(`${r.name}: ${r.circular ? 'the ring is not cut' : 'no sites'} — ${names(p.enzymeNames).join(', ')}`)
        parts = parts.concat(pieces)
      }
      products = await rpc<Product[]>('assembly.cloneByLigation', [parts], 'Assembling the products')
    } else if (method === 'goldenGate') {
      const e = named(p.typeIIS)
      if (!e) { setP({ products: [], parts: [], notes: [...notes, `no enzyme ${p.typeIIS}`] }); return }
      const [out, gnotes] = await rpc<[Product[], string[]]>('assembly.goldenGate', [records, e], 'Assembling Golden Gate')
      products = out
      notes.push(...gnotes)
      for (const r of records) parts = parts.concat(await rpc<Part[]>('assembly.digest', [r, [e]]))
    } else {
      const sel = d.sel
      parts = await Promise.all(records.map(async (r, i) => {
        if (i === 0 && p.useSelection && !amplified.has(OWN) && sel && sel.start !== sel.end) {
          const n = d.record.bases.length
          const piece = await rpc<SeqRecord>('assembly.piece', [r, sel.start, (sel.end > n ? sel.end - n : sel.end) - sel.start + (sel.end > n ? n : 0)])
          return { id: newId(), name: `${r.name} · selection`, source: r.name, record: piece, left: { kind: 'blunt', overhang: [], enzyme: null }, right: { kind: 'blunt', overhang: [], enzyme: null } }
        }
        return { id: newId(), name: r.name, source: r.name, record: { ...r, circular: false }, left: { kind: 'blunt', overhang: [], enzyme: null }, right: { kind: 'blunt', overhang: [], enzyme: null } }
      }))
      taking.forEach((x) => { if (x.record.circular && !amplified.has(x.key)) notes.push(`${x.record.name}: is circular — for overlap assembly it must be linearised (by PCR with your own primers here, or across the whole plasmid)`) })
      products = await rpc<Product[]>('assembly.cloneByOverlap', [parts, Math.round(p.minOverlap), Math.round(p.maxOverlap), tm], 'Finding overlaps')
    }
    setP({ products, parts, notes, amplicons, junction: products[0] ? { [products[0].id]: 0 } : {} })
  })
  const emptyHint = method === 'ligation'
    ? 'The fragment ends do not match. Check the enzymes: compatible ends must have the same overhangs.'
    : method === 'goldenGate'
      ? `The overhangs do not close into a ring. Check that the sites ${p.typeIIS} point into the right fragment.`
      : `No overlaps. The fragment ends must match over ${Math.round(p.minOverlap)}–${Math.round(p.maxOverlap)} bp`
  const crowded = useMemo(() => {
    const by = new Map<string, number>()
    for (const x of p.parts) by.set(x.source, (by.get(x.source) ?? 0) + 1)
    return [...by.entries()].filter(([, n]) => n > MAX_FRAGMENTS).map(([s]) => s)
  }, [p.parts])
  return (
    <div className="tool">
      <Card title="Assembly method" icon={Layers}>
        <Segmented value={method} onChange={(m) => setP({ method: m, products: null })} items={METHODS.map((m) => ({ id: m.id, label: m.label }))} full />
        <div className="small muted">{hint}</div>
        <Expander open={p.show} onToggle={() => setP({ show: !p.show })} title="Settings">
          {method === 'ligation' ? (
            <div className="col" style={{ gap: 6 }}>
              <span className="numline"><span className="muted">Enzymes (comma-separated)</span>
                <input className="input" style={{ width: 320 }} value={p.enzymeNames} onChange={(e) => setP({ enzymeNames: e.target.value, products: null })} placeholder="EcoRI, BamHI" />
              </span>
              <Notes items={[unknown.length ? `no such enzymes: ${unknown.join(', ')}` : null]} />
            </div>
          ) : method === 'goldenGate' ? (
            <div className="col" style={{ gap: 6 }}>
              <span className="numline"><span className="muted">Type IIS enzyme</span>
                <Select value={p.typeIIS} onChange={(typeIIS) => setP({ typeIIS, products: null })} items={TYPE_IIS.filter((n) => !enzymes.length || enzymes.some((e) => e.name === n)).map((n) => ({ id: n, label: n }))} width={140} />
              </span>
              {iisInfo && <div className="small muted mono">{iisInfo.notation} · overhang {iisInfo.overhang.length} nt</div>}
            </div>
          ) : (
            <div className="row wrap" style={{ gap: 14 }}>
              <Num label="Overlap from" value={p.minOverlap} onChange={(minOverlap) => setP({ minOverlap, products: null })} unit="bp" min={2} />
              <Num label="to" value={p.maxOverlap} onChange={(maxOverlap) => setP({ maxOverlap, products: null })} unit="bp" min={2} />
            </div>
          )}
        </Expander>
      </Card>
      <Card title="What to assemble" icon={CircleDashed} actions={<button className="pill accent sm" disabled={busy || !p.partners.length} onClick={go}><Layers size={13} />Assemble</button>}>
        <div className="row wrap" style={{ gap: 10 }}>
          <b>{d.record.name}</b>
          <Chip>{fmtInt(d.record.bases.length)} bp</Chip>
          <Chip>{d.record.circular ? 'circular' : 'linear'}</Chip>
          {method === 'overlap' && d.sel && d.sel.start !== d.sel.end && <Switch checked={p.useSelection} onChange={(useSelection) => setP({ useSelection, products: null })} label="use the selection" />}
          <span className="grow" />
          <span className="small muted">open molecule</span>
        </div>
        {molecules.length === 0
          ? <div className="small muted">There are no other sequences in the folder. Assembly needs at least one more: create or add a file.</div>
          : (
            <>
              <div className="small muted">Add to the reaction</div>
              <PickList items={molecules} picked={p.partners} onChange={(partners) => setP({ partners, products: null })} />
            </>
          )}
        <OwnPrimers
          rows={[{ key: OWN, label: `${d.record.name} (open)` }, ...p.partners.map((id) => ({ key: id, label: molecules.find((m) => m.id === id)?.label ?? id.replace(/^\w+:/, '') }))]}
          values={p.primers} open={p.showPrimers} onToggle={() => setP({ showPrimers: !p.showPrimers })}
          onChange={(primers) => setP({ primers, products: null, amplicons: null })} />
        <ErrorNote error={error} />
        {busy && <Wait text="Calculating the assembly" inline />}
      </Card>
      {p.products && (
        <>
          <Notes items={[
            ...p.notes,
            !p.partners.length ? null : p.parts.length > MAX_FRAGMENTS && crowded.length === 0 ? `${p.parts.length} fragments, but at most ${MAX_FRAGMENTS} can be tried: take an enzyme that cuts less often, or add a second molecule to the reaction` : null,
            crowded.length ? `molecules ${crowded.join(', ')} have too many fragments: one goes into the product, but not all variants are tried` : null,
          ]} />
          {p.amplicons && p.amplicons.length > 0 && <AmpliconsCard list={p.amplicons} />}
          {p.parts.length > 0 && <PartsCard parts={p.parts} method={method} />}
          {method !== 'ligation' && p.parts.length >= 2 && <PrimersCard parts={p.parts} method={method} typeIIS={p.typeIIS} minOverlap={Math.round(p.minOverlap)} enzyme={named(p.typeIIS)} />}
          {p.products.length === 0
            ? <Card title="No products" icon={CircleDashed}><div className="muted">{emptyHint}</div></Card>
            : p.products.map((x) => (
              <ProductCard key={x.id} product={x} ownName={d.record.name} junction={p.junction[x.id] ?? null}
                onJunction={(i) => setP({ junction: { ...p.junction, [x.id]: i as number } })} />
            ))}
        </>
      )}
    </div>
  )
}

/** The open molecule's key in the primer table. */
const OWN = 'own'

/** Own primer pairs per source. A list pasted into any field (table, FASTA, bare column) is spread over the rows. */
function OwnPrimers({ rows, values, open, onToggle, onChange }: {
  rows: { key: string; label: string }[]; values: Record<string, PrimerPairInput>; open: boolean; onToggle: () => void
  onChange: (next: Record<string, PrimerPairInput>) => void
}) {
  const [note, setNote] = useState<string[]>([])
  const set = (key: string, side: 'f' | 'r', value: string) => onChange({ ...values, [key]: { ...{ f: '', r: '' }, ...values[key], [side]: value } })
  const count = rows.filter((x) => filled(values[x.key])).length
  /** A pasted list: pairs go to the rows from this one down, and a single sequence falls into the field itself. */
  const spread = async (from: number, side: 'f' | 'r', pasted: string) => {
    const many = /[\n\t;,>]/.test(pasted.trim())
    if (!many) return false
    const out = await rpc<ParsedPrimers>('primers.parsePairs', [pasted], 'Reading the primers')
    if (!out.pairs.length && !out.extra.length) return false
    const next = { ...values }
    const notes = [...out.notes]
    out.pairs.forEach((pair, i) => {
      const row = rows[from + i]
      if (!row) { if (i === 0) notes.push('more pairs pasted than molecules in the reaction'); return }
      next[row.key] = { f: pair[0].sequence, r: pair[1].sequence }
    })
    if (out.pairs.length === 0 && out.extra.length === 1) next[rows[from].key] = { ...{ f: '', r: '' }, ...next[rows[from].key], [side]: out.extra[0].sequence }
    if (out.pairs.length > rows.length - from) notes.push(`pairs pasted: ${out.pairs.length}, molecules below — ${rows.length - from}`)
    onChange(next)
    setNote(notes)
    return true
  }
  const copyAll = async () => {
    const lines: string[] = []
    for (const row of rows) {
      const v = values[row.key]
      if (v?.f?.trim()) lines.push(`${row.label} F\t${v.f.trim()}`)
      if (v?.r?.trim()) lines.push(`${row.label} R\t${v.r.trim()}`)
    }
    if (lines.length && (await copyText(lines.join('\n')))) toast('Primers copied', 'ok')
  }
  return (
    <Expander open={open} onToggle={onToggle} title={count ? `Own primers · ${plural(count, 'fragment', 'fragments', 'fragments')}` : 'Own primers (optional)'}>
      <div className="col" style={{ gap: 8 }}>
        <div className="small muted">
          Enter your own primer pair — with tails, as you ordered them — and the program runs the PCR on this molecule itself: the amplicon goes into the assembly, not the whole molecule.
          No separate virtual PCR or file per fragment is needed. A primer list can be pasted whole into any field: from a table, FASTA or just a column — it spreads over the rows by itself.
        </div>
        {rows.map((row, i) => (
          <div key={row.key} className="row wrap" style={{ gap: 8, alignItems: 'center' }}>
            <span className="small ellipsis" style={{ width: 190, flex: 'none' }} title={row.label}>{row.label}</span>
            {(['f', 'r'] as const).map((side) => (
              <input key={side} className="input mono small" style={{ width: 260 }} spellCheck={false}
                placeholder={side === 'f' ? 'forward primer' : 'reverse primer'}
                value={values[row.key]?.[side] ?? ''}
                onChange={(e) => set(row.key, side, e.target.value)}
                onPaste={(e) => {
                  const pasted = e.clipboardData.getData('text')
                  if (!/[\n\t;,>]/.test(pasted.trim())) return
                  e.preventDefault()
                  void spread(i, side, pasted).then((done) => { if (!done) set(row.key, side, pasted.trim()) })
                }} />
            ))}
            {filled(values[row.key]) && <Chip tone="accent">PCR</Chip>}
          </div>
        ))}
        <div className="row wrap" style={{ gap: 8 }}>
          <button className="pill sm" onClick={copyAll} disabled={!count}><Copy size={13} />Copy all</button>
          <button className="pill sm" onClick={() => { onChange({}); setNote([]) }} disabled={!count}><Trash2 size={13} />Clear</button>
        </div>
        <Notes items={note} />
      </div>
    </Expander>
  )
}

/** What the user's own primers gave on each molecule, before the fragments are joined. */
function AmpliconsCard({ list }: { list: Amplicon[] }) {
  return (
    <Card title="Amplicons" icon={ArrowRight}>
      <div className="small muted">PCR with your primers: these fragments, with their tails, go into the assembly.</div>
      {list.map((a, i) => (
        <div key={i} className="row wrap" style={{ gap: 10, alignItems: 'baseline' }}>
          <b className="small ellipsis" style={{ width: 190, flex: 'none' }} title={a.name}>{a.name}</b>
          {a.products === 0
            ? <span className="small danger-text">no product</span>
            : <>
                <Chip>{fmtInt(a.length)} bp</Chip>
                <span className="tiny muted">template {a.template}</span>
                {(a.forwardTail > 0 || a.reverseTail > 0) && <span className="tiny warm-text">tails {a.forwardTail} / {a.reverseTail} nt</span>}
              </>}
          <span className="grow" />
          <Notes items={a.warnings} />
        </div>
      ))}
    </Card>
  )
}

function PartsCard({ parts, method }: { parts: Part[]; method: Method }) {
  return (
    <Card title={plural(parts.length, 'Fragment', 'Fragments', 'Fragments')} icon={Scissors}>
      <div className="row" style={{ gap: 8, overflowX: 'auto' }}>
        {parts.map((x) => (
          <div key={x.id} className="col" style={{ gap: 4, padding: 8, minWidth: 190, borderRadius: 10, background: 'var(--panel-fill)', flex: 'none' }}>
            <b className="small ellipsis">{x.name}</b>
            <span className="tiny muted">{fmtInt(x.record.bases.length)} bp</span>
            {method === 'overlap'
              ? <span className="tiny muted">the ends join by matching</span>
              : <div className="row" style={{ gap: 4 }}><Chip tone={x.left.kind === 'blunt' ? undefined : 'accent'}>{endText(x.left)}</Chip><ArrowRight size={10} /><Chip tone={x.right.kind === 'blunt' ? undefined : 'accent'}>{endText(x.right)}</Chip></div>}
          </div>
        ))}
      </div>
      {method !== 'overlap' && <EndsTable parts={parts} />}
    </Card>
  )
}

/** Which end fits which: the same check the core does when it ligates. */
function EndsTable({ parts }: { parts: Part[] }) {
  const flip = (e: DnaEnd): DnaEnd => ({ ...e, overhang: [...e.overhang].reverse().map((b) => complement(String.fromCharCode(b)).charCodeAt(0)) })
  const rights = parts.flatMap((x) => [{ name: x.name, end: x.right }, { name: `${x.name} ↺`, end: flip(x.left) }])
  const lefts = parts.flatMap((x) => [{ name: x.name, end: x.left }, { name: `${x.name} ↺`, end: flip(x.right) }])
  const same = (a: DnaEnd, b: DnaEnd) => a.kind === b.kind && text(a.overhang) === text(b.overhang)
  return (
    <div className="col" style={{ gap: 6 }}>
      <b className="small">Fragment ends</b>
      {parts.map((part) => (
        <div key={part.id} className="frag-row">
          <span className="ellipsis" style={{ width: 150 }}>{part.name}</span>
          {([['left', part.left, rights], ['right', part.right, lefts]] as [string, DnaEnd, { name: string; end: DnaEnd }[]][]).map(([side, end, others]) => {
            const fits = others.filter((o) => !o.name.startsWith(part.name) && same(o.end, end))
            return (
              <span key={side} className="row small" style={{ gap: 4 }}>
                <span className="muted">{side}</span>
                <Chip tone={end.kind === 'blunt' ? 'warn' : 'accent'}>{endText(end)}</Chip>
                {fits.length === 0 ? <span className="tiny danger-text">nothing to join with</span> : <span className="tiny muted ellipsis">fits: {fits.slice(0, 2).map((o) => o.name).join(', ')}</span>}
              </span>
            )
          })}
        </div>
      ))}
    </div>
  )
}

function PrimersCard({ parts, method, typeIIS, minOverlap, enzyme }: { parts: Part[]; method: Method; typeIIS: string; minOverlap: number; enzyme: Enzyme | null }) {
  const tm = useApp((s) => s.tm)!
  const [pairs, setPairs] = useState<[AssemblyPrimer, AssemblyPrimer][] | null>(null)
  const chosen = useMemo(() => (method === 'overlap' ? parts : parts.filter((x) => x.left.enzyme)).slice(0, MAX_FRAGMENTS), [parts, method])
  useEffect(() => {
    let alive = true
    if (chosen.length < 2) { setPairs(null); return }
    const make = async () => {
      const style = method === 'overlap'
        ? { overlap: { length: minOverlap } }
        : { goldenGate: { enzyme: enzyme ?? undefined, overhangs: await rpc<number[][]>('mutagenesis.overhangs', [chosen.length, []]) } }
      if (method !== 'overlap' && !enzyme) return
      const out = await rpc<[AssemblyPrimer, AssemblyPrimer][]>('mutagenesis.assemblyPrimers', [chosen, style, tm, 60], 'Calculating primers')
      if (alive) setPairs(out)
    }
    make().catch(() => { if (alive) setPairs(null) })
    return () => { alive = false }
  }, [chosen, method, typeIIS, minOverlap, tm])
  if (!pairs || pairs.length === 0) return null
  const all = pairs.flat()
  return (
    <Card title="Primers to make the fragments" icon={ArrowRight} actions={<button className="pill sm" title="Name and sequence separated by a tab, as oligo order forms ask"
      onClick={async () => { if (await copyText(all.map((x) => `${x.name}\t${text(x.sequence)}`).join('\n'))) toast('Primers copied', 'ok') }}><Copy size={13} />Copy all</button>}>
      <div className="small muted">{method === 'overlap'
        ? 'A tail with the end of the previous fragment is added to each fragment’s forward primer: after PCR neighbouring fragments overlap. If a fragment already overlaps the previous one (your primers with tails), no tail is added — otherwise the overlap would enter the product twice.'
        : `A tail with the site is added to both primers ${typeIIS} and an overhang: after cutting, the fragments come together in the given order.`}</div>
      {pairs.map((pair, i) => (
        <div key={i} className="col" style={{ gap: 4, padding: 8, borderRadius: 9, background: 'var(--panel-fill)' }}>
          {pair.map((x) => <PrimerRow key={x.name} name={x.name} seq={text(x.sequence)} tail={x.sequence.length - x.annealing} annealing={x.annealing} tm={x.tm} note={x.note} />)}
        </div>
      ))}
    </Card>
  )
}

/** A primer with its tail in warm colour and the part that lands on the template in plain text. */
function PrimerRow({ name, seq, tail, annealing, tm, note, warnings }: { name: string; seq: string; tail: number; annealing: number; tm: number | null; note?: string; warnings?: string[] }) {
  return (
    <div className="col" style={{ gap: 3 }}>
      <div className="row" style={{ gap: 10, alignItems: 'flex-start' }}>
        <b className="small ellipsis" style={{ width: 200, flex: 'none' }} title={name}>{name}</b>
        <div className="col grow" style={{ gap: 2, minWidth: 0 }}>
          <span className="mono small selectable" style={{ overflowWrap: 'anywhere' }}>
            {tail > 0 && <span className="warm-text">{seq.slice(0, tail)}</span>}{seq.slice(tail)}
          </span>
          <span className="tiny muted">{seq.length} nt · annealing {annealing} nt{tail > 0 ? ` · tail ${tail} nt` : ''}{tm != null ? ` · annealing Tm ${fmt(tm, 1)} °C` : ''}{note ? ` · ${note}` : ''}</span>
        </div>
        <CopyButton text={seq} />
      </div>
      <Notes items={warnings ?? []} />
    </div>
  )
}

function ProductCard({ product, ownName, junction, onJunction }: { product: Product; ownName: string; junction: number | null; onJunction: (i: number | null) => void }) {
  const circular = product.record.circular
  const [gc, setGc] = useState<number | null>(null)
  useEffect(() => { let a = true; rpc<number>('dna.gcPercent', [product.record.bases]).then((v) => a && setGc(v)).catch(() => {}); return () => { a = false } }, [product.record.bases])
  const added = product.order.filter((s) => s.source !== ownName).reduce((t, s) => t + s.length, 0)
  const risky = product.junctions.some((j) => j.kind === 'blunt ends' || isPalindromic(j))
  return (
    <Card title={circular ? 'Circular product' : 'Linear product'} icon={circular ? CircleDashed : ArrowRight} result
      actions={<button className="pill accent sm" title="Save the product as a new sequence next to the open one"
        onClick={() => void createSequence({ ...product.record, name: `${ownName}_assembly` }, `${ownName}_assembly`)}>Create file</button>}>
      <div className="row wrap" style={{ gap: 10 }}>
        <b style={{ fontSize: 17 }}>{fmtInt(product.record.bases.length)} bp</b>
        <Chip>{plural(product.record.features.length, 'feature', 'features', 'features')}</Chip>
        {gc != null && <Chip>GC {fmt(gc, 1)}%</Chip>}
        {added > 0 && <Chip tone="accent">+{fmtInt(added)} bp new</Chip>}
      </div>
      <AssemblyMap product={product} selected={junction} onPick={onJunction} />
      <div className="row wrap tiny muted" style={{ gap: 14 }}>
        <span className="row" style={{ gap: 5 }}><i style={{ width: 3, height: 12, background: 'var(--text)', borderRadius: 2 }} />junction</span>
        {risky && <span className="row" style={{ gap: 5 }}><i style={{ width: 3, height: 12, background: 'var(--warm)', borderRadius: 2 }} />{product.junctions.some((j) => j.kind === 'blunt ends') ? 'blunt junction: ligates poorly' : 'palindromic overhang: orientation not fixed'}</span>}
        {!circular && <span className="row" style={{ gap: 5 }}><i style={{ width: 12, height: 2, background: 'var(--muted)', opacity: 0.6 }} />dashed edges: free ends</span>}
      </div>
      <div className="row" style={{ gap: 6, overflowX: 'auto' }}>
        {product.order.map((s, i) => (
          <span key={i} className="row" style={{ gap: 5, padding: '5px 8px', borderRadius: 999, background: 'var(--panel-fill)', flex: 'none' }}>
            <i style={{ width: 8, height: 8, borderRadius: 4, background: colorOf(i) }} />
            <span className="small ellipsis">{s.name}</span>
            <span className="tiny muted">{fmtInt(s.length)} bp</span>
            {s.flipped && <span className="tiny warm-text" title="fragment reversed">↺</span>}
          </span>
        ))}
      </div>
      {product.junctions.length > 0 && (
        <div className="col" style={{ gap: 6 }}>
          <span className="tiny muted">Junctions: choose one to see how the strands met</span>
          <div className="row wrap" style={{ gap: 6 }}>
            {product.junctions.map((j, i) => (
              <button key={i} className={`pill sm ${junction === i ? 'accent' : ''}`} onClick={() => onJunction(junction === i ? null : i)}>
                <span className="mono">{j.shared.length ? text(j.shared) : fmtInt(j.position + 1)}</span>
              </button>
            ))}
          </div>
          {junction != null && product.junctions[junction] && <JunctionView product={product} j={product.junctions[junction]} />}
        </div>
      )}
      <Notes items={product.warnings} />
    </Card>
  )
}

/** The product as a ring or a line, with the fragments in colour and the junctions marked. */
function AssemblyMap({ product, selected, onPick }: { product: Product; selected: number | null; onPick: (i: number | null) => void }) {
  const n = Math.max(product.record.bases.length, 1)
  const W = 640
  if (product.record.circular) {
    const H = 260
    const cx = W / 2, cy = H / 2, r = Math.min(W, H) / 2 - 46, width = 16
    const angle = (pos: number) => -Math.PI / 2 + (2 * Math.PI * pos) / n
    const point = (pos: number, rad: number) => [cx + rad * Math.cos(angle(pos)), cy + rad * Math.sin(angle(pos))]
    const arc = (from: number, to: number, rad: number) => {
      const [x1, y1] = point(from, rad)
      const [x2, y2] = point(to, rad)
      const large = (to - from) / n > 0.5 ? 1 : 0
      return `M${x1.toFixed(1)} ${y1.toFixed(1)} A${rad} ${rad} 0 ${large} 1 ${x2.toFixed(1)} ${y2.toFixed(1)}`
    }
    return (
      <svg viewBox={`0 0 ${W} ${H}`} style={{ width: '100%', height: H }} role="img" aria-label="Assembly product diagram">
        {product.order.map((s, i) => s.length > 0 && <path key={i} d={arc(s.start, s.start + s.length, r)} stroke={colorOf(i)} strokeWidth={width} fill="none" />)}
        {product.junctions.map((j, i) => {
          const [x1, y1] = point(j.boundary, r - width / 2 - 4)
          const [x2, y2] = point(j.boundary, r + width / 2 + 4)
          const risky = j.kind === 'blunt ends' || isPalindromic(j)
          const [tx, ty] = point(j.boundary, r + width + 16)
          return (
            <g key={i} onClick={() => onPick(selected === i ? null : i)} style={{ cursor: 'pointer' }}>
              <line x1={x1} y1={y1} x2={x2} y2={y2} stroke={risky ? 'var(--warm)' : 'var(--text)'} strokeWidth={selected === i ? 3.5 : 2.5} strokeLinecap="round" />
              <text x={tx} y={ty} textAnchor="middle" className="chart-text" style={{ fill: risky ? 'var(--warm)' : 'var(--text)', fontWeight: 600 }}>
                {j.kind === 'blunt ends' ? 'blunt' : j.kind === 'overlap' ? `${j.shared.length} bp` : text(j.shared)}
              </text>
            </g>
          )
        })}
        <text x={cx} y={cy} textAnchor="middle" style={{ fontSize: 13, fontWeight: 650, fill: 'var(--text)' }}>{fmtInt(product.record.bases.length)} bp</text>
        <text x={cx} y={cy + 15} textAnchor="middle" className="chart-text">ring</text>
      </svg>
    )
  }
  const H = 150, left = 76, right = W - 76, y = H / 2, h = 18
  const x = (pos: number) => left + ((right - left) * pos) / n
  return (
    <svg viewBox={`0 0 ${W} ${H}`} style={{ width: '100%', height: H }} role="img" aria-label="Assembly product diagram">
      {product.order.map((s, i) => s.length > 0 && (
        <g key={i}>
          <rect x={x(s.start)} y={y - h / 2} width={Math.max(1, x(s.start + s.length) - x(s.start))} height={h} fill={colorOf(i)} />
          {x(s.start + s.length) - x(s.start) > 90 && <>
            <text x={(x(s.start) + x(s.start + s.length)) / 2} y={y + 4} textAnchor="middle" style={{ fontSize: 10, fontWeight: 600, fill: '#fff' }}>{s.name}{s.flipped ? ' ↺' : ''}</text>
            <text x={(x(s.start) + x(s.start + s.length)) / 2} y={y + h + 10} textAnchor="middle" className="chart-text">{fmtInt(s.length)} bp</text>
          </>}
        </g>
      ))}
      {([[product.leftEnd, x(0), true], [product.rightEnd, x(n), false]] as [DnaEnd | null, number, boolean][]).map(([e, px, leading], i) => e && (
        <g key={i}>
          <line x1={px} y1={y} x2={leading ? px - 12 : px + 12} y2={y} stroke="var(--muted)" strokeWidth={2} strokeDasharray="3 3" />
          <text x={leading ? px - 16 : px + 16} y={y + 3} textAnchor={leading ? 'end' : 'start'} className="chart-text" style={{ fill: e.kind === 'blunt' ? 'var(--warm)' : 'var(--accent)', fontWeight: 600 }}>{endText(e)}</text>
        </g>
      ))}
      {product.junctions.map((j, i) => {
        const risky = j.kind === 'blunt ends' || isPalindromic(j)
        return (
          <g key={i} onClick={() => onPick(selected === i ? null : i)} style={{ cursor: 'pointer' }}>
            <rect x={x(j.boundary) - 1.5} y={y - h / 2 - 5} width={selected === i ? 4 : 3} height={h + 10} rx={1.5} fill={risky ? 'var(--warm)' : 'var(--text)'} />
            <text x={x(j.boundary)} y={y - h / 2 - 10} textAnchor="middle" className="chart-text" style={{ fill: risky ? 'var(--warm)' : 'var(--text)', fontWeight: 600 }}>
              {j.kind === 'blunt ends' ? 'blunt' : j.kind === 'overlap' ? `${j.shared.length} bp` : text(j.shared)}
            </text>
          </g>
        )
      })}
    </svg>
  )
}

/** The two strands around a junction: the shared part in accent, the seams the ligase closes as dashes. */
function JunctionView({ product, j }: { product: Product; j: Junction }) {
  const flank = 9
  const n = Math.max(product.record.bases.length, 1)
  const shared = j.shared.length
  const from = j.position - flank
  const total = flank + shared + flank
  const top = Array.from({ length: total }, (_, i) => product.record.bases[(((from + i) % n) + n) % n] ?? 'N')
  const bottom = top.map((b) => complement(b))
  const explanation = j.kind === 'sticky ends'
    ? `Overhangs ${j.overhang ?? ''}-${text(j.shared)} matched and paired; ligase sealed the nick in each strand: the seam is covalent and leaves no trace in the sequence.${isPalindromic(j) ? ' The overhang is self-complementary, so the fragment could also go in the other way round.' : ''}`
    : j.kind === 'blunt ends'
      ? 'Blunt end to blunt end: ligase joins them, but slowly and in either direction. In the tube such a junction often fails altogether, and the fragment can go in backwards.'
      : `The fragment ends match over ${shared} bp: an exonuclease chews back one strand, the ends anneal, a polymerase fills the gap and ligase seals it. No seam is left in the sequence.`
  return (
    <div className="col" style={{ gap: 8, padding: 10, borderRadius: 10, background: 'var(--panel-fill)' }}>
      <div className="row wrap" style={{ gap: 8 }}>
        <Chip tone={j.kind === 'blunt ends' ? 'warn' : 'accent'}>{j.kind}</Chip>
        <span className="small bold">{j.left} → {j.right}</span>
        <span className="small muted num">position {fmtInt(j.position + 1)}</span>
        {shared > 0 && <span className="small muted">{shared} bp shared</span>}
        {j.tm != null && <Chip tone="accent">Tm {fmt(j.tm, 0)} °C</Chip>}
      </div>
      <div className="strands">
        {[top, bottom].map((line, row) => (
          <div key={row} className="mono small row" style={{ gap: 0 }}>
            <span className="tiny muted" style={{ width: 18 }}>{row === 0 ? "5'" : "3'"}</span>
            {line.map((b, i) => {
              const inShared = i >= flank && i < flank + shared
              const seam = (j.kind === 'sticky ends' && ((j.overhang === "5'" ? row === 0 : row === 1) ? i === flank : i === flank + shared)) || (j.kind === 'blunt ends' && i === flank)
              return <span key={i} className={inShared ? 'accent-text bold' : ''} style={{ width: 13, textAlign: 'center', borderLeft: seam ? '2px dashed var(--warm)' : undefined }}>{b}</span>
            })}
          </div>
        ))}
      </div>
      <div className="small muted">{explanation}</div>
    </div>
  )
}

// MARK: Overlap PCR (SOE)

interface SoePrimer { name: string; sequence: number[]; tailLength: number; annealingLength: number; tm: number | null; report: { warnings?: string[] } }
interface SoeJunction { index: number; left: string; right: string; overlap: number[]; leftArm: number; rightArm: number; insert: number[]; overlapTm: number | null; overlapGC: number; forwardInner: SoePrimer; reverseInner: SoePrimer; position: number; unique: boolean; siteCount: number; warnings: string[] }
interface Round1 { fragment: string; template: string; forwardPrimer: string; reversePrimer: string; amplicon: number[] }
interface SoeResult { product: SeqRecord; junctions: SoeJunction[]; outerForward: SoePrimer; outerReverse: SoePrimer; round1: Round1[]; round2Note: string; finalProductChecks: boolean; warnings: string[] }
interface Row { key: string; molecule: string; useSelection: boolean; reversed: boolean; insert: string }

function OverlapPanel({ d }: { d: Doc }) {
  const defaults = useApp((s) => s.defaults)!
  const tm = useApp((s) => s.tm)!
  const molecules = useMolecules(d.id)
  const base = defaults.overlapPCR as any
  const [p, setP] = usePanel(d.id, 'soe', () => ({
    rows: [] as Row[], targetTm: base.targetTm ?? 60, minOverlap: base.minOverlap as number, maxOverlap: base.maxOverlap as number,
    result: null as SoeResult | null, show: false, junction: 0, seeded: false,
  }))
  const { busy, error, run } = useRun()
  if (!p.seeded) {
    const hasSel = !!d.sel && d.sel.start !== d.sel.end
    setP({ seeded: true, rows: [{ key: newId(), molecule: '', useSelection: hasSel, reversed: false, insert: '' }, { key: newId(), molecule: molecules[0]?.id ?? '', useSelection: false, reversed: false, insert: '' }] })
  }
  const rows = p.rows
  const setRows = (next: Row[]) => setP({ rows: next, result: null })
  const patch = (i: number, x: Partial<Row>) => setRows(rows.map((r, k) => (k === i ? { ...r, ...x } : r)))
  const move = (i: number, step: number) => { const j = i + step; if (j < 0 || j >= rows.length) return; const next = [...rows]; [next[i], next[j]] = [next[j], next[i]]; setRows(next) }
  const go = () => run(async () => {
    const fragments = []
    for (const [i, row] of rows.entries()) {
      const own = !row.molecule
      const source = own ? d.record : await recordOfItem(row.molecule)
      if (!source) throw new Error(`could not read the region ${i + 1}`)
      let start = 0
      let end = source.bases.length
      let name = `${source.name} #${i + 1}`
      if (own && row.useSelection && d.sel && d.sel.start !== d.sel.end) {
        const n = d.record.bases.length
        start = d.sel.start
        end = d.sel.end > n ? d.sel.end - n : d.sel.end
        name = `${source.name} · selection #${i + 1}`
      }
      const insert = row.insert ? await rpc<string>('dna.clean', [row.insert]) : ''
      fragments.push({ name, source, start, end, reversed: row.reversed, insertAfter: [...insert].map((c) => c.charCodeAt(0)) })
    }
    if (fragments.length < 2) throw new Error('at least two regions are needed')
    const settings = { ...base, targetTm: p.targetTm, minOverlap: Math.max(2, Math.round(p.minOverlap)), maxOverlap: Math.max(2, Math.round(p.maxOverlap)), conditions: tm }
    const result = await rpc<SoeResult | null>('overlapPCR.design', [fragments, settings], 'Designing the joint')
    if (!result) throw new Error('design failed: the regions are too short or no overlaps were found')
    setP({ result, junction: 0 })
  })
  const r = p.result
  const j = r && r.junctions[Math.min(p.junction, r.junctions.length - 1)]
  const allPrimers = r ? [r.outerForward, ...r.junctions.flatMap((x) => [x.reverseInner, x.forwardInner]), r.outerReverse] : []
  return (
    <div className="tool">
      <Card title="Overlap PCR (SOE)" icon={Merge}>
        <div className="small muted">Joins two or more amplicons through complementary tails: each inner primer carries the end of the neighbouring region as a tail, and the overlap assembles the molecule in a second PCR round, with no enzyme and no ligase.</div>
        <Expander open={p.show} onToggle={() => setP({ show: !p.show })} title="Overlap settings">
          <div className="col" style={{ gap: 6 }}>
            <div className="row wrap" style={{ gap: 14 }}>
              <Num label="Target overlap Tm" value={p.targetTm} onChange={(targetTm) => setP({ targetTm, result: null })} unit="°C" step={0.5} />
              <Num label="Overlap from" value={p.minOverlap} onChange={(minOverlap) => setP({ minOverlap, result: null })} unit="bp" min={2} />
              <Num label="to" value={p.maxOverlap} onChange={(maxOverlap) => setP({ maxOverlap, result: null })} unit="bp" min={2} />
            </div>
            <div className="small muted">Our convention: an overlap of 15–40 bp with a Tm near 60 °C is common SOE/Gibson practice, not a published constant.</div>
          </div>
        </Expander>
      </Card>
      <Card title="Regions in joining order" icon={ListOrdered} actions={<button className="pill accent sm" disabled={busy || rows.length < 2} onClick={go}><Merge size={13} />Design</button>}>
        {rows.map((row, i) => (
          <div key={row.key} className="col" style={{ gap: 6, padding: 8, borderRadius: 10, background: 'var(--panel-fill)' }}>
            <div className="row wrap" style={{ gap: 8 }}>
              <span className="chip tint num" style={{ width: 24, justifyContent: 'center' }}>{i + 1}</span>
              <Select value={row.molecule} onChange={(molecule) => patch(i, { molecule })} width={260}
                items={[{ id: '', label: `${d.record.name} (open)` }, ...molecules.map((m) => ({ id: m.id, label: m.label }))]} />
              {!row.molecule && d.sel && d.sel.start !== d.sel.end && <Switch checked={row.useSelection} onChange={(useSelection) => patch(i, { useSelection })} label="selection" />}
              <Switch checked={row.reversed} onChange={(reversed) => patch(i, { reversed })} label="reverse" />
              <span className="grow" />
              <button className="pill ghost icon sm" disabled={i === 0} onClick={() => move(i, -1)} title="Up"><ChevronUp size={13} /></button>
              <button className="pill ghost icon sm" disabled={i === rows.length - 1} onClick={() => move(i, 1)} title="Down"><ChevronDown size={13} /></button>
              <button className="pill ghost icon sm" disabled={rows.length <= 2} onClick={() => setRows(rows.filter((_, k) => k !== i))} title="Remove"><Trash2 size={13} /></button>
            </div>
            {i < rows.length - 1 && (
              <div className="row" style={{ gap: 6, paddingLeft: 28 }}>
                <span className="tiny muted">↳</span>
                <input className="input mono" style={{ width: 320 }} placeholder="insertion at the junction (linker), optional" value={row.insert} onChange={(e) => patch(i, { insert: e.target.value })} />
              </div>
            )}
          </div>
        ))}
        <div><button className="pill sm" onClick={() => setRows([...rows, { key: newId(), molecule: molecules[0]?.id ?? '', useSelection: false, reversed: false, insert: '' }])}>Add a region</button></div>
        <ErrorNote error={error} />
        {busy && <Wait text="Designing the joint" inline />}
      </Card>
      {r && (
        <>
          <Card title="Joined product" icon={ArrowRight} result actions={<button className="pill accent sm" title="Save the predicted product as a new sequence next to the open one" onClick={() => void createSequence(r.product, r.product.name)}>Create file</button>}>
            <div className="row wrap" style={{ gap: 10 }}>
              <b style={{ fontSize: 17 }}>{fmtInt(r.product.bases.length)} bp</b>
              <Chip>{plural(r.product.features.length, 'feature', 'features', 'features')}</Chip>
              <Chip tone={r.finalProductChecks ? 'ok' : 'warn'}>{r.finalProductChecks ? 'the outer primers give one product' : 'the outer primers do not meet'}</Chip>
            </div>
            <div className="small muted">Predicted by overlap assembly of the first-round amplicons: the shared part is counted once, features are carried over with a shift.</div>
          </Card>
          <Card title={plural(r.junctions.length, 'Junction', 'Junctions', 'Junctions')} icon={Merge}>
            {r.junctions.length > 1 && <Segmented value={String(p.junction)} onChange={(v) => setP({ junction: Number(v) })} items={r.junctions.map((x, i) => ({ id: String(i), label: `${x.left} ↔ ${x.right}` }))} full />}
            {j && (
              <>
                <div className="stats">
                  <Stat label="Overlap" value={j.overlap.length} unit="bp" />
                  <Stat label="Tm of the overlap" value={j.overlapTm == null ? 'unknown' : fmt(j.overlapTm, 1)} unit={j.overlapTm == null ? undefined : '°C'} />
                  <Stat label="GC" value={fmt(j.overlapGC, 0)} unit="%" />
                  <Stat label="Arms" value={`${j.leftArm} + ${j.rightArm}`} />
                  <Stat label="Annealing" value={j.unique ? 'unique' : `in ${j.siteCount} places`} tone={j.unique ? 'ok' : 'bad'} />
                </div>
                <div className="col" style={{ gap: 4, padding: 10, borderRadius: 10, background: 'var(--panel-fill)' }}>
                  <span className="tiny muted">Shared part of both amplicons (junction):</span>
                  <span className="mono small selectable" style={{ overflowWrap: 'anywhere' }}>
                    <span className="accent-text">{text(j.overlap).slice(0, j.leftArm)}</span>
                    <span className="warm-text">{text(j.insert)}</span>
                    <span className="accent-text" style={{ opacity: 0.75 }}>{text(j.overlap).slice(text(j.overlap).length - j.rightArm)}</span>
                  </span>
                  <span className="tiny muted">end of “{j.left}”{j.insert.length ? ` · insertion ${j.insert.length} nt` : ''} · start of “{j.right}”</span>
                </div>
                <Notes items={j.warnings} />
              </>
            )}
          </Card>
          <Card title="Primers" icon={ArrowRight} actions={<button className="pill sm" title="Name and sequence separated by a tab, as in an oligo order form"
            onClick={async () => { if (await copyText(allPrimers.map((x) => `${x.name}\t${text(x.sequence)}`).join('\n'))) toast('Primers copied', 'ok') }}><Copy size={13} />Copy all</button>}>
            <div className="small muted">The inner primer’s tail (warm colour) repeats the end of the neighbouring region; the 3'-part anneals to the template. Outer primers: on the ends of the whole joint.</div>
            {allPrimers.map((x, i) => (
              <div key={i} style={{ padding: 8, borderRadius: 9, background: 'var(--panel-fill)' }}>
                <PrimerRow name={x.name} seq={text(x.sequence)} tail={x.tailLength} annealing={x.annealingLength} tm={x.tm} warnings={x.report?.warnings ?? []} />
              </div>
            ))}
          </Card>
          <Card title="Two-round plan" icon={ListOrdered}>
            <b className="small">First round: one PCR per region</b>
            {r.round1.map((x, i) => (
              <div key={i} className="frag-row">
                <span className="chip tint num" style={{ width: 24, justifyContent: 'center' }}>{i + 1}</span>
                <div className="col grow" style={{ gap: 1, minWidth: 0 }}>
                  <b className="small ellipsis">{x.fragment} · template “{x.template}”</b>
                  <span className="tiny muted">primers: {x.forwardPrimer} + {x.reversePrimer} → amplicon {fmtInt(x.amplicon.length)} bp</span>
                </div>
              </div>
            ))}
            <div className="row" style={{ gap: 6 }}><Merge size={14} className="accent-text" /><span className="small">{r.round2Note}</span></div>
          </Card>
          <Notes items={r.warnings} />
        </>
      )}
    </div>
  )
}

// MARK: Cloning strategy

type Issue = Record<string, unknown>
interface Candidate { id: string; upstreamEnzyme: string; downstreamEnzyme: string; upstreamEnd: DnaEnd; downstreamEnd: DnaEnd; orientations: string[]; insertNeedsTails: boolean; vectorSelfLigates: boolean; issues: Issue[]; penalty: number }
const ISSUE_TEXT: Record<string, string> = {
  vectorSelfLigation: 'the vector ends are compatible with each other: it can close without an insert',
  bluntEnd: 'blunt end: ligates slowly, and the insert can go in backwards',
  ambiguousOrientation: 'the insert goes in either way: the direction is not fixed',
  insertNeedsTails: 'the sites will have to be added to the insert with PCR tails',
}
const issueText = (i: Issue) => ISSUE_TEXT[Object.keys(i)[0]] ?? Object.keys(i)[0]

function StrategyPanel({ d }: { d: Doc }) {
  const chosen = useApp((s) => s.chosen)
  const defaults = useApp((s) => s.defaults)!
  const enzymes = useEnzymes()
  const molecules = useMolecules(d.id)
  const [p, setP] = usePanel(d.id, 'strategy', () => ({
    vectorId: '', vector: null as SeqRecord | null, target: 'whole', from: '', to: '', set: 'common' as 'common' | 'chosen' | 'nonRedundant',
    allowSingle: true, result: null as Candidate[] | null, title: '', key: '', picked: null as string | null,
  }))
  const { busy, error, run } = useRun()
  const n = d.record.bases.length
  const sel = d.sel && d.sel.start !== d.sel.end ? d.sel : null
  const insertCore = sel ? { start: sel.start, end: sel.end > n ? sel.end - n : sel.end } : { start: 0, end: n }
  const common: string[] = defaults.commonEnzymes ?? []
  const nonRedundant = useMemo(() => enzymes.filter((e) => e.unique), [enzymes])
  const picked: EnzymeInfo[] | null = p.set === 'chosen' ? enzymes.filter((e) => chosen.includes(e.name)) : p.set === 'nonRedundant' ? nonRedundant : enzymes.filter((e) => common.includes(e.name))
  // Reading the vector: once per pick; a feature that looks like a polylinker becomes the target.
  useEffect(() => {
    let alive = true
    if (!p.vectorId) { setP({ vector: null }); return }
    recordOfItem(p.vectorId).then((v) => {
      if (!alive || !v) return
      const words = ['mcs', 'polylinker', 'multiple cloning', 'polylinker']
      const i = v.features.findIndex((f) => f.type !== 'source' && f.segments.length > 0 && words.some((w) => (f.qualifiers.find((q) => q.key === 'label' || q.key === 'gene')?.value ?? '').toLowerCase().includes(w)))
      setP({ vector: v, target: i >= 0 ? `f${i}` : 'whole', result: null })
    }).catch(() => { if (alive) setP({ vector: null }) })
    return () => { alive = false }
  }, [p.vectorId])
  const v = p.vector
  const targetItems = useMemo(() => {
    if (!v) return []
    return v.features.map((f, i) => ({ f, i })).filter(({ f }) => f.type !== 'source' && f.segments.length > 0).slice(0, 300)
      .map(({ f, i }) => {
        const start = Math.min(...f.segments.map((s) => s.start))
        const end = Math.max(...f.segments.map((s) => s.end))
        const name = f.qualifiers.find((q) => q.key === 'label')?.value ?? f.type
        return { id: `f${i}`, label: `${name} · ${rangeText(start, end, v.bases.length)}` }
      })
  }, [v])
  const region = useMemo(() => {
    if (!v) return null
    const len = v.bases.length
    if (p.target === 'whole') return { start: 0, end: len }
    if (p.target === 'range') {
      const a = Number(p.from.trim()), b = Number(p.to.trim())
      if (!Number.isInteger(a) || !Number.isInteger(b) || a < 1 || b < 1 || a > len || b > len) return null
      if (a <= b || v.circular) return { start: a - 1, end: b }
      return null
    }
    const i = Number(p.target.slice(1))
    const f = v.features[i]
    if (!f) return null
    const start = Math.min(...f.segments.map((s) => s.start))
    const end = Math.max(...f.segments.map((s) => s.end))
    return { start, end: end === 0 && start > 0 ? len : end }
  }, [v, p.target, p.from, p.to])
  const key = `${p.vectorId}|${p.target}|${p.from}|${p.to}|${p.set}|${p.set === 'chosen' ? chosen.join(',') : ''}|${p.allowSingle}|${insertCore.start}|${insertCore.end}`
  const go = () => run(async () => {
    if (!v || !region || !picked?.length) return
    const request = { vector: v, vectorTarget: region, insert: d.record, insertCore, enzymes: picked.map((e) => e.enzyme), allowSingleEnzyme: p.allowSingle }
    const title = `insertion ${rangeText(insertCore.start, insertCore.end, n)} → ${v.name}, region ${rangeText(region.start, region.end, v.bases.length)}`
    const result = await rpc<Candidate[]>('cloning.candidates', [request], 'Trying enzymes')
    setP({ result, title, key, picked: null })
  })
  const found = p.result
  const clean = found ? found.filter((c) => c.issues.length === 0).length : 0
  const selfLig = found ? found.filter((c) => c.vectorSelfLigates).length : 0
  const copyOne = async (c: Candidate) => {
    const title = c.upstreamEnzyme === c.downstreamEnzyme ? c.upstreamEnzyme : `${c.upstreamEnzyme} + ${c.downstreamEnzyme}`
    const lines = [
      `${title}: ${c.orientations.length > 1 ? 'the insert goes in either way' : `insert orientation: ${c.orientations[0] ?? 'not defined'}`}`,
      `right end of the vector — ${c.upstreamEnzyme}, ${endText(c.upstreamEnd)}; left — ${c.downstreamEnzyme}, ${endText(c.downstreamEnd)}`,
      c.insertNeedsTails ? 'the sites are added to the insert with PCR tails' : 'the insert is cut out with the same enzymes',
      ...c.issues.map((i) => `note: ${issueText(i)}`),
    ]
    if (await copyText(lines.join('\n'))) toast('Option copied', 'ok')
  }
  return (
    <div className="tool">
      <Card title="Cloning strategy" icon={Wand2} actions={<button className="pill accent sm" disabled={busy || !v || !region || !picked?.length} onClick={go}><Scissors size={13} />{busy ? 'Searching…' : 'Find enzymes'}</button>}>
        <div className="row wrap" style={{ gap: 10 }}>
          <Chip tone={sel ? 'accent' : 'warn'} title="The region of this record that must stay intact: enzymes that cut inside it are not used.">
            {sel ? `insert: ${rangeText(sel.start, sel.end, n)}` : `insert: the whole record, ${fmtInt(n)} bp`}
          </Chip>
          <ArrowRight size={13} className="muted" />
          <span className="numline"><span className="muted">Vector</span>
            <Select value={p.vectorId} onChange={(vectorId) => setP({ vectorId, result: null })} items={[{ id: '', label: 'choose…' }, ...molecules]} width={260} />
          </span>
          {v && (
            <span className="numline"><span className="muted">Vector region</span>
              <Select value={p.target} onChange={(target) => setP({ target, result: null })} width={300}
                items={[{ id: 'whole', label: 'whole vector' }, { id: 'range', label: 'by coordinates' }, ...targetItems]} />
              <Help>Where the vector cut should fall, usually the polylinker. Choose a vector feature or enter coordinates.</Help>
            </span>
          )}
          {v && p.target === 'range' && (
            <span className="row" style={{ gap: 6 }}>
              <input className="input num" style={{ width: 72 }} placeholder="from" value={p.from} onChange={(e) => setP({ from: e.target.value, result: null })} />
              <span className="muted">..</span>
              <input className="input num" style={{ width: 72 }} placeholder="to" value={p.to} onChange={(e) => setP({ to: e.target.value, result: null })} />
              <span className="small muted">of {fmtInt(v.bases.length)}</span>
            </span>
          )}
        </div>
        <div className="row wrap" style={{ gap: 12 }}>
          <span className="numline"><span className="muted">Enzymes</span>
            <Select value={p.set} onChange={(s) => setP({ set: s as any, result: null })} width={300} items={[
              { id: 'common', label: `Popular for cloning (${common.length})` },
              { id: 'chosen', label: `Enzyme set (${chosen.length})` },
              { id: 'nonRedundant', label: `The whole database without isoschizomers (${nonRedundant.length})` },
            ]} />
          </span>
          <Switch checked={p.allowSingle} onChange={(allowSingle) => setP({ allowSingle, result: null })} label="One enzyme for both ends" title="Also show single-site options: the vector then usually closes on itself, and the insert direction is not fixed" />
        </div>
        <div className="small muted">Enzymes are taken that cut the vector exactly once, inside the chosen region, and do not cut the insert; methylation-dependent ones are not considered. Whether the ends fit each other is decided by the same ligation calculation as on the assembly tab. Buffers for a double digest are not considered here.</div>
        <Notes items={[
          v && p.target === 'whole' ? 'The vector region is not set: the cut may fall anywhere, including the origin or the resistance gene. Usually the polylinker is chosen.' : null,
          v && !region ? `The vector region coordinates are wrong: numbers from 1 to ${fmtInt(v.bases.length)}${v.circular ? '.' : ', are needed, start not greater than end.'}` : null,
          v && v.recordsInFile > 1 ? `The vector file has ${v.recordsInFile} records: the first one is taken.` : null,
          p.set === 'chosen' && chosen.length === 0 ? 'The enzyme set is empty: fill it on the map (Enzyme sets…) or on the restriction tab.' : null,
          found && p.key !== key ? `The input changed after the search: the list below belongs to the previous one (${p.title}). Click “Find enzymes” again.` : null,
        ]} />
        <ErrorNote error={error} />
        {busy && <Wait text="Trying enzyme pairs" inline />}
      </Card>
      {!found && !busy && <Empty icon={Scissors} title={v ? 'No options found yet' : 'Choose a vector'}
        text={v ? 'Click “Find enzymes”: pairs that open the vector in the chosen region and do not cut the insert will be tried.' : 'The insert is the selected region of this record. The vector is another file; in it, set the region where the cut should fall (usually the polylinker).'} />}
      {found && found.length === 0 && <Empty icon={Scissors} title="No options" text="No enzyme of the set cuts the vector exactly once inside the chosen region without touching the insert, or the ends do not join. Widen the vector region or take another enzyme set." />}
      {found && found.length > 0 && (
        <>
          <div className="row wrap" style={{ gap: 8 }}>
            <span className="small muted grow ellipsis">{p.title}</span>
            <Chip tone="accent">{plural(found.length, 'option', 'options', 'options')}</Chip>
            <Chip tone={clean > 0 ? 'ok' : undefined}>no remarks {clean}</Chip>
            {selfLig > 0 && <Chip tone="bad">the vector closes on itself: {selfLig}</Chip>}
          </div>
          {found.map((c) => {
            const single = c.upstreamEnzyme === c.downstreamEnzyme
            const oneWay = c.orientations.length === 1
            return (
              <div key={c.id} className={`assay ${p.picked === c.id ? 'on' : ''}`} onClick={() => setP({ picked: c.id })}>
                <div className="row wrap" style={{ gap: 10 }}>
                  <b style={{ minWidth: 130 }}>{single ? c.upstreamEnzyme : `${c.upstreamEnzyme} + ${c.downstreamEnzyme}`}</b>
                  {single && <Chip tone="warn">one enzyme</Chip>}
                  <Chip tone={oneWay ? 'accent' : 'warn'} title="Orientation relative to the insert record">{oneWay ? `insert orientation: ${c.orientations[0]}` : 'the insert goes in either way'}</Chip>
                  <Chip tone={c.insertNeedsTails ? 'warn' : 'ok'}>{c.insertNeedsTails ? 'PCR tails needed' : 'the insert is cut out as is'}</Chip>
                  {c.vectorSelfLigates && <Chip tone="bad">the vector closes on itself</Chip>}
                  <span className="grow" />
                  <Stat label="Right end of the vector" value={endText(c.upstreamEnd)} help={`${c.upstreamEnzyme}. The start of the insert is joined to it (in forward orientation).`} />
                  <Stat label="Left end of the vector" value={endText(c.downstreamEnd)} help={`${c.downstreamEnzyme}. The end of the insert is joined to it: this junction closes the ring.`} />
                  <button className="pill ghost icon sm" title="Copy the option" onClick={(e) => { e.stopPropagation(); void copyOne(c) }}><Copy size={13} /></button>
                </div>
                {c.issues.length === 0
                  ? <div className="row small success-text" style={{ gap: 6 }}><Check size={13} />No remarks: the vector ends are sticky and not compatible with each other, the insert goes in one way, no tails needed.</div>
                  : <Notes items={c.issues.map(issueText)} />}
              </div>
            )
          })}
        </>
      )}
    </div>
  )
}
