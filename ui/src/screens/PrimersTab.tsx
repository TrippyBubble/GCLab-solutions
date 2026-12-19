// Primers and PCR tab: design for the selection, the report of each primer with its annealing sites, the pair with
// its PCR products, mutagenesis primers, the reaction conditions; and qPCR assays. Every number is the core's.

import { useEffect, useState } from 'react'
import { ArrowLeft, ArrowRight, BadgeCheck, Copy, FlaskConical, Pencil, Ruler, SlidersHorizontal, Wand2 } from 'lucide-react'
import { copyText, rpc } from '../lib/api'
import { addFeature, createSequence, fail, selectedBases, setGroup, setSel, toast, updateFeature, useApp, usePanel, type Doc } from '../lib/store'
import type { Dimer, PrimerDesignSettings, PrimerPair, PrimerReport, SeqRecord, TmConditions } from '../lib/types'
import { fmt, fmtInt, plural, rangeText, text, withQualifier } from '../lib/seq'
import { Card, Chip, Empty, Help, Notes, Num, Segmented, Select, Stat, Switch, Wait } from '../components/ui'
import { CopyButton, ErrorNote, Expander, GroupBar, selCore, useRun } from '../components/tools'
import { ConditionsEditor, conditionsLine } from '../components/conditions'
import { DimerDiagram, StructureDiagrams, StylePicker, useStructureStyle } from '../components/structures'

type Group = 'primers' | 'qpcr'
const GROUPS: { id: Group; label: string }[] = [{ id: 'primers', label: 'Primers' }, { id: 'qpcr', label: 'qPCR' }]

export function PrimersTab({ d }: { d: Doc }) {
  const group = useApp((s) => (s.groups.primers as Group) ?? 'primers')
  return (
    <>
      <GroupBar items={GROUPS} value={group} onChange={(g) => setGroup('primers', g)} />
      {group === 'primers' ? <PrimerPanel d={d} /> : <QpcrPanel d={d} />}
    </>
  )
}

// MARK: Primers

interface Site { start: number; end: number; strand: number; annealed: number; mismatches: number; boundStart: number; boundEnd: number; bound: number; mutation: string | null }
interface PrimerAnswer { sequence: string; report: PrimerReport | null; warnings: string[]; sites: Site[] }
interface ProductRow {
  product: any; id: string; sequence: string; length: number; gc: number; forwardTm: number | null; reverseTm: number | null
  forwardLength: number; reverseLength: number; forwardPrimer: number; reversePrimer: number; canCircle: boolean
}
interface PairAnswer { dimer: { any: Dimer | null; end: Dimer | null }; tmForward: number | null; tmReverse: number | null; products: ProductRow[]; forwardLength: number; reverseLength: number }

const stored = (key: string) => localStorage.getItem(key) ?? ''
const DIMER_LIMIT = -9, END_DIMER_LIMIT = -5

function PrimerPanel({ d }: { d: Doc }) {
  const tm = useApp((s) => s.tm)!
  const defaults = useApp((s) => s.defaults)!
  const designRequest = useApp((s) => s.designRequest)
  const [forward, setForwardRaw] = useState(() => stored('gc.forward'))
  const [reverse, setReverseRaw] = useState(() => stored('gc.reverse'))
  const setForward = (v: string) => { setForwardRaw(v); localStorage.setItem('gc.forward', v) }
  const setReverse = (v: string) => { setReverseRaw(v); localStorage.setItem('gc.reverse', v) }
  const [design, setDesignRaw] = useState<PrimerDesignSettings>(() => { try { return { ...defaults.primerDesign, ...JSON.parse(stored('gc.primerDesign') || '{}') } } catch { return defaults.primerDesign } })
  const setDesign = (patch: Partial<PrimerDesignSettings>) => { const next = { ...design, ...patch }; setDesignRaw(next); localStorage.setItem('gc.primerDesign', JSON.stringify(next)) }
  const [p, setP] = usePanel(d.id, 'primers', () => ({ fTail: '', rTail: '', issues: [] as string[], showDesign: false, showConditions: false, seen: 0 }))
  const sel = selCore(d)
  const empty = !d.sel || d.sel.start === d.sel.end
  const length = empty ? 0 : d.sel!.end - d.sel!.start

  const designPrimers = async () => {
    const region = selectedBases(d)
    if (!region) return
    try {
      const pair = await rpc<PrimerPair | null>('primerDesign.pair', [region, design, tm], 'Designing primers')
      if (!pair) { setP({ issues: ['the region is too short'] }); return }
      const tails = await Promise.all([rpc<string>('dna.clean', [p.fTail]), rpc<string>('dna.clean', [p.rTail])])
      setForward(tails[0] + text(pair.forward.sequence))
      setReverse(tails[1] + text(pair.reverse.sequence))
      const issues = [...pair.forward.issues.map((x) => `forward: ${x}`), ...pair.reverse.issues.map((x) => `reverse: ${x}`)]
      if (pair.tmDifference > pair.limit) issues.push(`Tm difference ${fmt(pair.tmDifference, 1)} °C more than ${fmt(pair.limit, 1)}`)
      if (pair.dimerNote) issues.push(pair.dimerNote)
      setP({ issues })
    } catch (e) { fail(e) }
  }
  // "primers for the selection" from the map's menu designs at once
  useEffect(() => {
    if (designRequest > p.seen) { setP({ seen: designRequest }); if (!empty) void designPrimers() }
  }, [designRequest]) // eslint-disable-line react-hooks/exhaustive-deps

  return (
    <div className="tool">
      <Card title="Design for the selected region" icon={Wand2}>
        <div className="row wrap">
          <Chip tone={empty ? 'warn' : 'accent'}>{empty ? 'no region selected' : `${rangeText(sel!.start, sel!.end, d.record.bases.length)} (${fmtInt(length)} bp)`}</Chip>
          {empty ? <span className="small muted">Select a region on the map or in the sequence: the primers will sit on its edges.</span>
            : length < 2 * design.minLength ? <span className="small warm-text">The region is shorter than two primers.</span> : null}
        </div>
        <div className="row wrap" style={{ gap: 14 }}>
          <Num label="Target Tm" value={design.targetTm} onChange={(targetTm) => setDesign({ targetTm })} unit="°C" step={0.5} />
          <Num label="Length from" value={design.minLength} onChange={(v) => setDesign({ minLength: Math.max(0, Math.round(v)) })} unit="nt" />
          <Num label="to" value={design.maxLength} onChange={(v) => setDesign({ maxLength: Math.max(0, Math.round(v)) })} unit="nt" />
          <span className="numline"><span className="muted">5'-forward tail</span><input className="input mono" style={{ width: 150 }} placeholder="e.g. GAATTC" value={p.fTail} onChange={(e) => setP({ fTail: e.target.value })} /></span>
          <span className="numline"><span className="muted">5'-reverse tail</span><input className="input mono" style={{ width: 150 }} placeholder="e.g. GGATCC" value={p.rTail} onChange={(e) => setP({ rTail: e.target.value })} /></span>
        </div>
        <Expander open={p.showDesign} onToggle={() => setP({ showDesign: !p.showDesign })} title="Design settings"
          summary={`Tm ±${fmt(design.tmTolerance, 1)} · GC ${fmt(design.gcMin, 0)}–${fmt(design.gcMax, 0)}% · ΔTm ≤ ${fmt(design.maxTmDifference, 1)}${design.gcClamp ? " · G/C at the 3'" : ''}${design.shift > 0 ? ` · shift up to ${design.shift}` : ''}`}>
          <div className="row wrap" style={{ gap: 14 }}>
            <Num label="Tm tolerance, ±" value={design.tmTolerance} onChange={(tmTolerance) => setDesign({ tmTolerance })} unit="°C" step={0.5} />
            <Num label="Pair Tm difference, up to" value={design.maxTmDifference} onChange={(maxTmDifference) => setDesign({ maxTmDifference })} unit="°C" step={0.5} />
            <Num label="GC from" value={design.gcMin} onChange={(gcMin) => setDesign({ gcMin })} unit="%" />
            <Num label="GC to" value={design.gcMax} onChange={(gcMax) => setDesign({ gcMax })} unit="%" />
            <Num label="Base run, up to" value={design.maxPolyX} onChange={(v) => setDesign({ maxPolyX: Math.max(0, Math.round(v)) })} unit="nt" />
          </div>
          <div className="row wrap" style={{ gap: 14 }}>
            <Num label="Dimer ΔG, not below" value={design.dimerDG} onChange={(dimerDG) => setDesign({ dimerDG })} unit="kcal" step={0.5} help="The strongest allowed dimer of a primer with itself and with its partner: ΔG at 37 °C, kcal/mol" />
            <Num label="3'-dimer ΔG, not below" value={design.endDimerDG} onChange={(endDimerDG) => setDesign({ endDimerDG })} unit="kcal" step={0.5} help="The same for dimers where the 3'-end is paired: the polymerase extends them" />
            <Num label="Shift into the region, up to" value={design.shift} onChange={(v) => setDesign({ shift: Math.max(0, Math.round(v)) })} unit="nt" help="A primer may start a little inside the selection: the product gets shorter, but the primer better" />
            <Switch checked={design.gcClamp} onChange={(gcClamp) => setDesign({ gcClamp })} label="G/C at the 3'-end" />
            <Switch checked={design.avoidHairpins} onChange={(avoidHairpins) => setDesign({ avoidHairpins })} label="No hairpins" title="Drop candidates with a stable hairpin" />
          </div>
          <div className="row">
            <span className="small muted grow">Of all lengths and shifts the pair with the smallest total deviation from the settings is chosen; Tm is calculated under the reaction conditions below.</span>
            <button className="pill sm" onClick={() => { setDesignRaw(defaults.primerDesign); localStorage.removeItem('gc.primerDesign') }}>Reset settings</button>
          </div>
        </Expander>
        {p.issues.length > 0 && <Notes items={p.issues.map((x) => `The best pair does not fit the settings: ${x}`)} />}
        <div className="row" style={{ justifyContent: 'center' }}>
          <button className="pill accent lg" disabled={empty || length < 2 * design.minLength} onClick={designPrimers}><Wand2 size={15} />Design primers</button>
        </div>
      </Card>
      <div className="primer-two">
        <PrimerBlock d={d} title="Forward primer" name="F" value={forward} onChange={setForward} tm={tm} />
        <PrimerBlock d={d} title="Reverse primer" name="R" value={reverse} onChange={setReverse} tm={tm} />
      </div>
      {forward.trim() && reverse.trim() && <PairBlock d={d} forward={forward} reverse={reverse} tm={tm} />}
      <MutagenesisCard d={d} tm={tm} use={(f, r) => { setForward(f); setReverse(r); toast('The pair is placed in the primer fields', 'ok') }} />
      <Card title="Reaction conditions" icon={SlidersHorizontal}>
        <Expander open={p.showConditions} onToggle={() => setP({ showConditions: !p.showConditions })} title={conditionsLine(tm)}>
          <ConditionsEditor />
        </Expander>
      </Card>
      <div className="small muted">Tm uses the nearest-neighbour model (by default SantaLucia &amp; Hicks 2004, salt corrections Owczarzy and von Ahsen; the “As Primer3” mode uses SantaLucia 1998); ΔG uses SantaLucia 1998. Hairpins and dimers: the structure with the lowest ΔG at 37 °C (SantaLucia &amp; Hicks 2004). Annealing: at least 15 bases of the 3'-end; substitutions, insertions and deletions in mutagenic primers are recognised and taken into account in Tm.</div>
    </div>
  )
}

function PrimerBlock({ d, title, name, value, onChange, tm }: { d: Doc; title: string; name: 'F' | 'R'; value: string; onChange: (v: string) => void; tm: TmConditions }) {
  const [a, setA] = useState<PrimerAnswer | null>(null)
  const [open, setOpen] = useState(false)
  useEffect(() => {
    if (!value.trim()) { setA(null); return }
    let live = true
    const t = setTimeout(() => { rpc<PrimerAnswer>('app.primer', [value, d.record, tm]).then((v) => live && setA(v)).catch(() => live && setA(null)) }, 120)
    return () => { live = false; clearTimeout(t) }
  }, [value, d.record, tm])
  const r = a?.report
  const n = d.record.bases.length
  const toMap = async (s: Site) => {
    const f = await addFeature(d.id, 'primer_bind', name, s.strand, '', { start: s.boundStart, end: s.boundEnd <= s.boundStart ? s.boundEnd + n : s.boundEnd })
    if (f && a) updateFeature(d.id, withQualifier(f, 'note', `5'-${a.sequence}-3'${s.mutation ? `; mutagenesis: ${s.mutation}` : ''}`))
  }
  return (
    <Card title={title} icon={name === 'F' ? ArrowRight : ArrowLeft} actions={a?.sequence ? <CopyButton text={a.sequence} /> : undefined}>
      <textarea className="textarea mono" rows={2} placeholder="5'-ACGT…-3'" value={value} onChange={(e) => onChange(e.target.value)} spellCheck={false} />
      {!value.trim() && <div className="small muted">Paste a 5'→3' sequence or design one for the selection.</div>}
      {a && a.sequence.length > 0 && a.sequence.length < 8 && <div className="small muted">The primer is too short: at least 8 nt are needed.</div>}
      {r && a && a.sequence.length >= 8 && (
        <>
          <div className="stats">
            <Stat label="Length" value={r.length} unit="nt" />
            <Stat label="GC" value={fmt(r.gc, 1)} unit="%" />
            <Stat label={r.mismatchShift != null ? 'Tm (with mismatches)' : r.tmFull == null ? 'Tm' : 'Tm (anneals)'} value={r.tm == null ? '—' : fmt(r.tm, 1)} unit={r.tm == null ? undefined : `°C${r.tmRange ? ` (${fmt(r.tmRange[0], 1)}–${fmt(r.tmRange[1], 1)})` : ''}`} />
            {r.tmFull != null && <Stat label={r.mismatchShift != null ? 'Tm (after the mutation)' : 'Tm (whole)'} value={fmt(r.tmFull, 1)} unit="°C" />}
            <Stat label="Self-dimer ΔG₃₇" value={r.selfDimer ? fmt(r.selfDimer.dG37, 1) : 'no'} unit={r.selfDimer ? 'kcal/mol' : undefined} />
            <Stat label="Dimer with the 3'-end" value={r.selfDimerEnd ? fmt(r.selfDimerEnd.dG37, 1) : 'no'} unit={r.selfDimerEnd ? 'kcal/mol' : undefined} />
            <Stat label="ΔG 3'-end" value={r.endStability == null ? '—' : `−${fmt(r.endStability, 2)}`} unit={r.endStability == null ? undefined : 'kcal/mol'} />
            <Stat label="Mass" value={fmt(r.mw, 1)} unit="g/mol" />
            {tm.hairpins ? <>
              <Stat label="Hairpin ΔG₃₇" value={r.hairpin ? fmt(r.hairpin.dG37, 2) : 'no'} unit={r.hairpin ? 'kcal/mol' : undefined} />
              <Stat label="Hairpin Tm" value={r.hairpin ? fmt(r.hairpin.tm, 1) : '—'} unit={r.hairpin ? '°C' : undefined} />
              <Stat label="Stem / loop" value={r.hairpin ? `${r.hairpin.stem} / ${r.hairpin.loop}` : '—'} unit={r.hairpin ? 'bp / nt' : undefined} />
              <Stat label="3'-end" value={r.hairpin && (r.hairpin as any).blocks3End ? 'in a stem' : 'free'} />
            </> : <Stat label="Hairpin" value="not searched" help="Hairpin search is off in the reaction conditions (the “Hairpins” switch)." />}
          </div>
          {(r.selfDimer || r.hairpin) && (
            <Expander open={open} onToggle={() => setOpen(!open)} title="Structures: hairpin and dimers">
              <StructureDiagrams bases={a.sequence} hairpin={r.hairpin} selfDimer={r.selfDimer} selfDimerEnd={r.selfDimerEnd} />
            </Expander>
          )}
          <div className="col" style={{ gap: 4 }}>
            {a.sites.length === 0 ? <div className="small muted">Does not anneal to this sequence (at least 15 nt of the 3'-end are needed).</div> : (
              <>
                <div className="small bold">Binding sites: {a.sites.length}</div>
                {a.sites.slice(0, 8).map((s, i) => (
                  <div key={i} className="frag-row">
                    <span className="num small">{s.strand > 0 ? '→' : '←'} {rangeText(s.boundStart, s.boundEnd, n)}</span>
                    <span className="grow small">
                      <span className="muted">anneals {s.bound} nt{a.sequence.length > s.bound ? `, tail ${a.sequence.length - s.bound}` : ''}</span>
                      {s.mutation && <div className="warm-text">mutagenesis: {s.mutation}</div>}
                    </span>
                    <button className="pill sm" onClick={() => setSel({ start: s.boundStart, end: s.boundEnd <= s.boundStart ? s.boundEnd + n : s.boundEnd })}>Select</button>
                    <button className="pill sm" title="Add a primer_bind feature" onClick={() => toMap(s)}>To the map</button>
                  </div>
                ))}
              </>
            )}
          </div>
          <Notes items={a.warnings} />
        </>
      )}
    </Card>
  )
}

function PairBlock({ d, forward, reverse, tm }: { d: Doc; forward: string; reverse: string; tm: TmConditions }) {
  const [a, setA] = useState<PairAnswer | null>(null)
  const [open, setOpen] = useState(false)
  const [style, setStyle] = useStructureStyle()
  const [clean, setClean] = useState<[string, string]>(['', ''])
  useEffect(() => {
    let live = true
    const t = setTimeout(() => {
      Promise.all([rpc<PairAnswer>('app.pcr', [forward, reverse, d.record, tm]), rpc<string>('dna.clean', [forward]), rpc<string>('dna.clean', [reverse])])
        .then(([v, f, r]) => { if (live) { setA(v); setClean([f, r]) } }).catch(() => live && setA(null))
    }, 150)
    return () => { live = false; clearTimeout(t) }
  }, [forward, reverse, d.record, tm])
  if (!a) return null
  const { any, end } = a.dimer
  const dTm = a.tmForward != null && a.tmReverse != null ? Math.abs(a.tmForward - a.tmReverse) : null
  const complementary = any && any.pairs.length * 5 >= Math.min(a.forwardLength, a.reverseLength) * 4
  const shown = end ?? any
  return (
    <Card result title="Pair and PCR product" icon={BadgeCheck}>
      <div className="stats">
        <Stat label="Pair dimer ΔG₃₇" value={any ? fmt(any.dG37, 1) : 'no'} unit={any ? 'kcal/mol' : undefined} />
        <Stat label="Dimer with the 3'-end" value={end ? fmt(end.dG37, 1) : 'no'} unit={end ? 'kcal/mol' : undefined} />
        {dTm != null && <Stat label="ΔTm" value={fmt(dTm, 1)} unit="°C" tone={dTm > 5 ? 'warn' : undefined} />}
      </div>
      {complementary ? <div className="small muted">The primers are complementary to each other ({any!.pairs.length} pairs): this is how whole-plasmid mutagenesis with a pair of overlapping primers works.</div>
        : end && end.dG37 < END_DIMER_LIMIT ? <Notes items={[`pair dimer with the 3'-end: ${end.pairs.length} pairs, ΔG ${fmt(end.dG37, 1)} kcal/mol, risk of primer dimers`]} />
        : any && any.dG37 < DIMER_LIMIT ? <Notes items={[`pair dimer: ${any.pairs.length} pairs, ΔG ${fmt(any.dG37, 1)} kcal/mol`]} /> : null}
      {shown && (
        <Expander open={open} onToggle={() => setOpen(!open)} title="Pair dimer structure">
          <div><StylePicker value={style} onChange={setStyle} /></div>
          <DimerDiagram dimer={shown} first={clean[0]} second={clean[1]} caption="forward on top, reverse below" style={style} />
        </Expander>
      )}
      {dTm != null && dTm > 5 && <Notes items={['Tm of the primers differ by more than 5 °C']} />}
      {a.products.length === 0 ? <div className="muted">No product: the forward primer must anneal to the top strand and the reverse one to the bottom strand downstream.</div>
        : a.products.map((p) => <Amplicon key={p.id} d={d} p={p} forward={forward} reverse={reverse} />)}
    </Card>
  )
}

function Amplicon({ d, p, forward, reverse }: { d: Doc; p: ProductRow; forward: string; reverse: string }) {
  const n = d.record.bases.length
  const P = p.product
  const deg = (v: number | null) => (v == null ? 'unknown' : `${fmt(v, 1)} °C`)
  const dTm = p.forwardTm != null && p.reverseTm != null ? Math.abs(p.forwardTm - p.reverseTm) : null
  const fw = Math.min(100, Math.max(1.5, (100 * p.forwardLength) / Math.max(p.length, 1)))
  const rw = Math.max(0, Math.min(100 - fw, Math.max(1.5, (100 * p.reverseLength) / Math.max(p.length, 1))))
  const make = async (method: string, label: string) => {
    try {
      const rec = await rpc<SeqRecord | null>(method, method === 'app.pcrCircle' ? [d.record, P] : [d.record, P, forward, reverse], label)
      if (rec) await createSequence(rec, rec.name)
    } catch (e) { fail(e) }
  }
  return (
    <div className="amplicon">
      <div className="row wrap">
        <Ruler size={14} className="success-text" /><b>Amplicon</b>
        <Chip tone="accent">{d.record.name} {rangeText(P.forward.start, P.reverse.end, n)}</Chip>
        {P.wholeCircle && <Chip tone="warn">around the whole plasmid</Chip>}
        {P.swapped && <Chip tone="warn">the primers are swapped</Chip>}
      </div>
      <div className="stats">
        <Stat label="Product length" value={fmtInt(p.length)} unit="bp" />
        <Stat label="GC products" value={fmt(p.gc, 1)} unit="%" />
        <Stat label={`Tm of F annealing · ${P.forward.annealed} nt`} value={deg(p.forwardTm)} />
        <Stat label={`Tm of R annealing · ${P.reverse.annealed} nt`} value={deg(p.reverseTm)} />
        <Stat label="ΔTm binding sites" value={deg(dTm)} />
      </div>
      <div>
        <div className="amp-bar" title={`Product ${fmtInt(p.length)} bp; template region ${rangeText(P.forward.start, P.reverse.end, n)}`}>
          <span className="f" style={{ width: `${fw}%` }} title={`Forward primer: ${p.forwardPrimer} nt, annealing ${rangeText(P.forward.boundStart, P.forward.boundEnd, n)}${P.forwardTail > 0 ? `, 5'-tail ${P.forwardTail} nt outside the template` : ''}`} />
          <span className="r" style={{ width: `${rw}%` }} title={`Reverse primer: ${p.reversePrimer} nt, annealing ${rangeText(P.reverse.boundStart, P.reverse.boundEnd, n)}${P.reverseTail > 0 ? `, 5'-tail ${P.reverseTail} nt outside the template` : ''}`} />
        </div>
        <div className="row tiny" style={{ gap: 12, marginTop: 4 }}>
          <span className="accent-text">→ forward {p.forwardPrimer} nt</span><span className="warm-text">← reverse {p.reversePrimer} nt</span><span className="muted">template between them</span>
        </div>
      </div>
      <div className="row wrap" style={{ justifyContent: 'flex-end' }}>
        <button className="pill sm" title="Product sequence 5'→3'" onClick={async () => { if (await copyText(p.sequence)) toast('Product copied', 'ok') }}><Copy size={13} />Copy product</button>
        {p.canCircle && <button className="pill sm" title="The product is closed into a ring: the original plasmid with the changes the primers bring. Features are kept." onClick={() => make('app.pcrCircle', 'Closing the product into a ring')}>Create plasmid</button>}
        <button className="pill sm" onClick={() => setSel({ start: P.forward.start, end: P.reverse.end <= P.forward.start ? P.reverse.end + n : P.reverse.end })}>Select</button>
        <button className="pill sm accent" title="A new .gb sequence: the product with the primers and the template’s features" onClick={() => make('app.pcrRecord', 'Building the product')}>Create product file</button>
      </div>
    </div>
  )
}

// MARK: Mutagenesis

const SCHEMES = ['Overlapping (QuikChange)', 'Back to back (inverse PCR)']
const AMINO: [string, string][] = [['A', 'alanine'], ['R', 'arginine'], ['N', 'asparagine'], ['D', 'aspartate'], ['C', 'cysteine'], ['Q', 'glutamine'], ['E', 'glutamate'], ['G', 'glycine'], ['H', 'histidine'], ['I', 'isoleucine'],
  ['L', 'leucine'], ['K', 'lysine'], ['M', 'methionine'], ['F', 'phenylalanine'], ['P', 'proline'], ['S', 'serine'], ['T', 'threonine'], ['W', 'tryptophan'], ['Y', 'tyrosine'], ['V', 'valine'], ['*', 'stop']]
type EditKind = 'substitution' | 'insertion' | 'deletion' | 'codon'
interface MutAnswer {
  edit: unknown | null; label: string | null; aminoChange: { from: string; to: string } | null
  pair: { forward: string; reverse: string; forwardTm: number | null; reverseTm: number | null; mutantTm: number | null; leftArm: number; rightArm: number; warnings: string[] } | null
}

function MutagenesisCard({ d, tm, use }: { d: Doc; tm: TmConditions; use: (f: string, r: string) => void }) {
  const [p, setP] = usePanel(d.id, 'mutagenesis', () => ({ kind: 'substitution' as EditKind, position: 1, bases: '', remove: 3, amino: 'A' }))
  const [scheme, setSchemeRaw] = useState(() => { const v = stored('gc.mutScheme'); return v && SCHEMES.includes(v) ? v : SCHEMES[0] })
  const [targetTm, setTargetRaw] = useState(() => Number(stored('gc.mutTm')) || 60)
  const [a, setA] = useState<MutAnswer | null>(null)
  useEffect(() => {
    let live = true
    const t = setTimeout(() => {
      rpc<MutAnswer>('app.mutagenesis', [d.record, { kind: p.kind, position: Math.max(0, p.position - 1), bases: p.bases, remove: p.remove, amino: p.amino }, scheme, targetTm, tm])
        .then((v) => live && setA(v)).catch(() => live && setA(null))
    }, 150)
    return () => { live = false; clearTimeout(t) }
  }, [d.record, p.kind, p.position, p.bases, p.remove, p.amino, scheme, targetTm, tm])
  const takeSelection = () => {
    if (!d.sel) return
    const len = d.sel.end - d.sel.start
    const patch: Partial<typeof p> = { position: d.sel.start + 1 }
    if (len > 0) patch.remove = len
    if (p.kind === 'substitution' && len > 0 && len <= 24) patch.bases = selectedBases(d)
    setP(patch)
  }
  const mutant = async () => {
    if (!a?.edit) return
    try { const rec = await rpc<SeqRecord>('app.mutant', [d.record, a.edit, p.position], 'Making the edit'); await createSequence(rec, rec.name) } catch (e) { fail(e) }
  }
  return (
    <Card title="Mutagenesis: primers for an edit" icon={Pencil}>
      <div className="small muted">Specify what to change in the molecule: GCLab will design a pair of primers that make the change.</div>
      <div><Segmented value={p.kind} onChange={(kind) => setP({ kind })} items={[{ id: 'substitution', label: 'Replacement' }, { id: 'insertion', label: 'Insertion' }, { id: 'deletion', label: 'Deletion' }, { id: 'codon', label: 'Codon' }]} /></div>
      <div className="row wrap" style={{ gap: 14 }}>
        <Num label={p.kind === 'insertion' ? 'Insert before' : 'Position'} value={p.position} onChange={(v) => setP({ position: Math.max(1, Math.round(v)) })} unit="bp" min={1} width={80} />
        {(p.kind === 'substitution' || p.kind === 'insertion') && <span className="numline"><span className="muted">{p.kind === 'substitution' ? 'Put' : 'Insertion'}</span><input className="input mono" style={{ width: 170 }} placeholder="ACGT" value={p.bases} onChange={(e) => setP({ bases: e.target.value })} /></span>}
        {p.kind === 'deletion' && <Num label="Delete" value={p.remove} onChange={(v) => setP({ remove: Math.max(0, Math.round(v)) })} unit="bp" min={0} />}
        {p.kind === 'codon' && <span className="numline"><span className="muted">Amino acid</span><Select value={p.amino} onChange={(amino) => setP({ amino })} items={AMINO.map(([k, v]) => ({ id: k, label: `${k} — ${v}` }))} width={190} /></span>}
        <button className="pill sm" disabled={!d.sel} title="Set the position (and length) from the selected region" onClick={takeSelection}>Take from the selection</button>
      </div>
      <div className="row wrap" style={{ gap: 14 }}>
        <span className="numline"><span className="muted">Scheme</span><Select value={scheme} onChange={(v) => { setSchemeRaw(v); localStorage.setItem('gc.mutScheme', v) }} items={SCHEMES.map((s) => ({ id: s, label: s }))} /></span>
        <Num label="Tm annealing" value={targetTm} onChange={(v) => { setTargetRaw(v); localStorage.setItem('gc.mutTm', String(v)) }} unit="°C" step={0.5} />
      </div>
      <div className="small muted">{scheme === SCHEMES[0]
        ? 'Overlapping: both primers carry the edit and run towards each other around the circle. Product: the whole plasmid; the template is removed with DpnI.'
        : 'Back to back: the primers run apart from the edit site; product: the whole plasmid; the ends are phosphorylated and ligated.'}</div>
      {a && !a.edit && <div className="small muted">{p.kind === 'deletion' ? 'Enter how many bases to delete.' : 'Enter which bases to put in.'}</div>}
      {!!a?.edit && !a.pair && <Notes items={['could not design the arms: the edit is too close to the end of a linear molecule or the molecule is short']} />}
      {!!a?.edit && a.pair && (
        <>
          <div className="row wrap" style={{ gap: 14 }}>
            <Chip tone="warn">{a.label}</Chip>
            {a.aminoChange && <Chip>{a.aminoChange.from} → {a.aminoChange.to}</Chip>}
            <span className="small"><span className="muted">Arms</span> <b>{a.pair.leftArm} / {a.pair.rightArm} nt</b></span>
            <span className="small"><span className="muted">Tm annealing</span> <b>{a.pair.forwardTm == null ? '—' : `${fmt(a.pair.forwardTm, 1)} °C`}</b></span>
            {a.pair.mutantTm != null && <span className="small"><span className="muted">Tm after the edit</span> <b>{fmt(a.pair.mutantTm, 1)} °C</b></span>}
          </div>
          {([['Direct', a.pair.forward], ['Reverse', a.pair.reverse]] as const).map(([title, seq]) => (
            <div key={title} className="col" style={{ gap: 3 }}>
              <div className="row"><b className="small">{title}</b><span className="tiny muted">{seq.length} nt</span><span className="grow" /><CopyButton text={seq} /></div>
              <div className="seqbox">5'-{seq}-3'</div>
            </div>
          ))}
          <Notes items={a.pair.warnings} />
          <div className="row wrap">
            <button className="pill accent" title="Put the pair into the fields above: hairpins, dimers and binding sites are shown there" onClick={() => use(a.pair!.forward, a.pair!.reverse)}>Use as primers</button>
            <button className="pill" title="A new file with the edit made: features are shifted" onClick={mutant}>Create the edited molecule</button>
          </div>
        </>
      )}
    </Card>
  )
}

// MARK: qPCR

interface Oligo { start: number; end: number; strand: number; gc: number; tm: number; issues: string[]; sequence: number[] | string }
interface Assay { amplicon: number[] | string; forward: Oligo; reverse: Oligo; probe: Oligo | null; notes: string[]; penalty: number; productCount: number; productStart: number; productEnd: number; productLength: number; productLengths: number[]; tmDifference: number }
const MODES = ['With a probe (TaqMan)', 'Without a probe (SYBR Green)']

function QpcrPanel({ d }: { d: Doc }) {
  const defaults = useApp((s) => s.defaults)!
  const tm = useApp((s) => s.tm)!
  const [p, setP] = usePanel(d.id, 'qpcr', () => ({ settings: structuredClone(defaults.qpcr) as any, region: 'selection' as 'selection' | 'whole', assays: null as Assay[] | null, picked: 0, notice: null as string | null, show: false }))
  const { busy, error, run } = useRun()
  const s = p.settings
  const set = (patch: any) => setP({ settings: { ...s, ...patch } })
  const setPrimers = (patch: any) => set({ primers: { ...s.primers, ...patch } })
  const setProbe = (patch: any) => set({ probe: { ...s.probe, ...patch } })
  const n = d.record.bases.length
  const go = () => run(async () => {
    const settings = { ...s, conditions: tm, productLength: [Math.min(s.productLength[0], s.productLength[1]), Math.max(s.productLength[0], s.productLength[1])] }
    if (p.region === 'selection') {
      const sel = selCore(d)
      if (!sel || sel.start === sel.end) { setP({ notice: 'For the “Selection” target, select a region on the map.', assays: null }); return }
      setP({ notice: null, picked: 0, assays: await rpc<Assay[]>('qpcr.assaysIn', [d.record, sel.start, sel.end, settings], 'Designing a qPCR assay') })
    } else {
      setP({ notice: null, picked: 0, assays: await rpc<Assay[]>('qpcr.assays', [d.record, settings], 'Designing a qPCR assay') })
    }
  })
  const pick = (a: Assay, i: number) => { setP({ picked: i }); setSel({ start: a.productStart, end: a.productEnd <= a.productStart ? a.productEnd + n : a.productEnd }) }
  const oligo = (label: string, o: Oligo) => (
    <div className="frag-row">
      <b style={{ width: 70 }}>{label}</b>
      <span className="mono small grow selectable" style={{ overflowWrap: 'anywhere' }}>{text(o.sequence)}</span>
      <span className="small muted num">{text(o.sequence).length} nt · Tm {fmt(o.tm, 1)} °C · GC {fmt(o.gc, 0)}% · {rangeText(o.start, o.end, n)}</span>
      <CopyButton text={text(o.sequence)} />
    </div>
  )
  return (
    <div className="tool">
      <Card title="qPCR assay" icon={FlaskConical} actions={<button className="pill accent sm" disabled={busy || !n} onClick={go}>Find</button>}>
        <div className="row wrap" style={{ gap: 12 }}>
          <span className="numline"><span className="muted">Mode</span><Select value={s.mode} onChange={(mode) => set({ mode })} items={MODES.map((m) => ({ id: m, label: m }))} /></span>
          <span className="numline"><span className="muted">Target</span><Segmented value={p.region} onChange={(region) => setP({ region })} items={[{ id: 'selection', label: 'Selection' }, { id: 'whole', label: 'Whole molecule' }]} /></span>
          <Chip tone="accent">product {Math.min(s.productLength[0], s.productLength[1])}–{Math.max(s.productLength[0], s.productLength[1])} bp</Chip>
          <button className="pill sm" onClick={() => setP({ show: !p.show })}><SlidersHorizontal size={13} />Settings</button>
          {p.assays && p.assays.length > 0 && <Chip tone="accent">{plural(p.assays.length, 'option', 'options', 'options')}</Chip>}
        </div>
        {p.show && (
          <div className="col" style={{ gap: 10 }}>
            <div className="row wrap" style={{ gap: 14 }}>
              <b className="small">Product length</b>
              <Num label="from" value={s.productLength[0]} onChange={(v) => set({ productLength: [Math.round(v), s.productLength[1]] })} unit="bp" step={5} min={40} max={1000} />
              <Num label="to" value={s.productLength[1]} onChange={(v) => set({ productLength: [s.productLength[0], Math.round(v)] })} unit="bp" step={5} min={40} max={1000} />
              <Num label="Show options" value={s.limit} onChange={(v) => set({ limit: Math.max(1, Math.min(50, Math.round(v))) })} min={1} max={50} />
            </div>
            <div className="row wrap" style={{ gap: 14 }}>
              <b className="small">Primers</b>
              <Num label="length from" value={s.primers.minLength} onChange={(v) => setPrimers({ minLength: Math.round(v) })} unit="nt" min={10} max={40} />
              <Num label="to" value={s.primers.maxLength} onChange={(v) => setPrimers({ maxLength: Math.round(v) })} unit="nt" min={10} max={40} />
              <Num label="Target Tm" value={s.primers.targetTm} onChange={(targetTm) => setPrimers({ targetTm })} unit="°C" step={0.5} />
              <Num label="Tm tolerance" value={s.primers.tmTolerance} onChange={(tmTolerance) => setPrimers({ tmTolerance })} unit="°C" step={0.5} />
              <Num label="Pair Tm difference" value={s.primers.maxTmDifference} onChange={(maxTmDifference) => setPrimers({ maxTmDifference })} unit="°C" step={0.5} />
              <Num label="GC from" value={s.primers.gcMin} onChange={(gcMin) => setPrimers({ gcMin })} unit="%" />
              <Num label="to" value={s.primers.gcMax} onChange={(gcMax) => setPrimers({ gcMax })} unit="%" />
            </div>
            {s.mode === MODES[0] && (
              <div className="row wrap" style={{ gap: 14 }}>
                <b className="small">TaqMan probe</b>
                <Num label="length from" value={s.probe.minLength} onChange={(v) => setProbe({ minLength: Math.round(v) })} unit="nt" min={10} max={40} />
                <Num label="to" value={s.probe.maxLength} onChange={(v) => setProbe({ maxLength: Math.round(v) })} unit="nt" min={10} max={40} />
                <Num label="Tm above the primers by, from" value={s.probe.tmAboveMin} onChange={(tmAboveMin) => setProbe({ tmAboveMin })} unit="°C" step={0.5} />
                <Num label="to" value={s.probe.tmAboveMax} onChange={(tmAboveMax) => setProbe({ tmAboveMax })} unit="°C" step={0.5} />
                <Num label="GC from" value={s.probe.gcMin} onChange={(gcMin) => setProbe({ gcMin })} unit="%" />
                <Num label="to" value={s.probe.gcMax} onChange={(gcMax) => setProbe({ gcMax })} unit="%" />
              </div>
            )}
            <div className="row">
              <span className="small muted grow">Option penalty: a transparent sum by the primer design rules (about 1 point per 1 °C of Tm deviation). It is a way to order the options, not a prediction of efficiency.<Help>Tm is calculated under the reaction conditions from the calculation settings.</Help></span>
              <button className="pill sm" onClick={() => setP({ settings: structuredClone(defaults.qpcr) })}>Reset</button>
            </div>
          </div>
        )}
        <Notes items={[p.notice]} />
        <ErrorNote error={error} />
      </Card>
      {busy ? <Wait text="Designing a qPCR assay" /> : !p.assays ? (p.notice ? null : <Empty icon={FlaskConical} title="No assay designed yet" text="Choose the mode and target, then “Find”. The uniqueness of the product is checked over the whole molecule." />)
        : p.assays.length === 0 ? <Empty icon={FlaskConical} title="No options" text="Widen the product length window or relax the requirements for the primers and probe." />
        : p.assays.map((a, i) => {
          const remarks = [...a.forward.issues.map((x) => `forward: ${x}`), ...a.reverse.issues.map((x) => `reverse: ${x}`), ...(a.probe?.issues ?? []).map((x) => `probe: ${x}`), ...a.notes.filter((x) => !x.includes('product'))]
          return (
            <div key={i} className={`assay ${p.picked === i ? 'on' : ''}`} onClick={() => pick(a, i)}>
              <div className="row wrap" style={{ gap: 12 }}>
                <b style={{ fontSize: 16 }} className="num">{a.productLength} bp</b>
                {a.productCount === 1 ? <Chip tone="ok">single product</Chip> : <span className="notes warn">The pair gives {plural(a.productCount, 'product', 'products', 'products')} on the molecule: {a.productLengths.join(', ')} bp. The signal will not come only from the target.</span>}
                <span className="grow" />
                <button className="pill sm" title="Copy the product sequence" onClick={async (e) => { e.stopPropagation(); if (await copyText(text(a.amplicon))) toast('Amplicon copied', 'ok') }}>Amplicon</button>
                <button className="pill sm" title="Primers and probe on one line" onClick={async (e) => { e.stopPropagation(); if (await copyText([`F ${text(a.forward.sequence)}`, `R ${text(a.reverse.sequence)}`, ...(a.probe ? [`Probe ${text(a.probe.sequence)}`] : [])].join('\t'))) toast('Pair copied', 'ok') }}>Pair for ordering</button>
              </div>
              {oligo('Direct', a.forward)}
              {oligo('Reverse', a.reverse)}
              {a.probe && oligo('Probe', a.probe)}
              <div className="row wrap small" style={{ gap: 16 }}>
                <span><span className="muted">Product</span> <b>{rangeText(a.productStart, a.productEnd, n)}</b></span>
                <span><span className="muted">ΔTm of the pair</span> <b>{fmt(a.tmDifference, 1)} °C</b></span>
                <span><span className="muted">Penalty</span> <b>{fmt(a.penalty, 1)}</b> <span className="muted">(our sum, not efficiency)</span></span>
              </div>
              <Notes items={remarks} />
            </div>
          )
        })}
    </div>
  )
}
