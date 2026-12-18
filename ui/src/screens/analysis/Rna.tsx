// RNA folding tab: the secondary structure of a region or of the whole molecule at 37 °C. Computed by the core (Turner
// 2004 for RNA, SantaLucia 2004 for DNA); there are no pseudoknots. Here: the choice of parameter set, the optimal and
// the suboptimal structures, the arc diagram and the dot-bracket notation.

import { Fragment } from 'react'
import { Activity, Copy, SlidersHorizontal, Waves } from 'lucide-react'
import { rpc } from '../../lib/api'
import { setSel, useApp, usePanel, type Doc } from '../../lib/store'
import { fmt, fmtInt, plural } from '../../lib/seq'
import { Card, Chip, Empty, Field, Notes, Num, Segmented, Select, Stat, Switch, Wait } from '../../components/ui'
import { CopyButton, ErrorNote, Expander, selCore, useRun } from '../../components/tools'
import { conditionsLine } from '../../components/conditions'
import { foldMemoryText, structureShape, type BasePair } from '../../lib/analysis'

interface Structure { dG37: number; dotBracket: string; pairs: BasePair[] }
interface Folded { alphabet: string; caveats: string[]; length: number; mfe: Structure; parameterSet: string; suboptimal: Structure[]; suboptimalTruncated: boolean }
type Outcome =
  | { folded: { _0: Folded } }
  | { tooLong: { length: number; limit: number } }
  | { cancelled: Record<string, never> }
  | { alphabetMismatch: Record<string, never> }
  | { invalidParameters: { reason?: string } }

type ParamChoice = 'rna' | 'dna' | 'dnaBranched'
const PARAMS: { id: ParamChoice; label: string }[] = [
  { id: 'rna', label: 'RNA, Turner 2004' },
  { id: 'dna', label: 'DNA, SantaLucia 2004' },
  { id: 'dnaBranched', label: 'DNA with Turner multiloops' },
]

const memory = (length: number) => foldMemoryText(length, fmt)

export function RnaPanel({ d }: { d: Doc }) {
  const tm = useApp((s) => s.tm)!
  const sel = selCore(d)
  const [p, setP] = usePanel(d.id, 'rna', () => ({
    source: 'molecule' as 'molecule' | 'selection', params: 'rna' as ParamChoice, maxLength: 1000, maxSuboptimal: 100,
    wantSuboptimal: false, energyWindow: 1, show: false, outcome: null as Outcome | null, shown: null as number | null,
    start: 0, bases: '', asRna: true,
  }))
  const { busy, error, run } = useRun()
  const n = d.record.bases.length
  // The selected stretch, taken through the origin on a circular molecule.
  const selBases = sel ? (sel.end >= sel.start ? d.record.bases.slice(sel.start, sel.end) : d.record.bases.slice(sel.start) + d.record.bases.slice(0, sel.end)) : ''
  const useSelection = p.source === 'selection' && !!sel
  const region = useSelection ? sel! : { start: 0, end: n }
  const bases = useSelection ? selBases : d.record.bases
  const go = () => run(async () => {
    // The DNA tables have no multiloop parameters: without them branching is forbidden. the "DNA with multibranch loops" option
    // lends them from Turner 2004 (closing 9.3, −0.9 per helix, 0 per unpaired base).
    const params = p.params === 'rna'
      ? await rpc<any>('rnafold.turner2004')
      : await rpc<any>('rnafold.dnaSantaLucia2004', [tm, p.params === 'dnaBranched' ? { closing: 9.3, perBranch: -0.9, perUnpaired: 0 } : null])
    const options = { maxLength: p.maxLength, maxSuboptimal: p.wantSuboptimal ? p.maxSuboptimal : 0, energyWindow: p.wantSuboptimal ? p.energyWindow : null }
    const outcome = await rpc<Outcome>('rnafold.fold', [bases, params, options], 'Calculating the fold')
    setP({ outcome, shown: null, start: region.start, bases })
  })
  const folded = p.outcome && 'folded' in p.outcome ? p.outcome.folded._0 : null
  const structure = folded ? (p.shown === null ? folded.mfe : folded.suboptimal[p.shown] ?? folded.mfe) : null
  const shape = structure ? structureShape(structure.pairs) : null
  const letters = (p.asRna ? p.bases.replace(/T/gi, 'U') : p.bases).toUpperCase()
  const pairsTsv = () => (structure
    ? ['First (molecule)\tSecond (molecule)\tFirst (region)\tSecond (region)', ...structure.pairs.map((x) => `${p.start + x.first + 1}\t${p.start + x.second + 1}\t${x.first + 1}\t${x.second + 1}`)].join('\n')
    : '')
  return (
    <div className="tool">
      <Card title="RNA and DNA folding" icon={Waves} actions={<>
        <button className="pill sm" onClick={() => setP({ show: !p.show })}><SlidersHorizontal size={13} />Conditions</button>
        <button className="pill accent sm" disabled={busy || !bases.length} onClick={go}><Waves size={13} />Minimize</button>
      </>}>
        <div className="row wrap">
          <Field label="What to fold">
            <Select<'molecule' | 'selection'> value={p.source} onChange={(source) => setP({ source })} width={260}
              items={[
                { id: 'molecule' as const, label: `whole molecule (${fmtInt(n)} nt)` },
                ...(sel ? [{ id: 'selection' as const, label: `selected region (${fmtInt(selBases.length)} nt)` }] : []),
              ]} />
          </Field>
          <Field label="Parameters"><Select value={p.params} onChange={(params) => setP({ params })} items={PARAMS} width={230} /></Field>
          <span className="grow" />
          <Chip>{fmtInt(bases.length)} nt in the calculation</Chip>
        </div>
        {p.show && (
          <Expander open onToggle={() => setP({ show: false })} title="Calculation conditions">
            <div className="row wrap">
              <Num label="Length limit" value={p.maxLength} onChange={(maxLength) => setP({ maxLength })} unit="nt" step={100} min={10} width={90} />
              <span className="small muted">memory at this length: {memory(p.maxLength)}</span>
            </div>
            <div className="row wrap">
              <Switch checked={p.wantSuboptimal} onChange={(wantSuboptimal) => setP({ wantSuboptimal })} label="Also find suboptimal structures" />
              {p.wantSuboptimal && <Num label="Window above the optimum" value={p.energyWindow} onChange={(energyWindow) => setP({ energyWindow })} unit="kcal/mol" step={0.5} min={0} width={70} />}
              {p.wantSuboptimal && <Num label="At most structures" value={p.maxSuboptimal} onChange={(maxSuboptimal) => setP({ maxSuboptimal })} step={10} min={1} width={70} />}
            </div>
            <div className="tiny muted">
              Time grows as the cube of the length, memory as the square (24 bytes per pair of positions). The number of structures in the window grows with the window
              and the length exponentially: with a wide window the list is an arbitrary part of the window’s structures.
              DNA conditions come from the shared Tm settings ({conditionsLine(tm)}); of these only the monovalent cation correction is used.
            </div>
          </Expander>
        )}
        <ErrorNote error={error} />
        {busy && <Wait text="Calculating the fold" inline />}
      </Card>
      {!p.outcome && !busy && <Empty icon={Waves} title="No fold yet" text="Click “Fold”: the core finds the structure with the lowest free energy at 37 °C, branched ones included; pseudoknots are not considered." />}
      {p.outcome && 'tooLong' in p.outcome && (
        <Card title="Too long" icon={Activity}>
          <div className="small">
            Length {fmtInt(p.outcome.tooLong.length)} nt is above the limit {fmtInt(p.outcome.tooLong.limit)} nt.
            Such a length would need {memory(p.outcome.tooLong.length)} of working memory, and time grows as the cube of the length.
            Raise the limit in “Conditions” or select a smaller region.
          </div>
        </Card>
      )}
      {p.outcome && 'alphabetMismatch' in p.outcome && <Notes items={['the sequence has letters that are not in the chosen parameter set']} tone="bad" />}
      {p.outcome && 'invalidParameters' in p.outcome && <Notes items={[`the parameter set failed the check: ${p.outcome.invalidParameters.reason ?? 'no reason given'}`]} tone="bad" />}
      {p.outcome && 'cancelled' in p.outcome && <Notes items={['calculation interrupted — no result']} />}
      {folded && structure && shape && (
        <>
          <Card title="What was used" icon={Activity}>
            <div className="small bold selectable">{folded.parameterSet}</div>
            <div className="stats">
              <Stat label="Alphabet" value={folded.alphabet} />
              <Stat label="Length" value={fmtInt(folded.length)} unit="nt" />
              <Stat label="Working memory" value={memory(folded.length)} />
            </div>
            {folded.caveats.length === 0
              ? <div className="tiny muted">The set is complete: it has no caveats.</div>
              : <>
                <div className="tiny muted">What is approximate in the calculation (the set’s own caveats); the result may differ from other programs’ numbers:</div>
                <Notes items={folded.caveats} tone="muted" />
              </>}
            <div className="tiny muted">Temperature 37 °C only, pseudoknots are not considered. The fold is calculated for one strand as written; T and U are equivalent for the parameters.</div>
          </Card>
          <Card title={p.shown === null ? 'Optimal structure' : `Suboptimal structure no. ${p.shown + 1}`} icon={Waves} result actions={<>
            <CopyButton text={structure.dotBracket} title="Dot-bracket notation" label="Brackets" />
            <CopyButton text={pairsTsv()} title="Pair table" label="Pairs" />
            <Switch checked={p.asRna} onChange={(asRna) => setP({ asRna })} label="U instead of T" />
          </>}>
            <div className="stats">
              <Stat label="ΔG₃₇" value={fmt(structure.dG37, 1)} unit="kcal/mol" tone={structure.dG37 < 0 ? 'warn' : undefined} />
              <Stat label="Pairs" value={fmtInt(structure.pairs.length)} help={folded.length > 0 ? `${fmt((structure.pairs.length * 2 / folded.length) * 100, 0)} % bases` : undefined} />
              <Stat label="Helices" value={fmtInt(shape.helices)} help={shape.longestHelix > 0 ? `longest ${shape.longestHelix} pairs` : undefined} />
              <Stat label="Hairpin loops" value={fmtInt(shape.hairpins)} />
              <Stat label="Branches" value={shape.branching ? 'yes' : 'no'} />
            </div>
            {structure.pairs.length === 0
              ? <div className="small muted">No pairs: the most stable fold is the unfolded chain, ΔG₃₇ = 0.</div>
              : <>
                <Arcs pairs={structure.pairs} length={folded.length} />
                <DotBracket bases={letters} dotBracket={structure.dotBracket} offset={p.start} modulus={n} />
                <div className="row wrap">
                  <button className="pill sm" onClick={() => setSel({ start: p.start, end: Math.min(p.start + folded.length, n) })}>Select the region</button>
                  <span className="tiny muted">Row labels are in molecule coordinates: the region starts at {fmtInt(p.start + 1)}.</span>
                </div>
              </>}
          </Card>
          {folded.suboptimal.length > 0 && (
            <Card title={`Structures in the energy window: ${fmtInt(folded.suboptimal.length)}`} icon={Copy}>
              <div className="small muted">
                All folds with ΔG₃₇ not above the optimum plus the window, by increasing energy. A difference of a few tenths of a kcal/mol is smaller than
                the table precision (0.1) and the model error: such structures should be considered equal.
              </div>
              {folded.suboptimalTruncated && <Notes items={[`the list is cut at the limit of ${folded.suboptimal.length} ${plural(folded.suboptimal.length, 'structure', 'structures', 'structures').split(' ')[1]}: the window holds more`]} />}
              <Segmented value={p.shown === null ? 'mfe' : String(p.shown)} onChange={(v) => setP({ shown: v === 'mfe' ? null : Number(v) })}
                items={[{ id: 'mfe', label: `optimum ${fmt(folded.mfe.dG37, 1)}` }, ...folded.suboptimal.slice(0, 12).map((x, i) => ({ id: String(i), label: `№${i + 1} ${fmt(x.dG37, 1)}` }))]} />
              {folded.suboptimal.length > 12 && (
                <Field label="Others">
                  <Select value={p.shown === null ? '' : String(p.shown)} onChange={(v) => setP({ shown: v === '' ? null : Number(v) })} width={220}
                    items={[{ id: '', label: 'optimal' }, ...folded.suboptimal.map((x, i) => ({ id: String(i), label: `№${i + 1} · ${fmt(x.dG37, 1)} kcal/mol · ${x.pairs.length} pairs` }))]} />
                </Field>
              )}
            </Card>
          )}
        </>
      )}
    </div>
  )
}

/** Pairs as arcs over the strand: a quick look at helices and how they nest. */
function Arcs({ pairs, length }: { pairs: BasePair[]; length: number }) {
  const W = 980, H = 150, L = 10, R = 10
  const x = (i: number) => L + ((W - L - R) * i) / Math.max(length - 1, 1)
  const base = H - 18
  const maxSpan = Math.max(...pairs.map((p) => p.second - p.first), 1)
  return (
    <svg className="chart" viewBox={`0 0 ${W} ${H}`} role="img">
      <line x1={L} x2={W - R} y1={base} y2={base} stroke="var(--line)" strokeWidth={2} />
      {pairs.map((p, i) => {
        const a = x(p.first), b = x(p.second)
        const h = (base - 8) * ((p.second - p.first) / maxSpan)
        return <path key={i} d={`M${a.toFixed(1)},${base} Q${((a + b) / 2).toFixed(1)},${(base - h * 1.4).toFixed(1)} ${b.toFixed(1)},${base}`} fill="none" stroke="var(--accent)" strokeWidth={0.9} opacity={0.75} />
      })}
      <text className="chart-text" x={L} y={H - 4} fontSize="10">1</text>
      <text className="chart-text" x={W - R} y={H - 4} fontSize="10" textAnchor="end">{fmtInt(length)}</text>
    </svg>
  )
}

/** The sequence with brackets under it, 60 letters to a line, numbered in the molecule's coordinates. */
function DotBracket({ bases, dotBracket, offset, modulus }: { bases: string; dotBracket: string; offset: number; modulus: number }) {
  const PER = 60
  const lines = Math.ceil(bases.length / PER)
  return (
    <div className="seqbox">
      {Array.from({ length: lines }, (_, i) => {
        const from = i * PER
        const label = modulus > 0 ? ((offset + from) % modulus) + 1 : from + 1
        return (
          <Fragment key={i}>
            <div className="tiny muted">{fmtInt(label)}</div>
            <div>{bases.slice(from, from + PER)}</div>
            <div className="accent-text">{dotBracket.slice(from, from + PER)}</div>
          </Fragment>
        )
      })}
    </div>
  )
}
