// Genes and protein tab: open reading frames, bacterial gene prediction, protein properties and codon optimisation.
// Frames, scores, masses and the rewritten sequence are the core's; this file only lays them out.

import { useEffect, useMemo, useState } from 'react'
import { ArrowLeft, ArrowRight, Atom, BadgeCheck, BarChart3, Copy, Droplet, Info, ListFilter, Scissors, Search, ShieldCheck, SlidersHorizontal, Wand2, Waves } from 'lucide-react'
import { copyText, rpc } from '../lib/api'
import { createSequence, edit, fail, selectedBases, setGroup, setOrf, setSel, setView, toast, useApp, usePanel, type Doc } from '../lib/store'
import type { Feature, Orf, SeqRecord } from '../lib/types'
import { featureLength, featureName, fmt, fmtInt, newId, plural, rangeText, text } from '../lib/seq'
import { Card, Chip, Empty, Notes, Num, Segmented, Select, Stat, Switch, Wait } from '../components/ui'
import { CopyButton, ErrorNote, Expander, GroupBar, recordOf, useCodes, useEnzymes, useOnce, useRun } from '../components/tools'
import { menu } from '../components/dialogs'

type Group = 'orfs' | 'genes' | 'protein' | 'codons'
const GROUPS: { id: Group; label: string }[] = [{ id: 'orfs', label: 'ORF' }, { id: 'genes', label: 'Gene finding' }, { id: 'protein', label: 'Protein properties' }, { id: 'codons', label: 'Codons' }]

export function GenesTab({ d }: { d: Doc }) {
  const group = useApp((s) => (s.groups.genes as Group) ?? 'orfs')
  return (
    <>
      <GroupBar items={GROUPS} value={group} onChange={(g) => setGroup('genes', g)} />
      {group === 'orfs' ? <OrfPanel d={d} /> : group === 'genes' ? <GeneFinderPanel d={d} /> : group === 'protein' ? <ProteinPanel d={d} /> : <CodonPanel d={d} />}
    </>
  )
}

// MARK: Shared pieces

const frameText = (o: Orf) => (o.frame > 0 ? `+${o.frame}` : `${o.frame}`)
function FrameChip({ o }: { o: Orf }) {
  return <Chip tone={o.strand > 0 ? 'accent' : 'warn'}>{o.strand > 0 ? <ArrowRight size={12} /> : <ArrowLeft size={12} />}{frameText(o)}</Chip>
}
const selectOrf = (d: Doc, o: Orf) => setSel({ start: o.start, end: o.end <= o.start ? o.end + d.record.bases.length : o.end })

/** A CDS over a frame: one stretch, or two across the origin; /translation is the core's reading of it. */
async function addCds(d: Doc, o: Orf, prefix: string, code: number, note?: string) {
  const n = d.record.bases.length
  let segments = o.end > o.start ? [{ start: o.start, end: o.end, strand: o.strand }] : [{ start: o.start, end: n, strand: o.strand }, { start: 0, end: o.end, strand: o.strand }]
  if (o.strand < 0) segments = segments.reverse()
  const index = d.record.features.filter((f) => f.type === 'CDS' && featureName(f).startsWith(prefix)).length + 1
  const label = `${prefix.trim()} ${index}`
  const qualifiers = [{ key: 'label', value: label }, { key: 'codon_start', value: '1' }]
  if (code !== 1) qualifiers.push({ key: 'transl_table', value: String(code) })
  if (note) qualifiers.push({ key: 'note', value: note })
  const f: Feature = { id: newId(), type: 'CDS', segments, qualifiers }
  try {
    const tr = await rpc<Record<string, [number, string][]>>('app.translations', [{ ...d.record, features: [f] }])
    const protein = (tr[f.id] ?? []).map((x) => x[1]).filter((a) => a !== '*').join('')
    f.qualifiers = [...qualifiers, { key: 'translation', value: protein }]
    edit(d.id, 'New CDS', { ...d.record, features: [...d.record.features, f] }, undefined, f.id)
    toast(`CDS added: “${label}”`, 'ok')
  } catch (e) { fail(e) }
}

function CodeSelect({ value, onChange, width = 240 }: { value: number; onChange: (v: number) => void; width?: number }) {
  const codes = useCodes()
  const items = codes.length ? codes.map((c) => ({ id: c.id, label: `${c.id}. ${c.name}` })) : [{ id: value, label: String(value) }]
  return <Select value={value} onChange={onChange} items={items} width={width} />
}

// MARK: ORF

function OrfPanel({ d }: { d: Doc }) {
  const orf = useApp((s) => s.orf)!
  const onMap = useApp((s) => s.view.orfs)
  const [picked, setPicked] = useState<string | null>(null)
  const orfs = d.orfs ?? []
  const longest = Math.max(1, ...orfs.map((o) => o.length))
  const set = (patch: Record<string, unknown>) => setOrf({ ...orf, ...patch })
  const n = d.record.bases.length
  return (
    <div className="tool">
      <Card title="Open reading frames" icon={ArrowRight} actions={<Chip tone="accent">{orfs.length} ORF</Chip>}>
        <div className="row wrap" style={{ gap: 14 }}>
          <Num label="At least" value={Math.round(orf.minLength / 3)} onChange={(v) => set({ minLength: Math.max(30, Math.min(6000, Math.round(v) * 3)) })} unit="aa" step={10} min={10} max={2000} />
          <span className="numline"><span className="muted">Code</span><CodeSelect value={orf.code} onChange={(code) => set({ code })} /></span>
          <Switch checked={orf.allowAlternativeStarts} onChange={(allowAlternativeStarts) => set({ allowAlternativeStarts })} label="Alternative starts (GTG, TTG…)" />
          <Switch checked={orf.allowNested} onChange={(allowNested) => set({ allowNested })} label="Nested frames" title="All starts up to one stop codon" />
          <span className="grow" />
          <Switch checked={onMap} onChange={(orfs) => setView({ orfs })} label="On the map" title="Show the frames on the molecule map" />
        </div>
      </Card>
      {d.analyzing && !d.orfs && <Wait text="Finding open reading frames" inline />}
      {!d.analyzing && orfs.length === 0 && <Empty icon={ArrowRight} title="No frames" text="Lower the minimum length or allow alternative starts." />}
      {orfs.map((o) => {
        const id = `${o.strand}|${o.start}|${o.end}`
        return (
          <div key={id} className={`assay ${picked === id ? 'on' : ''}`} style={{ flexDirection: 'row', alignItems: 'center', gap: 12 }} onClick={() => { setPicked(id); selectOrf(d, o) }}>
            <span style={{ width: 64 }}><FrameChip o={o} /></span>
            <div className="col grow" style={{ gap: 4, minWidth: 120 }}>
              <span className="num">{rangeText(o.start, o.end, n)}</span>
              <div style={{ height: 4, borderRadius: 2, width: `${Math.max(1, (o.length / longest) * 100)}%`, background: o.strand > 0 ? 'var(--accent)' : 'var(--warm)', opacity: 0.55 }} />
            </div>
            <Stat label="Length" value={fmtInt(o.length)} unit="bp" />
            <Stat label="Protein" value={fmtInt(Math.floor(o.length / 3) - (orf.includeStop ? 1 : 0))} unit="aa" />
            <button className="pill sm" title="Add a CDS feature with translation" onClick={(e) => { e.stopPropagation(); void addCds(d, o, 'ORF', orf.code) }}>Create CDS</button>
          </div>
        )
      })}
    </div>
  )
}

// MARK: Gene finder

interface RbsSite { start: number; end: number; paired: number; spacer: number; score: number; strand: number }
interface GeneStart { orf: Orf; startCodon: string; coding: number; rbs: number; score: number; site: RbsSite | null }
interface Gene { best: GeneStart; alternatives: GeneStart[]; inTrainingSet: boolean; overlaps: string[] }
interface Model { order: number; trainingORFs: Orf[]; trainingBases: number }
interface ReadyModel { name: string; accession: string; gc: number; value: number; tried: number }
interface Prediction { model: Model; genes: Gene[]; rejected: Gene[]; pretrained?: ReadyModel }
interface Shortfall { moleculeLength: number; trainingORFs: Orf[]; trainingBases: number; requiredBases: number }
interface Outcome { predicted?: { _0: Prediction }; notEnoughData?: { _0: Shortfall } }
const orfId = (o: Orf) => `${o.strand}|${o.start}|${o.end}`
type FinderMode = 'auto' | 'single' | 'pretrained'
const MODES: { id: FinderMode; label: string; title: string }[] = [
  { id: 'auto', label: 'Auto', title: 'Under 100 kb: the ready models; from 100 kb: a model trained on the molecule itself' },
  { id: 'single', label: 'Train on the molecule', title: 'The model is trained on the molecule’s own long frames; a short molecule may have too little data for it' },
  { id: 'pretrained', label: 'Ready models', title: 'Each of 50 models trained in advance on reference genomes of similar G+C scores the molecule; the best-scoring answer is kept' },
]

function GeneFinderPanel({ d }: { d: Doc }) {
  const defaults = useApp((s) => s.defaults)!
  const [p, setP] = usePanel(d.id, 'genes', () => ({
    cfg: structuredClone(defaults.geneFinder) as any, used: structuredClone(defaults.geneFinder) as any, outcome: null as Outcome | null,
    bases: '', circular: false, picked: null as string | null, show: false, rejected: false,
  }))
  const { busy, error, run } = useRun()
  const [since, setSince] = useState(0)
  const cfg = p.cfg
  const used = p.used
  const set = (patch: any) => setP({ cfg: { ...cfg, ...patch } })
  const n = d.record.bases.length
  // The result belongs to the molecule's coordinates: after an edit of the sequence it is no longer shown.
  const fresh = p.outcome && p.bases === d.record.bases && p.circular === d.record.circular
  const prediction = fresh ? p.outcome!.predicted?._0 ?? null : null
  const shortfall = fresh ? p.outcome!.notEnoughData?._0 ?? null : null
  const go = () => run(async () => {
    setSince(Date.now())
    const outcome = await rpc<Outcome>('genes.find', [d.record, cfg])
    setP({ outcome, used: cfg, bases: d.record.bases, circular: d.record.circular, picked: null })
  })
  const place = (o: Orf) => rangeText(o.start, o.end, n) + (o.strand > 0 ? ' (+)' : ' (−)')
  const lookup = useMemo(() => new Map((prediction?.genes ?? []).map((g) => [orfId(g.best.orf), g])), [prediction])
  const copyAll = async () => {
    if (!prediction) return
    const lines = ['№\tStart\tEnd\tStrand\tLength, nt\tStart codon\tScore, bits (not a probability)\tCoding potential, bits\tSD: pairs\tSD: to start, nt\tSD: strength\tOverlaps with']
    prediction.genes.forEach((g, i) => {
      const o = g.best.orf
      const site = g.best.site
      lines.push([
        i + 1, o.start + 1, o.end === 0 ? n : o.end, o.strand > 0 ? '+' : '-', o.length, g.best.startCodon, fmt(g.best.score, 2), fmt(g.best.coding, 2),
        site ? site.paired : '', site ? site.spacer : '', site ? fmt(g.best.rbs, 2) : '', g.overlaps.map((id) => lookup.get(id)).filter(Boolean).map((x) => place(x!.best.orf)).join('; '),
      ].join('\t'))
    })
    if (await copyText(lines.join('\n'))) toast('Gene table copied', 'ok')
  }
  const changed = JSON.stringify(used) !== JSON.stringify(cfg)
  const geneRow = (g: Gene, number: number, accepted: boolean) => {
    const o = g.best.orf
    const id = orfId(o)
    const others = g.overlaps.map((x) => lookup.get(x)).filter(Boolean).map((x) => place(x!.best.orf))
    const site = g.best.site
    return (
      <div key={`${accepted ? 'g' : 'r'}${id}`} className={`assay ${p.picked === id ? 'on' : ''}`} style={{ opacity: accepted ? 1 : 0.75 }} onClick={() => { setP({ picked: id }); selectOrf(d, o) }}>
        <div className="row wrap" style={{ gap: 12 }}>
          <span style={{ width: 64 }}><FrameChip o={o} /></span>
          <div className="col grow" style={{ gap: 3, minWidth: 180 }}>
            <div className="row" style={{ gap: 6 }}>{accepted && <span className="small muted bold">№ {number}</span>}<span className="num">{rangeText(o.start, o.end, n)}</span></div>
            <div className="row wrap" style={{ gap: 6 }}>
              <span className="small muted">{fmtInt(o.length)} nt · {fmtInt(Math.floor(o.length / 3) - 1)} aa · start {g.best.startCodon}</span>
              {g.inTrainingSet && <Chip title={used.leaveOneOut ? 'The frame was in the training set; it was scored by a model trained without it' : 'The frame was in the training set and was scored by a model trained on it: the score is inflated'}>in training</Chip>}
              {!accepted && <Chip tone="warn">below threshold</Chip>}
            </div>
          </div>
          <Stat label="Score, bits" value={fmt(g.best.score, 1)} help="Log-likelihood ratio, not a probability." />
          <Stat label="Coding potential" value={fmt(g.best.coding, 1)} unit="bits" />
          <Stat label="Shine–Dalgarno" value={site ? fmt(g.best.rbs, 2) : 'not found'}
            help={<>{site ? `${site.paired} pairs in a row · ${site.spacer} nt before the start. ` : 'There is no region before this start. '}Signal strength: the number of pairs with the 3'-end of 16S rRNA, times a factor for the distance to the start. This is a pair count, not a duplex energy. It enters the total score with a weight of {fmt(used.rbsWeight, 2)} bits per pair.</>} />
          {g.alternatives.length > 0 && (
            <button className="pill sm" title="Other starts with the same stop codon, by descending score; choosing one selects the frame from that start"
              onClick={(e) => { e.stopPropagation(); menu(e.currentTarget, g.alternatives.map((s) => ({ label: `${s.startCodon} · ${rangeText(s.orf.start, s.orf.end, n)} · ${fmt(s.score, 1)} bits${s.site ? '' : ' · no SD region'}`, onClick: () => { setP({ picked: id }); selectOrf(d, s.orf) } }))) }}>
              Starts: more {g.alternatives.length}
            </button>
          )}
          <button className="pill sm" title="Add a CDS feature with translation from the best start"
            onClick={(e) => { e.stopPropagation(); void addCds(d, o, 'gene ', used.code, `predicted by GCLab: score ${fmt(g.best.score, 1)} bits (log-likelihood ratio, not a probability), start ${g.best.startCodon}`) }}>Create CDS</button>
        </div>
        {others.length > 0
          ? <Notes items={[`Overlaps by more than ${used.maxOverlap} nt with ${plural(others.length, 'gene', 'genes', 'genes')} with a higher score: ${others.join(', ')}. The overlap is not resolved, only marked: most often it is a “shadow” frame of a real gene on the other strand or in another phase.`]} />
          : g.overlaps.length > 0 && <Notes items={[`Overlaps by more than ${used.maxOverlap} nt with ${plural(g.overlaps.length, 'gene', 'genes', 'genes')} with a higher score.`]} />}
      </div>
    )
  }
  return (
    <div className="tool">
      <Card title="Bacterial gene finding" icon={Search} actions={<>
        {prediction && prediction.genes.length > 0 && <button className="pill sm" title="Predicted gene table to the clipboard" onClick={copyAll}><Copy size={13} />Copy</button>}
        <button className="pill accent sm" disabled={busy || !n} onClick={go}><Search size={13} />{busy ? 'Searching…' : 'Find genes'}</button>
      </>}>
        <div className="row wrap" style={{ gap: 14 }}>
          <Num label="At least" value={cfg.minLength} onChange={(v) => set({ minLength: Math.max(30, Math.min(6000, Math.round(v))) })} unit="nt" step={30} min={30} max={6000} help="The shortest frame considered, stop codon included." />
          <Num label="Overlap up to" value={cfg.maxOverlap} onChange={(v) => set({ maxOverlap: Math.max(0, Math.min(600, Math.round(v))) })} unit="nt" step={5} min={0} max={600} help="The overlap of two frames still considered normal for neighbouring genes. Frames overlapping more are not trained on together, and are marked among the predictions." />
          <Num label="Order up to" value={cfg.maxOrder} onChange={(v) => set({ maxOrder: Math.max(0, Math.min(6, Math.round(v))) })} min={0} max={6} width={52} help="The highest Markov model order: how many preceding bases are in the context. With little data the order is lowered." />
          <span className="numline"><span className="muted">Code</span><CodeSelect value={cfg.code} onChange={(code) => set({ code })} /></span>
          <span className="numline"><span className="muted">Model</span><Segmented value={(cfg.mode ?? 'auto') as FinderMode} onChange={(mode) => set({ mode })} items={MODES} /></span>
          <button className="pill sm" onClick={() => setP({ show: !p.show })}><ListFilter size={13} />Parameters</button>
        </div>
        {p.show && (
          <div className="col" style={{ gap: 10 }}>
            <div className="row wrap" style={{ gap: 14 }}>
              <Num label="Training frame from" value={cfg.trainingMinLength} onChange={(v) => set({ trainingMinLength: Math.max(30, Math.round(v)) })} unit="nt" step={30} min={30} width={72} />
              <Num label="Training data from" value={cfg.minTrainingBases} onChange={(v) => set({ minTrainingBases: Math.max(0, Math.round(v)) })} unit="nt" step={100} min={0} width={72} help="How many nucleotides of long frames are needed to train the model at all; with fewer there will be no scores." />
              <Num label="Observations per context from" value={cfg.minObservationsPerContext} onChange={(v) => set({ minObservationsPerContext: Math.max(1, Math.round(v)) })} min={1} help="If there is on average less data per context, the model order is lowered." />
            </div>
            <div className="row wrap" style={{ gap: 14 }}>
              <Num label="Pairs in the SD region from" value={cfg.minPaired} onChange={(v) => set({ minPaired: Math.max(1, Math.round(v)) })} min={1} width={52} help={`The shortest continuous run of pairs with the 3'-end of 16S rRNA (${cfg.antiSD}), that counts as a Shine–Dalgarno region.`} />
              <Num label="SD region weight" value={cfg.rbsWeight} onChange={(rbsWeight) => set({ rbsWeight })} unit="bits/pair" step={0.5} help="Sets only the scale and was not fitted to any data." />
              <Num label="Coding potential weight" value={cfg.codingWeight} onChange={(codingWeight) => set({ codingWeight })} step={0.1} />
              <Num label="Score threshold" value={cfg.minScore} onChange={(minScore) => set({ minScore })} unit="bits" step={1} help="A frame counts as a predicted gene if its total score is above the threshold. Zero: the coding model and the background explain the frame equally well." />
            </div>
            <Switch checked={cfg.leaveOneOut} onChange={(leaveOneOut) => set({ leaveOneOut })} label="Score a training-set frame with a model trained without it" title="Without this the model scores what it was trained on, and the score is inflated" />
            <Switch checked={cfg.resolveOverlaps} onChange={(resolveOverlaps) => set({ resolveOverlaps })} label="Resolve overlaps and shadow frames" title="Of overlapping frames one stays among the genes; frames whose region another frame codes better go to the rejected list. On GC-rich genomes training takes only the frames with the most GC-rich third codon position. Off: the previous list of all candidates with overlaps marked." />
            <div className="row">
              <span className="small muted grow">The Shine–Dalgarno region is searched for at a distance of {cfg.spacerBestMin}–{cfg.spacerBestMax} nt before the start (tolerance ±{cfg.spacerTolerance}); starts: {cfg.startCodons?.length ? cfg.startCodons.join(', ') : 'all starts of the code'}. All numbers here are this module’s settings; there are no published constants among them.</span>
              <button className="pill sm" onClick={() => setP({ cfg: structuredClone(defaults.geneFinder) })}>Reset</button>
            </div>
          </div>
        )}
        <div className="notes muted" style={{ flexDirection: 'row', gap: 8 }}>
          <Info size={14} style={{ flex: 'none', marginTop: 2 }} />
          <div>
            <div>The score in bits is the log-likelihood ratio “coding model / background”, not the probability of a gene and not a p-value. It is not calibrated on annotated genomes.</div>
            <div>Model: a Markov chain of one fixed order with period 3, not an interpolated one as in Glimmer. A molecule under 100 kb has too little data to train on well, so Auto scores it with ready models trained on 50 reference genomes and keeps the answer of the model that explains it best.</div>
          </div>
        </div>
        <ErrorNote error={error} />
        {busy && <Wait text="Scoring the frames" since={since} inline />}
      </Card>
      {!busy && !prediction && !shortfall && <Empty icon={Search} title="Genes not searched yet" text="Click “Find genes”. A model of coding sequence, trained on the molecule’s own long frames or ready-made for a short molecule, scores each open frame: does it look like a gene or did it arise by chance." />}
      {shortfall && (
        <Card title="Too little training data" icon={Info}>
          <Notes items={[`Nothing to train the model on: the molecule’s long frames hold ${plural(shortfall.trainingBases, 'nucleotide', 'nucleotides', 'nucleotides')}, and at least ${shortfall.requiredBases}. The coding potential was not scored.`]} />
          <div className="small muted">Frames fit for training (at least {used.trainingMinLength} nt): {shortfall.trainingORFs.length}. The thresholds can be lowered in the parameters, but a model trained on few frames scores worse. Shine–Dalgarno regions do not depend on training, but without coding potential this panel does not predict genes.</div>
          {shortfall.trainingORFs.map((o) => (
            <div key={orfId(o)} className="frag-row">
              <FrameChip o={o} />
              <span className="num">{rangeText(o.start, o.end, n)}</span>
              <span className="small muted grow">{fmtInt(o.length)} nt</span>
              <button className="pill sm" onClick={() => selectOrf(d, o)}>Select</button>
            </div>
          ))}
        </Card>
      )}
      {prediction && (
        <>
          <div className="col" style={{ gap: 4 }}>
            <div className="row wrap" style={{ gap: 8 }}>
              {prediction.pretrained
                ? <span className="small muted grow">Ready model of {prediction.pretrained.name} ({prediction.pretrained.accession}, G+C {fmt(prediction.pretrained.gc * 100, 1)} %): the best of {plural(prediction.pretrained.tried, 'model', 'models', 'models')} of similar G+C tried on this molecule, Markov order {prediction.model.order} with period 3. The genes are predicted on the molecule; the model only says what coding sequence looks like.</span>
                : <span className="small muted grow">Markov model of order {prediction.model.order} with period 3, trained on {plural(prediction.model.trainingORFs.length, 'frame', 'frames', 'frames')} ({plural(prediction.model.trainingBases, 'nucleotide', 'nucleotides', 'nucleotides')}). Background: the whole molecule on both strands.</span>}
              <Chip tone="accent">{plural(prediction.genes.length, 'gene', 'genes', 'genes')}</Chip>
              {prediction.rejected.length > 0 && <Switch checked={p.rejected} onChange={(rejected) => setP({ rejected })} label={`Rejected (${prediction.rejected.length})`} title="Show frames with a score not above the threshold" />}
            </div>
            {!prediction.pretrained && prediction.model.order < used.maxOrder && <div className="small warm-text">The model order was lowered from {used.maxOrder} to {prediction.model.order}: there is too little training data for a higher order.</div>}
            <Notes items={[
              !prediction.pretrained && !used.leaveOneOut ? 'Frames from the training set were scored by a model trained on them: their score is inflated.' : null,
              changed ? 'The settings changed after the search: the list was made with the previous ones. Click “Find genes” again.' : null,
            ]} />
          </div>
          {prediction.genes.map((g, i) => geneRow(g, i + 1, true))}
          {prediction.genes.length === 0 && !(p.rejected && prediction.rejected.length > 0) && <Empty icon={Search} title="No genes predicted" text="No frame scored above the threshold. Lower the minimum length or look at the rejected frames." />}
          {p.rejected && prediction.rejected.length > 0 && (
            <>
              <div className="small muted bold" style={{ marginTop: 6 }}>Frames with a score not above the threshold ({fmt(used.minScore, 2)} bits), probably random</div>
              {prediction.rejected.map((g) => geneRow(g, 0, false))}
            </>
          )}
        </>
      )}
    </div>
  )
}

// MARK: The stretch a protein or codon tool works on: the selection or a CDS-like feature

type Source = 'selection' | string
const isCoding = (f: Feature) => f.type === 'CDS' || f.type === 'gene' || f.type === 'mRNA'
function hasSel(d: Doc) { return !!d.sel && d.sel.start !== d.sel.end }
function selText(d: Doc): string {
  if (!d.sel) return ''
  const n = d.record.bases.length
  const len = d.sel.end - d.sel.start
  return `${fmtInt(d.sel.start + 1)}..${fmtInt(d.sel.end > n ? d.sel.end - n : d.sel.end)} (${fmtInt(len)} bp)`
}
/** The picker of the source; falls back to the first CDS when nothing is selected. */
function useSource(d: Doc, key: string): [Source | null, (s: Source) => void, { id: Source; label: string }[]] {
  const [p, setP] = usePanel(d.id, key, () => ({ source: null as Source | null }))
  const feats = d.record.features.filter(isCoding)
  const items: { id: Source; label: string }[] = []
  if (hasSel(d)) items.push({ id: 'selection', label: `selected region (${selText(d)})` })
  for (const f of feats) items.push({ id: f.id, label: `${featureName(f)} · ${f.type} · ${fmtInt(featureLength(f))} nt` })
  const valid = p.source && items.some((x) => x.id === p.source)
  const source = valid ? p.source : (items[0]?.id ?? null)
  return [source, (s) => setP({ source: s }), items]
}
/** The selection as a one-strand CDS feature (two segments across the origin). */
function selectionFeature(d: Doc): Feature | null {
  if (!hasSel(d)) return null
  const n = d.record.bases.length
  const s = d.sel!
  const segments = s.end <= n ? [{ start: s.start, end: s.end, strand: 1 }] : [{ start: s.start, end: n, strand: 1 }, { start: 0, end: s.end - n, strand: 1 }]
  return { id: newId(), type: 'CDS', segments, qualifiers: [] }
}

// MARK: Protein

interface Composition { code: string; letter: number; count: number; fraction: number }
interface Properties {
  length: number; unknown: number; averageMass: number; monoisotopicMass: number; formula: { c: number; h: number; n: number; o: number; s: number; se: number }
  isoelectricPoint: number; chargeAtNeutral: number; negative: number; positive: number; extinctionReduced: number; extinctionOxidized: number
  absorbanceReduced: number; absorbanceOxidized: number; gravy: number; aliphaticIndex: number; composition: Composition[]; sequence: string
}
interface CdsProtein { protein: string; geneticCode: number; codonStart: number; terminated: boolean; internalStops: number; matchesAnnotation: boolean | null; properties: Properties | null }
interface HydroPoint { position: number; value: number }
interface PolicyOption { key: string; default: string; variants: { value: string; note: string; reference: string | null }[] }

function formulaText(f: Properties['formula']): string {
  return ([['C', f.c], ['H', f.h], ['N', f.n], ['O', f.o], ['S', f.s], ['Se', f.se]] as [string, number][]).filter((x) => x[1] > 0).map((x) => `${x[0]}${x[1]}`).join('')
}

function ProteinPanel({ d }: { d: Doc }) {
  const [source, setSource, items] = useSource(d, 'protein.source')
  const codes = useCodes()
  const [cds, setCds] = useState<CdsProtein | null>(null)
  const [error, setError] = useState<string | null>(null)
  const [p, setP] = usePanel(d.id, 'protein', () => ({ window: 9, a280: 1, oxidized: false }))
  const [profile, setProfile] = useState<HydroPoint[]>([])
  const [rule, setRule] = useState(0)
  const selKey = source === 'selection' ? `${d.sel?.start}:${d.sel?.end}` : ''
  useEffect(() => {
    let alive = true
    const f = source === 'selection' ? selectionFeature(d) : d.record.features.find((x) => x.id === source) ?? null
    if (!f) { setCds(null); return }
    rpc<CdsProtein>('protein.cdsProtein', [f, d.record]).then((c) => { if (alive) { setCds(c); setError(null) } }).catch((e) => { if (alive) { setCds(null); setError(String(e?.message ?? e)) } })
    return () => { alive = false }
  }, [source, selKey, d.record, rule])
  const props = cds?.properties ?? null
  useEffect(() => {
    let alive = true
    if (!props) { setProfile([]); return }
    rpc<HydroPoint[]>('protein.hydropathyProfile', [props.sequence, Math.max(1, Math.round(p.window))]).then((h) => { if (alive) setProfile(h) }).catch(() => { if (alive) setProfile([]) })
    return () => { alive = false }
  }, [props?.sequence, p.window, rule])
  const known = props ? props.length - props.unknown : 0
  const absorbance = props ? (p.oxidized ? props.absorbanceOxidized : props.absorbanceReduced) : 0
  const extinction = props ? (p.oxidized ? props.extinctionOxidized : props.extinctionReduced) : 0
  const rare = !!props?.composition.some((c) => (c.code === 'Sec' || c.code === 'Pyl') && c.count > 0)
  return (
    <div className="tool">
      <Card title="What to calculate" icon={Scissors}>
        {items.length > 0
          ? <span className="numline"><span className="muted">Source</span><Select value={source ?? ''} onChange={setSource} items={items} width={520} /></span>
          : <div className="muted">Choose a CDS feature or select a region of the sequence.</div>}
        <div className="small muted">The calculation uses one strand as written: N-terminal Met removal, modifications and prosthetic groups are not taken into account; pI is approximate for the native protein.</div>
        <ErrorNote error={error} />
      </Card>
      {cds && (
        <Card title="Translation" icon={ArrowRight} actions={<CopyButton text={cds.protein} label="Protein" title="Copy the protein" />}>
          <div className="stats">
            <Stat label="Length" value={fmtInt(cds.protein.length)} unit="aa" />
            <Stat label="Code" wide value={`${cds.geneticCode}. ${codes.find((c) => c.id === cds.geneticCode)?.name ?? ''}`} />
            <Stat label="Frame" value={`codon_start ${cds.codonStart}`} />
            <Stat label="Stop" value={cds.terminated ? 'yes' : 'no'} tone={cds.terminated ? undefined : 'warn'} />
          </div>
          {cds.matchesAnnotation === true && <div className="row small success-text" style={{ gap: 6 }}><BadgeCheck size={14} />The protein matches /translation</div>}
          {cds.matchesAnnotation === null && source !== 'selection' && <div className="small muted">The feature has no /translation: nothing to compare with.</div>}
          <Notes items={[
            cds.matchesAnnotation === false ? 'The protein from the CDS does not match the /translation qualifier: check the frame, the code or /transl_except.' : null,
            cds.internalStops > 0 ? `The frame has ${plural(cds.internalStops, 'internal stop codon', 'internal stop codons', 'internal stop codons')}: this is not a whole CDS.` : null,
            !cds.terminated ? 'The frame does not end with a stop codon: the region may be cut short.' : null,
          ]} />
          <div className="seqbox" style={{ maxHeight: 96, overflow: 'auto' }}>{cds.protein}</div>
        </Card>
      )}
      {cds && !props && <Card title="Protein" icon={Atom}><div className="muted">The frame has no recognised amino acid: nothing to calculate the properties from.</div></Card>}
      {props && (
        <>
          <Card title="Protein properties" icon={Atom} result>
            <div className="stats">
              <Stat label="Residues" value={fmtInt(props.length)} help={props.unknown > 0 ? `Recognised ${fmtInt(known)}.` : undefined} />
              <Stat label="Average mass" value={fmt(props.averageMass, 1)} unit="Yes" />
              <Stat label="Monoisotopic mass" value={fmt(props.monoisotopicMass, 1)} unit="Yes" />
              <Stat label="Formula" wide value={<span className="selectable">{formulaText(props.formula)}</span>} />
              <Stat label="pI" value={fmt(props.isoelectricPoint, 2)} />
              <Stat label="Charge at pH 7" value={fmt(props.chargeAtNeutral, 2)} />
              <Stat label="Acidic (D+E)" value={fmtInt(props.negative)} />
              <Stat label="Basic (R+K)" value={fmtInt(props.positive)} />
              <Stat label="ε reduced" value={fmtInt(props.extinctionReduced)} unit="M⁻¹·cm⁻¹" />
              <Stat label="ε oxidised" value={fmtInt(props.extinctionOxidized)} unit="M⁻¹·cm⁻¹" help="All cysteines are in cystines." />
              <Stat label="A280 (1 mg/ml), red." value={fmt(props.absorbanceReduced, 3)} />
              <Stat label="A280 (1 mg/ml), ox." value={fmt(props.absorbanceOxidized, 3)} />
              <Stat label="GRAVY" value={fmt(props.gravy, 3)} />
              <Stat label="Aliphatic index" value={fmt(props.aliphaticIndex, 2)} />
            </div>
            <Notes items={[props.unknown > 0 ? `${plural(props.unknown, 'unrecognised residue', 'unrecognised residues', 'unrecognised residues')} (X, B, Z or an internal stop): they are left out of the mass, charge and indices, so the mass is underestimated.` : null]} />
            {props.extinctionReduced === 0 && <div className="small muted">ε = 0: the protein has no Trp, Tyr or cystine, so the concentration cannot be found from A280.</div>}
          </Card>
          <Card title="Concentration from A280" icon={Droplet}>
            <div className="small muted">By the calculated coefficient, without corrections. A280 from a spectrophotometer (1 cm cuvette).</div>
            <div className="row wrap" style={{ gap: 14 }}>
              <Num label="A280" value={p.a280} onChange={(a280) => setP({ a280 })} step={0.05} min={0} />
              <span className="numline"><span className="muted">Form</span><Segmented value={p.oxidized ? 'ox' : 'red'} onChange={(v) => setP({ oxidized: v === 'ox' })} items={[{ id: 'red', label: 'reduced' }, { id: 'ox', label: 'oxidised (cystines)' }]} /></span>
            </div>
            {absorbance > 0 ? (
              <>
                <div className="stats">
                  <Stat label="Concentration" value={fmt(p.a280 / absorbance, 3)} unit="mg/ml" />
                  <Stat label="Molar" value={fmt(extinction > 0 ? (p.a280 / extinction) * 1_000_000 : 0, 2)} unit="µM" />
                </div>
                <div className="small muted">For the {p.oxidized ? 'oxidised' : 'reduced'} protein (ε = {fmtInt(extinction)} M⁻¹·cm⁻¹).</div>
              </>
            ) : <Notes items={['The extinction coefficient is zero: the concentration cannot be calculated from A280, measure it another way (for example BCA).']} />}
          </Card>
          <Card title="Hydropathy profile (Kyte & Doolittle)" icon={Waves}>
            <div className="row wrap" style={{ gap: 14 }}>
              <Num label="Window" value={p.window} onChange={(v) => setP({ window: Math.max(1, Math.min(99, Math.round(v))) })} unit="aa" step={2} min={1} max={99} />
              <span className="grow" />
              <span className="small muted">above zero is hydrophobic</span>
            </div>
            {rare && <RareHydropathy onChange={() => setRule((x) => x + 1)} />}
            {profile.length === 0
              ? <div className="muted">The window is longer than the chain ({props.length} aa): no profile.</div>
              : <HydropathyChart points={profile} length={props.length} />}
          </Card>
          <Card title="Amino-acid composition" icon={BarChart3}>
            <div className="comp-grid">
              {props.composition.map((c) => (
                <div key={c.code} className="row small" style={{ gap: 6 }}>
                  <span className="mono muted" style={{ width: 64 }}>{c.code} ({String.fromCharCode(c.letter)})</span>
                  <span className="num bold" style={{ width: 36, textAlign: 'right' }}>{fmtInt(c.count)}</span>
                  <span className="num muted">{fmt(c.fraction * 100, 1)}%</span>
                </div>
              ))}
            </div>
            {props.unknown > 0 && <div className="small muted">Shares of the recognised residues ({fmtInt(known)}); unrecognised {fmtInt(props.unknown)}.</div>}
          </Card>
        </>
      )}
    </div>
  )
}

/** The rule for U and O in the Kyte–Doolittle scale: the core's policy, changed here as in the settings. */
function RareHydropathy({ onChange }: { onChange: () => void }) {
  const options = useOnce<PolicyOption[]>('policy.options')
  const [values, setValues] = useState<Record<string, unknown> | null>(null)
  useEffect(() => { rpc<Record<string, unknown>>('policy.get').then(setValues).catch(() => {}) }, [])
  const o = options?.find((x) => x.key === 'rareHydropathy')
  if (!o || !values) return null
  const labels: Record<string, string> = { derived: 'GCLab values: −3.4 and −3.5', substitute: 'as C and K: 2.5 and −3.9', skip: 'leave out' }
  const set = async (value: string) => {
    const next = { ...values, rareHydropathy: value }
    try { await rpc('policy.set', [next]); localStorage.setItem('gc.policy', JSON.stringify(next)); setValues(next); onChange() } catch (e) { fail(e) }
  }
  return (
    <div className="col" style={{ gap: 6 }}>
      <span className="numline"><span className="muted">U and O (Sec, Pyl)</span><Select value={String(values.rareHydropathy ?? o.default)} onChange={set} items={o.variants.map((v) => ({ id: v.value, label: labels[v.value] ?? v.value }))} width={300} /></span>
      <div className="small muted">The Kyte–Doolittle scale has no U and O. The GCLab values follow similar amino acids: the Sec selenol is ionised at pH 7 (pKa 5.24), so U is closer to Asp and Glu; the Pyl side chain is a neutral amide, like Gln and Asn.</div>
    </div>
  )
}

function HydropathyChart({ points, length }: { points: HydroPoint[]; length: number }) {
  const W = 1000, H = 180, padL = 40, padR = 12, padT = 10, padB = 30
  const maxAbs = Math.max(4.5, ...points.map((p) => Math.abs(p.value)))
  const lo = points[0]?.position ?? 0
  const hi = points[points.length - 1]?.position ?? Math.max(1, length - 1)
  const span = Math.max(1, hi - lo)
  const x = (pos: number) => padL + ((pos - lo) / span) * (W - padL - padR)
  const mid = padT + (H - padT - padB) / 2
  const y = (v: number) => mid - (v / maxAbs) * ((H - padT - padB) / 2)
  const path = points.map((p, i) => `${i ? 'L' : 'M'}${x(p.position).toFixed(1)} ${y(p.value).toFixed(1)}`).join(' ')
  return (
    <svg viewBox={`0 0 ${W} ${H}`} className="chart" role="img" aria-label={`Hydropathy profile, ${points.length} points`} preserveAspectRatio="none" style={{ width: '100%', height: 180 }}>
      <line x1={padL} x2={W - padR} y1={y(0)} y2={y(0)} stroke="var(--border-strong, var(--border))" strokeDasharray="3 3" vectorEffect="non-scaling-stroke" />
      <path d={path} fill="none" stroke="var(--accent)" strokeWidth={1.8} strokeLinejoin="round" strokeLinecap="round" vectorEffect="non-scaling-stroke" />
      {[maxAbs, 0, -maxAbs].map((v) => <text key={v} x={padL - 6} y={y(v) + 3} textAnchor="end" className="chart-text">{fmt(v, 1)}</text>)}
      {[lo, (lo + hi) / 2, hi].map((pos, i) => <text key={i} x={x(pos)} y={H - padB + 13} textAnchor="middle" className="chart-text">{Math.floor(pos) + 1}</text>)}
      <text x={(padL + W - padR) / 2} y={H - 3} textAnchor="middle" className="chart-text">position, aa</text>
    </svg>
  )
}

// MARK: Codons

interface Usage { id: string; name: string; taxid: number; cdsCount: number; codonCount: number; counts: Record<string, number> }
interface Problem { kind: { site?: { _0: string }; run?: { _0: number }; repeated?: unknown; windowGC?: { _0: number }; totalGC?: { _0: number } }; start: number; length: number }
interface Optimization { bases: number[] | string; protein: string; caiBefore: number | null; caiAfter: number | null; gcBefore: number; gcAfter: number; changed: number; codons: number; removed: Problem[]; problems: Problem[] }
const STYLES = ['Most frequent codon', 'By the organism’s frequencies']

function problemText(p: Problem): string {
  const at = `${fmtInt(p.start + 1)}..${fmtInt(p.start + p.length)}`
  if (p.kind.site) return `region ${p.kind.site._0} in ${at}`
  if (p.kind.run) return `${p.length} ${String.fromCharCode(p.kind.run._0)} in a row in ${at}`
  if (p.kind.windowGC) return `window GC ${fmt(p.kind.windowGC._0, 1)}% in ${at}`
  if (p.kind.totalGC) return `GC of the whole sequence ${fmt(p.kind.totalGC._0, 1)}%`
  return `repeat ${p.length} bp in ${at}`
}

function CodonPanel({ d }: { d: Doc }) {
  const defaults = useApp((s) => s.defaults)!
  const library = useOnce<[string, Usage[]]>('codon.library')
  const enzymes = useEnzymes()
  const [source, setSource, items] = useSource(d, 'codon.source')
  const base = defaults.codon as any
  const [p, setP] = usePanel(d.id, 'codon', () => ({
    organism: '', code: 0, style: base.style as string, minFraction: base.minFraction as number, useTotal: true, gcLow: base.gcRange?.[0] ?? 30, gcHigh: base.gcRange?.[1] ?? 70,
    useWindow: true, windowSize: base.windowSize as number, windowLow: base.windowGCRange?.[0] ?? 25, windowHigh: base.windowGCRange?.[1] ?? 75, maxRun: base.maxRun as number, maxRepeat: base.maxRepeat as number,
    result: null as Optimization | null, resultOrganism: '', showEnzymes: false, query: '',
  }))
  const [avoid, setAvoidState] = useState<string[]>(() => { try { return JSON.parse(localStorage.getItem('gc.codon.avoid') ?? '[]') } catch { return [] } })
  const setAvoid = (list: string[]) => { localStorage.setItem('gc.codon.avoid', JSON.stringify(list)); setAvoidState(list) }
  const { busy, error, run } = useRun()
  const [input, setInput] = useState<string>('')
  const usages = library?.[1] ?? []
  const usage = usages.find((u) => u.id === p.organism) ?? usages[0] ?? null
  const feature = source && source !== 'selection' ? d.record.features.find((f) => f.id === source) ?? null : null
  // The code follows the CDS's /transl_table until the user picks another.
  const tableOf = feature ? Number(feature.qualifiers.find((q) => q.key === 'transl_table')?.value ?? '') : NaN
  const code = p.code || (Number.isFinite(tableOf) && tableOf > 0 ? tableOf : 1)
  const selKey = source === 'selection' ? `${d.sel?.start}:${d.sel?.end}` : ''
  useEffect(() => {
    let alive = true
    if (source === 'selection') { setInput(selectedBases(d)); return }
    if (!feature) { setInput(''); return }
    rpc<string>('app.featureBases', [d.record, feature]).then((dna) => {
      if (!alive) return
      const frame = Math.max(1, Math.min(3, Number(feature.qualifiers.find((q) => q.key === 'codon_start')?.value ?? '1') || 1))
      setInput(dna.length >= frame - 1 + 3 ? dna.slice(frame - 1) : '')
    }).catch(() => { if (alive) setInput('') })
    return () => { alive = false }
  }, [source, selKey, d.record])
  const go = () => run(async () => {
    if (!usage || !input) return
    const settings = {
      ...base, usage, code, style: p.style, minFraction: p.minFraction,
      gcRange: p.useTotal ? [Math.min(p.gcLow, p.gcHigh), Math.max(p.gcLow, p.gcHigh)] : null,
      windowGCRange: p.useWindow ? [Math.min(p.windowLow, p.windowHigh), Math.max(p.windowLow, p.windowHigh)] : null,
      windowSize: Math.max(0, Math.round(p.windowSize)), maxRun: Math.max(0, Math.round(p.maxRun)), maxRepeat: Math.max(0, Math.round(p.maxRepeat)),
      avoidEnzymes: enzymes.filter((e) => avoid.includes(e.name)).map((e) => e.enzyme),
    }
    setP({ result: null })
    const result = await rpc<Optimization>('codon.optimize', [input, settings], 'Rewriting the codons')
    setP({ result, resultOrganism: usage.name })
  })
  const choices = useMemo(() => {
    const q = p.query.trim().toLowerCase()
    return enzymes
      .filter((e) => e.common || avoid.includes(e.name))
      .filter((e) => avoid.includes(e.name) || !q || e.name.toLowerCase().includes(q) || e.site.toLowerCase().includes(q))
      .sort((a, b) => (avoid.includes(a.name) === avoid.includes(b.name) ? a.name.localeCompare(b.name, undefined, { numeric: true }) : avoid.includes(a.name) ? -1 : 1))
  }, [enzymes, avoid, p.query])
  const r = p.result
  const removedSites = r ? r.removed.filter((x) => x.kind.site) : []
  const newBases = r ? text(r.bases) : ''
  const makeDocument = () => {
    const record: SeqRecord = { ...recordOf(newBases, `${d.record.name}_opt`), definition: `Codon optimisation for ${p.resultOrganism || usage?.name || ''}`, molecule: d.record.molecule }
    void createSequence(record, record.name)
  }
  if (library && usages.length === 0) return <div className="tool"><Card title="Codon optimisation" icon={Wand2}><Notes items={['No codon usage tables. Optimisation is unavailable.']} /></Card></div>
  return (
    <div className="tool">
      <Card title="What to optimise" icon={Scissors}>
        <div className="small muted">The rewrite puts a synonymous codon at every position: the amino-acid sequence does not change. It is best to take a whole CDS from start to stop.</div>
        {items.length > 0
          ? <span className="numline"><span className="muted">Source</span><Select value={source ?? ''} onChange={setSource} items={items} width={520} /></span>
          : <div className="muted">Choose a CDS or select a region of the sequence.</div>}
        {input && (
          <div className="row" style={{ gap: 8 }}>
            <Chip>{fmtInt(input.length)} nt</Chip>
            <Chip tone="accent">{fmtInt(Math.floor(input.length / 3))} codons</Chip>
            {input.length % 3 !== 0 && <Chip tone="warn">not a multiple of three</Chip>}
          </div>
        )}
      </Card>
      <Card title="Optimisation settings" icon={SlidersHorizontal} actions={<button className="pill accent sm" disabled={busy || !input || !usage} onClick={go}><Wand2 size={13} />Optimise</button>}>
        {usage && (
          <>
            <div className="row wrap" style={{ gap: 14 }}>
              <span className="numline"><span className="muted">Organism</span><Select value={usage.id} onChange={(organism) => setP({ organism })} items={usages.map((u) => ({ id: u.id, label: u.name }))} width={260} /></span>
              <span className="numline"><span className="muted">Code</span><CodeSelect value={code} onChange={(c) => setP({ code: c })} /></span>
            </div>
            <div className="small muted">{usage.cdsCount > 0 ? `${usage.name} · ${fmtInt(usage.cdsCount)} CDS, ${fmtInt(usage.codonCount)} codons` : usage.name}. Source: {library?.[0]}.</div>
          </>
        )}
        <span className="numline"><span className="muted">Style</span><Segmented value={p.style} onChange={(style) => setP({ style })} items={STYLES.map((s) => ({ id: s, label: s }))} /></span>
        <div className="row wrap" style={{ gap: 14 }}>
          <Num label="Codon frequency threshold" value={p.minFraction} onChange={(minFraction) => setP({ minFraction })} step={0.05} min={0} max={1} help="Codons with a share below this are not used (each amino acid keeps at least one codon)." />
          <Num label="Max. base run" value={p.maxRun} onChange={(maxRun) => setP({ maxRun })} unit="nt" min={0} />
          <Num label="Max. direct repeat" value={p.maxRepeat} onChange={(maxRepeat) => setP({ maxRepeat })} unit="nt" min={0} />
          <span className="small muted">At 0 they are not checked.</span>
        </div>
        <div className="row wrap" style={{ gap: 14 }}>
          <Switch checked={p.useTotal} onChange={(useTotal) => setP({ useTotal })} label="Keep the overall GC within" />
          {p.useTotal && <><Num label="GC at least" value={p.gcLow} onChange={(gcLow) => setP({ gcLow })} unit="%" min={0} max={100} /><Num label="at most" value={p.gcHigh} onChange={(gcHigh) => setP({ gcHigh })} unit="%" min={0} max={100} /></>}
        </div>
        <div className="row wrap" style={{ gap: 14 }}>
          <Switch checked={p.useWindow} onChange={(useWindow) => setP({ useWindow })} label="Check the local GC of a window" />
          {p.useWindow && <><Num label="Window length" value={p.windowSize} onChange={(windowSize) => setP({ windowSize })} unit="nt" min={0} /><Num label="GC window at least" value={p.windowLow} onChange={(windowLow) => setP({ windowLow })} unit="%" min={0} max={100} /><Num label="at most" value={p.windowHigh} onChange={(windowHigh) => setP({ windowHigh })} unit="%" min={0} max={100} /></>}
        </div>
        <Expander open={p.showEnzymes} onToggle={() => setP({ showEnzymes: !p.showEnzymes })} title="Remove enzyme sites" summary={avoid.length ? `selected ${avoid.length}: ${avoid.join(', ')}` : 'none selected'}>
          <div className="col" style={{ gap: 8 }}>
            <div className="row" style={{ gap: 8 }}>
              <input className="input" style={{ width: 240 }} placeholder="Enzyme or site" value={p.query} onChange={(e) => setP({ query: e.target.value })} />
              {avoid.length > 0 && <button className="pill ghost sm" onClick={() => setAvoid([])}>Clear all ({avoid.length})</button>}
            </div>
            <div className="pick-list">
              {choices.map((e) => {
                const on = avoid.includes(e.name)
                return (
                  <label key={e.name} className={`pick-row ${on ? 'on' : ''}`}>
                    <input type="checkbox" checked={on} onChange={() => setAvoid(on ? avoid.filter((x) => x !== e.name) : [...avoid, e.name].sort())} />
                    <b style={{ width: 90 }}>{e.name}</b>
                    <span className="mono muted">{e.notation}</span>
                  </label>
                )
              })}
            </div>
          </div>
        </Expander>
        <ErrorNote error={error} />
        {busy && <Wait text="Rewriting the codons" inline />}
      </Card>
      {r && (
        <Card title={`Result${p.resultOrganism ? ` · ${p.resultOrganism}` : ''}`} icon={BadgeCheck} result>
          <div className="row success-text bold" style={{ gap: 6 }}><ShieldCheck size={15} />The protein did not change: {fmtInt(r.protein.length)} aa</div>
          <div className="stats">
            <Stat label="CAI to" value={r.caiBefore == null ? '—' : fmt(r.caiBefore, 3)} />
            <Stat label="CAI after" value={r.caiAfter == null ? '—' : fmt(r.caiAfter, 3)} />
            <Stat label="GC to" value={fmt(r.gcBefore, 1)} unit="%" />
            <Stat label="GC after" value={fmt(r.gcAfter, 1)} unit="%" />
            <Stat label="Codons changed" value={`${fmtInt(r.changed)} of ${fmtInt(r.codons)}`} />
          </div>
          {(r.caiBefore == null || r.caiAfter == null) && <div className="small muted">CAI not calculated: the sequence has no codons with a choice of synonyms.</div>}
          {removedSites.length === 0
            ? <div className="small muted">Restriction sites were not removed (there were none or none were selected).</div>
            : <div className="col small" style={{ gap: 2 }}><b>{plural(removedSites.length, 'removed site', 'removed sites', 'removed sites')}</b>{removedSites.map((x, i) => <span key={i} className="muted num">• {problemText(x)}</span>)}</div>}
          {r.removed.length > 0 && r.removed.length !== removedSites.length && <div className="small muted">Problems removed in total: {r.removed.length}.</div>}
          {r.problems.length > 0 && (
            <div className="col" style={{ gap: 6 }}>
              <b className="small">Remaining {r.problems.length}: not enough synonymous substitutions</b>
              <Notes items={r.problems.slice(0, 30).map(problemText)} />
              {r.problems.length > 30 && <div className="small muted">Showing the first 30 of {r.problems.length}.</div>}
            </div>
          )}
          <div className="row" style={{ gap: 8 }}>
            <b className="small grow">New sequence</b>
            <CopyButton text={newBases} label="Copy" />
            <button className="pill accent sm" title="Save the optimised sequence as a new file next to it" onClick={makeDocument}>Create document</button>
          </div>
          <div className="seqbox" style={{ maxHeight: 120, overflow: 'auto' }}>{newBases}</div>
        </Card>
      )}
    </div>
  )
}
