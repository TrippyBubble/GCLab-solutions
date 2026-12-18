// Clones tab: a series of sequenced colonies against a reference. Every clone is aligned to the open record in full, on
// both strands; the differences are given in the reference's coordinates, with the effect on the protein when the site
// falls inside a CDS.

import { Copy, FileDown, Layers, ListChecks, SlidersHorizontal, Tag } from 'lucide-react'
import { rpc, saveText } from '../../lib/api'
import { addFeatures, setSel, toast, usePanel, type Doc } from '../../lib/store'
import { fmt, fmtInt, newId, plural, text } from '../../lib/seq'
import { Card, Chip, Empty, Notes, Num, Stat, Wait } from '../../components/ui'
import { CopyButton, ErrorNote, Expander, PickList, recordOfItem, useMolecules, useRun } from '../../components/tools'
import { spanText } from '../../lib/analysis'

interface Effect { feature: string; kind: string; label: string }
interface Difference { kind: string; position: number; reference: number[]; clone: number[]; label: string; effects: Effect[] }
interface Row {
  id: number; name: string; length: number; circular: boolean; status: string; flipped: boolean; identity: number
  differences: Difference[]; coveredStart: number; coveredLength: number; referenceLength: number
  overhangStart: number; overhangEnd: number; ambiguous: number; notes: string[]
}
interface Shared { difference: Difference; rows: number[]; clones: string[] }
interface Settings { maxLength: number; maxDifferencesPer100: number; anchorLength: number; anchorProbes: number; sharedMin: number; listLimit: number }
interface Summary { reference: { name: string; circular: boolean; bases: string }; rows: Row[]; shared: Shared[]; settings: Settings }

const span = (start: number, length: number, n: number) => spanText(start, length, n, fmtInt)
const clean = (r: Row) => r.status === 'compared' && r.differences.length === 0
const coversAll = (r: Row) => r.status === 'compared' && r.coveredLength >= r.referenceLength

export function ClonesPanel({ d }: { d: Doc }) {
  const molecules = useMolecules(d.id)
  const [p, setP] = usePanel(d.id, 'clones', () => ({
    picked: [] as string[], summary: null as Summary | null, settings: null as Settings | null, show: false, open: {} as Record<number, boolean>,
  }))
  const { busy, error, run, setError } = useRun()
  const n = d.record.bases.length
  const go = () => run(async () => {
    const defaults = await rpc<any>('app.defaults')
    const settings: Settings = p.settings ?? defaults.cloneCompare
    const clones = []
    const notes: string[] = []
    for (const id of p.picked) {
      try { const r = await recordOfItem(id); if (r) clones.push(r) } catch (e: any) { notes.push(String(e?.message ?? e)) }
    }
    if (!clones.length) { setError(notes.join('; ') || 'No clone selected.'); return }
    const summary = await rpc<Summary>('cloneCompare.compare', [d.record, clones, settings], 'Comparing clones')
    setP({ summary, settings })
  })
  const reset = async () => { const defaults = await rpc<any>('app.defaults'); setP({ settings: defaults.cloneCompare }) }
  const settings = p.settings
  const s = p.summary
  const compared = s ? s.rows.filter((r) => r.status === 'compared').length : 0
  const cleanCount = s ? s.rows.filter(clean).length : 0
  const withDiff = s ? s.rows.filter((r) => r.status === 'compared' && r.differences.length > 0).length : 0
  const skipped = s ? s.rows.length - compared : 0
  const saveReport = () => run(async () => {
    if (!s) return
    const now = new Date()
    const md = await rpc<string>('cloneCompare.markdown', [s, [now.getFullYear(), now.getMonth() + 1, now.getDate()]])
    if (await saveText(`Clones ${d.record.name}.md`, md)) toast('Report saved', 'ok')
  })
  const tsv = () => {
    if (!s) return ''
    const head = ['Clone', 'State', 'Strand', 'Reference region', 'Identity, %', 'Differences', 'What', 'Position', 'Was', 'Now', 'Effect'].join('\t')
    const lines = [head]
    for (const r of s.rows) {
      const base = [r.name, r.status, r.flipped ? 'reverse' : 'forward', span(r.coveredStart, r.coveredLength, n), fmt(r.identity, 3), String(r.differences.length)]
      if (!r.differences.length) lines.push([...base, '', '', '', '', ''].join('\t'))
      for (const x of r.differences) lines.push([...base, x.kind, String(x.position + 1), text(x.reference) || '—', text(x.clone) || '—', x.effects.map((e) => `${e.feature}: ${e.label}`).join('; ')].join('\t'))
    }
    return lines.join('\n')
  }
  const mark = (x: Difference, rowName: string) => {
    const start = x.position
    const end = Math.min(start + Math.max(x.reference.length, 1), n)
    addFeatures(d.id, [{
      id: newId(), type: 'variation', segments: [{ start, end, strand: 1 }], ordered: false, partialStart: false, partialEnd: false,
      qualifiers: [{ key: 'label', value: `${text(x.reference) || '—'}→${text(x.clone) || '—'} (${rowName})` }, { key: 'note', value: `${x.kind}: ${x.label}` }],
    }], 'Clone difference')
    toast('Difference marked on the map', 'ok')
  }
  return (
    <div className="tool">
      <Card title="Clones" icon={Layers} actions={<>
        <button className="pill sm" onClick={() => setP({ show: !p.show })}><SlidersHorizontal size={13} />Settings</button>
        <button className="pill accent sm" disabled={busy || !p.picked.length} onClick={go}><ListChecks size={13} />Compare clones</button>
      </>}>
        <div className="small muted">
          Each clone is aligned to the whole reference on both strands. Differences are in reference coordinates; edge gaps are
          the unread part of the reference, not deletions. A circular reference is cut outside the region covered by the clone, so a different
          origin and reads across the origin are handled.
        </div>
        <div className="row wrap">
          <Chip tone="accent">reference: {d.record.name}</Chip>
          <Chip>{fmtInt(n)} bp · {d.record.circular ? 'circular' : 'linear'}</Chip>
          <span className="grow" />
          {molecules.length > 0 && <button className="pill sm" onClick={() => setP({ picked: p.picked.length === molecules.length ? [] : molecules.map((m) => m.id), summary: null })}>{p.picked.length === molecules.length ? 'Clear' : 'Select all'}</button>}
        </div>
        {molecules.length === 0
          ? <div className="small muted">There are no other sequences in the folder. Clones are separate files: add the colony reads to the working folder or open them.</div>
          : <PickList items={molecules} picked={p.picked} onChange={(picked) => setP({ picked, summary: null })} height={220} />}
        {p.show && settings && (
          <Expander open onToggle={() => setP({ show: false })} title="Comparison settings">
            <div className="row wrap">
              <Num label="Differences per 100 nt, up to" value={settings.maxDifferencesPer100} onChange={(maxDifferencesPer100) => setP({ settings: { ...settings, maxDifferencesPer100 } })} step={0.5} min={0} width={70} />
              <Num label="Length limit" value={settings.maxLength} onChange={(maxLength) => setP({ settings: { ...settings, maxLength } })} unit="nt" step={1000} min={100} width={90} />
              <Num label="Shared difference: in clones from" value={settings.sharedMin} onChange={(sharedMin) => setP({ settings: { ...settings, sharedMin } })} min={2} width={60} />
              <Num label="Seed" value={settings.anchorLength} onChange={(anchorLength) => setP({ settings: { ...settings, anchorLength } })} unit="nt" min={8} width={60} />
              <Num label="Seeds" value={settings.anchorProbes} onChange={(anchorProbes) => setP({ settings: { ...settings, anchorProbes } })} min={1} width={60} />
              <Num label="Differences per row, up to" value={settings.listLimit} onChange={(listLimit) => setP({ settings: { ...settings, listLimit } })} min={1} width={60} />
              <span className="grow" />
              <button className="pill sm" onClick={reset}>Reset</button>
            </div>
            <div className="tiny muted">The defaults belong to the core. Insertions and deletions in repeats stand where the alignment put them: they are not normalised separately.</div>
          </Expander>
        )}
        <ErrorNote error={error} />
        {busy && <Wait text="Comparing clones" inline />}
      </Card>
      {!s && !busy && <Empty icon={Layers} title="Clones not compared yet" text="Check the clone reads and click “Compare clones”. The calculation runs in the core and takes time on long molecules." />}
      {s && (
        <>
          <Card title="Summary" icon={ListChecks} result actions={<>
            <CopyButton text={tsv()} title="Difference table (TSV)" label="Table" />
            <button className="pill sm" onClick={saveReport}><FileDown size={13} />Save report…</button>
          </>}>
            <div className="stats">
              <Stat label="Clones" value={fmtInt(s.rows.length)} help={`compared ${compared}`} />
              <Stat label="Without differences" value={fmtInt(cleanCount)} tone={cleanCount ? 'ok' : undefined} help={`covering the whole reference: ${s.rows.filter((r) => clean(r) && coversAll(r)).length}`} />
              <Stat label="With differences" value={fmtInt(withDiff)} tone={withDiff ? 'warn' : undefined} />
              <Stat label="Not compared" value={fmtInt(skipped)} help={skipped > 0 ? 'the reasons are in the rows' : undefined} />
              <Stat label="Shared differences" value={fmtInt(s.shared.length)} help={`in ${s.settings.sharedMin} clones or more`} />
            </div>
            <div className="tiny muted">“Without differences” refers only to the covered region: the clone says nothing about the unread part of the reference.</div>
          </Card>
          <Card title="Clone → differences" icon={Layers}>
            {s.rows.map((r) => {
              const open = p.open[r.id] ?? false
              return (
                <Expander key={r.id} open={open} onToggle={() => setP({ open: { ...p.open, [r.id]: !open } })}
                  title={<span className="row" style={{ gap: 8 }}>
                    <span className="bold ellipsis" style={{ maxWidth: 240 }}>{r.name}</span>
                    <Chip tone={clean(r) ? 'ok' : r.status !== 'compared' ? 'bad' : 'warn'}>
                      {r.status !== 'compared' ? r.status : clean(r) ? 'no differences' : plural(r.differences.length, 'difference', 'differences', 'differences')}
                    </Chip>
                  </span>}
                  summary={r.status === 'compared' ? `${fmt(r.identity, 3)}% · reference ${span(r.coveredStart, r.coveredLength, n)} · ${r.flipped ? 'reverse strand' : 'forward strand'}` : `${fmtInt(r.length)} nt`}>
                  <div className="stats">
                    <Stat label="Strand" value={r.status === 'compared' ? (r.flipped ? 'reverse' : 'forward') : 'unknown'} />
                    <Stat label="Reference region" value={r.status === 'compared' ? span(r.coveredStart, r.coveredLength, n) : 'unknown'} help={r.status === 'compared' ? `covered ${fmt(Math.min(r.coveredLength, r.referenceLength) / Math.max(r.referenceLength, 1) * 100, 1)}%` : undefined} wide />
                    <Stat label="Identity" value={r.status === 'compared' || r.status === 'does not resemble the reference' ? `${fmt(r.identity, r.status === 'compared' ? 3 : 2)} %` : 'unknown'} />
                    <Stat label="Differences" value={r.status === 'compared' ? fmtInt(r.differences.length) : 'not listed'} />
                    <Stat label="Clone length" value={fmtInt(r.length)} unit="nt" help={r.circular ? 'circular' : 'linear'} />
                    {r.ambiguous > 0 && <Stat label="Undetermined" value={fmtInt(r.ambiguous)} tone="warn" help="N and other ambiguous letters" />}
                  </div>
                  <Notes items={r.notes} />
                  {(r.overhangStart > 0 || r.overhangEnd > 0) && (
                    <div className="tiny muted">Overhanging ends: {fmtInt(r.overhangStart)} nt before the covered region and {fmtInt(r.overhangEnd)} nt after it — they have no partner in the reference and are not counted as differences.</div>
                  )}
                  {r.differences.map((x, i) => (
                    <div key={i} className="frag-row">
                      <Chip tone={x.kind === 'substitution' ? 'warn' : 'bad'}>{x.kind}</Chip>
                      <span className="mono small num" style={{ width: 80 }}>{fmtInt(x.position + 1)}</span>
                      <span className="mono small ellipsis" style={{ width: 160 }}>
                        <span className="muted">{text(x.reference) || '—'}</span> → {text(x.clone) || '—'}
                      </span>
                      <span className="small muted grow ellipsis">{x.effects.map((e) => `${e.feature}: ${e.label}`).join('; ') || x.label}</span>
                      <button className="pill sm" onClick={() => setSel({ start: x.position, end: Math.min(x.position + Math.max(x.reference.length, 1), n) })}>Show</button>
                      <button className="pill sm" title="Add a variation feature" onClick={() => mark(x, r.name)}><Tag size={13} />Mark</button>
                    </div>
                  ))}
                  {r.status === 'compared' && r.differences.length >= s.settings.listLimit && (
                    <div className="tiny muted">Showing at most {s.settings.listLimit} differences per clone — this is the limit in the settings.</div>
                  )}
                </Expander>
              )
            })}
          </Card>
          {s.shared.length > 0 && (
            <Card title="Shared differences" icon={Copy}>
              <div className="small muted">Repeated in {s.settings.sharedMin} clones or more: most often this is not a cloning error but a difference of the reference itself or of the original template.</div>
              {s.shared.map((x, i) => (
                <div key={i} className="frag-row">
                  <Chip tone="warn">{x.difference.kind}</Chip>
                  <span className="mono small num" style={{ width: 80 }}>{fmtInt(x.difference.position + 1)}</span>
                  <span className="mono small" style={{ width: 160 }}><span className="muted">{text(x.difference.reference) || '—'}</span> → {text(x.difference.clone) || '—'}</span>
                  <span className="small muted grow ellipsis">in {x.clones.join(', ')}</span>
                  <button className="pill sm" onClick={() => setSel({ start: x.difference.position, end: Math.min(x.difference.position + Math.max(x.difference.reference.length, 1), n) })}>Show</button>
                </div>
              ))}
            </Card>
          )}
        </>
      )}
    </div>
  )
}
