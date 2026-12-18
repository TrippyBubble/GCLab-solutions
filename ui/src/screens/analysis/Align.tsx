// Alignment tab: multiple alignment of the open record with the other molecules of the project.
// Pairwise distances → tree → merging of profiles; the columns and the differences are shown relative to
// the majority or to the chosen row.

import { Fragment } from 'react'
import { AlignLeft, Layers, SlidersHorizontal } from 'lucide-react'
import { rpc } from '../../lib/api'
import { setSel, usePanel, type Doc } from '../../lib/store'
import { fmt, fmtInt, text } from '../../lib/seq'
import { Card, Chip, Empty, Field, Notes, Num, Select, Stat, Switch, Wait } from '../../components/ui'
import { CopyButton, ErrorNote, Expander, PickList, recordOfItem, useMolecules, useRun } from '../../components/tools'

interface Row { index: number; name: string; bases: string; aligned: string; flipped: boolean; weight: number; offsets: number[] }
interface Column { index: number; majority: number; support: number; tie: boolean; differing: number[] }
interface Tree { leaf?: { row: number; length: number }; node?: { left: Tree; right: Tree; length: number } }
interface Alignment { rows: Row[]; columns: Column[]; tree: Tree; pairwiseIdentity: number[][]; alignedIdentity: number[][]; thorough: boolean }
interface Difference { row: number; kind: string; columns: [number, number]; position: number; referencePosition: number; reference: number[]; found: number[] }
interface Settings { match: number; mismatch: number; gapOpen: number; gapExtend: number; maxLength: number; minWeight: number; refinement: string; weighting: string; adjustDirection: boolean }

const BLOCK = 60
const BLOCKS_AT_ONCE = 20

export function AlignPanel({ d }: { d: Doc }) {
  const molecules = useMolecules(d.id)
  const [p, setP] = usePanel(d.id, 'align', () => ({
    picked: [] as string[], settings: null as Settings | null, show: false, result: null as Alignment | null,
    reference: -1, page: 0, columns: true, differences: null as Difference[] | null, note: null as string | null,
  }))
  const { busy, error, run, setError } = useRun()
  const a = p.result
  const count = p.picked.length + 1
  const go = () => run(async () => {
    const defaults = await rpc<any>('app.defaults')
    const settings: Settings = p.settings ?? defaults.msa
    const inputs = [{ name: d.record.name, bases: d.record.bases }]
    const notes: string[] = []
    for (const id of p.picked) {
      try { const r = await recordOfItem(id); if (r) inputs.push({ name: r.name, bases: r.bases }) } catch (e: any) { notes.push(String(e?.message ?? e)) }
    }
    if (inputs.length < 2) { setError(notes.join('; ') || 'At least two sequences are needed for an alignment.'); return }
    const result = await rpc<Alignment | null>('msa.align', [inputs, settings], 'Aligning')
    if (!result) { setP({ result: null, settings, note: `cannot align: length limit ${fmtInt(settings.maxLength)} nt per sequence` }); return }
    const differences = await rpc<Difference[]>('msa.differences', [result, 0, null])
    setP({ result, settings, page: 0, reference: -1, differences, note: notes.join('; ') || null })
  })
  const pickReference = (reference: number) => run(async () => {
    setP({ reference })
    if (!a) return
    const differences = await rpc<Difference[]>('msa.differences', [a, 0, reference < 0 ? null : reference])
    setP({ differences })
  })
  const reset = async () => { const defaults = await rpc<any>('app.defaults'); setP({ settings: defaults.msa }) }
  const settings = p.settings
  const conserved = a ? a.columns.filter((c) => c.differing.length === 0).length : 0
  const ties = a ? a.columns.filter((c) => c.tie).length : 0
  const referenceName = a ? (p.reference < 0 ? 'majority by column' : a.rows[p.reference]?.name ?? '') : ''
  const fasta = () => (a ? a.rows.map((r) => `>${r.name}${r.flipped ? ' (reverse complement)' : ''}\n${(r.aligned.match(/.{1,70}/g) ?? []).join('\n')}`).join('\n') : '')
  const blocksText = () => {
    if (!a) return ''
    const width = Math.max(...a.rows.map((r) => r.name.length)) + 2
    const out: string[] = []
    for (let from = 0; from < a.columns.length; from += BLOCK) {
      for (const r of a.rows) out.push(r.name.padEnd(width) + r.aligned.slice(from, from + BLOCK))
      out.push('')
    }
    return out.join('\n')
  }
  const matrixText = () => {
    if (!a) return ''
    const head = ['', ...a.rows.map((r) => r.name)].join('\t')
    return [head, ...a.rows.map((r, i) => [r.name, ...a.pairwiseIdentity[i].map((v) => fmt(v, 2))].join('\t'))].join('\n')
  }
  const differencesText = () => {
    if (!p.differences) return ''
    const head = ['What', 'Columns', 'In the row', 'In the reference', 'Reference', 'Found'].join('\t')
    return [head, ...p.differences.map((x) => [x.kind, `${x.columns[0] + 1}..${x.columns[1]}`, String(x.position + 1), String(x.referencePosition + 1), text(x.reference) || '—', text(x.found) || '—'].join('\t'))].join('\n')
  }
  const newick = () => run(async () => {
    if (!a) return
    const s = await rpc<string>('msa.newick', [a.tree, a.rows.map((r) => r.name)])
    await navigator.clipboard.writeText(s)
  })
  const pages = a ? Math.ceil(a.columns.length / (BLOCK * BLOCKS_AT_ONCE)) : 0
  const from = p.page * BLOCK * BLOCKS_AT_ONCE
  const to = a ? Math.min(from + BLOCK * BLOCKS_AT_ONCE, a.columns.length) : 0
  return (
    <div className="tool">
      <Card title="What to align" icon={Layers} actions={<>
        <button className="pill sm" onClick={() => setP({ show: !p.show })}><SlidersHorizontal size={13} />Settings</button>
        <button className="pill accent sm" disabled={busy || !p.picked.length} onClick={go}><AlignLeft size={13} />Align</button>
      </>}>
        <div className="row wrap">
          <Chip tone="accent">first row: {d.record.name}</Chip>
          <span className="grow" />
          {molecules.length > 0 && <button className="pill sm" onClick={() => setP({ picked: p.picked.length === molecules.length ? [] : molecules.map((m) => m.id), result: null })}>{p.picked.length === molecules.length ? 'Clear' : 'Select all'}</button>}
        </div>
        {molecules.length === 0
          ? <div className="small muted">There are no other sequences in the folder. An alignment needs at least one more: add or open a file.</div>
          : <PickList items={molecules} picked={p.picked} onChange={(picked) => setP({ picked, result: null })} height={220} />}
        <div className="tiny muted">
          The work grows as the square of the number of sequences: {count >= 2 ? (count * (count - 1)) / 2 : 0} pairwise alignments
          and {Math.max(count - 1, 0)} profile merges.
        </div>
        {p.show && settings && (
          <Expander open onToggle={() => setP({ show: false })} title="Alignment settings">
            <div className="row wrap">
              <Num label="Identity" value={settings.match} onChange={(match) => setP({ settings: { ...settings, match } })} step={1} width={60} />
              <Num label="Replacement" value={settings.mismatch} onChange={(mismatch) => setP({ settings: { ...settings, mismatch } })} step={1} width={60} />
              <Num label="Gap, first nt" value={settings.gapOpen} onChange={(gapOpen) => setP({ settings: { ...settings, gapOpen } })} step={1} width={60} />
              <Num label="Gap, extension" value={settings.gapExtend} onChange={(gapExtend) => setP({ settings: { ...settings, gapExtend } })} step={1} width={60} />
              <Num label="Length limit" value={settings.maxLength} onChange={(maxLength) => setP({ settings: { ...settings, maxLength } })} unit="nt" step={1000} min={100} width={90} />
              <Num label="Weight floor" value={settings.minWeight} onChange={(minWeight) => setP({ settings: { ...settings, minWeight } })} step={0.05} min={0} max={1} width={70} />
            </div>
            <div className="row wrap">
              <Field label="Weights"><Select value={settings.weighting} onChange={(weighting) => setP({ settings: { ...settings, weighting } })} items={[{ id: 'by tree', label: 'by tree' }, { id: 'equal', label: 'equal' }]} width={150} /></Field>
              <Field label="Mode"><Select value={settings.refinement} onChange={(refinement) => setP({ settings: { ...settings, refinement } })} items={[{ id: 'auto', label: 'auto' }, { id: 'fast', label: 'fast' }, { id: 'accurate', label: 'accurate' }]} width={130} /></Field>
              <Switch checked={settings.adjustDirection} onChange={(adjustDirection) => setP({ settings: { ...settings, adjustDirection } })} label="Orient by the best strand" />
              <span className="grow" />
              <button className="pill sm" onClick={reset}>Reset</button>
            </div>
            <div className="tiny muted">
              The scores apply only when profiles are added in “fast” mode. They do not affect pairwise distances.
              “Accurate” mode does not use the scores: it fits the gap probabilities from the sequences themselves.
            </div>
          </Expander>
        )}
        <ErrorNote error={error} />
        <Notes items={[p.note]} />
        {busy && <Wait text="Aligning" inline />}
      </Card>
      {!a && !busy && <Empty icon={AlignLeft} title="No alignment yet" text="Check at least one sequence and click “Align”. On long molecules the calculation takes noticeable time." />}
      {a && (
        <>
          <Card title="Alignment" icon={AlignLeft} result actions={<>
            <CopyButton text={fasta()} title="Alignment as FASTA" label="FASTA" />
            <CopyButton text={blocksText()} title="Alignment in blocks" label="Blocks" />
            <button className="pill ghost sm" onClick={newick}>Tree (Newick)</button>
            <CopyButton text={matrixText()} title="Identity matrix (TSV)" label="Matrix" />
            <CopyButton text={differencesText()} title="Row differences (TSV)" label="Differences" />
          </>}>
            <div className="stats">
              <Stat label="Rows" value={fmtInt(a.rows.length)} />
              <Stat label="Columns" value={fmtInt(a.columns.length)} />
              <Stat label="Identical columns" value={fmtInt(conserved)} help={`${fmt((conserved / Math.max(a.columns.length, 1)) * 100, 1)}% of the length`} />
              <Stat label="With differences" value={fmtInt(a.columns.length - conserved)} tone={a.columns.length - conserved ? 'warn' : 'ok'} />
              <Stat label="No majority" value={fmtInt(ties)} help={ties > 0 ? 'votes split' : undefined} />
              <Stat label="Mode" value={a.thorough ? 'accurate' : 'fast'} />
            </div>
            <div className="row wrap">
              <Field label="Reference">
                <Select value={String(p.reference)} onChange={(v) => pickReference(Number(v))} width={240}
                  items={[{ id: '-1', label: 'majority by column' }, ...a.rows.map((r) => ({ id: String(r.index), label: r.name }))]} />
              </Field>
              <Switch checked={p.columns} onChange={(columns) => setP({ columns })} label="Columns" />
              <span className="grow" />
              {a.rows.some((r) => r.flipped) && <Chip tone="warn">some rows are taken as the reverse complement</Chip>}
            </div>
            <div className="rows-grid">
              <span className="tiny muted">row</span>
              <span className="tiny muted">length</span>
              <span className="tiny muted">weight</span>
              <span className="tiny muted">identity with the first</span>
              {a.rows.map((r) => (
                <Fragment key={r.index}>
                  <span className="small ellipsis">{r.name}{r.flipped ? ' ↺' : ''}</span>
                  <span className="small mono num">{fmtInt(r.bases.length)}</span>
                  <span className="small mono num">{fmt(r.weight, 2)}</span>
                  <span className="small mono num">{fmt(a.pairwiseIdentity[0]?.[r.index] ?? 0, 2)}%</span>
                </Fragment>
              ))}
            </div>
          </Card>
          {p.columns && (
            <Card title="Columns" icon={AlignLeft} actions={pages > 1 ? <>
              <button className="pill sm" disabled={p.page === 0} onClick={() => setP({ page: p.page - 1 })}>Back</button>
              <Chip>{p.page + 1} of {pages}</Chip>
              <button className="pill sm" disabled={p.page >= pages - 1} onClick={() => setP({ page: p.page + 1 })}>Next</button>
            </> : undefined}>
              <div className="small muted">Reference: {referenceName}. In red: what differs from it; “–” is a gap.</div>
              <div className="align-view">
                {Array.from({ length: Math.ceil((to - from) / BLOCK) }, (_, b) => {
                  const start = from + b * BLOCK
                  const end = Math.min(start + BLOCK, to)
                  return (
                    <div key={start} className="align-block">
                      <div className="tiny muted">columns {fmtInt(start + 1)}..{fmtInt(end)}</div>
                      {a.rows.map((r) => (
                        <div key={r.index} className="align-row">
                          <span className="align-name ellipsis" title={r.name}>{r.name}</span>
                          <span className="mono">
                            {Array.from(r.aligned.slice(start, end)).map((ch, i) => {
                              const col = start + i
                              const expect = p.reference < 0 ? String.fromCharCode(a.columns[col].majority) : a.rows[p.reference].aligned[col]
                              const bad = ch !== expect
                              return <span key={i} className={bad ? 'danger-text bold' : ''}>{ch}</span>
                            })}
                          </span>
                        </div>
                      ))}
                    </div>
                  )
                })}
              </div>
            </Card>
          )}
          {p.differences && p.differences.length > 0 && (
            <Card title={`Differences of the first row from the reference: ${fmtInt(p.differences.length)}`} icon={AlignLeft}>
              {p.differences.slice(0, 200).map((x, i) => (
                <div key={i} className="frag-row">
                  <Chip tone={x.kind === 'substitution' ? 'warn' : 'bad'}>{x.kind}</Chip>
                  <span className="mono small num" style={{ width: 90 }}>{fmtInt(x.position + 1)}</span>
                  <span className="mono small ellipsis grow"><span className="muted">{text(x.reference) || '—'}</span> → {text(x.found) || '—'}</span>
                  <span className="tiny muted">columns {fmtInt(x.columns[0] + 1)}..{fmtInt(x.columns[1])}</span>
                  <button className="pill sm" onClick={() => setSel({ start: x.position, end: Math.min(x.position + Math.max(x.found.length, 1), d.record.bases.length) })}>Show</button>
                </div>
              ))}
              {p.differences.length > 200 && <div className="small muted">Showing the first 200 of {fmtInt(p.differences.length)}.</div>}
            </Card>
          )}
        </>
      )}
    </div>
  )
}
