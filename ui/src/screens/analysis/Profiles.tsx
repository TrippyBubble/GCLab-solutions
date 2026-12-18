// Profiles tab: GC, GC skew, cumulative skew, local complexity and Tm in a sliding window,
// the extreme values and the regions that have gone beyond the thresholds set in the settings.

import { Activity, LineChart, SlidersHorizontal } from 'lucide-react'
import { rpc } from '../../lib/api'
import { setSel, useApp, usePanel, type Doc } from '../../lib/store'
import { fmt, fmtInt, plural } from '../../lib/seq'
import { Card, Chip, Empty, Help, Num, Segmented, Stat, Wait } from '../../components/ui'
import { CopyButton, ErrorNote, Expander, useRun } from '../../components/tools'
import { conditionsLine } from '../../components/conditions'

interface Point { start: number; end: number; length: number; value: number | null }
interface Profile { kind: string; window: number; step: number; moleculeLength: number; circular: boolean; points: Point[] }
interface Extremes { min: Point; max: Point }
interface Region { start: number; end: number; length: number; windows: number; reason: string; extreme: number; extremeStart: number }
interface All { gc: Profile; skew: Profile; cumulativeSkew: Profile; complexity: Profile; tm: Profile; summary: { extremes: [string, Extremes | null][]; regions: Region[] } }
interface Settings {
  window: number; step: number; complexityWord: number; tmWindow: number; minDetermined: number
  gcLow: number; gcHigh: number; complexityLow: number; tmLow: number; tmHigh: number; tm: Record<string, unknown>
}

type Which = 'gc' | 'skew' | 'cumulativeSkew' | 'complexity' | 'tm'
const WHICH: { id: Which; label: string }[] = [
  { id: 'gc', label: 'GC' },
  { id: 'skew', label: 'Skew' },
  { id: 'cumulativeSkew', label: 'Cumulative' },
  { id: 'complexity', label: 'Complexity' },
  { id: 'tm', label: 'Tm' },
]
const digitsOf = (kind: Which) => (kind === 'gc' ? 1 : kind === 'tm' ? 1 : 3)
const unitOf = (kind: Which) => (kind === 'gc' ? '%' : kind === 'tm' ? '°C' : '')

export function ProfilesPanel({ d }: { d: Doc }) {
  const tm = useApp((s) => s.tm)!
  const [p, setP] = usePanel(d.id, 'profiles', () => ({
    settings: null as Settings | null, show: false, result: null as All | null, which: 'gc' as Which, used: null as Settings | null,
  }))
  const { busy, error, run } = useRun()
  const go = () => run(async () => {
    const defaults = await rpc<any>('app.defaults')
    const settings: Settings = { ...(p.settings ?? defaults.profiles), tm }
    const result = await rpc<All>('profiles.all', [d.record, settings], 'Calculating profiles')
    setP({ result, settings, used: settings })
  })
  const reset = async () => { const defaults = await rpc<any>('app.defaults'); setP({ settings: { ...defaults.profiles, tm } }) }
  const r = p.result
  const settings = p.settings
  const used = p.used
  const profile = r ? r[p.which] : null
  const unknown = profile ? profile.points.filter((x) => x.value === null).length : 0
  const select = (x: Point) => setSel({ start: x.start, end: Math.min(x.end, d.record.bases.length) })
  const tsv = () => (profile ? ['Start\tEnd\tLength\tValue', ...profile.points.map((x) => `${x.start + 1}\t${x.end}\t${x.length}\t${x.value === null ? '' : fmt(x.value, 4)}`)].join('\n') : '')
  return (
    <div className="tool">
      <Card title="Sliding-window profiles" icon={Activity} actions={<>
        <button className="pill sm" onClick={() => setP({ show: !p.show })}><SlidersHorizontal size={13} />Parameters</button>
        <button className="pill accent sm" disabled={busy} onClick={go}><LineChart size={13} />Build</button>
      </>}>
        <div className="small muted">
          GC, GC skew, its cumulative sum, local complexity and Tm are calculated in a sliding window;
          next to them, the regions beyond the parameter thresholds.
        </div>
        {p.show && settings && (
          <Expander open onToggle={() => setP({ show: false })} title="Profile parameters">
            <div className="row wrap">
              <Num label="Window" value={settings.window} onChange={(window) => setP({ settings: { ...settings, window } })} unit="nt" step={10} min={1} width={80} />
              <Num label="Step" value={settings.step} onChange={(step) => setP({ settings: { ...settings, step } })} unit="nt" step={5} min={1} width={80} />
              <Num label="Word for complexity" value={settings.complexityWord} onChange={(complexityWord) => setP({ settings: { ...settings, complexityWord } })} unit="nt" min={1} width={60} />
              <Num label="Tm window" value={settings.tmWindow} onChange={(tmWindow) => setP({ settings: { ...settings, tmWindow } })} unit="nt" step={5} min={2} width={70} />
              <Num label="Determined in the window from" value={settings.minDetermined} onChange={(minDetermined) => setP({ settings: { ...settings, minDetermined } })} step={0.1} min={0} max={1} width={70} />
            </div>
            <div className="small bold">Thresholds for the region list</div>
            <div className="row wrap">
              <Num label="Low GC" value={settings.gcLow} onChange={(gcLow) => setP({ settings: { ...settings, gcLow } })} unit="%" step={5} min={0} max={100} width={70} />
              <Num label="High GC" value={settings.gcHigh} onChange={(gcHigh) => setP({ settings: { ...settings, gcHigh } })} unit="%" step={5} min={0} max={100} width={70} />
              <Num label="Low complexity" value={settings.complexityLow} onChange={(complexityLow) => setP({ settings: { ...settings, complexityLow } })} step={0.05} min={0} max={1} width={70} />
              <Num label="Low Tm" value={settings.tmLow} onChange={(tmLow) => setP({ settings: { ...settings, tmLow } })} unit="°C" step={1} width={70} />
              <Num label="High Tm" value={settings.tmHigh} onChange={(tmHigh) => setP({ settings: { ...settings, tmHigh } })} unit="°C" step={1} width={70} />
              <span className="grow" />
              <button className="pill sm" onClick={reset}>Reset</button>
            </div>
            <div className="tiny muted">
              The Tm conditions are the program’s shared settings ({conditionsLine(tm)}). They are edited in the primer panel so that Tm is
              calculated the same everywhere. The thresholds are GCLab’s choice for plasmids of a few thousand base pairs, not biological constants.
            </div>
          </Expander>
        )}
        <ErrorNote error={error} />
        {busy && <Wait text="Calculating profiles" inline />}
      </Card>
      {!r && !busy && <Empty icon={LineChart} title="No profiles yet" text="Click “Build”: a window runs along the molecule, and the chart shows where the composition changes." />}
      {r && profile && used && (
        <>
          <Card title="Profile" icon={LineChart} result actions={<CopyButton text={tsv()} title="All windows as a table" label="Table" />}>
            <Segmented value={p.which} onChange={(which) => setP({ which })} items={WHICH} />
            <Chart profile={profile} which={p.which} onPick={select} />
            <div className="stats">
              <Stat label="Window" value={fmtInt(profile.window)} unit="nt" help={profile.window !== used.window && p.which !== 'cumulativeSkew' ? `requested ${used.window}` : undefined} />
              <Stat label="Step" value={fmtInt(profile.step)} unit="nt" help={profile.step !== used.step ? `requested ${used.step}` : undefined} />
              <Stat label="Windows" value={fmtInt(profile.points.length)} />
              <Stat label="No value" value={unknown === 0 ? 'no' : fmtInt(unknown)} tone={unknown ? 'warn' : undefined} help={unknown ? 'too many undetermined letters in the window' : undefined} />
              <Stat label="Molecule" value={fmtInt(profile.moleculeLength)} unit="nt" help={profile.circular ? 'circular' : 'linear'} />
            </div>
          </Card>
          <Card title="Extreme values" icon={Activity}>
            {r.summary.extremes.map(([kind, e]) => (
              <div key={kind} className="frag-row">
                <span className="bold" style={{ width: 190 }}>{kind}</span>
                {e ? <>
                  <span className="small">lowest <span className="mono bold">{fmt(e.min.value, kind.includes('GC, %') ? 1 : 3)}</span> <span className="muted">{fmtInt(e.min.start + 1)}..{fmtInt(e.min.end)}</span></span>
                  <span className="small">highest <span className="mono bold">{fmt(e.max.value, kind.includes('GC, %') ? 1 : 3)}</span> <span className="muted">{fmtInt(e.max.start + 1)}..{fmtInt(e.max.end)}</span></span>
                  <span className="grow" />
                  <button className="pill sm" onClick={() => select(e.min)}>Minimum</button>
                  <button className="pill sm" onClick={() => select(e.max)}>Maximum</button>
                </> : <span className="small muted">no values</span>}
              </div>
            ))}
            <div className="tiny muted">With equal values the first window is taken. For the cumulative skew the value refers to the right edge of the block.</div>
          </Card>
          <Card title={`Regions beyond the thresholds: ${fmtInt(r.summary.regions.length)}`} icon={Activity}>
            <div className="small muted">
              Low GC below {fmt(used.gcLow, 0)} %, high above {fmt(used.gcHigh, 0)} %, low complexity below {fmt(used.complexityLow, 2)} from
              of the possible in the window, Tm outside {fmt(used.tmLow, 0)}…{fmt(used.tmHigh, 0)} °C. Skew has no thresholds. Neighbouring windows beyond a threshold are merged into one region.
              <Help>The thresholds are program settings, not biological constants.</Help>
            </div>
            {r.summary.regions.length === 0
              ? <div className="small success-text">No profile went beyond the thresholds.</div>
              : r.summary.regions.map((x, i) => (
                <div key={i} className="frag-row">
                  <Chip tone="warn">{x.reason}</Chip>
                  <span className="mono small num" style={{ width: 130 }}>{fmtInt(x.start + 1)}..{fmtInt(x.end)}</span>
                  <span className="small muted" style={{ width: 150 }}>{fmtInt(x.length)} nt · {plural(x.windows, 'window', 'windows', 'windows')}</span>
                  <span className="small grow">extreme <span className="mono bold">{fmt(x.extreme, 1)}</span> <span className="muted">in the window from {fmtInt(x.extremeStart + 1)}</span></span>
                  <button className="pill sm" onClick={() => setSel({ start: x.start, end: Math.min(x.end, d.record.bases.length) })}>Select</button>
                </div>
              ))}
          </Card>
        </>
      )}
    </div>
  )
}

/** The profile as a line; every nth window is drawn when there are more points than pixels. */
function Chart({ profile, which, onPick }: { profile: Profile; which: Which; onPick: (p: Point) => void }) {
  const W = 980, H = 190, L = 54, R = 12, T = 12, B = 26
  const values = profile.points.map((x) => x.value).filter((v): v is number => v !== null)
  if (!values.length) return <div className="small muted">No values: every window has too many undetermined letters.</div>
  const lo = Math.min(...values), hi = Math.max(...values)
  const pad = (hi - lo) * 0.08 || Math.abs(hi) * 0.08 || 1
  const min = lo - pad, max = hi + pad
  const step = Math.max(1, Math.ceil(profile.points.length / (W - L - R)))
  const shown = profile.points.filter((_, i) => i % step === 0)
  const n = profile.moleculeLength
  const x = (pos: number) => L + ((W - L - R) * pos) / Math.max(n, 1)
  const y = (v: number) => T + (H - T - B) * (1 - (v - min) / Math.max(max - min, 1e-9))
  // On a circular molecule the last windows run through the origin (end below start): their centre comes back to
  // the left, so the line is broken there instead of being drawn across the whole picture.
  const centre = (pt: Point) => (pt.start + pt.length / 2) % Math.max(n, 1)
  const parts: string[] = []
  let previous = -1
  for (const pt of shown) {
    if (pt.value === null) { previous = -1; continue }
    const c = centre(pt)
    parts.push(`${c < previous || previous < 0 ? 'M' : 'L'}${x(c).toFixed(1)},${y(pt.value).toFixed(1)}`)
    previous = c
  }
  const line = parts.join(' ')
  const zero = min < 0 && max > 0 ? y(0) : null
  const ticks = [min, (min + max) / 2, max]
  return (
    <>
      <svg className="chart" viewBox={`0 0 ${W} ${H}`} role="img">
        <rect x={L} y={T} width={W - L - R} height={H - T - B} fill="none" stroke="var(--line)" />
        {ticks.map((v, i) => (
          <g key={i}>
            <line x1={L} x2={W - R} y1={y(v)} y2={y(v)} stroke="var(--line)" strokeDasharray={i === 1 ? '3 4' : undefined} opacity={i === 1 ? 0.7 : 0.4} />
            <text className="chart-text" x={L - 6} y={y(v) + 3} textAnchor="end" fontSize="10">{fmt(v, digitsOf(which))}</text>
          </g>
        ))}
        {zero !== null && <line x1={L} x2={W - R} y1={zero} y2={zero} stroke="var(--warm)" opacity={0.6} />}
        <path d={line} fill="none" stroke="var(--accent)" strokeWidth={1.4} />
        {[0, 0.25, 0.5, 0.75, 1].map((f) => (
          <text key={f} className="chart-text" x={x(n * f)} y={H - 8} textAnchor="middle" fontSize="10">{fmtInt(Math.round(n * f))}</text>
        ))}
        <text className="chart-text" x={L} y={H - 8} textAnchor="start" fontSize="10" opacity={0}>.</text>
      </svg>
      <div className="row wrap small muted">
        <span>{profile.kind}{unitOf(which) ? '' : ''}</span>
        <span className="grow" />
        {step > 1 && <span>the chart shows every {step}-th window of {fmtInt(profile.points.length)}; the table has all</span>}
        <button className="pill sm" onClick={() => { const best = profile.points.reduce((a, b) => ((b.value ?? -Infinity) > (a.value ?? -Infinity) ? b : a)); onPick(best) }}>Select the maximum</button>
      </div>
    </>
  )
}
