// A virtual agarose gel: a marker lane and sample lanes. Band positions come from the core (`gel.position`),
// the ladders too (`gel.ladders`).

import { useEffect, useState } from 'react'
import { batch, rpc } from '../lib/api'
import { fmtInt } from '../lib/seq'
import { Select } from './ui'

export interface GelLane { label: string; bands: { size: number; strong?: boolean }[] }
interface Ladder { name: string; sizes: number[] }

let ladderCache: Ladder[] | null = null
export function useLadders(): Ladder[] {
  const [l, setL] = useState<Ladder[]>(ladderCache ?? [])
  useEffect(() => { if (!ladderCache) rpc<Ladder[]>('gel.ladders').then((v) => { ladderCache = v; setL(v) }).catch(() => {}) }, [])
  return l
}

export function Gel({ lanes, height = 300 }: { lanes: GelLane[]; height?: number }) {
  const ladders = useLadders()
  const [name, setName] = useState(() => localStorage.getItem('gc.ladder') ?? '')
  const ladder = ladders.find((l) => l.name === name) ?? ladders[0]
  const [pos, setPos] = useState<Map<number, number>>(new Map())
  const sizes = [...new Set([...(ladder?.sizes ?? []), ...lanes.flatMap((l) => l.bands.map((b) => b.size))])]
  const key = `${ladder?.name}|${sizes.join(',')}`
  useEffect(() => {
    if (!ladder) return
    let live = true
    batch<number>(sizes.map((s) => ['gel.position', [s, ladder.sizes]])).then((r) => {
      if (live) setPos(new Map(sizes.map((s, i) => [s, r[i] ?? 0.5])))
    }).catch(() => {})
    return () => { live = false }
  }, [key]) // eslint-disable-line react-hooks/exhaustive-deps
  if (!ladder) return null
  const left = 46, top = 34, laneW = 46
  const all: (GelLane & { marker?: boolean })[] = [{ label: 'M', bands: ladder.sizes.map((size) => ({ size })), marker: true }, ...lanes]
  const H = height - top - 12
  const width = left + all.length * laneW + 8
  const y = (size: number) => top + (pos.get(size) ?? 0.5) * H
  return (
    <div className="gel">
      <Select value={ladder.name} onChange={(v) => { localStorage.setItem('gc.ladder', v); setName(v) }} items={ladders.map((l) => ({ id: l.name, label: l.name }))} width={Math.max(width, 200)} title="Маркер длин" />
      <svg viewBox={`0 0 ${width} ${height}`} width={width} height={height} style={{ marginTop: 6 }} role="img" aria-label={`Гель, ${all.length} дорожек`}>
        <rect x={left - 4} y={top - 8} width={all.length * laneW + 8} height={H + 14} rx={8} className="gel-bg" />
        <text x={left - 10} y={top - 15} textAnchor="end" className="gel-text out">п.н.</text>
        {pos.size > 0 && ladder.sizes.map((s) => <text key={s} x={left - 10} y={y(s) + 3} textAnchor="end" className="gel-text out">{fmtInt(s)}</text>)}
        {all.map((lane, i) => {
          const x = left + i * laneW
          return (
            <g key={i}>
              <rect x={x + 7} y={top - 6} width={laneW - 14} height={6} className="gel-well" />
              <text x={x + laneW / 2} y={top - 15} textAnchor="middle" className="gel-text out bold">{lane.label.slice(0, 7)}</text>
              {pos.size > 0 && lane.bands.map((b, k) => (
                <rect key={k} x={x + 7} y={y(b.size) - (b.strong ? 2.5 : 1.5)} width={laneW - 14} height={b.strong ? 5 : 3} rx={1.5} className="gel-band" style={{ opacity: b.strong ? 0.95 : 0.72 }}>
                  <title>{fmtInt(b.size)} п.н.{b.strong ? ' (несколько фрагментов)' : ''}</title>
                </rect>
              ))}
            </g>
          )
        })}
      </svg>
    </div>
  )
}
