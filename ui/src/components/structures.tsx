// Pictures of what a primer folds into: a hairpin and dimers. The pairs come from the core; here they are only
// laid out, as three text lines (strand, bonds, strand) or as the same grid drawn with nucleotide circles.

import { useState } from 'react'
import { fmt } from '../lib/seq'
import type { Dimer, Hairpin } from '../lib/types'
import { Segmented } from './ui'

interface Grid { top: string; bonds: string; bottom: string; loop: boolean }

/** First strand 5'→3' on top, second 3'→5' below; unpaired stretches inside the structure are padded with «-».
 *  For a hairpin both strands are the same oligo and the loop closes the right end. */
function layout(first: string, second: string, pairs: { first: number; second: number }[], hairpin: boolean): Grid {
  if (!pairs.length) return { top: '', bonds: '', bottom: '', loop: false }
  const head = pairs[0], tail = pairs[pairs.length - 1]
  const rev = (s: string) => s.split('').reverse().join('')
  const leftTop = first.slice(0, head.first), leftBottom = rev(second.slice(head.second + 1))
  const left = Math.max(leftTop.length, leftBottom.length)
  let top = leftTop.padStart(left), bottom = leftBottom.padStart(left), bonds = ' '.repeat(left)
  pairs.forEach((p, k) => {
    top += first[p.first]; bottom += second[p.second]; bonds += '|'
    const next = pairs[k + 1]
    if (!next) return
    const a = first.slice(p.first + 1, next.first), b = rev(second.slice(next.second + 1, p.second))
    const w = Math.max(a.length, b.length)
    top += a.padEnd(w, '-'); bottom += b.padEnd(w, '-'); bonds += ' '.repeat(w)
  })
  if (hairpin) {
    const loop = first.slice(tail.first + 1, tail.second)
    const half = Math.ceil(loop.length / 2)
    top += loop.slice(0, half); bottom += rev(loop.slice(half))
  } else {
    top += first.slice(tail.first + 1); bottom += rev(second.slice(0, tail.second))
  }
  return { top, bonds, bottom, loop: hairpin }
}

const BASE_COLOR: Record<string, string> = { A: '#2FA84F', C: '#2E5BFF', G: '#8A8F9C', T: '#FF383C', U: '#FF383C' }

function Drawing({ g }: { g: Grid }) {
  const step = 21, r = 8.5, y1 = 14, y2 = 46
  const n = Math.max(g.top.length, g.bottom.length)
  const width = n * step + (g.loop ? 26 : 8)
  const cell = (c: string, i: number, y: number) => c === ' ' || c === '-' || !c ? null : (
    <g key={`${y}:${i}`}>
      <circle cx={i * step + r + 2} cy={y} r={r} fill={BASE_COLOR[c.toUpperCase()] ?? 'var(--muted)'} opacity={0.9} />
      <text x={i * step + r + 2} y={y + 3.5} textAnchor="middle" fontSize={10} fontWeight={700} fill="#fff" fontFamily="var(--mono)">{c}</text>
    </g>
  )
  const lastTop = g.top.trimEnd().length - 1, lastBottom = g.bottom.trimEnd().length - 1
  return (
    <div style={{ overflowX: 'auto' }}>
      <svg width={width} height={62} role="img" aria-label="Structure">
        {g.bonds.split('').map((c, i) => c === '|' ? <line key={i} x1={i * step + r + 2} y1={y1 + r} x2={i * step + r + 2} y2={y2 - r} stroke="var(--muted)" strokeWidth={1.6} /> : null)}
        {g.loop && <path d={`M ${lastTop * step + 2 * r + 3} ${y1} C ${Math.max(lastTop, lastBottom) * step + 44} ${y1}, ${Math.max(lastTop, lastBottom) * step + 44} ${y2}, ${lastBottom * step + 2 * r + 3} ${y2}`} fill="none" stroke="var(--muted)" strokeWidth={1.4} />}
        {g.top.split('').map((c, i) => cell(c, i, y1))}
        {g.bottom.split('').map((c, i) => cell(c, i, y2))}
      </svg>
    </div>
  )
}

type Style = 'drawing' | 'text'
let styleMemo: Style = (localStorage.getItem('gc.structureStyle') as Style) ?? 'drawing'

function View({ g, style, single }: { g: Grid; style: Style; single?: boolean }) {
  if (style === 'drawing') return <Drawing g={g} />
  return (
    <div className="mono small selectable" style={{ whiteSpace: 'pre', overflowX: 'auto', lineHeight: 1.25 }}>
      {`5' ${g.top}${single ? '' : " 3'"}\n   ${g.bonds}\n3' ${g.bottom}${single ? '' : " 5'"}`}
    </div>
  )
}

/** A dimer of two oligos (or of two copies of one). */
export function DimerDiagram({ dimer, first, second, caption, style }: { dimer: Dimer; first: string; second: string; caption?: string; style: Style }) {
  return (
    <div className="col" style={{ gap: 4 }}>
      <div className="small muted">ΔG₃₇ {fmt(dimer.dG37, 1)} kcal/mol · {dimer.pairs.length} pairs · Tm {fmt(dimer.tm, 0)} °C{caption ? ` · ${caption}` : dimer.firstEnd3 || dimer.secondEnd3 ? " · 3'-end paired" : ''}</div>
      <View g={layout(first, second, dimer.pairs, false)} style={style} />
    </div>
  )
}

export function useStructureStyle(): [Style, (s: Style) => void] {
  const [s, set] = useState<Style>(styleMemo)
  return [s, (v) => { styleMemo = v; localStorage.setItem('gc.structureStyle', v); set(v) }]
}

export function StylePicker({ value, onChange }: { value: Style; onChange: (s: Style) => void }) {
  return <Segmented value={value} onChange={onChange} items={[{ id: 'drawing', label: 'Drawing' }, { id: 'text', label: 'Text' }]} />
}

/** The hairpin and the dimers of two copies of one primer. */
export function StructureDiagrams({ bases, hairpin, selfDimer, selfDimerEnd }: { bases: string; hairpin: Hairpin | null; selfDimer: Dimer | null; selfDimerEnd: Dimer | null }) {
  const [style, setStyle] = useStructureStyle()
  const pairs = (hairpin as any)?.pairs as { first: number; second: number }[] | undefined
  const same = selfDimer && selfDimerEnd && JSON.stringify(selfDimer.pairs) === JSON.stringify(selfDimerEnd.pairs)
  return (
    <div className="col" style={{ gap: 12 }}>
      <div><StylePicker value={style} onChange={setStyle} /></div>
      {hairpin && pairs && (
        <div className="col" style={{ gap: 4 }}>
          <div className="small muted">Hairpin: ΔG₃₇ {fmt(hairpin.dG37, 2)} kcal/mol · Tm {fmt(hairpin.tm, 0)} °C{Number((hairpin as any).count) > 1 ? ` · hairpins ${(hairpin as any).count}` : ''}</div>
          <View g={layout(bases, bases, pairs, true)} style={style} single />
        </div>
      )}
      {selfDimer && <DimerDiagram dimer={selfDimer} first={bases} second={bases} caption="the most stable" style={style} />}
      {selfDimerEnd && !same && <DimerDiagram dimer={selfDimerEnd} first={bases} second={bases} caption="with the 3'-end" style={style} />}
    </div>
  )
}
