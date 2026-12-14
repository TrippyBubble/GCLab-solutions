// Small pure helpers of the analysis screens, kept out of the components so they can be tested.

export interface BasePair { first: number; second: number }

/** Helices, hairpin loops and branching of a folded structure, counted from the nesting of its pairs. */
export function structureShape(pairs: BasePair[]) {
  const sorted = [...pairs].sort((a, b) => a.first - b.first)
  const children = sorted.map(() => 0)
  const parent = sorted.map(() => -1)
  const stack: number[] = []
  for (let i = 0; i < sorted.length; i++) {
    while (stack.length && sorted[stack[stack.length - 1]].second < sorted[i].first) stack.pop()
    const top = stack[stack.length - 1]
    if (top !== undefined) { children[top] += 1; parent[i] = top }
    stack.push(i)
  }
  let helices = 0, hairpins = 0, run = 0, longest = 0
  for (let i = 0; i < sorted.length; i++) {
    if (children[i] === 0) hairpins += 1
    const up = parent[i]
    // A pair continues its parent's helix when it is the parent's only child and lies right inside it.
    const stacked = up >= 0 && children[up] === 1 && sorted[up].first + 1 === sorted[i].first && sorted[up].second - 1 === sorted[i].second
    if (stacked) run += 1
    else { helices += 1; longest = Math.max(longest, run); run = 1 }
  }
  longest = Math.max(longest, run)
  return { helices, hairpins, branching: children.some((c) => c >= 2), longestHelix: longest }
}

/** A stretch of a molecule as text, written through the origin when it runs past the end. */
export function spanText(start: number, length: number, n: number, group = (v: number) => String(v)): string {
  if (length <= 0 || n <= 0) return '—'
  const end = start + length
  return end <= n ? `${group(start + 1)}..${group(end)}` : `${group(start + 1)}..${group(n)}, 1..${group(end - n)}`
}

/** 3,2·10¹¹ — a count of molecules the way a person reads it. */
export function copiesText(value: number, fmt: (v: number, digits: number) => string): string {
  if (!(value > 0) || !isFinite(value)) return '—'
  const power = Math.floor(Math.log10(value))
  const mantissa = value / Math.pow(10, power)
  const digits = '⁰¹²³⁴⁵⁶⁷⁸⁹'
  const exponent = String(power).split('').map((c) => (c === '-' ? '⁻' : digits[Number(c)])).join('')
  return `${fmt(mantissa, 1)}·10${exponent}`
}

/** The working memory the core needs to fold a sequence: 24 bytes per pair of positions. */
export function foldMemoryText(length: number, fmt: (v: number, digits: number) => string): string {
  const bytes = 24 * length * length
  return bytes >= 1e9 ? `${fmt(bytes / 1e9, 1)} ГБ` : bytes >= 1e6 ? `${fmt(bytes / 1e6, 0)} МБ` : `${fmt(bytes / 1e3, 0)} КБ`
}
