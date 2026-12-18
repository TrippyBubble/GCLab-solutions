// Small display helpers: names and colours of features, lanes that keep arcs from overlapping, number
// formatting. No biology is computed here: Tm, sites, digests and designs come from the core.

import type { Feature, Segment } from './types'

// Same order as the core's `SeqFeature::name` (label -> gene -> product -> locus_tag -> standard_name -> note),
// so a feature is not named one thing on the map and another in a report.
const NAME_KEYS = ['label', 'gene', 'product', 'locus_tag', 'standard_name', 'note']

export function featureName(f: Feature): string {
  for (const k of NAME_KEYS) {
    const q = f.qualifiers?.find((x) => x.key === k && x.value?.trim())
    if (q?.value) return q.value.length > 40 ? q.value.slice(0, 38) + '…' : q.value
  }
  return f.type
}

/** Russian name of a feature type, for lists. */
export function typeLabel(t: string): string {
  return ({
    CDS: 'protein (CDS)', gene: 'gene', promoter: 'promoter', terminator: 'terminator', rep_origin: 'origin of replication',
    primer_bind: 'primer binding site', misc_feature: 'element', protein_bind: 'protein binding site', RBS: 'RBS',
    regulatory: 'regulatory', source: 'source', mRNA: 'mRNA', enhancer: 'enhancer', polyA_signal: 'polyA signal',
    LTR: 'LTR', intron: 'intron', exon: 'exon', sig_peptide: 'signal peptide', misc_binding: 'binding site',
    oriT: 'oriT', mobile_element: 'mobile element', ncRNA: 'ncRNA', tRNA: 'tRNA', rRNA: 'rRNA',
  } as Record<string, string>)[t] ?? t
}

/** Colour of a feature on the map and in the sequence: its own (saved by ApE, Benchling, SnapGene or GCLab), else by type. */
export function featureColor(f: Feature | string): string {
  if (typeof f !== 'string') {
    for (const key of ['ApEinfo_fwdcolor', 'color']) {
      const v = f.qualifiers?.find((q) => q.key === key)?.value
      if (v && /^#[0-9a-fA-F]{6}$/.test(v)) return v
    }
  }
  const t = typeof f === 'string' ? f : f.type
  switch (t) {
    case 'CDS': case 'gene': case 'mRNA': case 'exon': return 'var(--f-cds)'
    case 'promoter': case 'enhancer': case 'regulatory': case 'RBS': return 'var(--f-promoter)'
    case 'terminator': case 'polyA_signal': return 'var(--f-terminator)'
    case 'rep_origin': case 'oriT': return 'var(--f-origin)'
    case 'primer_bind': return 'var(--f-primer)'
    case 'protein_bind': case 'misc_binding': case 'sig_peptide': case 'mat_peptide': return 'var(--f-binding)'
    default: return 'var(--f-misc)'
  }
}

/** Feature types offered when a feature is created or edited. */
export const COMMON_TYPES = ['CDS', 'gene', 'promoter', 'terminator', 'rep_origin', 'primer_bind', 'misc_feature', 'RBS', 'protein_bind', 'regulatory',
  'polyA_signal', 'enhancer', 'sig_peptide', 'LTR', 'repeat_region', 'misc_RNA', 'ncRNA', 'rRNA', 'tRNA', 'mRNA', 'exon', 'intron', "5'UTR", "3'UTR",
  'mobile_element', 'oriT', 'misc_binding', 'stem_loop', 'mat_peptide', 'variation', 'misc_difference']

/** NCBI's editorial marks: listed in the feature table, not drawn on the map or in the sequence. */
const EDITORIAL = new Set(['old_sequence', 'conflict', 'unsure', 'misc_difference', 'variation', 'modified_base', 'gap'])

/** Features worth drawing: no whole-record «source», no editorial marks, no `gene` that repeats a CDS or RNA of the same span. */
export function drawable(fs: Feature[]): Feature[] {
  const key = (f: Feature) => { const a = Math.min(...f.segments.map((s) => s.start)); const b = Math.max(...f.segments.map((s) => s.end)); return `${a}-${b}` }
  const products = new Set(fs.filter((f) => ['CDS', 'mRNA', 'rRNA', 'tRNA', 'ncRNA'].includes(f.type) && f.segments.length).map(key))
  return fs.filter((f) => f.segments.length > 0 && f.type !== 'source' && !EDITORIAL.has(f.type) && !(f.type === 'gene' && products.has(key(f))))
}

// MARK: Tags of a feature: kept in its /note as "tags: a, b", so they stay in the GenBank file

const TAG_PREFIX = 'tags:'
/** Files written by the earlier Russian interface keep their tags under «теги:»; they are read as well. */
const TAG_PREFIXES = [TAG_PREFIX, 'теги:']
const tagPrefix = (t: string) => TAG_PREFIXES.find((p) => t.toLowerCase().startsWith(p))
export function featureTags(f: Feature): string[] {
  const note = qualifier(f, 'note')
  for (const line of note.split(';')) {
    const t = line.trim()
    const p = tagPrefix(t)
    if (p) return t.slice(p.length).split(',').map((x) => x.trim()).filter(Boolean)
  }
  return []
}
export function withTags(f: Feature, tags: string[]): Feature {
  const rest = qualifier(f, 'note').split(';').map((x) => x.trim()).filter((x) => x && !tagPrefix(x))
  const clean = tags.map((x) => x.trim()).filter(Boolean)
  return withQualifier(f, 'note', [...rest, ...(clean.length ? [`${TAG_PREFIX} ${clean.join(', ')}`] : [])].join('; '))
}

export function featureStrand(f: Feature): number {
  return f.segments[0]?.strand ?? 0
}

/** Span of a feature on the forward strand, [start, end) with end possibly past n for an origin-crossing one. */
export function featureSpan(f: Feature, n: number, circular: boolean): { start: number; end: number } {
  const segs = [...f.segments].sort((a, b) => a.start - b.start)
  if (segs.length === 0) return { start: 0, end: 0 }
  // an origin-crossing feature is written as two segments [x, n) and [0, y)
  if (circular && segs.length >= 2 && segs[0].start === 0 && segs[segs.length - 1].end === n) {
    const wrapAt = segs.findIndex((s, i) => i > 0 && s.start !== segs[i - 1].end)
    if (wrapAt > 0) return { start: segs[wrapAt].start, end: n + segs[wrapAt - 1].end }
  }
  return { start: segs[0].start, end: segs[segs.length - 1].end }
}

export function featureLength(f: Feature): number {
  return f.segments.reduce((a, s: Segment) => a + (s.end - s.start), 0)
}

/** Greedy lanes: each span takes the first lane where it overlaps nothing. Spans may run past n (circular). */
export function lanes(spans: { start: number; end: number }[], n: number, circular: boolean): number[] {
  const order = spans.map((s, i) => ({ ...s, i })).sort((a, b) => (b.end - b.start) - (a.end - a.start))
  const taken: { start: number; end: number }[][] = []
  const out = new Array<number>(spans.length).fill(0)
  const overlaps = (a: { start: number; end: number }, b: { start: number; end: number }) => {
    const hit = (x: { start: number; end: number }, y: { start: number; end: number }) => x.start < y.end && y.start < x.end
    if (hit(a, b)) return true
    if (!circular || n <= 0) return false
    return hit({ start: a.start + n, end: a.end + n }, b) || hit(a, { start: b.start + n, end: b.end + n })
  }
  for (const s of order) {
    let lane = 0
    while (taken[lane]?.some((t) => overlaps(t, s))) lane++
    ;(taken[lane] ??= []).push(s)
    out[s.i] = lane
  }
  return out
}

const COMP: Record<string, string> = { A: 'T', T: 'A', G: 'C', C: 'G', U: 'A', R: 'Y', Y: 'R', K: 'M', M: 'K', S: 'S', W: 'W', B: 'V', V: 'B', D: 'H', H: 'D', N: 'N' }
export const complement = (s: string) => s.replace(/[A-Za-z]/g, (c) => { const u = COMP[c.toUpperCase()] ?? 'N'; return c === c.toUpperCase() ? u : u.toLowerCase() })

/** Bases [start, end) of a circular or linear sequence; end may run past n on a circular one. */
export function slice(bases: string, start: number, end: number): string {
  const n = bases.length
  if (end <= n) return bases.slice(start, end)
  return bases.slice(start) + bases.slice(0, end - n)
}

/** 2686 → "2,686" (a comma between thousands). */
export function fmtInt(v: number): string {
  return Math.round(v).toString().replace(/\B(?=(\d{3})+(?!\d))/g, ',')
}
export function fmt(v: number | null | undefined, digits = 1): string {
  if (v === null || v === undefined || !Number.isFinite(v)) return '—'
  return v.toFixed(digits).replace('-', '−')
}

/** n bp with the unit spelled for the size: "2,686 bp", "32.1 kb" for big ones. */
export function bp(n: number): string {
  return n >= 10000 ? `${fmt(n / 1000, 1)} kb` : `${fmtInt(n)} bp`
}

/** Bases the core sends as an array of ASCII codes (its `Vec<u8>` fields) as a string. */
export function text(s: number[] | string | null | undefined): string {
  if (!s) return ''
  if (typeof s === 'string') return s
  let out = ''
  for (let i = 0; i < s.length; i += 0x8000) out += String.fromCharCode(...s.slice(i, i + 0x8000))
  return out
}
export const candidateSeq = text

/** A string as the array of ASCII codes the core expects in nested `Vec<u8>` fields. */
export function bytes(s: string): number[] {
  const out = new Array<number>(s.length)
  for (let i = 0; i < s.length; i++) out[i] = s.charCodeAt(i) & 0xff
  return out
}

/** "1 read", "2 reads". `few` stays in the signature for callers written for three-form languages; English uses
 *  `one` for exactly one and `many` otherwise. */
export function plural(n: number, one: string, few: string, many: string): string {
  void few
  return `${fmtInt(n)} ${Math.abs(n) === 1 ? one : many}`
}

/** A new feature id, in the form the core writes (an upper-case UUID). */
export const newId = () => crypto.randomUUID().toUpperCase()

/** «1 201..1 450»: one-based, inclusive, as in GenBank. `end` may run past n on a circular molecule. */
export function rangeText(start: number, end: number, n: number): string {
  const e = end > n ? end - n : end
  return `${fmtInt(start + 1)}..${fmtInt(e === 0 ? n : e)}`
}

/** Qualifier value of a feature, or '' when it has none. */
export function qualifier(f: Feature, key: string): string {
  return f.qualifiers?.find((q) => q.key === key)?.value ?? ''
}

/** The feature with one qualifier set (or removed when the value is empty). */
export function withQualifier(f: Feature, key: string, value: string): Feature {
  const rest = f.qualifiers.filter((q) => q.key !== key)
  return { ...f, qualifiers: value.trim() ? [...rest, { key, value: value.trim() }] : rest }
}

export function gcPercent(s: string): number {
  if (!s.length) return 0
  let gc = 0
  for (const c of s) if (c === 'G' || c === 'C' || c === 'S' || c === 'g' || c === 'c' || c === 's') gc++
  return (gc / s.length) * 100
}
