// Shapes of what the engine answers. Field names are the core's own JSON.
// The records, features and the few results every screen shares are typed here; results of single tools are
// read where they are shown (see the core's Rust types for their fields).

export interface Segment { start: number; end: number; strand: number }
export interface Qualifier { key: string; value: string | null }
export interface Feature {
  id: string
  type: string
  segments: Segment[]
  qualifiers: Qualifier[]
  partialStart?: boolean
  partialEnd?: boolean
  ordered?: boolean
}
export interface SeqRecord {
  name: string
  definition: string
  accession: string
  version: string
  molecule: string
  circular: boolean
  division: string
  date: string | null
  bases: string
  features: Feature[]
  headerExtra: string[]
  recordsInFile: number
}
export interface Opened { path: string; name: string; source: string; note: string | null; records: SeqRecord[]; modified: number | null }

export interface FileNode { path: string; name: string; kind: 'folder' | 'sequence' | 'trace' | 'table' | 'text' | 'other'; size?: number; children?: FileNode[] }

export interface CutPair { top: number; bottom: number }
export interface EnzymeSite { enzyme: string; position: number; strand: number; length: number; cuts: CutPair[] }
export interface Enzyme { name: string; site: string; cutDirect: number; cutComplement: number; cutDirect2?: number | null; cutComplement2?: number | null; suppliers: string }
export interface Cutter {
  name: string
  site: string
  /** REBASE notation: G^AATTC, GGTCTC(1/5) */
  notation: string
  overhang: { kind: string; length: number }
  enzyme: Enzyme
  suppliers: string
  common: boolean
  unique: boolean
  methyl: boolean
  palindromic: boolean
  count: number
  cuts: number[]
  sites: EnzymeSite[]
  omitted: boolean
}
export interface Cutters { enzymes: Cutter[]; suppliers: Record<string, string>; dbVersion: string; reduced: boolean }
export interface Fragment { start: number; end: number; length: number; leftEnzyme: string | null; rightEnzyme: string | null; leftOverhang: string; rightOverhang: string }

export interface Orf { start: number; end: number; length: number; strand: number; frame: number; [k: string]: unknown }
export interface MotifHit { start: number; length: number; strand: number; mismatches: number; frame: number }

export interface TmConditions {
  method: string
  salt: string
  oligoNM: number
  monovalentMM: number
  divalentMM: number
  dntpMM: number
  dmsoPercent: number
  dmsoFactor: number
  formamideM: number
  heatCapacity: boolean
  magnesiumModel: boolean
  hairpins: boolean
}
export interface PrimerDesignSettings {
  minLength: number; maxLength: number; targetTm: number; tmTolerance: number; maxTmDifference: number
  gcMin: number; gcMax: number; gcClamp: boolean; maxPolyX: number; dimerDG: number; endDimerDG: number
  avoidHairpins: boolean; shift: number
}
/** `app.defaults`: the starting settings of every tool. */
export interface Defaults {
  tm: TmConditions
  tmPrimer3: TmConditions
  orf: Record<string, any>
  primerDesign: PrimerDesignSettings
  commonEnzymes: string[]
  [tool: string]: any
}

export interface Dimer { dG37: number; dH: number; dS: number; tm: number; pairs: { first: number; second: number }[]; firstEnd3: boolean; secondEnd3: boolean }
export interface Hairpin { stem: number; loop: number; dG37: number; tm: number; blocks3end?: boolean; [k: string]: unknown }
export interface PrimerReport {
  sequence: string
  length: number
  gc: number
  tm: number | null
  tmRange: [number, number] | null
  tmFull: number | null
  mismatchShift: number | null
  selfDimer: Dimer | null
  selfDimerEnd: Dimer | null
  endStability: number | null
  mw: number
  polyX: number
  gcClamp: number
  hairpin: Hairpin | null
  [k: string]: unknown
}
export interface PrimerSite { start: number; end: number; strand: number; annealed: number; mismatches: number; footprint: number; boundStart: number; boundEnd: number; [k: string]: unknown }
export interface PrimerCandidate { sequence: number[] | string; offset: number; tm: number; penalty: number; issues: string[]; acceptable: boolean }
export interface PrimerPair { forward: PrimerCandidate; reverse: PrimerCandidate; tmDifference: number; product: number; dimerNote: string | null; limit: number; acceptable: boolean }
