// The three protein-search modes of annotation and what each costs and loses, as measured on 2026-12-19
// (442 RefSeq plasmids: 200 from the plasmid release, 242 held out from building the database; one thread of a cloud
// Xeon; the protein part of the search only). Shown in Settings → Annotation and under the annotation card.
// Every number comes from that one measurement; nothing here is estimated.

import type { ProteinSeeding } from './store'

export interface ModeFigures { id: ProteinSeeding; name: string; speed: string; speedNote: string; missed: number; weakest: string }

export const HITS_TOTAL = 6137

export const MODE_FIGURES: ModeFigures[] = [
  { id: 'exact', name: 'Exact', speed: '1×', speedNote: 'the reference', missed: 0, weakest: '—' },
  { id: 'balanced', name: 'Balanced', speed: '2.8–3.1×', speedNote: 'faster than exact', missed: 4, weakest: '≤ 38 %' },
  { id: 'fast', name: 'Fast', speed: '4.8–5.2×', speedNote: 'faster than exact', missed: 14, weakest: '≤ 38 %' },
]

export const MEASURED = 'Measured 19 Dec 2026 on 442 RefSeq plasmids (200 from the plasmid release, 242 held out from building the database), one thread of a cloud Xeon. Speed is the protein part of the search; DNA matching is the same in every mode. False hits checked on 100 shuffled plasmids.'
