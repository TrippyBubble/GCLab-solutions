// Analysis tab: annotation against a database of known elements plus the related calculations, clone comparison,
// multiple alignment, sliding-window profiles and RNA folding. Each group lives in its own file.

import { GroupBar } from '../components/tools'
import { setGroup, useApp, type Doc } from '../lib/store'
import { ToolsPanel } from './analysis/Tools'
import { ClonesPanel } from './analysis/Clones'
import { AlignPanel } from './analysis/Align'
import { ProfilesPanel } from './analysis/Profiles'
import { RnaPanel } from './analysis/Rna'

type Group = 'tools' | 'clones' | 'align' | 'profiles' | 'rna'
const GROUPS: { id: Group; label: string }[] = [
  { id: 'tools', label: 'Annotation' },
  { id: 'clones', label: 'Clones' },
  { id: 'align', label: 'Alignment' },
  { id: 'profiles', label: 'Profiles' },
  { id: 'rna', label: 'RNA folding' },
]

export function AnalysisTab({ d }: { d: Doc }) {
  const group = useApp((s) => (s.groups.analysis as Group) ?? 'tools')
  return (
    <>
      <GroupBar items={GROUPS} value={group} onChange={(g) => setGroup('analysis', g)} />
      {group === 'clones' ? <ClonesPanel d={d} />
        : group === 'align' ? <AlignPanel d={d} />
        : group === 'profiles' ? <ProfilesPanel d={d} />
        : group === 'rna' ? <RnaPanel d={d} />
        : <ToolsPanel d={d} />}
    </>
  )
}
