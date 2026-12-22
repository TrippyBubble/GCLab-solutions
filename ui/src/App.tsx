// The window, as in YourLab and FlowLab: a top line with a capsule and the open files as tabs, a rail of
// tiles on the left (the tabs of the editor), the project folder beside it, and one centre card with
// the open document: its header, the chosen tab and the line about the selection.

import { useEffect, useState, type CSSProperties, type DragEvent } from 'react'
import { Activity, AudioWaveform, CircleDot, Crosshair, Dna, FolderSearch, Info, Layers, Moon, MoveHorizontal, PanelLeft, Plus, Scissors, Settings, Sun, X, type LucideIcon } from 'lucide-react'
import { isMac, isDesktop, isWeb, onMenu, onWaits, pendingWaits, type PendingWait } from './lib/api'
import { boot, closeDoc, currentDoc, getState, redo, saveNow, setSel, setSide, setState, setTab, setTheme, undo, useApp, type TabId } from './lib/store'
import { importFiles, openDropped, openFiles } from './lib/open'
import { Tile, Wait } from './components/ui'
import { Dialogs, menu } from './components/dialogs'
import { Splitter, usePaneSize } from './components/panes'
import { UpdateCorner } from './components/updater'
import { EnzymeSetsSheet } from './components/enzymeSets'
import { CreateSheet, FilesSide } from './screens/Files'
import { DocHeader, StatusBar } from './screens/Editor'
import { MapTab } from './screens/MapTab'
import { RestrictionTab } from './screens/Restriction'
import { PrimersTab } from './screens/PrimersTab'
import { CrisprTab } from './screens/Crispr'
import { GenesTab } from './screens/Genes'
import { AssemblyTab } from './screens/Assembly'
import { SequencingTab } from './screens/Sequencing'
import { AnalysisTab } from './screens/Analysis'
import { ProjectSearch } from './screens/ProjectSearch'
import { AboutSheet, FileDoc, SettingsSheet, Start } from './screens/Other'
import { closed, isTrial, TrialNote } from './web/trial'
import { LangSwitch } from './web/LangSwitch'

const tabs: { id: TabId; title: string; label: string; icon: LucideIcon }[] = [
  { id: 'map', title: 'Map, linear view and sequence', label: 'Map', icon: CircleDot },
  { id: 'analysis', title: 'Analysis: annotation, clones, alignment, profiles, RNA folding', label: 'Analysis', icon: Activity },
  { id: 'restriction', title: 'Restriction: sites, buffers, methylation', label: 'Restriction', icon: Scissors },
  { id: 'primers', title: 'Primers and PCR, mutagenesis, qPCR', label: 'Primers', icon: MoveHorizontal },
  { id: 'crispr', title: 'CRISPR: guide design', label: 'CRISPR', icon: Crosshair },
  { id: 'genes', title: 'Genes and protein: ORFs, gene finding, protein properties, codons', label: 'Genes', icon: Dna },
  { id: 'assembly', title: 'Assembly: Gibson, ligation, Golden Gate, overlap PCR, strategy', label: 'Assembly', icon: Layers },
  { id: 'sequencing', title: 'Sequencing: reads and plan', label: 'Sequencing', icon: AudioWaveform },
  { id: 'project', title: 'Search across all project files', label: 'Search', icon: FolderSearch },
]

function DocTabs() {
  const docs = useApp((s) => s.docs)
  const cur = useApp((s) => s.doc)
  return (
    <div className="tabs">
      {docs.map((d) => (
        <button key={d.id} className={`tab ${d.id === cur ? 'on' : ''}`} onClick={() => setState({ doc: d.id })} title={d.path}
          onContextMenu={(e) => { e.preventDefault(); menu(e, [{ label: 'Close Tab', onClick: () => closeDoc(d.id) }, { label: 'Close Other Tabs', disabled: docs.length < 2, onClick: () => docs.filter((x) => x.id !== d.id).forEach((x) => closeDoc(x.id)) }]) }}>
          <span className="label">{d.dirty ? '• ' : ''}{d.name}</span>
          <span className="x" role="button" aria-label="Close" onClick={(e) => { e.stopPropagation(); closeDoc(d.id) }}><X size={11} /></span>
        </button>
      ))}
    </div>
  )
}

/** Whatever the app is waiting for longer than 300 ms, in one calm line. */
function WaitChip() {
  const [w, setW] = useState<PendingWait | null>(null)
  useEffect(() => {
    let timer: ReturnType<typeof setTimeout> | undefined
    const update = () => {
      clearTimeout(timer)
      const oldest = pendingWaits()[0] ?? null
      if (!oldest) return setW(null)
      const age = Date.now() - oldest.since
      if (age >= 300) setW(oldest)
      else timer = setTimeout(update, 300 - age)
    }
    const off = onWaits(update)
    return () => { off(); clearTimeout(timer) }
  }, [])
  if (!w) return null
  return <div className="wait-chip"><Wait key={w.id} text={w.text} since={w.since} /></div>
}

const inField = () => { const a = document.activeElement; return !!a && (a.tagName === 'INPUT' || a.tagName === 'TEXTAREA' || a.tagName === 'SELECT') }

/** What a menu item or its shortcut does. Undo and «select all» go to the text field when the cursor is in one. */
function command(what: string) {
  const s = getState()
  const d = currentDoc(s)
  const seq = d && d.kind === 'sequence' ? d : null
  switch (what) {
    case 'open': void openFiles(); break
    case 'new': if (s.folder) setState({ sheet: { kind: 'newSequence', folder: s.folder } }); break
    case 'ncbi': if (s.folder) setState({ sheet: { kind: 'ncbi', folder: s.folder } }); break
    case 'import': void importFiles(); break
    case 'close': if (d) closeDoc(d.id); break
    case 'save': if (seq) void saveNow(seq.id); break
    case 'undo': if (inField()) document.execCommand('undo'); else if (seq) undo(seq.id); break
    case 'redo': if (inField()) document.execCommand('redo'); else if (seq) redo(seq.id); break
    case 'select-all': { const a = document.activeElement as HTMLInputElement | null; if (inField()) a?.select?.(); else if (seq) setSel({ start: 0, end: seq.record.bases.length }) } break
    case 'find': if (seq) setState((x) => ({ findRequest: x.findRequest + 1 })); break
    case 'about': setState({ sheet: { kind: 'about' } }); break
    case 'settings': setState({ sheet: { kind: 'settings' } }); break
    case 'files': setSide(!s.side); break
    case 'theme': setTheme(s.theme === 'dark' ? 'light' : 'dark'); break
  }
}

export function App() {
  const tab = useApp((s) => s.tab)
  const theme = useApp((s) => s.theme)
  const toasts = useApp((s) => s.toasts)
  const ready = useApp((s) => !!s.defaults && !!s.folder)
  const doc = useApp(currentDoc)
  const hasDocs = useApp((s) => s.docs.length > 0)
  const side = useApp((s) => s.side)
  const sheet = useApp((s) => s.sheet)
  const [dragOver, setDragOver] = useState(false)
  // a red dot on Settings until they are opened once, so a new user looks at what is there
  const [settingsSeen, setSettingsSeen] = useState(() => localStorage.getItem('gc.settingsSeen') === '1')
  useEffect(() => { if (sheet?.kind === 'settings' && !settingsSeen) { localStorage.setItem('gc.settingsSeen', '1'); setSettingsSeen(true) } }, [sheet, settingsSeen])
  const [sideW, setSideW, resetSideW] = usePaneSize('files', 236, 170, 460)

  useEffect(() => {
    void boot()
    return onMenu(command)
  }, [])
  useEffect(() => {
    // in a browser the same shortcuts as the desktop menu (there the menu handles them)
    if (isDesktop) return
    const onKey = (e: KeyboardEvent) => {
      if (!(e.metaKey || e.ctrlKey)) return
      const k = e.key.toLowerCase()
      const what = k === 'o' ? 'open' : k === 's' ? 'save' : k === 'f' ? 'find' : k === 'z' ? (e.shiftKey ? 'redo' : 'undo') : k === 'y' ? 'redo' : null
      if (!what || ((what === 'undo' || what === 'redo') && inField())) return
      e.preventDefault()
      command(what)
    }
    window.addEventListener('keydown', onKey)
    return () => window.removeEventListener('keydown', onKey)
  }, [])

  const onDrop = (e: DragEvent) => {
    e.preventDefault()
    setDragOver(false)
    if (e.dataTransfer.files.length) void openDropped(e.dataTransfer.files)
  }
  const mac = isDesktop && isMac
  const seq = doc && doc.kind === 'sequence' ? doc : null
  const showTabs = !!seq || tab === 'project'
  return (
    <div className={`window ${side ? '' : 'no-side'} ${mac ? 'mac' : ''} ${dragOver ? 'drag-over-window' : ''}`} style={{ '--side-w': `${sideW}px` } as CSSProperties}
      onDragOver={(e) => { if (e.dataTransfer.types.includes('Files')) { e.preventDefault(); setDragOver(true) } }} onDragLeave={(e) => { if (e.currentTarget === e.target) setDragOver(false) }} onDrop={onDrop}>
      <div className="topline" data-tauri-drag-region>
        <span className="brand" data-tauri-drag-region><span className="brand-mark">GC</span><b>GCLab</b></span>
        <button className="glass-circle" style={{ width: 40, height: 40 }} onClick={() => command('new')} title="New: plasmid, fragment, primer, NCBI record (⌘N)"><Plus size={17} /></button>
        {hasDocs ? <DocTabs /> : <div className="top-spacer" data-tauri-drag-region />}
        <div className="top-actions">
          {isWeb && <LangSwitch />}
          <button className="glass-circle" style={{ width: 36, height: 36 }} onClick={() => setTheme(theme === 'dark' ? 'light' : 'dark')} title="Light or Dark Theme">{theme === 'dark' ? <Sun size={16} /> : <Moon size={16} />}</button>
        </div>
      </div>
      <nav className="rail">
        <div className="rail-scroll">
          {tabs.map((x) => {
            const usable = !!seq || x.id === 'project'
            return (
              <button key={x.id} className={`rail-tile ${usable && showTabs && tab === x.id ? 'on' : ''}`} title={x.title} disabled={!usable} onClick={() => setTab(x.id)}>
                <Tile icon={x.icon} size={36} active={usable && showTabs && tab === x.id} />
                {closed(x.id) && <span className="rail-lock" />}
                <span className="cap">{x.label}</span>
              </button>
            )
          })}
        </div>
        <div className="rail-bottom">
          <div className="rail-sep" />
          <button className="pill icon ghost" title="Project files" onClick={() => setSide(!side)}><PanelLeft size={16} /></button>
          <button className="pill icon ghost settings-btn" title={settingsSeen ? 'Settings' : 'Settings — have a look at what can be tuned'} onClick={() => command('settings')}>
            <Settings size={16} />{!settingsSeen && <span className="notice-dot" />}
          </button>
          <button className="pill icon ghost" title="About" onClick={() => command('about')}><Info size={16} /></button>
          <UpdateCorner />
        </div>
      </nav>
      {side && ready && <FilesSide />}
      {side && ready && <Splitter dir="x" size={sideW} sign={1} onSize={setSideW} onReset={resetSideW}
        style={{ gridRow: 2, gridColumn: 2, justifySelf: 'end', position: 'relative', marginRight: -4, height: '100%' }} />}
      <main className="center">
        {!ready ? null : isTrial && closed(tab) ? <TrialNote title={tabs.find((x) => x.id === tab)!.label} /> : tab === 'project' && (!doc || doc.kind === 'sequence') ? (
          <>
            {seq && <DocHeader d={seq} />}
            <ProjectSearch d={seq} />
            {seq && <StatusBar d={seq} />}
          </>
        ) : !doc ? <Start /> : !seq ? <FileDoc key={doc.id} d={doc} /> : (
          <>
            <DocHeader d={seq} />
            {tab === 'map' ? <MapTab d={seq} />
              : tab === 'restriction' ? <RestrictionTab d={seq} />
              : tab === 'primers' ? <PrimersTab d={seq} />
              : tab === 'crispr' ? <CrisprTab d={seq} />
              : tab === 'genes' ? <GenesTab d={seq} />
              : tab === 'assembly' ? <AssemblyTab d={seq} />
              : tab === 'sequencing' ? <SequencingTab d={seq} />
              : <AnalysisTab d={seq} />}
            <StatusBar d={seq} />
          </>
        )}
      </main>
      <WaitChip />
      <Dialogs />
      {sheet?.kind === 'newSequence' && <CreateSheet folder={sheet.folder} />}
      {sheet?.kind === 'ncbi' && <CreateSheet folder={sheet.folder} start="ncbi" />}
      {sheet?.kind === 'settings' && <SettingsSheet />}
      {sheet?.kind === 'about' && <AboutSheet />}
      {sheet?.kind === 'enzymeSets' && <EnzymeSetsSheet />}
      {dragOver && <div className="drop-hint">Drop the files to add them to the project folder</div>}
      {toasts.map((t, i) => <div key={t.id} className={`toast ${t.kind}`} style={{ bottom: 26 + i * 46 }}>{t.text}</div>)}
    </div>
  )
}
