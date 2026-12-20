// The project folder on the left: a tree of folders and files — open,
// create (plasmid, fragment, primer, folder, note, table, a record from NCBI), add files, rename, duplicate,
// move by dragging, send to the Trash.

import { useState, type DragEvent, type MouseEvent } from 'react'
import { ChevronDown, ChevronRight, CircleDashed, HardDrive, Download, File, FileText, Folder, FolderOpen, Globe, Minus, MoveRight, Plus, RefreshCw, Table, Waves, type LucideIcon } from 'lucide-react'
import { copyText, isDesktop, pickFolder, rpc } from '../lib/api'
import { fail, openPath, refreshTree, relocateDocs, setFolder, setState, toast, useApp } from '../lib/store'
import { importFiles, openDropped, openFiles } from '../lib/open'
import { ask, confirm, menu, type MenuItem } from '../components/dialogs'
import { Sheet, Switch } from '../components/ui'
import type { FileNode } from '../lib/types'
import { fmt, fmtInt } from '../lib/seq'

const ICON: Record<FileNode['kind'], LucideIcon> = { folder: Folder, sequence: CircleDashed, trace: Waves, table: Table, text: FileText, other: File }
const dirOf = (p: string) => p.replace(/[\\/][^\\/]*$/, '')
const baseOf = (p: string) => p.split(/[\\/]/).pop() ?? p
const stemOf = (name: string) => name.replace(/\.[^.]+$/, '')

async function act(f: () => Promise<unknown>) {
  try { await f() } catch (e) { fail(e) }
  await refreshTree()
}

async function rename(node: FileNode) {
  const name = await ask({ title: 'Rename', value: node.kind === 'folder' ? node.name : stemOf(node.name), ok: 'Rename' })
  if (!name) return
  await act(async () => { const to = await rpc<string>('fs.rename', [node.path, name]); relocateDocs(node.path, to) })
}

async function trash(node: FileNode) {
  if (!(await confirm({ title: `Move “${node.name}” to the Trash?`, text: 'It can be restored from the Trash.', ok: 'Move to Trash', danger: true }))) return
  await act(async () => { await rpc('fs.trash', [node.path]); relocateDocs(node.path, null) })
}

async function newFolder(dir: string) {
  const name = await ask({ title: 'New folder', value: 'New folder', ok: 'Create' })
  if (name) await act(() => rpc('fs.createFolder', [dir, name]))
}

function nodeMenu(e: MouseEvent, node: FileNode) {
  e.preventDefault()
  e.stopPropagation()
  const dir = node.kind === 'folder' ? node.path : dirOf(node.path)
  const items: MenuItem[] = node.kind === 'folder'
    ? [
        { label: 'Create here…', onClick: () => setState({ sheet: { kind: 'newSequence', folder: dir } }) },
        { label: 'New folder', onClick: () => newFolder(dir) },
        { label: 'Add files…', onClick: () => importFiles(dir) },
        { label: '', sep: true },
      ]
    : [{ label: 'Open', onClick: () => openPath(node.path) }]
  items.push(
    { label: 'Duplicate', onClick: () => act(() => rpc('fs.copy', [[node.path], dirOf(node.path)])) },
    { label: 'Rename…', onClick: () => rename(node) },
    { label: 'Copy path', onClick: async () => { if (await copyText(node.path)) toast('Path copied', 'ok') } },
    { label: '', sep: true },
    { label: 'Move to Trash…', danger: true, onClick: () => trash(node) },
  )
  menu(e, items)
}

function Node({ node, depth, open, toggle }: { node: FileNode; depth: number; open: Set<string>; toggle: (p: string) => void }) {
  const cur = useApp((s) => s.docs.find((d) => d.id === s.doc)?.path)
  const [over, setOver] = useState(false)
  const Icon = node.kind === 'folder' ? (open.has(node.path) ? FolderOpen : Folder) : ICON[node.kind]
  const isFolder = node.kind === 'folder'
  const onDrop = async (e: DragEvent) => {
    e.preventDefault()
    e.stopPropagation()
    setOver(false)
    const dir = isFolder ? node.path : dirOf(node.path)
    if (e.dataTransfer.files.length) { await openDropped(e.dataTransfer.files, dir); return }
    const from = e.dataTransfer.getData('application/x-gclab-path')
    if (from && from !== dir && isFolder) await act(async () => { const to = await rpc<string>('fs.move', [from, dir]); relocateDocs(from, to) })
  }
  return (
    <>
      <button className={`side-row tree-row ${cur === node.path ? 'on' : ''} ${over ? 'drag-over' : ''}`} style={{ paddingLeft: 6 + depth * 14 }} draggable
        title={node.name}
        onDragStart={(e) => e.dataTransfer.setData('application/x-gclab-path', node.path)}
        onDragOver={(e) => { if (isFolder) { e.preventDefault(); setOver(true) } }} onDragLeave={() => setOver(false)} onDrop={onDrop}
        onClick={() => (isFolder ? toggle(node.path) : openPath(node.path))} onContextMenu={(e) => nodeMenu(e, node)}>
        {isFolder ? (open.has(node.path) ? <ChevronDown size={12} className="muted" /> : <ChevronRight size={12} className="muted" />) : <span style={{ width: 12 }} />}
        <Icon size={14} className={node.kind === 'sequence' ? 'accent-text' : 'muted'} />
        <span className="ellipsis grow">{isFolder ? node.name : stemOf(node.name)}</span>
        {isFolder ? <span className="count">{node.children?.length ?? 0}</span> : node.kind !== 'sequence' && <span className="count tiny">{node.name.split('.').pop()}</span>}
      </button>
      {isFolder && open.has(node.path) && (node.children?.length
        ? node.children.map((c) => <Node key={c.path} node={c} depth={depth + 1} open={open} toggle={toggle} />)
        : <div className="muted tiny" style={{ paddingLeft: 40 + depth * 14, lineHeight: '22px' }}>empty</div>)}
    </>
  )
}

export function FilesSide() {
  const folder = useApp((s) => s.folder)
  const tree = useApp((s) => s.tree)
  const docs = useApp((s) => s.docs)
  const outside = docs.filter((d) => folder && !d.path.startsWith(folder))
  const cur = useApp((s) => s.doc)
  const [open, setOpen] = useState<Set<string>>(() => new Set(JSON.parse(localStorage.getItem('gc.open') ?? '[]')))
  const toggle = (p: string) => setOpen((s) => { const n = new Set(s); if (n.has(p)) n.delete(p); else n.add(p); localStorage.setItem('gc.open', JSON.stringify([...n])); return n })
  if (!folder) return null
  const choose = async () => {
    const picked = isDesktop ? await pickFolder('Folder with sequences (GenBank, FASTA, SnapGene)', folder) : await ask({ title: 'Project folder', label: 'Path to the folder on this computer', value: folder, ok: 'Choose' })
    if (picked) await setFolder(picked)
  }
  const rootMenu = (e: MouseEvent) => {
    e.preventDefault()
    menu(e, [
      { label: 'New…', onClick: () => setState({ sheet: { kind: 'newSequence', folder } }) },
      { label: 'New folder', onClick: () => newFolder(folder) },
      { label: 'Add files…', onClick: () => importFiles(folder) },
      { label: '', sep: true },
      { label: 'Change folder…', onClick: choose },
      { label: 'Copy folder path', onClick: async () => { if (await copyText(folder)) toast('Path copied', 'ok') } },
    ])
  }
  const localOpen = !open.has('§local-closed')
  return (
    <aside className="side files" onContextMenu={rootMenu} onDragOver={(e) => e.preventDefault()} onDrop={(e) => { e.preventDefault(); if (e.dataTransfer.files.length) void openDropped(e.dataTransfer.files, folder) }}>
      <div className="side-section" onContextMenu={rootMenu}>
        <button className="pill icon ghost sm" style={{ width: 16 }} onClick={() => toggle('§local-closed')} aria-label="Show or hide">{localOpen ? <ChevronDown size={12} /> : <ChevronRight size={12} />}</button>
        <HardDrive size={12} /> Local folders
        <span className="spacer" />
        <button className="pill icon ghost sm" title="Refresh the list" onClick={() => refreshTree()}><RefreshCw size={13} /></button>
        <button className="pill icon ghost sm" title="New: plasmid, fragment, primer, folder, note, NCBI record" onClick={() => setState({ sheet: { kind: 'newSequence', folder } })}><Plus size={15} /></button>
      </div>
      {localOpen && (
        <>
          <div className="side-sub">
            <Folder size={13} />
            <button className="folder-name ellipsis" title={`${folder}\nClick to change the folder`} onClick={choose}>{baseOf(folder)}</button>
          </div>
          <div className="col" style={{ gap: 1 }}>
            {tree.map((n) => <Node key={n.path} node={n} depth={0} open={open} toggle={toggle} />)}
            {tree.length === 0 && <div className="muted small" style={{ padding: 10 }}>The folder is empty. Click “+” to create a sequence, or drag files here.</div>}
          </div>
        </>
      )}
      {outside.length > 0 && (
        <>
          <div className="side-head">Opened outside the folder</div>
          {outside.map((d) => (
            <button key={d.id} className={`side-row tree-row ${cur === d.id ? 'on' : ''}`} title={d.path} onClick={() => setState({ doc: d.id })}>
              <span style={{ width: 12 }} /><CircleDashed size={14} className="muted" /><span className="ellipsis grow">{d.name}</span>
            </button>
          ))}
        </>
      )}
    </aside>
  )
}

// MARK: Create

type Template = 'plasmid' | 'fragment' | 'primer' | 'folder' | 'note' | 'table' | 'ncbi'
const TEMPLATES: { id: Template | 'files' | 'open'; title: string; about: string; icon: LucideIcon }[] = [
  { id: 'plasmid', title: 'Plasmid', about: 'Circular DNA: map, restriction, primers', icon: CircleDashed },
  { id: 'fragment', title: 'Linear fragment', about: 'Linear DNA: gene, PCR product', icon: Minus },
  { id: 'primer', title: 'Primer', about: 'Oligonucleotide: Tm, hairpins, dimers', icon: MoveRight },
  { id: 'folder', title: 'Folder', about: 'Group files', icon: Folder },
  { id: 'note', title: 'Note', about: 'Text next to your constructs', icon: FileText },
  { id: 'table', title: 'Table', about: 'CSV: list of primers, strains', icon: Table },
  { id: 'ncbi', title: 'From NCBI', about: 'A Nucleotide record by accession', icon: Globe },
  { id: 'files', title: 'Add files', about: 'Copy into this folder: GenBank, FASTA, .dna and any others', icon: Download },
  { id: 'open', title: 'Open file', about: 'Open in place, without copying into the folder', icon: FolderOpen },
]

export function CreateSheet({ folder, start }: { folder: string; start?: Template }) {
  const [t, setT] = useState<Template | null>(start ?? null)
  const [name, setName] = useState('')
  const [text, setText] = useState('')
  const [circular, setCircular] = useState(true)
  const [busy, setBusy] = useState(false)
  const [error, setError] = useState<string | null>(null)
  const close = () => setState({ sheet: null })
  const bases = text.split('\n').filter((l) => !l.startsWith('>')).join('').replace(/[^A-Za-z]/g, '')
  const go = async (f: () => Promise<string | null>) => {
    setBusy(true)
    setError(null)
    try {
      const path = await f()
      await refreshTree()
      if (path) await openPath(path)
      close()
    } catch (e: any) { setError(e?.message ?? String(e)) } finally { setBusy(false) }
  }
  const pick = (id: Template | 'files' | 'open') => {
    if (id === 'files') { close(); void importFiles(folder); return }
    if (id === 'open') { close(); void openFiles(); return }
    setCircular(id === 'plasmid')
    setError(null)
    setT(id)
  }
  const where = baseOf(folder)
  if (!t) {
    return (
      <Sheet title={<>Create <span className="muted small" style={{ fontWeight: 400 }}>in the folder “{where}”</span></>} onClose={close} size="wide">
        <div className="template-grid">
          {TEMPLATES.map((x) => (
            <button key={x.id} className="template" onClick={() => pick(x.id)}>
              <span className="tile tinted" style={{ width: 34, height: 34, borderRadius: 10 }}><x.icon size={16} /></span>
              <span><b>{x.title}</b><small>{x.about}</small></span>
            </button>
          ))}
        </div>
      </Sheet>
    )
  }
  const back = <button className="pill" onClick={() => setT(null)}>Back</button>
  const err = error && <div className="danger-text small" style={{ marginTop: 8 }}>{error}</div>
  if (t === 'ncbi') {
    return (
      <Sheet title="Download from NCBI Nucleotide" onClose={close}
        foot={<>{back}<span className="grow" /><button className="pill" onClick={close}>Cancel</button><button className="pill accent" disabled={busy || !name.trim()} onClick={() => go(() => rpc<string>('ncbi.fetch', [name.trim(), folder], 'Downloading the record from NCBI'))}>Download</button></>}>
        <input autoFocus className="input" style={{ width: '100%' }} placeholder="Accession, for example L09137 (pUC19) or NC_001416" value={name} onChange={(e) => setName(e.target.value)} onKeyDown={(e) => e.key === 'Enter' && name.trim() && go(() => rpc<string>('ncbi.fetch', [name.trim(), folder], 'Downloading the record from NCBI'))} />
        <div className="muted tiny" style={{ marginTop: 8 }}>Requested from NCBI E-utilities (efetch, rettype=gbwithparts). Large genomes (files over 30 MB) are not downloaded. The network is needed only here.</div>
        {err}
      </Sheet>
    )
  }
  if (t === 'folder' || t === 'note' || t === 'table') {
    const make = () => go(async () => {
      if (t === 'folder') { await rpc('fs.createFolder', [folder, name]); return null }
      return rpc<string>('fs.createText', [folder, name, t === 'note' ? 'md' : 'csv', t === 'note' ? `# ${name.trim()}\n\n` : 'Name,Sequence,Note\n'])
    })
    return (
      <Sheet title={t === 'folder' ? 'New folder' : t === 'note' ? 'New note' : 'New table'} onClose={close}
        foot={<>{back}<span className="grow" /><button className="pill" onClick={close}>Cancel</button><button className="pill accent" disabled={busy || !name.trim()} onClick={make}>Create</button></>}>
        <input autoFocus className="input" style={{ width: '100%' }} placeholder="Name" value={name} onChange={(e) => setName(e.target.value)} onKeyDown={(e) => e.key === 'Enter' && name.trim() && make()} />
        {err}
      </Sheet>
    )
  }
  if (t === 'primer') {
    const make = () => go(() => rpc<string>('fs.newSequence', [folder, name, text, false, 'fasta']))
    return (
      <Sheet title="Primer" onClose={close}
        foot={<>{back}<span className="grow" /><button className="pill" onClick={close}>Cancel</button><button className="pill accent" disabled={busy || !name.trim() || bases.length < 8} onClick={make}>Create</button></>}>
        <div className="col" style={{ gap: 8 }}>
          <input autoFocus className="input" placeholder="Name, for example pBR-bla-F" value={name} onChange={(e) => setName(e.target.value)} />
          <textarea className="textarea mono" rows={3} placeholder="Sequence 5'→3'" value={text} onChange={(e) => setText(e.target.value)} />
          <PrimerPreview text={text} />
          {err}
        </div>
      </Sheet>
    )
  }
  const make = () => go(() => rpc<string>('fs.newSequence', [folder, name, text, circular, 'gb']))
  return (
    <Sheet title="New sequence" onClose={close} size="wide"
      foot={<><span className="muted small num">{fmtInt(bases.length)} nt</span>{back}<span className="grow" /><button className="pill" onClick={close}>Cancel</button><button className="pill accent" disabled={busy || !name.trim() || !text.trim()} onClick={make}>Create</button></>}>
      <div className="col" style={{ gap: 10 }}>
        <input autoFocus className="input" placeholder="Name" value={name} onChange={(e) => setName(e.target.value)} />
        <Switch checked={circular} onChange={setCircular} label="Circular (plasmid)" />
        <div className="muted tiny">Sequence (you can paste a whole FASTA or GenBank)</div>
        <textarea className="textarea mono" rows={9} value={text} onChange={(e) => setText(e.target.value)} />
        {err}
      </div>
    </Sheet>
  )
}

/** Length, GC and Tm of the typed primer, from the core. */
function PrimerPreview({ text }: { text: string }) {
  const tm = useApp((s) => s.tm)
  const [r, setR] = useState<{ key: string; length: number; gc: number; tm: number | null } | null>(null)
  const clean = text.toUpperCase().replace(/[^A-Z]/g, '')
  if (clean.length >= 8 && r?.key !== clean && tm) {
    void rpc<any>('primer.analyze', [clean, null, null, tm]).then((x) => setR({ key: clean, length: x.length, gc: x.gc, tm: x.tm })).catch(() => {})
  }
  if (clean.length < 8) return <div className="muted tiny">Only A, C, G, T and IUPAC codes; spaces and digits are dropped.</div>
  if (!r || r.key !== clean) return null
  return <div className="row" style={{ gap: 18 }}><span>Length <b className="num">{r.length} nt</b></span><span>GC <b className="num">{fmt(r.gc)}%</b></span><span>Tm <b className="num">{r.tm === null ? '—' : `${fmt(r.tm)} °C`}</b></span></div>
}
