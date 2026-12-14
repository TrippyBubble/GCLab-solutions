// Getting files into the app: the open dialog (a file stays where it is), import into the project folder
// (a copy), and files dropped on the window (copied into the folder, since a drop gives bytes, not a path).

import { fileToBase64, isDesktop, pickBrowserFiles, pickFiles, rpc } from './api'
import { fail, getState, openPath, refreshTree, SEQ_EXT, TRACE_EXT } from './store'

const OPEN_EXT = [...SEQ_EXT, ...TRACE_EXT, 'txt', 'md', 'csv', 'tsv']

/** Copies picked File objects into a folder of the project; returns their new paths. */
export async function importFileObjects(files: FileList | File[], folder?: string): Promise<string[]> {
  const dir = folder ?? getState().folder
  if (!dir) return []
  const out: string[] = []
  for (const f of Array.from(files)) {
    try { out.push(await rpc<string>('doc.importBytes', [dir, f.name, await fileToBase64(f)], `Добавляю ${f.name}`)) } catch (e) { fail(e) }
  }
  await refreshTree()
  return out
}

/** Open… (⌘O): on the desktop the file opens in place; in a browser it is first copied into the folder. */
export async function openFiles() {
  if (isDesktop) {
    for (const p of await pickFiles('Последовательности и файлы проекта', OPEN_EXT)) await openPath(p)
    return
  }
  const paths = await importFileObjects(await pickBrowserFiles(OPEN_EXT.map((e) => '.' + e).join(',')))
  for (const p of paths) await openPath(p)
}

/** "Add files…": copies into the folder (any files), opens the single one. */
export async function importFiles(folder?: string) {
  const dir = folder ?? getState().folder
  if (!dir) return
  let paths: string[] = []
  if (isDesktop) {
    const picked = await pickFiles('Добавить в папку проекта', null)
    if (!picked.length) return
    try { paths = await rpc<string[]>('fs.copy', [picked, dir]) } catch (e) { fail(e) }
    await refreshTree()
  } else {
    paths = await importFileObjects(await pickBrowserFiles(''), dir)
  }
  if (paths.length === 1) await openPath(paths[0])
}

export async function openDropped(files: FileList, folder?: string) {
  const paths = await importFileObjects(files, folder)
  if (paths.length === 1) await openPath(paths[0])
}
