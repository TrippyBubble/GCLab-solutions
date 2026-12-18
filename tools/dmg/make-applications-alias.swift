// The Applications shortcut in the disk image window: a Finder alias with its own icon.
// Finder draws every icon in a window at the same size, but the folder should look smaller than the app,
// so the alias gets the folder icon with transparent margins (the scale is the second argument).
import AppKit

let args = CommandLine.arguments
let out = URL(fileURLWithPath: args[1])
let scale = CGFloat(Double(args[2]) ?? 1)

let target = URL(fileURLWithPath: "/Applications", isDirectory: true)
let bookmark = try target.bookmarkData(options: .suitableForBookmarkFile, includingResourceValuesForKeys: nil, relativeTo: nil)
try? FileManager.default.removeItem(at: out)
try URL.writeBookmarkData(bookmark, to: out)

let folder = NSWorkspace.shared.icon(forFile: target.path)
let side: CGFloat = 1024
let icon = NSImage(size: NSSize(width: side, height: side))
icon.lockFocus()
let inner = side * scale
folder.draw(in: NSRect(x: (side - inner) / 2, y: (side - inner) / 2, width: inner, height: inner))
icon.unlockFocus()
guard NSWorkspace.shared.setIcon(icon, forFile: out.path, options: []) else { fatalError("could not set the icon") }
