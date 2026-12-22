import { useEffect, useState } from 'react'
import { getLang, langs, setLang, watchLang } from './lang'

/** EN · RU · 中文 in the top line of the browser version. */
export function LangSwitch() {
  const [lang, show] = useState(getLang)
  useEffect(() => {
    watchLang()
    const f = () => show(getLang())
    window.addEventListener('gc-lang', f)
    return () => window.removeEventListener('gc-lang', f)
  }, [])
  return (
    <div className="lang-switch" role="group" aria-label="Language" data-notranslate>
      {langs.map((l) => <button key={l.id} className={l.id === lang ? 'on' : ''} aria-pressed={l.id === lang} onClick={() => setLang(l.id)}>{l.label}</button>)}
    </div>
  )
}
