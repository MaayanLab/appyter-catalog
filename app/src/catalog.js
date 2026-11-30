// The catalog (`appyters.json`) & site configuration (`config.json`) are fetched at runtime
//  (see index.js) so that the UI doesn't need to be rebuilt when appyters are added or removed.
//  `appyters.json` is served by the appyters-registry in kubernetes, or is a static file
//  (compose/build_appyters.py) otherwise. `config.json` is optional and rendered from the
//  environment when the container starts (see Dockerfile).
const catalog = {
  appyters: [],
  global_tags: [],
}
export default catalog

async function fetch_json(path, fallback) {
  try {
    const res = await fetch(path, { cache: 'no-cache' })
    if (!res.ok) throw new Error(`${path}: ${res.status} ${res.statusText}`)
    return await res.json()
  } catch (e) {
    console.warn(e)
    return fallback
  }
}

function load_script(src) {
  return new Promise((resolve, reject) => {
    const script = document.createElement('script')
    script.src = src
    script.async = true
    script.onload = resolve
    script.onerror = reject
    document.head.appendChild(script)
  })
}

export async function load_catalog() {
  const [appyters, config] = await Promise.all([
    fetch_json('/appyters.json', {}),
    fetch_json('/config.json', {}),
  ])
  // site configuration takes precedence over anything in appyters.json
  Object.assign(catalog, appyters, config)
  if (!Array.isArray(catalog.appyters)) catalog.appyters = []
  if (catalog.ga_id) {
    window.dataLayer = window.dataLayer || []
    window.gtag = function gtag() { window.dataLayer.push(arguments) }
    window.gtag('js', new Date())
    window.gtag('config', catalog.ga_id)
    load_script(`https://www.googletagmanager.com/gtag/js?id=${encodeURIComponent(catalog.ga_id)}`).catch(console.error)
  }
  if (catalog.keycloak !== undefined) {
    try {
      await load_script(`${catalog.keycloak.url}/js/keycloak.js`)
    } catch (e) {
      console.error(e)
    }
  }
  return catalog
}
