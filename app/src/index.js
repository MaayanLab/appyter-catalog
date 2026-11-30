import 'bootstrap/dist/css/bootstrap.min.css'
import { load_catalog } from './catalog.js'

// the app's modules read the catalog when they're imported, so it must be loaded first
const app = load_catalog().then(async () => {
  const { default: App } = await import('./App.svelte')
  return new App({
    target: document.body,
    props: {},
  })
})

export default app
