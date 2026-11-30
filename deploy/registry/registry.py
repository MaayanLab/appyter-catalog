#!/usr/bin/env python3
''' appyters-registry: discover appyters running in kubernetes and serve the catalog (/appyters.json)

Appyters register themselves by labeling their Service with `appyters.maayanlab.cloud/appyter=<name>`
(any namespace). The registry periodically lists those services along with their EndpointSlices
(which carry the service's labels) and, for each service with a ready endpoint, fetches the appyter's
catalog metadata (`<prefix>static/appyter-catalog.json`, written by the catalog image layer).
Only appyters which are ready are listed, so they appear once they come up and disappear when removed.

Optional Service annotations:
  appyters.maayanlab.cloud/prefix: the path the appyter is served under (default: /<name>/)
  appyters.maayanlab.cloud/port: the service port name or number to use (default: the first port)

Environment:
  REGISTRY_HOST, REGISTRY_PORT: where to listen (default 0.0.0.0:8080)
  REGISTRY_NAMESPACES: comma separated namespaces to watch (default: all namespaces)
  REGISTRY_INTERVAL: seconds between reconciliations (default 10)
  REGISTRY_METADATA_TTL: seconds after which metadata is re-fetched even if pods didn't change (default 600)
'''
import os
import json
import time
import logging
import threading
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from http.server import ThreadingHTTPServer, BaseHTTPRequestHandler

logger = logging.getLogger('appyters-registry')

LABEL = 'appyters.maayanlab.cloud/appyter'
PREFIX_ANNOTATION = 'appyters.maayanlab.cloud/prefix'
PORT_ANNOTATION = 'appyters.maayanlab.cloud/port'
METADATA_PATH = 'static/appyter-catalog.json'

class KubeSource:
  ''' Lists appyter services & endpoint slices using the kubernetes api
  '''
  def __init__(self, namespaces=None):
    from kubernetes import client, config
    try:
      config.load_incluster_config()
    except config.ConfigException:
      config.load_kube_config()
    self.core = client.CoreV1Api()
    self.discovery = client.DiscoveryV1Api()
    self.namespaces = namespaces

  def _list(self, all_namespaces, namespaced):
    if self.namespaces:
      return [item for ns in self.namespaces for item in namespaced(ns, label_selector=LABEL).items]
    return all_namespaces(label_selector=LABEL).items

  def services(self):
    for svc in self._list(self.core.list_service_for_all_namespaces, self.core.list_namespaced_service):
      yield dict(
        namespace=svc.metadata.namespace,
        name=svc.metadata.name,
        appyter=(svc.metadata.labels or {}).get(LABEL),
        annotations=svc.metadata.annotations or {},
        ports=[dict(name=p.name, port=p.port) for p in (svc.spec.ports or [])],
      )

  def endpoint_slices(self):
    for eps in self._list(self.discovery.list_endpoint_slice_for_all_namespaces, self.discovery.list_namespaced_endpoint_slice):
      yield dict(
        namespace=eps.metadata.namespace,
        service=(eps.metadata.labels or {}).get('kubernetes.io/service-name'),
        ready_addresses=[
          address
          for endpoint in (eps.endpoints or [])
          # ready is nil when unknown, which should be interpreted as ready
          if endpoint.conditions is None or endpoint.conditions.ready is not False
          for address in (endpoint.addresses or [])
        ],
      )

def fetch_json(url, timeout=5):
  with urllib.request.urlopen(url, timeout=timeout) as res:
    return json.load(res)

class Registry:
  def __init__(self, source, fetch=fetch_json, metadata_ttl=600, service_url=None):
    self.source = source
    self.fetch = fetch
    self.metadata_ttl = metadata_ttl
    self.service_url = service_url or (lambda ns, name, port: f"http://{name}.{ns}.svc:{port}")
    self._cache = {} # (namespace, service) -> dict(key=..., fetched=..., metadata=...)
    self._lock = threading.Lock()
    self.catalog = dict(appyters=[])
    self.last_success = None

  def _candidates(self):
    ''' Appyter services with at least one ready endpoint
    '''
    ready = {}
    for eps in self.source.endpoint_slices():
      ready.setdefault((eps['namespace'], eps['service']), set()).update(eps['ready_addresses'])
    for svc in self.source.services():
      addresses = ready.get((svc['namespace'], svc['name']))
      if not svc['appyter'] or not addresses or not svc['ports']: continue
      port_hint = svc['annotations'].get(PORT_ANNOTATION)
      port = next(
        (p['port'] for p in svc['ports'] if port_hint in (p['name'], str(p['port']))),
        svc['ports'][0]['port'],
      )
      prefix = svc['annotations'].get(PREFIX_ANNOTATION) or f"/{svc['appyter']}/"
      prefix = '/' + prefix.strip('/') + '/'
      yield dict(svc, port=port, prefix=prefix, addresses=frozenset(addresses))

  def _metadata(self, candidate):
    ''' Fetch the appyter's metadata, re-using what we have unless its pods changed or it went stale
    '''
    cache_key = (candidate['namespace'], candidate['name'])
    key = (candidate['port'], candidate['prefix'], candidate['addresses'])
    cached = self._cache.get(cache_key)
    if cached and cached['key'] == key and time.time() - cached['fetched'] < self.metadata_ttl:
      return cached['metadata']
    url = self.service_url(candidate['namespace'], candidate['name'], candidate['port']) + candidate['prefix'] + METADATA_PATH
    try:
      metadata = self.fetch(url)
      assert isinstance(metadata, dict) and metadata.get('name'), 'metadata is missing a name'
    except Exception as e:
      logger.warning(f"{candidate['namespace']}/{candidate['name']}: failed to fetch {url}: {e}")
      # keep serving what we had (e.g. a transient error during a rollout)
      return cached['metadata'] if cached else None
    self._cache[cache_key] = dict(key=key, fetched=time.time(), metadata=metadata)
    return metadata

  def reconcile(self):
    candidates = list(self._candidates())
    with ThreadPoolExecutor(max_workers=8) as pool:
      results = list(pool.map(self._metadata, candidates))
    appyters = {}
    for candidate, metadata in sorted(zip(candidates, results), key=lambda r: (r[0]['namespace'], r[0]['name'])):
      if metadata is None: continue
      where = f"{candidate['namespace']}/{candidate['name']}"
      name = metadata['name']
      # the catalog links to appyters by name, so they must be served under /<name>/
      if candidate['prefix'] != f"/{name}/":
        logger.warning(f"{where}: appyter {name!r} is served under {candidate['prefix']!r} instead of '/{name}/', skipping")
        continue
      if name in appyters:
        logger.warning(f"{where}: appyter {name!r} is already provided by {appyters[name][0]}, skipping")
        continue
      appyters[name] = (where, metadata)
    # forget metadata of services which are gone
    current = {(c['namespace'], c['name']) for c in candidates}
    for cache_key in list(self._cache):
      if cache_key not in current: del self._cache[cache_key]
    catalog = dict(appyters=[metadata for _, (_, metadata) in sorted(appyters.items())])
    with self._lock:
      self.catalog = catalog
      self.last_success = time.time()
    return catalog

  def catalog_json(self):
    with self._lock:
      return json.dumps(self.catalog).encode()

  def run(self, interval=10, stop=None):
    stop = stop or threading.Event()
    while not stop.is_set():
      try:
        catalog = self.reconcile()
        logger.debug(f"catalog has {len(catalog['appyters'])} appyters")
      except Exception:
        logger.exception('reconciliation failed')
      stop.wait(interval)

def make_handler(registry, interval):
  class Handler(BaseHTTPRequestHandler):
    def _send(self, status, body, content_type='application/json'):
      self.send_response(status)
      self.send_header('Content-Type', content_type)
      self.send_header('Content-Length', str(len(body)))
      self.send_header('Cache-Control', 'no-cache')
      self.end_headers()
      if self.command != 'HEAD':
        self.wfile.write(body)

    def do_GET(self):
      path = self.path.split('?', 1)[0]
      if path in ('/appyters.json', '/'):
        self._send(200, registry.catalog_json())
      elif path == '/healthz':
        healthy = registry.last_success is not None and time.time() - registry.last_success < 6 * interval
        self._send(200 if healthy else 503, b'ok' if healthy else b'not ready', 'text/plain')
      else:
        self._send(404, b'not found', 'text/plain')

    do_HEAD = do_GET

    def log_message(self, format, *args):
      logger.debug(format % args)
  return Handler

def main():
  logging.basicConfig(level=os.environ.get('REGISTRY_LOG_LEVEL', 'INFO'))
  namespaces = [ns.strip() for ns in os.environ.get('REGISTRY_NAMESPACES', '').split(',') if ns.strip()]
  interval = float(os.environ.get('REGISTRY_INTERVAL', '10'))
  registry = Registry(
    KubeSource(namespaces=namespaces or None),
    metadata_ttl=float(os.environ.get('REGISTRY_METADATA_TTL', '600')),
  )
  threading.Thread(target=registry.run, kwargs=dict(interval=interval), daemon=True).start()
  server = ThreadingHTTPServer(
    (os.environ.get('REGISTRY_HOST', '0.0.0.0'), int(os.environ.get('REGISTRY_PORT', '8080'))),
    make_handler(registry, interval),
  )
  logger.info(f"listening on {server.server_address}")
  server.serve_forever()

if __name__ == '__main__':
  main()
